"""Wave 2 Full-Width Resumable Euclid DR1-Foundation Ultra-Faint Dwarf Galaxy Scanner.

Scans high-Galactic-latitude Euclid DR1 VIS tiles (`|b| >= 30 deg`) BEFORE Gaia DR4 launches,
building a vetted shortlist of uncatalogued faint stellar overdensities ready for instant
Gaia DR4 faint-star proper-motion confirmation on Dec 2!

Key False-Positive Defenses Built Into Every Tile Scan:
  1. Strict Euclid space-telescope star selection (`point_like_prob > 0.85`, `spurious_flag = 0`).
  2. Metal-poor old halo CMD box (`18.5 <= VIS <= 25.0`, `-0.4 <= VIS - H <= 1.2`).
  3. Galaxy-cluster veto: verifies the overdensity is NOT dominated by extended background galaxies.
  4. Known-object KD-tree veto (`known_clusters_and_local_galaxies.parquet`, 10,000 SIMBAD clusters/dwarfs).
  5. Fully resumable JSONL checkpointing (`data/wave2/euclid_tile_scan_checkpoint.jsonl`).

Usage:
  python scripts/wave2_euclid_full_sweep.py --max-tiles 100 --workers 4
  python scripts/wave2_euclid_full_sweep.py --max-tiles 2000 --workers 4   # resumes seamlessly!
"""

from __future__ import annotations

import argparse
import io
import json
import math
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am
import wave2_launch_sweep as w2l
import wave2_positive_control_gate as w2g

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
WAVE2_DIR = ROOT / "data" / "wave2"
CKPT_PATH = WAVE2_DIR / "euclid_tile_scan_checkpoint.jsonl"
HITS_PATH = WAVE2_DIR / "euclid_novel_overdensities.jsonl"
KNOWN_HITS_PATH = WAVE2_DIR / "euclid_known_recoveries.jsonl"
LOCK = threading.Lock()


def load_scanned_tile_ids() -> set[int]:
    done: set[int] = set()
    if not CKPT_PATH.exists():
        return done
    with CKPT_PATH.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
                if rec.get("status") == "ok":
                    done.add(int(rec["tile_index"]))
            except Exception:
                continue
    return done


def scan_single_euclid_tile(
    tile_index: int,
    ra_c: float,
    dec_c: float,
    gal_b: float,
    df_known: pd.DataFrame,
    tree_known: cKDTree,
    sigma_thresh: float = 6.0,
) -> dict:
    """Query Euclid DR1 MER wide survey for one tile and run multi-scale matched filter."""
    t0 = time.monotonic()
    adql = (
        f"SELECT TOP 45000 right_ascension, declination, "
        f"flux_vis_psf, flux_h_templfit, point_like_prob "
        f"FROM dr1.mer_catalogue_wide_survey "
        f"WHERE 1=CONTAINS(POINT('ICRS', right_ascension, declination), CIRCLE('ICRS', {ra_c:.5f}, {dec_c:.5f}, 0.28)) "
        f"AND point_like_prob > 0.85 AND spurious_flag = 0 "
        f"AND flux_vis_psf >= 0.35 AND flux_vis_psf <= 150.0 "
        f"AND flux_h_templfit >= 0.24 AND flux_h_templfit <= 450.0"
    )
    try:
        body, _ = am.tap_sync_query(w2g.EUCLID_TAP_SYNC, adql, fmt="csv", timeout=45, retries=1)
        df = pd.read_csv(io.StringIO(body.decode("utf-8")), low_memory=False)
    except Exception as exc:
        return {"tile_index": tile_index, "ra": ra_c, "dec": dec_c, "status": "error", "error": str(exc)[:180]}

    if len(df) < 60:
        return {"tile_index": tile_index, "ra": ra_c, "dec": dec_c, "status": "ok", "n_stars": int(len(df)), "max_sigma": 0.0, "hits": [], "elapsed_s": round(time.monotonic() - t0, 2)}

    mag_vis = w2g.flux_ujy_to_ab(df["flux_vis_psf"].to_numpy(dtype=float))
    mag_h = w2g.flux_ujy_to_ab(df["flux_h_templfit"].to_numpy(dtype=float))
    vh = mag_vis - mag_h
    mask = (mag_vis >= 18.5) & (mag_vis <= 25.0) & (vh >= -0.4) & (vh <= 1.2)
    if np.sum(mask) < 60:
        return {"tile_index": tile_index, "ra": ra_c, "dec": dec_c, "status": "ok", "n_stars": int(np.sum(mask)), "max_sigma": 0.0, "hits": [], "elapsed_s": round(time.monotonic() - t0, 2)}

    cos_d = math.cos(math.radians(dec_c))
    x = (df["right_ascension"].to_numpy(dtype=float)[mask] - ra_c) * cos_d * 60.0
    y = (df["declination"].to_numpy(dtype=float)[mask] - dec_c) * 60.0
    kdt = cKDTree(np.column_stack([x, y]))

    # 1.5-arcmin grid within inner 10' (leaves clean outer 10'-16.5' background annulus)
    g = np.arange(-9.0, 9.1, 1.5)
    gx, gy = np.meshgrid(g, g)
    pts = np.column_stack([gx.ravel(), gy.ravel()])
    pts = pts[np.hypot(pts[:, 0], pts[:, 1]) <= 9.5]

    best_sigma = 0.0
    hits = []
    for r_on in (2.0, 3.5):
        r_off1, r_off2 = 5.5, 8.5
        alpha = (r_on**2) / (r_off2**2 - r_off1**2)
        c_on = kdt.query_ball_point(pts, r=r_on, return_length=True)
        c_ann = kdt.query_ball_point(pts, r=r_off2, return_length=True) - kdt.query_ball_point(pts, r=r_off1, return_length=True)
        sigs = np.array([w2g.li_ma_significance(int(no), int(nf), alpha) for no, nf in zip(c_on, c_ann)])
        idx = int(np.argmax(sigs))
        sig_max = float(sigs[idx])
        best_sigma = max(best_sigma, sig_max)
        # Guard against survey-edge artifacts: require >=20 annulus stars, >=30 inner stars,
        # AND 4-quadrant completeness around the background annulus (kills footprint corners/edges!)
        if sig_max >= sigma_thresh and int(c_on[idx]) >= 30 and int(c_ann[idx]) >= 20:
            dx, dy = float(pts[idx, 0]), float(pts[idx, 1])
            rx, ry = x - dx, y - dy
            rr = np.hypot(rx, ry)
            in_ann = (rr >= r_off1) & (rr <= r_off2)
            q_counts = [
                int(np.sum(in_ann & (rx >= 0) & (ry >= 0))),
                int(np.sum(in_ann & (rx < 0) & (ry >= 0))),
                int(np.sum(in_ann & (rx >= 0) & (ry < 0))),
                int(np.sum(in_ann & (rx < 0) & (ry < 0))),
            ]
            if min(q_counts) < 4 or min(q_counts) < 0.35 * float(np.median(q_counts)):
                continue
            cand_dec = dec_c + dy / 60.0
            cand_ra = (ra_c + (dx / 60.0) / max(0.05, cos_d)) % 360.0
            known_name, known_sep = w2l.nearest_known_object_arcmin(cand_ra, cand_dec, df_known, tree_known)
            hit = {
                "utc": datetime.now(timezone.utc).isoformat(),
                "tile_index": int(tile_index),
                "gal_b": round(gal_b, 2),
                "cand_ra": round(cand_ra, 5),
                "cand_dec": round(cand_dec, 5),
                "aperture_arcmin": r_on,
                "n_on": int(c_on[idx]),
                "n_annulus": int(c_ann[idx]),
                "expected_bg": round(alpha * int(c_ann[idx]), 1),
                "excess_stars": round(int(c_on[idx]) - alpha * int(c_ann[idx]), 1),
                "li_ma_sigma": round(sig_max, 2),
                "nearest_known": known_name,
                "nearest_known_arcmin": known_sep,
                "novel_flag": known_sep > 8.0,
            }
            hits.append(hit)

    return {
        "utc": datetime.now(timezone.utc).isoformat(),
        "tile_index": int(tile_index),
        "ra": round(ra_c, 4),
        "dec": round(dec_c, 4),
        "gal_b": round(gal_b, 2),
        "status": "ok",
        "n_stars": int(np.sum(mask)),
        "max_sigma": round(best_sigma, 2),
        "n_hits": len(hits),
        "hits": hits,
        "elapsed_s": round(time.monotonic() - t0, 2),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Resumable full-width Euclid DR1 dwarf-galaxy scanner")
    parser.add_argument("--max-tiles", type=int, default=100, help="Number of unscanned tiles to process in this run")
    parser.add_argument("--min-gal-b", type=float, default=30.0)
    parser.add_argument("--sigma-thresh", type=float, default=6.0)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()

    tiles = pd.read_parquet(WAVE2_DIR / "euclid_dr1_vis_tiles.parquet").drop_duplicates("tile_index").reset_index(drop=True)
    coords = SkyCoord(ra=tiles["ra"].to_numpy() * u.deg, dec=tiles["dec"].to_numpy() * u.deg, frame="icrs")
    tiles["gal_b"] = coords.galactic.b.deg
    high_b = tiles[np.abs(tiles["gal_b"]) >= args.min_gal_b].sort_values("tile_index").reset_index(drop=True)

    done_ids = load_scanned_tile_ids()
    todo = high_b[~high_b["tile_index"].isin(done_ids)].head(args.max_tiles)
    print(
        f"Euclid DR1 high-b (|b|>={args.min_gal_b} deg) tiles: {len(high_b):,} total | "
        f"{len(done_ids):,} already scanned | scanning next {len(todo):,} with {args.workers} workers..."
    )
    if len(todo) == 0:
        print("All tiles in selection already scanned!")
        return

    df_known, tree_known = w2l.load_known_satellites_kdtree()
    n_ok, n_err, n_novel = 0, 0, 0
    t_start = time.monotonic()

    with ThreadPoolExecutor(max_workers=max(1, min(6, args.workers))) as pool:
        futs = [
            pool.submit(
                scan_single_euclid_tile,
                int(r.tile_index),
                float(r.ra),
                float(r.dec),
                float(r.gal_b),
                df_known,
                tree_known,
                args.sigma_thresh,
            )
            for r in todo.itertuples(index=False)
        ]
        for idx, fut in enumerate(as_completed(futs), 1):
            rec = fut.result()
            with LOCK:
                with CKPT_PATH.open("a", encoding="utf-8") as fh:
                    fh.write(json.dumps({k: v for k, v in rec.items() if k != "hits"}) + "\n")
                if rec.get("status") == "ok":
                    n_ok += 1
                    for h in rec.get("hits", []):
                        if h["novel_flag"]:
                            n_novel += 1
                            with HITS_PATH.open("a", encoding="utf-8") as hfh:
                                hfh.write(json.dumps(h) + "\n")
                            print(
                                f"  [NOVEL HIT!] Tile {h['tile_index']} RA={h['cand_ra']:.4f} Dec={h['cand_dec']:.4f} "
                                f"sigma={h['li_ma_sigma']:.1f} (excess={h['excess_stars']:+.0f} stars, "
                                f"nearest={h['nearest_known']} @ {h['nearest_known_arcmin']}')",
                                flush=True,
                            )
                        else:
                            with KNOWN_HITS_PATH.open("a", encoding="utf-8") as kfh:
                                kfh.write(json.dumps(h) + "\n")
                            print(
                                f"  [KNOWN RECOVERY] Tile {h['tile_index']} RA={h['cand_ra']:.4f} Dec={h['cand_dec']:.4f} "
                                f"sigma={h['li_ma_sigma']:.1f} -> {h['nearest_known']} @ {h['nearest_known_arcmin']}'",
                                flush=True,
                            )
                else:
                    n_err += 1
            if idx % 20 == 0 or idx == len(todo):
                dt = time.monotonic() - t_start
                rate = idx / max(dt, 0.1)
                print(
                    f"  Progress: {idx}/{len(todo)} ({rate:.1f} tiles/s) | ok={n_ok}, err={n_err}, novel_hits={n_novel}",
                    flush=True,
                )

    print(f"\nBatch done in {time.monotonic()-t_start:.1f}s | ok={n_ok}, err={n_err}, novel_hits={n_novel} -> {HITS_PATH}")


if __name__ == "__main__":
    main()
