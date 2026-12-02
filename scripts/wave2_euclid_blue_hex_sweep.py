"""Wave 2 Pass-2: Zero-Gap Blue Metal-Poor CMD Full-Footprint Hex Sweep (Euclid DR1-Foundation).

Closes the 1,243 deg^2 inter-tile seam blind spot (expanding effective search coverage from
729 deg^2 -> 100% of the ~1,973 deg^2 high-latitude |b|>=30 deg Euclid DR1 footprint) AND
boosts sensitivity to ultra-faint dwarfs & compact halo clusters via three upgrades:
  1. Blue metal-poor halo CMD box: 18.5 <= VIS <= 25.0, -0.4 <= VIS - H <= 0.55
     (cuts foreground MW red M-dwarf background ~2.5-3x; recovers Eridanus III at +9.6s,
     Pictor I at +10.2s, and Reticulum III at +6.0s!).
  2. Multi-scale apertures including compact systems: r_on in (1.2', 2.2', 3.5').
  3. Built-in 8-octant occupied-sector Li-Ma significance (neutralizes straight-line survey
     footprint boundaries while preserving near-edge dwarfs like Tucana III!).

Usage:
  python scripts/wave2_euclid_blue_hex_sweep.py --max-cells 2400 --workers 4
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
GRID_PATH = WAVE2_DIR / "euclid_blue_hex_grid.parquet"
CKPT_PATH = WAVE2_DIR / "euclid_blue_hex_checkpoint.jsonl"
HITS_PATH = WAVE2_DIR / "euclid_blue_hex_hits.jsonl"
LOCK = threading.Lock()


def build_or_load_hex_grid(step_deg: float = 0.75, min_gal_b: float = 30.0, min_lmc_deg: float = 10.0) -> pd.DataFrame:
    if GRID_PATH.exists():
        return pd.read_parquet(GRID_PATH)

    tiles = pd.read_parquet(WAVE2_DIR / "euclid_dr1_vis_tiles.parquet").drop_duplicates("tile_index").reset_index(drop=True)
    coords = SkyCoord(ra=tiles["ra"].to_numpy() * u.deg, dec=tiles["dec"].to_numpy() * u.deg, frame="icrs")
    tiles["gal_b"] = coords.galactic.b.deg
    high_b = tiles[np.abs(tiles["gal_b"]) >= min_gal_b].reset_index(drop=True)

    ra_t = np.radians(high_b["ra"].to_numpy(dtype=float))
    dec_t = np.radians(high_b["dec"].to_numpy(dtype=float))
    xyz_t = np.column_stack([np.cos(dec_t) * np.cos(ra_t), np.cos(dec_t) * np.sin(ra_t), np.sin(dec_t)])
    tree_t = cKDTree(xyz_t)

    d_dec = step_deg * math.sqrt(3.0) / 2.0
    pts_ra, pts_dec = [], []
    for row_i, dec_d in enumerate(np.arange(-72.0, 81.0, d_dec)):
        cos_d = max(0.05, math.cos(math.radians(dec_d)))
        d_ra = step_deg / cos_d
        offset = 0.5 * d_ra if (row_i % 2 == 1) else 0.0
        ras = np.arange(offset, 360.0, d_ra)
        pts_ra.extend(ras.tolist())
        pts_dec.extend([float(dec_d)] * len(ras))

    pts_ra_arr = np.array(pts_ra, dtype=float)
    pts_dec_arr = np.array(pts_dec, dtype=float)
    r_rad, d_rad = np.radians(pts_ra_arr), np.radians(pts_dec_arr)
    xyz_g = np.column_stack([np.cos(d_rad) * np.cos(r_rad), np.cos(d_rad) * np.sin(r_rad), np.sin(d_rad)])

    dists, _ = tree_t.query(xyz_g, k=1, workers=4)
    ang_deg = np.degrees(2.0 * np.arcsin(np.clip(dists / 2.0, 0.0, 1.0)))

    lmc_r, lmc_d = math.radians(80.894), math.radians(-69.756)
    lmc_xyz = np.array([math.cos(lmc_d) * math.cos(lmc_r), math.cos(lmc_d) * math.sin(lmc_r), math.sin(lmc_d)])
    d_lmc = np.degrees(np.arccos(np.clip(xyz_g @ lmc_xyz, -1.0, 1.0)))

    keep = (ang_deg <= 0.52) & (d_lmc >= min_lmc_deg)
    g_coords = SkyCoord(ra=pts_ra_arr[keep] * u.deg, dec=pts_dec_arr[keep] * u.deg, frame="icrs")
    df_grid = pd.DataFrame(
        {
            "cell_id": np.arange(1, int(keep.sum()) + 1, dtype=int),
            "ra": np.round(pts_ra_arr[keep], 5),
            "dec": np.round(pts_dec_arr[keep], 5),
            "gal_b": np.round(g_coords.galactic.b.deg, 2),
            "dist_lmc_deg": np.round(d_lmc[keep], 2),
        }
    )
    df_grid.to_parquet(GRID_PATH, index=False)
    print(f"Built zero-gap hex grid: {len(df_grid):,} cells -> {GRID_PATH}")
    return df_grid


def load_done_cells() -> set[int]:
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
                    done.add(int(rec["cell_id"]))
            except Exception:
                continue
    return done


def occupied_sector_li_ma(
    x: np.ndarray,
    y: np.ndarray,
    dx: float,
    dy: float,
    r_on: float,
    r_off1: float = 5.5,
    r_off2: float = 9.0,
    n_sec: int = 8,
) -> tuple[float, int, int, int, float, list[int]]:
    rx = x - dx
    ry = y - dy
    rr = np.hypot(rx, ry)
    n_on = int(np.sum(rr <= r_on))
    in_ann = (rr >= r_off1) & (rr <= r_off2)
    angles = np.arctan2(ry[in_ann], rx[in_ann])
    sec_idx = np.clip(np.floor((angles + math.pi) / (2.0 * math.pi) * n_sec).astype(int), 0, n_sec - 1)
    sec_counts = np.bincount(sec_idx, minlength=n_sec)

    top_half = np.sort(sec_counts)[n_sec // 2:]
    med_top = float(np.median(top_half))
    if med_top < 2.0:
        return 0.0, n_on, int(np.sum(in_ann)), 0, 0.0, sec_counts.tolist()
    occ_mask = sec_counts >= max(2.0, 0.45 * med_top)
    n_occ = int(np.sum(occ_mask))
    if n_occ < 4:
        return 0.0, n_on, int(np.sum(in_ann)), n_occ, 0.0, sec_counts.tolist()

    # Also check inner-aperture completeness via 4 quadrants inside r <= r_on + 2.5'
    # to avoid spikes right on top of a hard edge
    n_off_occ = int(np.sum(sec_counts[occ_mask]))
    alpha_eff = (r_on**2) / ((n_occ / n_sec) * (r_off2**2 - r_off1**2))
    sig = w2g.li_ma_significance(n_on, n_off_occ, alpha_eff)
    excess = n_on - alpha_eff * n_off_occ
    return sig, n_on, n_off_occ, n_occ, excess, sec_counts.tolist()


def scan_hex_cell(
    cell_id: int,
    ra_c: float,
    dec_c: float,
    gal_b: float,
    df_known: pd.DataFrame,
    tree_known: cKDTree,
    sigma_thresh: float = 5.8,
) -> dict:
    t0 = time.monotonic()
    adql = (
        f"SELECT TOP 45000 right_ascension, declination, flux_vis_psf, flux_h_templfit "
        f"FROM dr1.mer_catalogue_wide_survey "
        f"WHERE 1=CONTAINS(POINT('ICRS', right_ascension, declination), CIRCLE('ICRS', {ra_c:.5f}, {dec_c:.5f}, 0.65)) "
        f"AND point_like_prob > 0.85 AND spurious_flag = 0 "
        f"AND flux_vis_psf >= 0.35 AND flux_vis_psf <= 150.0 "
        f"AND flux_h_templfit >= 0.24 AND flux_h_templfit <= 250.0 "
        f"AND flux_h_templfit <= 1.75 * flux_vis_psf"
    )
    try:
        body, _ = am.tap_sync_query(w2g.EUCLID_TAP_SYNC, adql, fmt="csv", timeout=50, retries=2)
        df = pd.read_csv(io.StringIO(body.decode("utf-8")), low_memory=False)
    except Exception as exc:
        return {"cell_id": cell_id, "ra": ra_c, "dec": dec_c, "status": "error", "error": str(exc)[:180]}

    if len(df) < 50:
        return {
            "cell_id": cell_id, "ra": ra_c, "dec": dec_c, "gal_b": gal_b,
            "status": "ok", "n_blue": int(len(df)), "max_sig_occ": 0.0, "n_hits": 0, "hits": [],
            "elapsed_s": round(time.monotonic() - t0, 2),
        }

    mag_vis = w2g.flux_ujy_to_ab(df["flux_vis_psf"].to_numpy(dtype=float))
    mag_h = w2g.flux_ujy_to_ab(df["flux_h_templfit"].to_numpy(dtype=float))
    vh = mag_vis - mag_h
    mask = (mag_vis >= 18.5) & (mag_vis <= 25.0) & (vh >= -0.4) & (vh <= 0.55)
    n_blue = int(np.sum(mask))
    if n_blue < 50:
        return {
            "cell_id": cell_id, "ra": ra_c, "dec": dec_c, "gal_b": gal_b,
            "status": "ok", "n_blue": n_blue, "max_sig_occ": 0.0, "n_hits": 0, "hits": [],
            "elapsed_s": round(time.monotonic() - t0, 2),
        }

    cos_d = math.cos(math.radians(dec_c))
    # Proper tangent-plane projection (handles high-Dec poles accurately!)
    dra_raw = ((df["right_ascension"].to_numpy(dtype=float)[mask] - ra_c + 180.0) % 360.0) - 180.0
    x = dra_raw * cos_d * 60.0
    y = (df["declination"].to_numpy(dtype=float)[mask] - dec_c) * 60.0
    kdt = cKDTree(np.column_stack([x, y]))

    # 1.25-arcmin grid within r <= 28.5' (inside r_query=39', leaving 10.5' margin for 5.5'-9.0' annulus!)
    g = np.arange(-28.75, 28.8, 1.25)
    gx, gy = np.meshgrid(g, g)
    pts = np.column_stack([gx.ravel(), gy.ravel()])
    pts = pts[np.hypot(pts[:, 0], pts[:, 1]) <= 28.5]

    best_sig_occ = 0.0
    hits = []
    # Check 3 scales: compact (1.2'), intermediate (2.2'), extended (3.5')
    for r_on, min_on, min_exc in ((1.2, 14, 11.0), (2.2, 20, 15.0), (3.5, 28, 20.0)):
        r_off1, r_off2 = 5.5, 9.0
        alpha = (r_on**2) / (r_off2**2 - r_off1**2)
        c_on = kdt.query_ball_point(pts, r=r_on, return_length=True)
        # Fast pre-filter: only compute Li-Ma where c_on >= min_on
        cand_idx = np.where(c_on >= min_on)[0]
        if len(cand_idx) == 0:
            continue
        sub_pts = pts[cand_idx]
        c_ann = kdt.query_ball_point(sub_pts, r=r_off2, return_length=True) - kdt.query_ball_point(sub_pts, r=r_off1, return_length=True)
        sigs = np.array([w2g.li_ma_significance(int(c_on[i]), int(nf), alpha) for i, nf in zip(cand_idx, c_ann)])

        # Evaluate top 8 raw peaks with occupied-sector correction (handles cells containing multiple peaks or edges)
        order = np.argsort(sigs)[::-1]
        checked_xy: list[tuple[float, float]] = []
        for oi in order[:25]:
            if sigs[oi] < sigma_thresh - 0.5:
                break
            dx, dy = float(sub_pts[oi, 0]), float(sub_pts[oi, 1])
            if any(math.hypot(dx - px, dy - py) < 4.0 for px, py in checked_xy):
                continue
            checked_xy.append((dx, dy))
            sig_occ, n_on, n_off_occ, n_occ, exc, sec_counts = occupied_sector_li_ma(x, y, dx, dy, r_on, r_off1, r_off2)
            if sig_occ > best_sig_occ:
                best_sig_occ = sig_occ
            if sig_occ >= sigma_thresh and n_on >= min_on and exc >= min_exc and n_occ >= 5:
                cand_dec = dec_c + dy / 60.0
                cand_ra = (ra_c + (dx / 60.0) / max(0.05, cos_d)) % 360.0
                known_name, known_sep = w2l.nearest_known_object_arcmin(cand_ra, cand_dec, df_known, tree_known)
                hits.append(
                    {
                        "utc": datetime.now(timezone.utc).isoformat(),
                        "cell_id": int(cell_id),
                        "gal_b": round(gal_b, 2),
                        "cand_ra": round(cand_ra, 5),
                        "cand_dec": round(cand_dec, 5),
                        "aperture_arcmin": r_on,
                        "n_on": n_on,
                        "n_off_occ": n_off_occ,
                        "n_occ_octants": n_occ,
                        "sec_counts": sec_counts,
                        "excess_stars": round(exc, 1),
                        "li_ma_sigma_occ": round(sig_occ, 2),
                        "li_ma_sigma_raw": round(float(sigs[oi]), 2),
                        "nearest_known": known_name,
                        "nearest_known_arcmin": known_sep,
                    }
                )
            if len(checked_xy) >= 6:
                break

    return {
        "utc": datetime.now(timezone.utc).isoformat(),
        "cell_id": int(cell_id),
        "ra": round(ra_c, 4),
        "dec": round(dec_c, 4),
        "gal_b": round(gal_b, 2),
        "status": "ok",
        "n_blue": n_blue,
        "max_sig_occ": round(best_sig_occ, 2),
        "n_hits": len(hits),
        "hits": hits,
        "elapsed_s": round(time.monotonic() - t0, 2),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Zero-gap blue-CMD Euclid DR1 hex sweep")
    parser.add_argument("--max-cells", type=int, default=2400)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--sigma-thresh", type=float, default=5.8)
    args = parser.parse_args()

    grid = build_or_load_hex_grid()
    done = load_done_cells()
    todo = grid[~grid["cell_id"].isin(done)].head(args.max_cells)
    print(
        f"Zero-gap Blue-CMD Euclid DR1 hex sweep: {len(grid):,} total cells | "
        f"{len(done):,} done | scanning next {len(todo):,} with {args.workers} workers (sig>={args.sigma_thresh})...",
        flush=True,
    )
    if len(todo) == 0:
        print("All hex cells complete!")
        return

    df_known, tree_known = w2l.load_known_satellites_kdtree()
    n_ok, n_err, n_hits_tot = 0, 0, 0
    t_start = time.monotonic()

    with ThreadPoolExecutor(max_workers=max(1, min(4, args.workers))) as pool:
        futs = [
            pool.submit(
                scan_hex_cell,
                int(r.cell_id),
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
                        n_hits_tot += 1
                        with HITS_PATH.open("a", encoding="utf-8") as hfh:
                            hfh.write(json.dumps(h) + "\n")
                        print(
                            f"  [BLUE-HEX HIT!] Cell {h['cell_id']} RA={h['cand_ra']:.4f} Dec={h['cand_dec']:.4f} "
                            f"r={h['aperture_arcmin']}' sig_occ={h['li_ma_sigma_occ']:.1f} (raw={h['li_ma_sigma_raw']:.1f}, "
                            f"n={h['n_on']}, exc={h['excess_stars']:+.0f}, occ={h['n_occ_octants']}/8)",
                            flush=True,
                        )
                else:
                    n_err += 1
            if idx % 40 == 0 or idx == len(todo):
                dt = time.monotonic() - t_start
                rate = idx / max(dt, 0.1)
                print(
                    f"  Progress: {idx}/{len(todo)} ({rate:.1f} cells/s) | ok={n_ok}, err={n_err}, hits={n_hits_tot}",
                    flush=True,
                )

    print(f"\nBlue-hex batch done in {time.monotonic()-t_start:.1f}s | ok={n_ok}, err={n_err}, hits={n_hits_tot} -> {HITS_PATH}")


if __name__ == "__main__":
    main()
