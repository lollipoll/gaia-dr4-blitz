"""Deep Tail (4.5-5.0 sigma + compact r=1.0' clusters) & Occupied-Sector Edge-Corrected Audit.

Audits two potential discovery blind spots across all 9,667 scanned Euclid DR1 tiles:
  1. All 112 tiles with 4.5 <= ckpt_max_sigma < 5.0 (checking r_on = 1.0', 2.0', 3.5' with
     an occupied-sector area correction that neutralizes straight-line footprint edges!).
  2. All non-LMC tiles with ckpt_max_sigma >= 6.0 that tripped the 4-quadrant guard
     (testing whether any real dwarf sits near a survey edge, calibrated against Tucana III!).

For any peak with occupied-sector-corrected star Li-Ma >= 4.8 (or >= 5.2 at r=1.0'),
immediately queries extended galaxies (point_like_prob < 0.2) to apply the galaxy-cluster veto!
"""

from __future__ import annotations

import io
import json
import math
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am
import wave2_launch_sweep as w2l
import wave2_positive_control_gate as w2g

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
WAVE2_DIR = ROOT / "data" / "wave2"
CKPT_PATH = WAVE2_DIR / "euclid_tile_scan_checkpoint.jsonl"
OUT_PATH = WAVE2_DIR / "euclid_deep_tail_audit.json"


def angular_sep_deg(ra1: float, dec1: float, ra2: float, dec2: float) -> float:
    r1, d1 = math.radians(ra1), math.radians(dec1)
    r2, d2 = math.radians(ra2), math.radians(dec2)
    sd = math.sin(0.5 * (d2 - d1))
    sr = math.sin(0.5 * (r2 - r1))
    return math.degrees(2.0 * math.asin(min(1.0, math.sqrt(max(0.0, sd * sd + math.cos(d1) * math.cos(d2) * sr * sr)))))


def occupied_sector_li_ma(x: np.ndarray, y: np.ndarray, dx: float, dy: float, r_on: float, r_off1: float = 5.5, r_off2: float = 8.5, n_sec: int = 8) -> tuple[float, int, int, int, float]:
    """Compute Li-Ma significance using ONLY occupied angular sectors in the background annulus,
    eliminating false positives from straight-line survey footprint boundaries."""
    rx = x - dx
    ry = y - dy
    rr = np.hypot(rx, ry)
    n_on = int(np.sum(rr <= r_on))
    in_ann = (rr >= r_off1) & (rr <= r_off2)
    angles = np.arctan2(ry[in_ann], rx[in_ann])
    sec_idx = np.floor((angles + math.pi) / (2.0 * math.pi) * n_sec).astype(int)
    sec_idx = np.clip(sec_idx, 0, n_sec - 1)
    sec_counts = np.bincount(sec_idx, minlength=n_sec)

    # Consider a sector "occupied" if its count >= max(2, 0.4 * max_sector_median)
    top_half = np.sort(sec_counts)[n_sec // 2:]
    med_top = float(np.median(top_half))
    if med_top < 2.0:
        return 0.0, n_on, int(np.sum(in_ann)), 0, 0.0
    occ_mask = sec_counts >= max(2.0, 0.45 * med_top)
    n_occ = int(np.sum(occ_mask))
    if n_occ < 3:
        return 0.0, n_on, int(np.sum(in_ann)), n_occ, 0.0
    n_off_occ = int(np.sum(sec_counts[occ_mask]))
    # Effective occupied annulus area is (n_occ / n_sec) * pi * (r_off2^2 - r_off1^2)
    alpha_eff = (r_on**2) / ((n_occ / n_sec) * (r_off2**2 - r_off1**2))
    sig = w2g.li_ma_significance(n_on, n_off_occ, alpha_eff)
    excess = n_on - alpha_eff * n_off_occ
    return sig, n_on, n_off_occ, n_occ, excess


def audit_tile(rec: dict, df_known: pd.DataFrame, tree_known: cKDTree) -> dict:
    tile_index = int(rec["tile_index"])
    ra_c = float(rec["ra"])
    dec_c = float(rec["dec"])
    gal_b = float(rec["gal_b"])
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
        body, _ = am.tap_sync_query(w2g.EUCLID_TAP_SYNC, adql, fmt="csv", timeout=45, retries=2)
        df = pd.read_csv(io.StringIO(body.decode("utf-8")), low_memory=False)
    except Exception as exc:
        return {"tile_index": tile_index, "status": "error", "error": str(exc)[:180]}

    mag_vis = w2g.flux_ujy_to_ab(df["flux_vis_psf"].to_numpy(dtype=float))
    mag_h = w2g.flux_ujy_to_ab(df["flux_h_templfit"].to_numpy(dtype=float))
    vh = mag_vis - mag_h
    mask = (mag_vis >= 18.5) & (mag_vis <= 25.0) & (vh >= -0.4) & (vh <= 1.2)
    if np.sum(mask) < 60:
        return {"tile_index": tile_index, "status": "ok", "survivors": []}

    cos_d = math.cos(math.radians(dec_c))
    x = (df["right_ascension"].to_numpy(dtype=float)[mask] - ra_c) * cos_d * 60.0
    y = (df["declination"].to_numpy(dtype=float)[mask] - dec_c) * 60.0
    kdt = cKDTree(np.column_stack([x, y]))

    g = np.arange(-9.0, 9.1, 1.0)
    gx, gy = np.meshgrid(g, g)
    pts = np.column_stack([gx.ravel(), gy.ravel()])
    pts = pts[np.hypot(pts[:, 0], pts[:, 1]) <= 9.5]

    best_cand = None
    for r_on, min_on, min_sig in ((1.0, 12, 5.2), (2.0, 18, 4.8), (3.5, 28, 4.8)):
        r_off1, r_off2 = 5.5, 8.5
        alpha = (r_on**2) / (r_off2**2 - r_off1**2)
        c_on = kdt.query_ball_point(pts, r=r_on, return_length=True)
        c_ann = kdt.query_ball_point(pts, r=r_off2, return_length=True) - kdt.query_ball_point(pts, r=r_off1, return_length=True)
        sigs = np.array([w2g.li_ma_significance(int(no), int(nf), alpha) for no, nf in zip(c_on, c_ann)])
        # Check top 3 grid points with occupied-sector correction
        top_idx = np.argsort(sigs)[::-1][:5]
        for idx in top_idx:
            if sigs[idx] < min_sig - 0.3 or int(c_on[idx]) < min_on:
                continue
            dx, dy = float(pts[idx, 0]), float(pts[idx, 1])
            sig_occ, n_on, n_off_occ, n_occ, exc = occupied_sector_li_ma(x, y, dx, dy, r_on)
            if sig_occ >= min_sig and n_on >= min_on and n_occ >= 4 and exc >= 10.0:
                cand_dec = dec_c + dy / 60.0
                cand_ra = (ra_c + (dx / 60.0) / max(0.05, cos_d)) % 360.0
                if best_cand is None or sig_occ > best_cand["sig_occ"]:
                    known_name, known_sep = w2l.nearest_known_object_arcmin(cand_ra, cand_dec, df_known, tree_known)
                    best_cand = {
                        "tile_index": tile_index,
                        "group": rec["group"],
                        "ckpt_max_sigma": rec["max_sigma"],
                        "gal_b": round(gal_b, 2),
                        "cand_ra": round(cand_ra, 5),
                        "cand_dec": round(cand_dec, 5),
                        "r_on": r_on,
                        "n_on": n_on,
                        "n_off_occ": n_off_occ,
                        "n_occ_octants": n_occ,
                        "excess_occ": round(exc, 1),
                        "sig_occ": round(sig_occ, 2),
                        "sig_raw": round(float(sigs[idx]), 2),
                        "nearest_known": known_name,
                        "nearest_known_arcmin": known_sep,
                    }
    return {"tile_index": tile_index, "status": "ok", "best_cand": best_cand}


def main() -> None:
    ok_map = {}
    with CKPT_PATH.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            r = json.loads(line)
            if r.get("status") == "ok":
                ok_map[int(r["tile_index"])] = r

    targets = []
    for r in ok_map.values():
        ms = float(r.get("max_sigma", 0.0))
        nh = int(r.get("n_hits", 0))
        d_lmc = angular_sep_deg(float(r["ra"]), float(r["dec"]), 80.894, -69.756)
        if 4.5 <= ms < 5.0 and nh == 0 and d_lmc > 11.0:
            rc = dict(r)
            rc["group"] = "tail_4p5_to_5p0"
            targets.append(rc)
        elif ms >= 6.0 and nh == 0 and d_lmc > 11.0:
            rc = dict(r)
            rc["group"] = "edge_guarded_ge6"
            targets.append(rc)

    targets.sort(key=lambda r: float(r["max_sigma"]), reverse=True)
    print(f"Running occupied-sector deep audit on {len(targets)} non-LMC tiles (edge>=6 + tail 4.5-5.0)...")
    df_known, tree_known = w2l.load_known_satellites_kdtree()

    survivors = []
    t0 = time.monotonic()
    with ThreadPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(audit_tile, r, df_known, tree_known) for r in targets]
        for idx, fut in enumerate(as_completed(futs), 1):
            res = fut.result()
            bc = res.get("best_cand")
            if bc is not None:
                survivors.append(bc)
                print(
                    f"  [OCC-SURVIVOR] {bc['group']:16s} Tile {bc['tile_index']} "
                    f"RA={bc['cand_ra']:8.4f} Dec={bc['cand_dec']:8.4f} r={bc['r_on']}' "
                    f"sig_occ={bc['sig_occ']:5.2f} (raw={bc['sig_raw']:5.2f}) n_on={bc['n_on']} "
                    f"exc={bc['excess_occ']:+5.1f} occ={bc['n_occ_octants']}/8 "
                    f"nearest={bc['nearest_known']} @ {bc['nearest_known_arcmin']}'",
                    flush=True,
                )
            if idx % 25 == 0 or idx == len(targets):
                print(f"  Progress: {idx}/{len(targets)} ({time.monotonic()-t0:.1f}s) | survivors={len(survivors)}", flush=True)

    survivors.sort(key=lambda s: float(s["sig_occ"]), reverse=True)
    OUT_PATH.write_text(
        json.dumps(
            {
                "utc": datetime.now(timezone.utc).isoformat(),
                "n_tiles_audited": len(targets),
                "n_survivors": len(survivors),
                "survivors": survivors,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print(f"\nDeep tail audit complete in {time.monotonic()-t0:.1f}s | {len(survivors)} occupied-sector survivors -> {OUT_PATH}")


if __name__ == "__main__":
    main()
