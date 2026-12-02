"""Targeted deep re-inspection of all Euclid DR1 tiles with max_sigma >= 5.0
that were not already logged in euclid_novel_overdensities.jsonl.

Specifically inspects:
  1. All tiles with max_sigma >= 6.0 and n_hits == 0 (diagnosing exact rejection reason:
     survey-edge 4-quadrant guard vs low n_on vs low annulus vs known object).
  2. All tiles with 5.0 <= max_sigma < 6.0 (checking for subtle ultra-faint dwarfs
     with 5.0 <= sigma < 6.0 or compact systems with 15 <= n_on < 30).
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
OUT_PATH = WAVE2_DIR / "euclid_5sigma_deep_audit.json"


def rescan_tile(rec: dict, df_known: pd.DataFrame, tree_known: cKDTree) -> dict:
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
        return {"tile_index": tile_index, "status": "ok", "n_stars": int(np.sum(mask)), "peaks": []}

    cos_d = math.cos(math.radians(dec_c))
    x = (df["right_ascension"].to_numpy(dtype=float)[mask] - ra_c) * cos_d * 60.0
    y = (df["declination"].to_numpy(dtype=float)[mask] - dec_c) * 60.0
    kdt = cKDTree(np.column_stack([x, y]))

    g = np.arange(-9.0, 9.1, 1.5)
    gx, gy = np.meshgrid(g, g)
    pts = np.column_stack([gx.ravel(), gy.ravel()])
    pts = pts[np.hypot(pts[:, 0], pts[:, 1]) <= 9.5]

    peaks = []
    for r_on in (2.0, 3.5):
        r_off1, r_off2 = 5.5, 8.5
        alpha = (r_on**2) / (r_off2**2 - r_off1**2)
        c_on = kdt.query_ball_point(pts, r=r_on, return_length=True)
        c_ann = kdt.query_ball_point(pts, r=r_off2, return_length=True) - kdt.query_ball_point(pts, r=r_off1, return_length=True)
        sigs = np.array([w2g.li_ma_significance(int(no), int(nf), alpha) for no, nf in zip(c_on, c_ann)])
        idx = int(np.argmax(sigs))
        sig_max = float(sigs[idx])
        if sig_max < 5.0:
            continue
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
        quad_pass = not (min(q_counts) < 4 or min(q_counts) < 0.35 * float(np.median(q_counts)))
        cand_dec = dec_c + dy / 60.0
        cand_ra = (ra_c + (dx / 60.0) / max(0.05, cos_d)) % 360.0
        known_name, known_sep = w2l.nearest_known_object_arcmin(cand_ra, cand_dec, df_known, tree_known)
        n_on = int(c_on[idx])
        n_ann = int(c_ann[idx])
        reason = "PASS_5SIG"
        if not quad_pass:
            reason = "FAIL_4QUAD_EDGE_GUARD"
        elif n_ann < 20:
            reason = "FAIL_LOW_ANNULUS"
        elif n_on < 15:
            reason = "FAIL_VERY_LOW_NON"
        elif n_on < 30:
            reason = "COMPACT_15_TO_29_NON"
        elif sig_max < 6.0:
            reason = "SUBTHRESHOLD_5_TO_6_SIGMA"

        peaks.append({
            "tile_index": tile_index,
            "gal_b": round(gal_b, 2),
            "cand_ra": round(cand_ra, 5),
            "cand_dec": round(cand_dec, 5),
            "aperture_arcmin": r_on,
            "n_on": n_on,
            "n_annulus": n_ann,
            "expected_bg": round(alpha * n_ann, 1),
            "excess_stars": round(n_on - alpha * n_ann, 1),
            "li_ma_sigma": round(sig_max, 2),
            "q_counts": q_counts,
            "quad_pass": quad_pass,
            "nearest_known": known_name,
            "nearest_known_arcmin": known_sep,
            "audit_tag": reason,
        })

    return {
        "tile_index": tile_index,
        "ra": ra_c,
        "dec": dec_c,
        "gal_b": gal_b,
        "ckpt_max_sigma": rec["max_sigma"],
        "n_stars": int(np.sum(mask)),
        "status": "ok",
        "peaks": peaks,
    }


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

    targets = [
        r for r in ok_map.values()
        if (float(r.get("max_sigma", 0.0)) >= 5.0 and int(r.get("n_hits", 0)) == 0)
    ]
    targets.sort(key=lambda r: float(r["max_sigma"]), reverse=True)
    print(f"Re-auditing {len(targets)} tiles with max_sigma >= 5.0 and n_hits == 0...")
    df_known, tree_known = w2l.load_known_satellites_kdtree()

    results = []
    t0 = time.monotonic()
    with ThreadPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(rescan_tile, r, df_known, tree_known) for r in targets]
        for idx, fut in enumerate(as_completed(futs), 1):
            res = fut.result()
            results.append(res)
            for p in res.get("peaks", []):
                if p["quad_pass"] and p["n_on"] >= 15 and p["n_annulus"] >= 20:
                    print(
                        f"  [{p['audit_tag']}] Tile {p['tile_index']} RA={p['cand_ra']:.4f} Dec={p['cand_dec']:.4f} "
                        f"sig={p['li_ma_sigma']:.2f} n_on={p['n_on']} exc={p['excess_stars']:+.1f} "
                        f"nearest={p['nearest_known']} @ {p['nearest_known_arcmin']}'",
                        flush=True,
                    )
            if idx % 25 == 0 or idx == len(targets):
                print(f"  Progress: {idx}/{len(targets)} ({time.monotonic()-t0:.1f}s)", flush=True)

    results.sort(key=lambda r: float(r.get("ckpt_max_sigma", 0.0)), reverse=True)
    OUT_PATH.write_text(
        json.dumps({"utc": datetime.now(timezone.utc).isoformat(), "n_tiles": len(results), "results": results}, indent=2) + "\n",
        encoding="utf-8",
    )
    print(f"Saved deep 5-sigma audit -> {OUT_PATH}")


if __name__ == "__main__":
    main()
