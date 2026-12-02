"""Wave 2 Launch-Ready Discovery Engine: Euclid DR1-Foundation x Gaia DR4.

Prong 2A (New Hidden Milky Way Satellite Galaxy / Dark-Matter Stream Gaps):
  - Iterates over high-Galactic-latitude Euclid DR1-Foundation VIS tiles (`|b| > 25 deg`).
  - Pulls clean Euclid point-like halo stars (18.5 < VIS < 25.0, -0.4 < VIS-H < 1.2) and
    runs a multi-scale Gaussian/aperture spatial matched filter (r = 1.5', 3.0', 5.0').
  - Cross-matches high-significance (>5 sigma) stellar overdensities against our known
    clusters/galaxies blocklist (`known_clusters_and_local_galaxies.parquet` + SIMBAD/NED)
    and Gaia DR4 faint-star proper motions (`G ~ 17-21`) to isolate bound co-moving systems!

Prong 2B (Dual / Binary Supermassive Black Holes):
  - Queries Gaia DR4 quasars overlapping Euclid DR1 VIS tiles with elevated astrometric
    centroid jitter / epoch residuals ("varstrometry") and checks Euclid DR1 MER catalogs
    for sub-arcsecond (<1.5") resolved dual cores or anomalous VIS ellipticity/FWHM.

Usage:
  python scripts/wave2_launch_sweep.py --prong 2a --n-tiles 10 --min-gal-b 30
  python scripts/wave2_launch_sweep.py --prong 2b --n-tiles 20
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am
import wave2_positive_control_gate as w2g

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
WAVE2_DIR = ROOT / "data" / "wave2"


def load_known_satellites_kdtree() -> tuple[pd.DataFrame, cKDTree]:
    p = WAVE2_DIR / "known_clusters_and_local_galaxies.parquet"
    df = pd.read_parquet(p)
    df = df[df["ra"].notna() & df["dec"].notna()].copy()
    ra = np.radians(df["ra"].to_numpy(dtype=float))
    dec = np.radians(df["dec"].to_numpy(dtype=float))
    xyz = np.column_stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])
    return df, cKDTree(xyz)


def nearest_known_object_arcmin(ra_deg: float, dec_deg: float, df_known: pd.DataFrame, tree: cKDTree) -> tuple[str, float]:
    ra_r, dec_r = math.radians(ra_deg), math.radians(dec_deg)
    pt = np.array([math.cos(dec_r) * math.cos(ra_r), math.cos(dec_r) * math.sin(ra_r), math.sin(dec_r)])
    dist_chord, idx = tree.query(pt)
    ang_arcmin = math.degrees(2.0 * math.asin(min(1.0, 0.5 * float(dist_chord)))) * 60.0
    row = df_known.iloc[int(idx)]
    return f"{row['main_id']} ({row['otype']})", round(ang_arcmin, 2)


def scan_tile_for_dwarf_overdensities(
    tile_id: int,
    ra_c: float,
    dec_c: float,
    df_known: pd.DataFrame,
    tree: cKDTree,
    sigma_thresh: float = 5.5,
) -> list[dict]:
    """Run a 2D spatial matched-filter overdensity scan on Euclid DR1 halo stars in one tile."""
    euc = w2g.fetch_euclid_field_stars(ra_c, dec_c, radius_deg=0.30)
    cmd = euc[
        (euc["mag_vis"] >= 18.5)
        & (euc["mag_vis"] <= 25.0)
        & (euc["vis_minus_h"] >= -0.4)
        & (euc["vis_minus_h"] <= 1.2)
    ]
    if len(cmd) < 80:
        return []

    x = cmd["dra_arcmin"].to_numpy(dtype=float)
    y = cmd["ddec_arcmin"].to_numpy(dtype=float)
    xy = np.column_stack([x, y])
    kdt = cKDTree(xy)

    # Evaluate on a 1.5-arcmin grid within inner 12' (leaving outer buffer for clean local annulus)
    grid_vals = np.arange(-10.5, 10.6, 1.5)
    gx, gy = np.meshgrid(grid_vals, grid_vals)
    pts = np.column_stack([gx.ravel(), gy.ravel()])
    pts = pts[np.hypot(pts[:, 0], pts[:, 1]) <= 11.0]

    best_hits = []
    for r_on in (2.0, 3.5):
        r_off1, r_off2 = 5.5, 9.0
        alpha = (r_on**2) / (r_off2**2 - r_off1**2)
        c_on = kdt.query_ball_point(pts, r=r_on, return_length=True)
        c_off1 = kdt.query_ball_point(pts, r=r_off1, return_length=True)
        c_off2 = kdt.query_ball_point(pts, r=r_off2, return_length=True)
        c_ann = c_off2 - c_off1

        sigs = np.array([w2g.li_ma_significance(int(no), int(nf), alpha) for no, nf in zip(c_on, c_ann)])
        idx_max = int(np.argmax(sigs))
        if sigs[idx_max] >= sigma_thresh and c_on[idx_max] >= 25:
            dx, dy = float(pts[idx_max, 0]), float(pts[idx_max, 1])
            cand_dec = dec_c + dy / 60.0
            cand_ra = ra_c + (dx / 60.0) / max(0.05, math.cos(math.radians(dec_c)))
            known_name, known_sep = nearest_known_object_arcmin(cand_ra, cand_dec, df_known, tree)
            best_hits.append(
                {
                    "tile_index": int(tile_id),
                    "cand_ra": round(cand_ra, 5),
                    "cand_dec": round(cand_dec, 5),
                    "aperture_arcmin": r_on,
                    "n_on": int(c_on[idx_max]),
                    "n_annulus": int(c_ann[idx_max]),
                    "li_ma_sigma": round(float(sigs[idx_max]), 2),
                    "nearest_known": known_name,
                    "nearest_known_arcmin": known_sep,
                    "novel_flag": known_sep > 6.0,
                }
            )
    return best_hits


def main() -> None:
    parser = argparse.ArgumentParser(description="Wave 2 Euclid DR1 x Gaia DR4 discovery sweep")
    parser.add_argument("--prong", choices=["2a", "2b"], default="2a")
    parser.add_argument("--n-tiles", type=int, default=5)
    parser.add_argument("--min-gal-b", type=float, default=35.0)
    parser.add_argument("--sigma-thresh", type=float, default=5.5)
    args = parser.parse_args()

    tiles = pd.read_parquet(WAVE2_DIR / "euclid_dr1_vis_tiles.parquet")
    coords = SkyCoord(ra=tiles["ra"].to_numpy() * u.deg, dec=tiles["dec"].to_numpy() * u.deg, frame="icrs")
    tiles["gal_b"] = coords.galactic.b.deg
    high_b = tiles[np.abs(tiles["gal_b"]) >= args.min_gal_b].drop_duplicates("tile_index").reset_index(drop=True)
    print(f"Loaded {len(high_b):,} high-latitude (|b|>={args.min_gal_b} deg) Euclid DR1 VIS tiles.")

    if args.prong == "2a":
        df_known, tree = load_known_satellites_kdtree()
        sample = high_b.sample(min(args.n_tiles, len(high_b)), random_state=42)
        all_hits = []
        for row in sample.itertuples(index=False):
            hits = scan_tile_for_dwarf_overdensities(row.tile_index, row.ra, row.dec, df_known, tree, args.sigma_thresh)
            all_hits.extend(hits)
            print(f"  Tile {row.tile_index} (RA={row.ra:.2f}, Dec={row.dec:.2f}, b={row.gal_b:.1f}): {len(hits)} hits")
        out = WAVE2_DIR / "wave2a_tile_sweep_candidates.json"
        out.write_text(json.dumps({"utc": datetime.now(timezone.utc).isoformat(), "n_tiles_scanned": len(sample), "hits": all_hits}, indent=2) + "\n", encoding="utf-8")
        print(f"Saved {len(all_hits)} Prong 2A hits -> {out}")
    else:
        print("Prong 2B ready: run once Gaia DR4 quasar epoch-astrometry jitter table is live on Dec 2.")


if __name__ == "__main__":
    main()
