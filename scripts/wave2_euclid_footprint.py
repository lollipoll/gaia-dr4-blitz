"""Probe Euclid DR1-Foundation TAP schema, columns, footprint, and known MW satellite overlaps."""

from __future__ import annotations

import io
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am

WAVE2_DIR = am.ROOT / "data" / "wave2"
EUCLID_TAP_SYNC = "https://eas.esac.esa.int/tap-server/tap/sync"

# Canonical sample of known Milky Way ultra-faint dwarfs, classical dwarfs, and halo globular clusters
KNOWN_MW_BENCHMARKS = [
    {"name": "Fornax", "type": "dSph", "ra": 39.997, "dec": -34.449, "dist_kpc": 147.0},
    {"name": "Sculptor", "type": "dSph", "ra": 15.039, "dec": -33.709, "dist_kpc": 86.0},
    {"name": "Reticulum II", "type": "UFD", "ra": 53.925, "dec": -54.049, "dist_kpc": 30.0},
    {"name": "Horologium I", "type": "UFD", "ra": 43.882, "dec": -54.119, "dist_kpc": 79.0},
    {"name": "Eridanus II", "type": "UFD", "ra": 56.088, "dec": -43.533, "dist_kpc": 366.0},
    {"name": "Pictor I", "type": "UFD", "ra": 70.948, "dec": -50.283, "dist_kpc": 114.0},
    {"name": "Phoenix II", "type": "UFD", "ra": 354.997, "dec": -54.406, "dist_kpc": 83.0},
    {"name": "Tucana II", "type": "UFD", "ra": 342.980, "dec": -58.570, "dist_kpc": 58.0},
    {"name": "Tucana III", "type": "UFD", "ra": 359.150, "dec": -59.600, "dist_kpc": 25.0},
    {"name": "Grus I", "type": "UFD", "ra": 344.176, "dec": -50.163, "dist_kpc": 120.0},
    {"name": "Columba I", "type": "UFD", "ra": 82.857, "dec": -28.042, "dist_kpc": 182.0},
    {"name": "Cetus II", "type": "UFD", "ra": 19.470, "dec": -17.420, "dist_kpc": 30.0},
    {"name": "Triangulum II", "type": "UFD", "ra": 33.322, "dec": 36.178, "dist_kpc": 30.0},
    {"name": "Draco", "type": "dSph", "ra": 260.052, "dec": 57.915, "dist_kpc": 76.0},
    {"name": "Draco II", "type": "UFD", "ra": 238.198, "dec": 64.565, "dist_kpc": 20.0},
    {"name": "Ursa Minor", "type": "dSph", "ra": 227.285, "dec": 67.222, "dist_kpc": 76.0},
    {"name": "Bootes I", "type": "UFD", "ra": 210.025, "dec": 14.500, "dist_kpc": 66.0},
    {"name": "Segue 1", "type": "UFD", "ra": 151.767, "dec": 16.082, "dist_kpc": 23.0},
    {"name": "Coma Berenices", "type": "UFD", "ra": 186.746, "dec": 23.904, "dist_kpc": 44.0},
    {"name": "Canes Venatici I", "type": "dSph", "ra": 202.015, "dec": 33.556, "dist_kpc": 218.0},
    {"name": "Canes Venatici II", "type": "UFD", "ra": 194.292, "dec": 34.321, "dist_kpc": 160.0},
    {"name": "Hercules", "type": "UFD", "ra": 247.758, "dec": 12.792, "dist_kpc": 132.0},
    {"name": "NGC 1261", "type": "GC", "ra": 48.068, "dec": -55.216, "dist_kpc": 16.4},
    {"name": "NGC 1851", "type": "GC", "ra": 78.528, "dec": -40.047, "dist_kpc": 12.0},
    {"name": "NGC 2419", "type": "GC", "ra": 114.535, "dec": 38.882, "dist_kpc": 88.5},
    {"name": "NGC 6229", "type": "GC", "ra": 251.745, "dec": 47.528, "dist_kpc": 30.1},
    {"name": "NGC 6541", "type": "GC", "ra": 272.010, "dec": -43.715, "dist_kpc": 7.5},
    {"name": "NGC 7006", "type": "GC", "ra": 315.372, "dec": 16.187, "dist_kpc": 41.2},
    {"name": "Palomar 12", "type": "GC", "ra": 326.662, "dec": -21.253, "dist_kpc": 18.5},
    {"name": "AM 1", "type": "GC", "ra": 58.760, "dec": -49.615, "dist_kpc": 123.3},
    {"name": "Eridanus GC", "type": "GC", "ra": 66.185, "dec": -21.187, "dist_kpc": 90.1},
    {"name": "Whiting 1", "type": "GC", "ra": 30.737, "dec": -3.253, "dist_kpc": 30.1},
]


def query_euclid_csv(adql: str, timeout: int = 45) -> pd.DataFrame:
    body, _ = am.tap_sync_query(EUCLID_TAP_SYNC, adql, fmt="csv", timeout=timeout, retries=1)
    return pd.read_csv(io.StringIO(body.decode("utf-8")), low_memory=False)


def main() -> None:
    WAVE2_DIR.mkdir(parents=True, exist_ok=True)
    report: dict = {"utc": datetime.now(timezone.utc).isoformat()}

    # 1. List all dr1 tables
    print("1/4 Listing Euclid DR1 TAP tables...")
    tbls = query_euclid_csv("SELECT table_name FROM tap_schema.tables WHERE schema_name = 'dr1' ORDER BY table_name")
    report["dr1_tables"] = tbls["table_name"].tolist()
    print(f"  Found {len(report['dr1_tables'])} dr1 tables:", report["dr1_tables"][:15])

    # 2. Inspect key columns of dr1.mer_catalogue_wide_survey
    print("2/4 Inspecting columns of dr1.mer_catalogue_wide_survey...")
    cols = query_euclid_csv(
        "SELECT column_name FROM tap_schema.columns WHERE table_name = 'dr1.mer_catalogue_wide_survey'"
    )
    all_cols = cols["column_name"].tolist()
    key_cols = [
        c for c in all_cols
        if any(k in c.lower() for k in ("object_id", "right_ascension", "declination", "flux_vis", "flux_y", "flux_j", "flux_h", "point_like", "spurious", "ellip", "fwhm", "gaia", "kron", "psf", "det_quality", "flag"))
    ]
    report["n_mer_wide_columns"] = len(all_cols)
    report["key_mer_wide_columns"] = key_cols[:60]
    print(f"  Total MER wide columns: {len(all_cols)}; key subset ({len(key_cols)}):", key_cols[:25])

    # 3. Map Euclid DR1 wide survey footprint in 2-deg x 2-deg sky tiles using fast server-side GROUP BY
    print("3/4 Mapping Euclid DR1-Foundation wide-survey footprint (2 deg bins)...")
    adql_fp = (
        "SELECT FLOOR(right_ascension / 2.0) * 2.0 AS ra_bin, "
        "FLOOR(declination / 2.0) * 2.0 AS dec_bin, "
        "COUNT(*) AS n_sources "
        "FROM dr1.mer_catalogue_wide_survey "
        "WHERE point_like_prob > 0.8 AND flux_vis_psf > 0 "
        "GROUP BY FLOOR(right_ascension / 2.0) * 2.0, FLOOR(declination / 2.0) * 2.0"
    )
    try:
        fp = query_euclid_csv(adql_fp, timeout=60)
        fp_path = WAVE2_DIR / "euclid_dr1_wide_footprint_2deg.parquet"
        fp.to_parquet(fp_path, index=False)
        area_deg2 = float(np.sum(4.0 * np.cos(np.radians(fp["dec_bin"] + 1.0))))
        report["footprint"] = {
            "n_2deg_bins": int(len(fp)),
            "approx_area_deg2": round(area_deg2, 1),
            "file": str(fp_path),
            "ra_range": [float(fp["ra_bin"].min()), float(fp["ra_bin"].max())],
            "dec_range": [float(fp["dec_bin"].min()), float(fp["dec_bin"].max())],
        }
        print(f"  Footprint mapped: {len(fp)} sky bins (~{area_deg2:.0f} deg^2) -> {fp_path}")
    except Exception as exc:
        report["footprint_error"] = str(exc)
        print(f"  Footprint GROUP BY failed ({exc}); falling back to direct benchmark probes.")

    # 4. Check which known MW dwarfs / GCs fall inside Euclid DR1 wide or deep surveys
    print("4/4 Probing known MW dwarfs & halo GCs inside Euclid DR1-Foundation...")
    overlaps = []
    for b in KNOWN_MW_BENCHMARKS:
        ra, dec = b["ra"], b["dec"]
        q = (
            f"SELECT COUNT(*) AS n_obj FROM dr1.mer_catalogue_wide_survey "
            f"WHERE 1=CONTAINS(POINT('ICRS', right_ascension, declination), CIRCLE('ICRS', {ra:.5f}, {dec:.5f}, 0.08))"
        )
        try:
            cnt_df = query_euclid_csv(q, timeout=20)
            n_obj = int(cnt_df["n_obj"].iloc[0])
            if n_obj > 0:
                entry = {**b, "n_euclid_wide_r5arcmin": n_obj}
                overlaps.append(entry)
                print(f"  [INSIDE EUCLID DR1] {b['name']:18s} ({b['type']:4s}, {b['dist_kpc']:5.1f} kpc): {n_obj:,} sources within 5'")
        except Exception as exc:
            print(f"  [ERR] {b['name']}: {exc}")
    report["euclid_dr1_mw_overlaps"] = overlaps

    out = WAVE2_DIR / "euclid_dr1_probe.json"
    out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved Euclid DR1 probe to {out} ({len(overlaps)} known MW satellites inside footprint!)")


if __name__ == "__main__":
    main()
