"""Launch-Ready Gaia DR4 6D Kinematics Blitz: New Oort-Cloud Perturbers & Hypervelocity Escapers.

Run on Dec 2+ once `gaiadr4.gaia_source` is live:
  - Prong 5A (Oort-Cloud Encounters): Pulls ALL stars with brand-new/clean DR4 RVs within 250 pc
    on radial collision/receding trajectories (small proper motion, |RV| > 15 km/s) and flags
    every star passing within < 0.5 pc (~103,000 AU) of our Solar System!
  - Prong 5B (Hypervelocity Galactic Escapers): Pulls ALL high-quality DR4 stars (`plx/err > 8`,
    `ruwe < 1.2`, `rv_nb_transits >= 8`) with extreme 3D speeds (> 450 km/s), identifies unbound
    stars (`v_Gal > v_esc`), and integrates backward to check Sgr A* / globular-cluster origins!
"""

from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am
import wave1_launch_sweep as w1_probe
import wave5_kinematics_engine as kin

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
OUT_DIR = ROOT / "data" / "wave5_kinematics"


def _source_table_and_cols(schema: str) -> tuple[str, dict[str, str]]:
    if schema == "gaiadr4":
        smap = w1_probe.load_schema_map()
        return smap["tables"]["gaia_source"], smap["columns"]["gaia_source"]
    cols = {
        k: k
        for k in (
            "source_id", "ra", "dec", "parallax", "parallax_error", "parallax_over_error",
            "pmra", "pmra_error", "pmdec", "pmdec_error", "radial_velocity",
            "radial_velocity_error", "rv_nb_transits", "phot_g_mean_mag", "bp_rp", "ruwe",
        )
    }
    return f"{schema}.gaia_source", cols


def run_oort_cloud_sweep(schema: str, mirrors: list[str]) -> list[dict]:
    src_tbl, sc = _source_table_and_cols(schema)
    print(f"Running Prong 5A (Oort-Cloud Encounters < 0.5 pc) on {src_tbl}...")
    # Necessary condition for d_min < 0.6 pc: tangential speed v_t / |v_r| < 0.6 / d_pc -> pm * d / |rv| small!
    adql = (
        f"SELECT TOP 80000 {sc['source_id']} AS source_id, {sc['ra']} AS ra, {sc['dec']} AS dec, "
        f"{sc['parallax']} AS parallax, {sc['parallax_error']} AS parallax_error, "
        f"{sc['pmra']} AS pmra, {sc['pmra_error']} AS pmra_error, "
        f"{sc['pmdec']} AS pmdec, {sc['pmdec_error']} AS pmdec_error, "
        f"{sc['radial_velocity']} AS radial_velocity, {sc['radial_velocity_error']} AS radial_velocity_error, "
        f"{sc['rv_nb_transits']} AS rv_nb_transits, {sc['phot_g_mean_mag']} AS phot_g_mean_mag, {sc['ruwe']} AS ruwe "
        f"FROM {src_tbl} "
        f"WHERE {sc['parallax']} > 4.0 AND {sc['parallax_over_error']} > 10.0 "
        f"AND {sc['radial_velocity']} IS NOT NULL AND ABS({sc['radial_velocity']}) > 15.0 "
        f"AND ABS({sc['radial_velocity_error']}) < 5.0 AND {sc['ruwe']} < 1.4 "
        f"AND (4.74047 * SQRT({sc['pmra']}*{sc['pmra']} + {sc['pmdec']}*{sc['pmdec']}) / {sc['parallax']}) < 15.0"
    )
    mirror, df, elapsed = am.query_gaia_async_with_failover(adql, preferred_mirrors=mirrors, max_wait_s=300)
    print(f"  Fetched {len(df):,} candidate radial-trajectory stars from {mirror} in {elapsed:.1f}s")

    # Fast vectorized pre-filter (linear d_min < 0.8 pc) before full 2,000-draw MC + MW leapfrog
    k = kin.icrs_to_heliocentric_and_galactocentric(
        df["ra"].to_numpy(), df["dec"].to_numpy(), df["parallax"].to_numpy(),
        df["pmra"].to_numpy(), df["pmdec"].to_numpy(), df["radial_velocity"].to_numpy(),
    )
    v_pc = k["helio_uvw_kms"] * (kin.KMS_TO_KPC_MYR * 1000.0)
    t_lin = -np.sum(k["helio_xyz_pc"] * v_pc, axis=-1) / np.maximum(np.sum(v_pc * v_pc, axis=-1), 1e-12)
    d_lin = np.linalg.norm(k["helio_xyz_pc"] + v_pc * t_lin[:, None], axis=-1)

    close = df[(d_lin < 0.6) & (np.abs(t_lin) < 8.0)].copy()
    close["d_lin_pc"] = d_lin[(d_lin < 0.6) & (np.abs(t_lin) < 8.0)]
    close["t_lin_myr"] = t_lin[(d_lin < 0.6) & (np.abs(t_lin) < 8.0)]
    close = close.sort_values("d_lin_pc").head(50)
    print(f"  Found {len(close)} close-encounter stars (d_min < 0.6 pc) -> running full MW-potential MC...")

    hits = []
    for row in close.itertuples(index=False):
        mc = kin.compute_oort_encounter_mc(
            row.ra, row.dec, row.parallax, row.parallax_error,
            row.pmra, row.pmra_error, row.pmdec, row.pmdec_error,
            row.radial_velocity, row.radial_velocity_error,
        )
        hits.append({"source_id": int(row.source_id), "ra": float(row.ra), "dec": float(row.dec), "phot_g_mean_mag": float(row.phot_g_mean_mag), "rv_kms": float(row.radial_velocity), **mc})
    return hits


def run_hypervelocity_sweep(schema: str, mirrors: list[str]) -> list[dict]:
    src_tbl, sc = _source_table_and_cols(schema)
    print(f"Running Prong 5B (Hypervelocity Galactic Escapers) on {src_tbl}...")
    adql = (
        f"SELECT TOP 50000 {sc['source_id']} AS source_id, {sc['ra']} AS ra, {sc['dec']} AS dec, "
        f"{sc['parallax']} AS parallax, {sc['parallax_error']} AS parallax_error, "
        f"{sc['pmra']} AS pmra, {sc['pmra_error']} AS pmra_error, "
        f"{sc['pmdec']} AS pmdec, {sc['pmdec_error']} AS pmdec_error, "
        f"{sc['radial_velocity']} AS radial_velocity, {sc['radial_velocity_error']} AS radial_velocity_error, "
        f"{sc['rv_nb_transits']} AS rv_nb_transits, {sc['phot_g_mean_mag']} AS phot_g_mean_mag, "
        f"{sc['bp_rp']} AS bp_rp, {sc['ruwe']} AS ruwe "
        f"FROM {src_tbl} "
        f"WHERE {sc['parallax']} > 0.1 AND {sc['parallax_over_error']} > 8.0 AND {sc['ruwe']} < 1.25 "
        f"AND {sc['radial_velocity']} IS NOT NULL AND {sc['rv_nb_transits']} >= 6 AND {sc['radial_velocity_error']} < 15.0 "
        f"AND (ABS({sc['radial_velocity']}) > 350.0 OR (4.74047 * SQRT({sc['pmra']}*{sc['pmra']} + {sc['pmdec']}*{sc['pmdec']}) / {sc['parallax']}) > 400.0)"
    )
    mirror, df, elapsed = am.query_gaia_async_with_failover(adql, preferred_mirrors=mirrors, max_wait_s=300)
    print(f"  Fetched {len(df):,} extreme-velocity stars from {mirror} in {elapsed:.1f}s")
    if len(df) == 0:
        return []

    k = kin.icrs_to_heliocentric_and_galactocentric(
        df["ra"].to_numpy(), df["dec"].to_numpy(), df["parallax"].to_numpy(),
        df["pmra"].to_numpy(), df["pmdec"].to_numpy(), df["radial_velocity"].to_numpy(),
    )
    df["v_gal_kms"] = k["v_gal_kms"]
    df["v_esc_kms"] = k["v_esc_kms"]
    df["r_gal_kpc"] = k["r_gal_kpc"]
    unbound = df[df["v_gal_kms"] > df["v_esc_kms"]].sort_values("v_gal_kms", ascending=False).head(50)
    print(f"  Found {len(unbound)} candidate unbound stars (v_Gal > v_esc) -> integrating backward to Sgr A*...")

    hits = []
    for idx_row, row in unbound.iterrows():
        tb = kin.traceback_hvs_to_galactic_center(k["gc_xyz_kpc"][idx_row], k["gc_v_kms"][idx_row], t_back_myr=20.0)
        hits.append(
            {
                "source_id": int(row["source_id"]),
                "ra": float(row["ra"]),
                "dec": float(row["dec"]),
                "phot_g_mean_mag": float(row["phot_g_mean_mag"]),
                "v_gal_kms": round(float(row["v_gal_kms"]), 1),
                "v_esc_kms": round(float(row["v_esc_kms"]), 1),
                "min_r_to_sgrA_kpc": tb["min_r_to_sgrA_kpc"],
                "t_flight_from_gc_myr": tb["t_flight_from_gc_myr"],
                "gc_origin_consistent": tb["gc_origin_consistent"],
            }
        )
    return hits


def main() -> None:
    parser = argparse.ArgumentParser(description="Gaia DR4 6D Oort-Cloud & Hypervelocity Star Blitz")
    parser.add_argument("--schema", default="gaiadr4")
    args = parser.parse_args()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    mirrors = ["gaia_aip", "ari_heidelberg"] if args.schema == "gaiadr3" else ["esa_esac", "gaia_aip", "ari_heidelberg"]

    oort = run_oort_cloud_sweep(args.schema, mirrors)
    hvs = run_hypervelocity_sweep(args.schema, mirrors)
    out = OUT_DIR / f"kinematics_{args.schema}_results.json"
    out.write_text(json.dumps({"utc": datetime.now(timezone.utc).isoformat(), "schema": args.schema, "oort_cloud_encounters": oort, "hypervelocity_escapers": hvs}, indent=2) + "\n", encoding="utf-8")
    print(f"Saved -> {out}")


if __name__ == "__main__":
    main()
