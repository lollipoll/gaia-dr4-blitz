"""Build Pre-Launch Wave 1 Sniper Lists (Prong 1A TESS-RUWE VIPs + Prong 1B DR3 Acc x RV-Trend BH Pool).

Runs locally + light ARI Heidelberg lookups (zero Euclid TAP traffic!).
"""

from __future__ import annotations

import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am
import gaia_id_utils as gid

CACHE_DIR = am.ROOT / "data" / "caches"


def build_prong1a_tess_and_exo_vip() -> dict:
    """Cross-match cached Confirmed Exoplanets + TESS TOIs against DR3 high-RUWE <100 pc.

    Uses exact 64-bit integer parsing (`Int64`) for Gaia source_ids so 18-19 digit IDs
    are never truncated through float64.
    """
    exo = pd.read_parquet(CACHE_DIR / "exoplanet_hosts_150pc.parquet")
    toi = pd.read_parquet(CACHE_DIR / "tess_toi_nearby.parquet")
    ruwe = pd.read_parquet(CACHE_DIR / "gaia_dr3_nearby_high_ruwe_100pc.parquet")

    # 1. Confirmed Exoplanets x DR3 high-RUWE (exact int64 source_id match — NO float64!)
    exo["dr3_id"] = gid.extract_gaia_id_series(exo["gaia_dr3_id"])
    exo["dr3_id_str"] = gid.extract_gaia_id_str_series(exo["gaia_dr3_id"])
    exo_valid = exo[exo["dr3_id"].notna()].copy()
    exo_valid["dr3_id"] = exo_valid["dr3_id"].astype("int64")
    ruwe_sub = ruwe[["source_id", "ruwe", "phot_g_mean_mag", "non_single_star", "parallax", "astrometric_excess_noise_sig"]].copy()
    ruwe_sub["source_id"] = ruwe_sub["source_id"].astype("int64")

    exo_vip = (
        exo_valid.merge(
            ruwe_sub,
            left_on="dr3_id",
            right_on="source_id",
            how="inner",
        )
        .sort_values("ruwe", ascending=False)
        .reset_index(drop=True)
    )
    assert (exo_vip["dr3_id"] == exo_vip["source_id"]).all(), "Exact int64 merge verification failed!"
    p_exo_vip = CACHE_DIR / "wave1a_confirmed_exo_ruwe_vip.parquet"
    exo_vip.to_parquet(p_exo_vip, index=False)

    # 2. TESS TOIs x DR3 high-RUWE (3D sky KD-tree + magnitude & PM consistency filter)
    r_ra = np.radians(ruwe["ra"].to_numpy(dtype=float))
    r_dec = np.radians(ruwe["dec"].to_numpy(dtype=float))
    r_xyz = np.column_stack([np.cos(r_dec) * np.cos(r_ra), np.cos(r_dec) * np.sin(r_ra), np.sin(r_dec)])
    tree = cKDTree(r_xyz)

    t_valid = toi[toi["ra"].notna() & toi["dec"].notna()].reset_index(drop=True)
    t_ra = np.radians(t_valid["ra"].to_numpy(dtype=float))
    t_dec = np.radians(t_valid["dec"].to_numpy(dtype=float))
    t_xyz = np.column_stack([np.cos(t_dec) * np.cos(t_ra), np.cos(t_dec) * np.sin(t_ra), np.sin(t_dec)])

    # Query within 5 arcsec, then enforce tight identity match (reject faint visual companions!)
    max_chord = 2.0 * math.sin(math.radians(5.0 / 3600.0) / 2.0)
    dists, idxs = tree.query(t_xyz, distance_upper_bound=max_chord)
    matched = np.isfinite(dists)
    toi_raw = t_valid[matched].copy().reset_index(drop=True)
    r_sub = ruwe.iloc[idxs[matched]].reset_index(drop=True)
    for col in ["source_id", "parallax", "pmra", "pmdec", "phot_g_mean_mag", "bp_rp", "ruwe", "non_single_star", "astrometric_excess_noise_sig"]:
        toi_raw[f"gaia_{col}"] = r_sub[col].to_numpy()
    toi_raw["gaia_source_id"] = toi_raw["gaia_source_id"].astype("int64")
    toi_raw["gaia_source_id_str"] = toi_raw["gaia_source_id"].astype(str)
    toi_raw["match_sep_arcsec"] = np.degrees(2.0 * np.arcsin(np.clip(0.5 * dists[matched], 0.0, 1.0))) * 3600.0

    # Magnitude consistency: Gaia G vs TESS Tmag (normal F/G/K/M stars have G - Tmag in [-0.5, +1.8])
    dmag = (toi_raw["gaia_phot_g_mean_mag"] - toi_raw["st_tmag"]).abs()
    mag_ok = dmag.isna() | (dmag <= 2.0)
    # Proper motion consistency when both are available
    dpm = np.hypot(toi_raw["gaia_pmra"] - toi_raw["st_pmra"], toi_raw["gaia_pmdec"] - toi_raw["st_pmdec"])
    pm_ok = dpm.isna() | (dpm <= 35.0)
    # Tight separation (<= 1.0", or <= 2.0" if PM matches closely)
    sep_ok = (toi_raw["match_sep_arcsec"] <= 1.0) | ((toi_raw["match_sep_arcsec"] <= 2.0) & dpm.notna() & (dpm <= 15.0))
    n_rejected_blends = int((~(mag_ok & pm_ok & sep_ok)).sum())

    toi_vip = toi_raw[mag_ok & pm_ok & sep_ok].sort_values("gaia_ruwe", ascending=False).reset_index(drop=True)

    p_toi_vip = CACHE_DIR / "wave1a_tess_ruwe_vip.parquet"
    toi_vip.to_parquet(p_toi_vip, index=False)

    print(
        f"[1A] Confirmed Exoplanet VIPs (d<100pc, RUWE>1.4): {len(exo_vip)} planets / "
        f"{exo_vip['hostname'].nunique()} hosts / {exo_vip['dr3_id'].nunique()} exact Gaia IDs -> {p_exo_vip.name}"
    )
    print(
        f"[1A] TESS TOI VIPs (d<100pc, RUWE>1.4): {len(toi_vip)} clean TOIs "
        f"(rejected {n_rejected_blends} wide/mag-mismatched neighbors; "
        f"{(toi_vip['gaia_non_single_star']==0).sum()} with NO DR3 orbit!) -> {p_toi_vip.name}"
    )
    return {
        "confirmed_exo_vip_rows": int(len(exo_vip)),
        "confirmed_exo_vip_hosts": int(exo_vip["hostname"].nunique()),
        "confirmed_exo_vip_unique_ids": int(exo_vip["dr3_id"].nunique()),
        "tess_toi_vip_rows": int(len(toi_vip)),
        "tess_toi_vip_rejected_neighbors": n_rejected_blends,
        "tess_toi_vip_no_dr3_nss": int((toi_vip["gaia_non_single_star"] == 0).sum()),
        "top_tess_vips": toi_vip[["toi", "tfopwg_disp", "st_dist", "pl_orbper", "pl_rade", "gaia_source_id", "gaia_ruwe", "gaia_non_single_star"]].head(10).to_dict(orient="records"),
    }


def build_prong1b_acc_x_rv_sniper_list() -> dict:
    """Intersect DR3 astrometric accelerations x DR3 non-linear RV trends -> prime DR4 long-period BH pool!"""
    acc = pd.read_parquet(CACHE_DIR / "gaia_dr3_nss_accelerations.parquet")
    rvt = pd.read_parquet(CACHE_DIR / "gaia_dr3_rv_trends.parquet")
    nss = pd.read_parquet(CACHE_DIR / "gaia_dr3_nss_baseline.parquet", columns=["source_id"])
    nss_set = set(nss["source_id"].dropna().astype(np.int64).tolist())

    both = acc.merge(rvt, on="source_id", suffixes=("_acc", "_rv"))
    both["in_dr3_orbit"] = both["source_id"].astype(np.int64).isin(nss_set)
    both["accel_tot_mas_yr2"] = np.hypot(both["accel_ra"], both["accel_dec"])
    both["abs_dv_dt_kms_yr"] = np.abs(both["first_deriv_velocity"]) * 365.25
    # Physical proxy for companion mass / orbital momentum kick: (accel_phys) * |dv/dt|
    plx_safe = np.maximum(both["parallax"].fillna(0.1).to_numpy(dtype=float), 0.1)
    both["accel_au_yr2"] = both["accel_tot_mas_yr2"] / plx_safe
    both["sniper_score"] = both["accel_au_yr2"] * np.log1p(both["abs_dv_dt_kms_yr"])

    # Enrich top 400 with Gaia DR3 photometry & RUWE via one fast batched ARI query
    both = both.sort_values("sniper_score", ascending=False).reset_index(drop=True)
    top_ids = both["source_id"].head(400).astype(np.int64).tolist()
    if top_ids:
        id_str = ",".join(str(x) for x in top_ids)
        adql = (
            f"SELECT source_id, phot_g_mean_mag, bp_rp, ruwe, parallax_over_error, "
            f"radial_velocity, radial_velocity_error, ipd_frac_multi_peak "
            f"FROM gaiadr3.gaia_source WHERE source_id IN ({id_str})"
        )
        try:
            mirror, gdf, elapsed = am.query_gaia_sync_df_with_failover(
                adql, preferred_mirrors=["ari_heidelberg", "gaia_aip"], timeout=35
            )
            both = both.merge(gdf, on="source_id", how="left")
            print(f"[1B] Enriched top {len(gdf)} Acc x RV-Trend targets from {mirror} in {elapsed:.1f}s")
        except Exception as exc:
            print(f"[1B] Photometry enrichment warning: {exc}")

    p_out = CACHE_DIR / "wave1b_bh_sniper_list.parquet"
    both.to_parquet(p_out, index=False)
    print(f"[1B] DR3 Acceleration x RV-Trend BH Sniper List: {len(both):,} stars ({(~both['in_dr3_orbit']).sum():,} had NO DR3 orbit!) -> {p_out.name}")
    cols = [c for c in ["source_id", "parallax", "phot_g_mean_mag", "bp_rp", "accel_tot_mas_yr2", "abs_dv_dt_kms_yr", "sniper_score"] if c in both.columns]
    return {
        "n_acc_x_rv_overlap": int(len(both)),
        "n_without_dr3_orbit": int((~both["in_dr3_orbit"]).sum()),
        "file": str(p_out),
        "top_10_sniper_targets": both[cols].head(10).to_dict(orient="records"),
    }


def main() -> None:
    import argparse

    parser = argparse.ArgumentParser(description="Build Wave 1 Sniper Lists (exact 64-bit Gaia IDs)")
    parser.add_argument("--prong1a-only", action="store_true", help="Rebuild only Prong 1A VIP caches (keep existing 1B cache)")
    args = parser.parse_args()

    out = CACHE_DIR / "wave1_sniper_summary.json"
    prev = json.loads(out.read_text(encoding="utf-8")) if out.exists() else {}
    report = {
        "utc": datetime.now(timezone.utc).isoformat(),
        "prong_1a": build_prong1a_tess_and_exo_vip(),
        "prong_1b": prev.get("prong_1b", {}) if args.prong1a_only else build_prong1b_acc_x_rv_sniper_list(),
    }
    out.write_text(json.dumps(report, indent=2, default=str) + "\n", encoding="utf-8")
    print(f"\nSaved Wave 1 sniper summary -> {out}")


if __name__ == "__main__":
    main()
