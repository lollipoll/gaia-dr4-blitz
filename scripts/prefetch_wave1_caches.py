"""Pre-fetch Wave 1 external target hit-lists & DR3 baselines before Dec 2 launch.

All caches are saved as compact Parquet files in data/caches/ (total ~15-40 MB).
"""

from __future__ import annotations

import io
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am

CACHE_DIR = am.ROOT / "data" / "caches"


def save_df_as_parquet(df: pd.DataFrame, out_parquet: Path, label: str) -> dict:
    # Convert any bytes columns from VOTable cleanly to str
    for col in df.select_dtypes(include=["object"]).columns:
        sample = df[col].dropna().head(1)
        if len(sample) and isinstance(sample.iloc[0], (bytes, bytearray)):
            df[col] = df[col].apply(lambda x: x.decode("utf-8", errors="replace") if isinstance(x, (bytes, bytearray)) else x)
    out_parquet.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(out_parquet, index=False)
    size_mb = out_parquet.stat().st_size / (1024 * 1024)
    print(f"  [OK] {label}: {len(df):,} rows -> {out_parquet.name} ({size_mb:.2f} MB)")
    return {"rows": int(len(df)), "file": str(out_parquet), "size_mb": round(size_mb, 3), "cols": list(df.columns)}


def save_csv_as_parquet(csv_bytes: bytes, out_parquet: Path, label: str) -> dict:
    df = pd.read_csv(io.BytesIO(csv_bytes), low_memory=False)
    return save_df_as_parquet(df, out_parquet, label)


def main() -> None:
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    manifest: dict = {"utc": datetime.now(timezone.utc).isoformat(), "caches": {}}

    # 1. NASA Exoplanet Archive: Confirmed planets within 150 pc
    p_exo = CACHE_DIR / "exoplanet_hosts_150pc.parquet"
    if p_exo.exists():
        df = pd.read_parquet(p_exo)
        print(f"1/5 [CACHED] {p_exo.name}: {len(df):,} rows")
        manifest["caches"]["exoplanet_hosts_150pc"] = {"rows": len(df), "file": str(p_exo), "size_mb": round(p_exo.stat().st_size / 1048576, 3)}
    else:
        print("1/5 Fetching NASA Exoplanet Archive confirmed planets (d <= 150 pc)...")
        adql_exo = (
            "SELECT pl_name, hostname, gaia_dr3_id, ra, dec, sy_dist, sy_plx, sy_gaiamag, "
            "st_mass, st_rad, st_teff, st_met, discoverymethod, disc_year, "
            "pl_orbper, pl_orbeccen, pl_bmassj, pl_bmassprov, pl_rade, rv_flag, tran_flag "
            "FROM pscomppars WHERE sy_dist <= 150 AND sy_dist > 0"
        )
        body, _ = am.tap_sync_query("https://exoplanetarchive.ipac.caltech.edu/TAP/sync", adql_exo, fmt="csv", timeout=60)
        manifest["caches"]["exoplanet_hosts_150pc"] = save_csv_as_parquet(
            body, p_exo, "Confirmed exoplanets <=150 pc"
        )

    # 2. NASA Exoplanet Archive: TESS TOIs (nearby / bright PC, KP, CP)
    p_toi = CACHE_DIR / "tess_toi_nearby.parquet"
    if p_toi.exists():
        df = pd.read_parquet(p_toi)
        print(f"2/5 [CACHED] {p_toi.name}: {len(df):,} rows")
        manifest["caches"]["tess_toi_nearby"] = {"rows": len(df), "file": str(p_toi), "size_mb": round(p_toi.stat().st_size / 1048576, 3)}
    else:
        print("2/5 Fetching TESS Objects of Interest (TOIs, d <= 150 pc or Tmag < 12)...")
        adql_toi = (
            "SELECT toi, tid, tfopwg_disp, ra, dec, st_pmra, st_pmdec, st_dist, st_tmag, "
            "st_teff, st_rad, pl_orbper, pl_rade, pl_eqt "
            "FROM toi WHERE tfopwg_disp IN ('PC','KP','CP','APC') AND (st_dist <= 150 OR st_tmag < 12.0)"
        )
        body, _ = am.tap_sync_query("https://exoplanetarchive.ipac.caltech.edu/TAP/sync", adql_toi, fmt="csv", timeout=60)
        manifest["caches"]["tess_toi_nearby"] = save_csv_as_parquet(
            body, p_toi, "TESS TOIs nearby/bright"
        )

    # 3. Gaia DR3 Baseline (Gaia@AIP primary — indexed parallax/RUWE!): Nearby high-RUWE stars (<100 pc)
    p_ruwe = CACHE_DIR / "gaia_dr3_nearby_high_ruwe_100pc.parquet"
    if p_ruwe.exists():
        df = pd.read_parquet(p_ruwe)
        print(f"3/5 [CACHED] {p_ruwe.name}: {len(df):,} rows")
        manifest["caches"]["gaia_dr3_nearby_high_ruwe_100pc"] = {"rows": len(df), "file": str(p_ruwe), "size_mb": round(p_ruwe.stat().st_size / 1048576, 3)}
    else:
        print("3/5 Fetching Gaia DR3 nearby high-RUWE baseline via Gaia@AIP (d < 100 pc, RUWE > 1.4, G < 16)...")
        adql_ruwe = (
            "SELECT TOP 60000 source_id, ra, dec, parallax, parallax_error, pmra, pmdec, "
            "phot_g_mean_mag, bp_rp, ruwe, astrometric_excess_noise, astrometric_excess_noise_sig, "
            "ipd_frac_multi_peak, non_single_star, radial_velocity, radial_velocity_error "
            "FROM gaiadr3.gaia_source "
            "WHERE parallax > 10.0 AND parallax_over_error > 10.0 AND phot_g_mean_mag < 16.0 "
            "AND ruwe > 1.4"
        )
        mirror, df, elapsed = am.query_gaia_sync_df_with_failover(
            adql_ruwe, preferred_mirrors=["gaia_aip", "ari_heidelberg"]
        )
        info = save_df_as_parquet(df, p_ruwe, f"DR3 high-RUWE <100pc ({mirror}, {elapsed:.1f}s)")
        info["mirror"] = mirror
        manifest["caches"]["gaia_dr3_nearby_high_ruwe_100pc"] = info

    # 4. Gaia DR3 Non-Linear Spectroscopic RV Trends (dedicated NSS table — fast!)
    p_rv = CACHE_DIR / "gaia_dr3_rv_trends.parquet"
    if p_rv.exists():
        df = pd.read_parquet(p_rv)
        print(f"4/6 [CACHED] {p_rv.name}: {len(df):,} rows")
        manifest["caches"]["gaia_dr3_rv_trends"] = {"rows": len(df), "file": str(p_rv), "size_mb": round(p_rv.stat().st_size / 1048576, 3)}
    else:
        print("4/6 Fetching Gaia DR3 non-linear RV trend watchlist (nss_non_linear_spectro)...")
        adql_rv = (
            "SELECT TOP 60000 source_id, nss_solution_type, rv_n_obs_primary, "
            "rv_n_good_obs_primary, mean_velocity, first_deriv_velocity, second_deriv_velocity, "
            "goodness_of_fit "
            "FROM gaiadr3.nss_non_linear_spectro"
        )
        mirror, df, elapsed = am.query_gaia_sync_df_with_failover(
            adql_rv, preferred_mirrors=["ari_heidelberg", "gaia_aip"], timeout=45
        )
        info = save_df_as_parquet(df, p_rv, f"DR3 non-linear RV trends ({mirror}, {elapsed:.1f}s)")
        info["mirror"] = mirror
        manifest["caches"]["gaia_dr3_rv_trends"] = info

    # 5. Gaia DR3 NSS Orbital Baseline (ARI/AIP): Existing DR3 NSS orbital source_ids (for DR3->DR4 novelty diff)
    p_nss = CACHE_DIR / "gaia_dr3_nss_baseline.parquet"
    if p_nss.exists():
        df = pd.read_parquet(p_nss)
        print(f"5/6 [CACHED] {p_nss.name}: {len(df):,} rows")
        manifest["caches"]["gaia_dr3_nss_baseline"] = {"rows": len(df), "file": str(p_nss), "size_mb": round(p_nss.stat().st_size / 1048576, 3)}
    else:
        print("5/6 Fetching Gaia DR3 NSS orbital baseline via ARI/AIP (nss_two_body_orbit)...")
        adql_nss = (
            "SELECT TOP 200000 source_id, nss_solution_type, period, eccentricity, "
            "semi_amplitude_primary, a_thiele_innes, b_thiele_innes, f_thiele_innes, g_thiele_innes, "
            "significance, goodness_of_fit "
            "FROM gaiadr3.nss_two_body_orbit "
            "WHERE nss_solution_type IN ('Orbital','AstroSpectroSB1','SB1','OrbitalTargetedSearch','OrbitalTargetedSearchValidated')"
        )
        mirror, df, elapsed = am.query_gaia_sync_df_with_failover(
            adql_nss, preferred_mirrors=["ari_heidelberg", "gaia_aip"], timeout=60
        )
        info = save_df_as_parquet(df, p_nss, f"DR3 NSS baseline ({mirror}, {elapsed:.1f}s)")
        info["mirror"] = mirror
        manifest["caches"]["gaia_dr3_nss_baseline"] = info

    # 6. Gaia DR3 Acceleration Baseline (ARI/AIP): DR3 accelerations ready to promote to DR4 full orbits!
    p_acc = CACHE_DIR / "gaia_dr3_nss_accelerations.parquet"
    if p_acc.exists():
        df = pd.read_parquet(p_acc)
        print(f"6/6 [CACHED] {p_acc.name}: {len(df):,} rows")
        manifest["caches"]["gaia_dr3_nss_accelerations"] = {"rows": len(df), "file": str(p_acc), "size_mb": round(p_acc.stat().st_size / 1048576, 3)}
    else:
        print("6/6 Fetching Gaia DR3 NSS acceleration baseline (nss_acceleration_astro)...")
        adql_acc = (
            "SELECT TOP 100000 source_id, nss_solution_type, ra, dec, parallax, "
            "accel_ra, accel_dec, significance, goodness_of_fit "
            "FROM gaiadr3.nss_acceleration_astro "
            "WHERE significance > 10.0"
        )
        mirror, df, elapsed = am.query_gaia_sync_df_with_failover(
            adql_acc, preferred_mirrors=["ari_heidelberg", "gaia_aip"], timeout=60
        )
        info = save_df_as_parquet(df, p_acc, f"DR3 NSS accelerations ({mirror}, {elapsed:.1f}s)")
        info["mirror"] = mirror
        manifest["caches"]["gaia_dr3_nss_accelerations"] = info

    manifest["total_project_disk_mb"] = round(am.project_disk_usage_bytes() / (1024 * 1024), 2)
    out = CACHE_DIR / "wave1_cache_manifest.json"
    out.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"\nAll Wave 1 caches saved! Manifest: {out} (project disk excluding .venv: {manifest['total_project_disk_mb']} MB)")


if __name__ == "__main__":
    main()
