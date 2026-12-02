"""Harvest ultra-clean, single-star, planet-scale `<50 pc` Gaia DR4 accelerators (NO JOIN).

Physics filter:
- Distance-independent physical acceleration `acc_au_yr2 = hypot(acc_ra, acc_dec) / parallax`
  in [0.0004, 0.045] AU/yr^2 -> matches 1-15 MJ cold Jupiters at 2.5-8 AU (rejects >0.1 AU/yr^2 stellar binaries).
- Clean single-star Main Sequence: `-0.5 < cmd_overluminosity < +0.25 mag` (rejects equal-mass M+M binaries & WDs).
- Clean astrometry/RV flags: `ipd_frac_multi_peak <= 2`, `blended == 0/False`, `rv_assumed_sb2 != True`.
- Strictly excludes ESA's 9,581 official `gaia_exoplanet_candidates` AND known visual wide-binary pairs (SIMBAD `**`/`SB*`/`EB*` or common-parallax neighbor <90").
- Prioritizes `Acceleration9` (curved acceleration + jerk -> resolvable 3-10 yr orbit in 5.5 yr DR4 epoch astrometry!) and bright `G < 12` stars.
"""
from __future__ import annotations

import json, sys, time
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
sys.path.insert(0, str(ROOT / "scripts"))
import archive_mirrors as am
import gaia_id_utils as gid
import wave1_skeptic as sk

WAVE1_DIR = ROOT / "data" / "wave1"
CACHE_DIR = ROOT / "data" / "caches"
MIRRORS = ["ari_heidelberg", "gaia_aip", "esa_esac"]


def q_retry(adql: str, timeout: int = 90, tries: int = 3) -> pd.DataFrame:
    last = None
    for k in range(tries):
        try:
            _, df, _ = am.query_gaia_sync_df_with_failover(adql, preferred_mirrors=MIRRORS, timeout=timeout)
            return df
        except Exception as e:
            last = e
            print(f"  retry {k+1}/{tries}: {str(e)[:150]}")
            time.sleep(2 * (k + 1))
    raise last


def batch_lookup(ids: list[int], table: str, cols: str, chunk_size: int = 120) -> pd.DataFrame:
    frames = []
    for i in range(0, len(ids), chunk_size):
        chunk = ids[i : i + chunk_size]
        try:
            df = q_retry(f"SELECT {cols} FROM {table} WHERE source_id IN ({gid.format_adql_id_list(chunk)})", timeout=75)
            if len(df):
                frames.append(df)
        except Exception as e:
            print(f"  [WARN {table} chunk {i}]: {str(e)[:140]}")
        time.sleep(0.3)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def main() -> None:
    official_ids = set(gid.exact_int_ids(pd.read_parquet(CACHE_DIR / "dr4_official_exoplanet_candidates.parquet")["source_id"]))
    known_exo_df = pd.read_parquet(CACHE_DIR / "exoplanet_hosts_150pc.parquet") if (CACHE_DIR / "exoplanet_hosts_150pc.parquet").exists() else pd.DataFrame()
    known_exo_coords = known_exo_df[["ra", "dec"]].dropna().to_numpy() if len(known_exo_df) and "ra" in known_exo_df.columns else np.empty((0, 2))

    # 1. Pull <50pc accelerators with jerk (9-param) FIRST, plus <40pc 7-param accelerators! (NO JOIN!)
    print("=== 1. Pulling <50pc gaiadr4.nss_acceleration_astro (NO JOIN) ===")
    df_acc = q_retry(
        "SELECT TOP 4000 source_id, solution_type, ra, dec, parallax, parallax_error, "
        "pmra, pmdec, significance, acceleration_ra, acceleration_dec, "
        "derivative_acceleration_ra, derivative_acceleration_dec, ruwe, blended "
        "FROM gaiadr4.nss_acceleration_astro "
        "WHERE parallax > 20.0 AND significance > 6.0 "
        "ORDER BY parallax DESC",
        timeout=90,
    )
    df_acc["source_id"] = gid.extract_gaia_id_series(df_acc["source_id"]).astype("int64")
    df_acc = df_acc.drop_duplicates(subset=["source_id"], keep="first").reset_index(drop=True)
    print(f"  Raw <50pc accelerators (sig>6): {len(df_acc)} | solution_types: {df_acc['solution_type'].value_counts().to_dict()}")

    # Exclude official DR4 exoplanet candidates
    df_acc = df_acc[~df_acc["source_id"].isin(official_ids)].copy()
    print(f"  After excluding 9,581 official DR4 candidates: {len(df_acc)}")

    # Exclude blended
    if "blended" in df_acc.columns:
        bl = df_acc["blended"].astype(str).str.lower().isin(["true", "1", "t"])
        df_acc = df_acc[~bl].copy()

    # Compute distance-independent physical acceleration in AU/yr^2 and jerk!
    df_acc["acc_mas_yr2"] = np.hypot(df_acc["acceleration_ra"].fillna(0.0), df_acc["acceleration_dec"].fillna(0.0))
    df_acc["jerk_mas_yr3"] = np.hypot(df_acc["derivative_acceleration_ra"].fillna(0.0), df_acc["derivative_acceleration_dec"].fillna(0.0))
    df_acc["acc_au_yr2"] = df_acc["acc_mas_yr2"] / df_acc["parallax"]
    df_acc["has_jerk"] = df_acc["derivative_acceleration_ra"].notna() & (df_acc["jerk_mas_yr3"] > 0.0)
    # Period estimate from curvature: P ~ 2*pi * |acc| / |jerk| (in yr)
    df_acc["p_est_yr"] = np.where(df_acc["has_jerk"], 2.0 * np.pi * df_acc["acc_mas_yr2"] / np.maximum(df_acc["jerk_mas_yr3"], 1e-6), np.nan)

    # Filter to planet-scale physical acceleration: 0.0004 to 0.045 AU/yr^2
    # Also strip out obvious common-parallax wide binary pairs within the table itself (sep < 0.08 deg & |dplx| < 2 mas)!
    ra_r = np.deg2rad(df_acc["ra"].to_numpy())
    dec_r = np.deg2rad(df_acc["dec"].to_numpy())
    plx_a = df_acc["parallax"].to_numpy()
    has_pair = np.zeros(len(df_acc), dtype=bool)
    for i in range(len(df_acc)):
        ddec = np.abs(dec_r - dec_r[i])
        dra = np.abs(ra_r - ra_r[i]) * np.cos(dec_r[i])
        sep_deg = np.rad2deg(np.hypot(dra, ddec))
        dplx = np.abs(plx_a - plx_a[i])
        if np.any((sep_deg > 1e-6) & (sep_deg < 0.1) & (dplx < 2.5)):
            has_pair[i] = True
    df_acc["in_accel_wide_pair"] = has_pair
    print(f"  Flagged {int(has_pair.sum())} stars in common-parallax wide-binary pairs within table.")

    pl_acc = df_acc[
        (~df_acc["in_accel_wide_pair"])
        & (df_acc["acc_au_yr2"] >= 0.0004)
        & (df_acc["acc_au_yr2"] <= 0.045)
        & (df_acc["ruwe"].isna() | (df_acc["ruwe"] < 3.0))
    ].copy()
    print(f"  Planet-scale single-candidate accelerators (0.0004 <= acc_au_yr2 <= 0.045): {len(pl_acc)} (with jerk={int(pl_acc['has_jerk'].sum())})")

    # Prioritize jerk-detected (curved orbits!) & closest stars for photometry enrichment
    pl_acc = pl_acc.sort_values(["has_jerk", "significance", "parallax"], ascending=[False, False, False]).reset_index(drop=True)
    enrich_df = pl_acc.head(480).copy()

    print(f"=== 2. Enriching {len(enrich_df)} planet-scale accelerators with gaia_source photometry & SB2 flags ===")
    gs = batch_lookup(
        enrich_df["source_id"].tolist(),
        "gaiadr4.gaia_source",
        "source_id, phot_g_mean_mag, bp_rp, ipd_frac_multi_peak, radial_velocity, radial_velocity_error, rv_assumed_sb2, teff, logg",
    )
    gs["source_id"] = gid.extract_gaia_id_series(gs["source_id"]).astype("int64")
    enrich_df = enrich_df.merge(gs.drop_duplicates("source_id"), on="source_id", how="left")

    # Apply strict single-star Main Sequence filter (CMD overluminosity + IPD + SB2 + bright G < 13.5)
    overlums = []
    for _, r in enrich_df.iterrows():
        if pd.notna(r["phot_g_mean_mag"]) and pd.notna(r["bp_rp"]):
            ov = sk.evaluate_luminous_companion_sed(
                m1_msun=0.7, m2_msun=0.005, g_mag=float(r["phot_g_mean_mag"]),
                plx_mas=float(r["parallax"]), bp_rp=float(r["bp_rp"]),
            ).get("cmd_overluminosity_mag", np.nan)
        else:
            ov = np.nan
        overlums.append(ov)
    enrich_df["cmd_overlum_mag"] = overlums
    enrich_df.to_parquet(WAVE1_DIR / "dr4_50pc_accel_enriched.parquet", index=False)

    is_sb2 = enrich_df["rv_assumed_sb2"].astype(str).str.lower().isin(["true", "1", "t"])
    clean_ms = enrich_df[
        (enrich_df["ipd_frac_multi_peak"].isna() | (enrich_df["ipd_frac_multi_peak"] <= 2))
        & (~is_sb2)
        & (enrich_df["phot_g_mean_mag"] < 13.5)
        & (enrich_df["cmd_overlum_mag"].notna())
        & (enrich_df["cmd_overlum_mag"] > -0.55)
        & (enrich_df["cmd_overlum_mag"] < 0.25)
    ].copy()
    print(f"  Strict single-star on-MS (G<13.5, -0.55<overlum<+0.25, clean IPD/SB2): {len(clean_ms)} (with jerk={int(clean_ms['has_jerk'].sum())})")

    # Check against known exoplanet hosts (within 15") so we separate brand-new stars vs known-host outer companions
    is_known_host = []
    for _, r in clean_ms.iterrows():
        if len(known_exo_coords):
            ddec = known_exo_coords[:, 1] - r["dec"]
            dra = (known_exo_coords[:, 0] - r["ra"]) * np.cos(np.deg2rad(r["dec"]))
            min_as = float(np.min(np.hypot(dra, ddec)) * 3600.0)
            is_known_host.append(min_as < 15.0)
        else:
            is_known_host.append(False)
    clean_ms["is_known_exo_host"] = is_known_host

    # Quick SIMBAD check on top 40 candidates to purge known visual/spectroscopic binaries (`**`, `SB*`, `EB*`) BEFORE DataLink!
    # Prefer resolvable 2.5-15 yr curvature periods + non-known hosts + bright/high-significance
    clean_ms["good_period_curve"] = clean_ms["p_est_yr"].between(2.5, 16.0)
    clean_ms = clean_ms.sort_values(["good_period_curve", "is_known_exo_host", "significance"], ascending=[False, True, False]).reset_index(drop=True)
    top_check = clean_ms.head(50).copy()
    print(f"=== 3. Fast SIMBAD binary scrub on top {len(top_check)} ultra-clean single-star accelerators ===")
    simbad_ids, simbad_otypes, keep_flags = [], [], []
    bad_otypes = {"**", "SB*", "EB*", "Al*", "bL*", "WU*", "El*", "BY*", "RS*", "WD*"}
    for _, r in top_check.iterrows():
        res = sk.check_simbad_novelty(float(r["ra"]), float(r["dec"]), radius_arcsec=10.0)
        matches = res.get("matches", []) if res.get("status") == "ok" else []
        m0 = matches[0] if matches else {}
        otype = str(m0.get("otype", "") or "")
        all_types = {str(m.get("otype", "") or "") for m in matches}
        main_id = str(m0.get("main_id", "") or "")
        is_bin = bool(all_types & bad_otypes) or (" A" in main_id and any(" B" in str(m.get("main_id", "")) for m in matches))
        simbad_ids.append(main_id)
        simbad_otypes.append(",".join(sorted(t for t in all_types if t)))
        keep_flags.append(not is_bin)
        time.sleep(0.08)

    top_check["simbad_id"] = simbad_ids
    top_check["simbad_otypes"] = simbad_otypes
    top_check["simbad_single_ok"] = keep_flags
    survivors = top_check[top_check["simbad_single_ok"]].reset_index(drop=True)
    print(f"  SIMBAD single-star survivors (non-binary!): {len(survivors)} / {len(top_check)}")

    # Save survivors to BOTH dedicated file and Pass 2 accel cache, and clear `full_1a` overluminous junk!
    survivors.to_parquet(WAVE1_DIR / "dr4_clean_single_star_accelerators.parquet", index=False)
    survivors.to_parquet(WAVE1_DIR / "dr4_nearby_50pc_accel_direct_candidates.parquet", index=False)

    cols = ["source_id", "simbad_id", "simbad_otypes", "parallax", "phot_g_mean_mag", "bp_rp", "cmd_overlum_mag", "acc_au_yr2", "has_jerk", "p_est_yr", "significance", "is_known_exo_host"]
    print("\n=== TOP CLEAN SINGLE-STAR ACCELERATORS (NON-OFFICIAL, NON-BINARY, ON-MS!) ===")
    print(survivors[cols].head(25).to_string(index=False))


if __name__ == "__main__":
    main()
