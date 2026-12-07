"""Wave 1B Expanded Dark Compact-Remnant Harvester (Mass-Gap BHs 2-5 Msun + Massive NS 1.4-2.5 Msun).

1. Pulls DPAC PV `RvCombinedOrbitalSolutions.parquet` from ESA CDN77 (novelty scrub).
2. Queries ARI Heidelberg TAP (`gaiadr4.nss_masses` + `gaiadr4.nss_masses_supp`) for:
   - Lane SB1: ALL `ASTROSPECTROSB1_M1` dark companions with `m1 <= 1.8`, `m2_lower >= 1.35`,
     `m2_lower > 1.2 * m1`, `(fluxratio IS NULL OR fluxratio < 0.08)` — highest self-contained
     proof power because DR4 provides BOTH epoch astrometry AND epoch RVs!
   - Lane MS-ORB: `ORBITAL_M1` dark companions around low-mass main-sequence primaries
     (`m1 <= 1.25`, `m2_lower >= 1.60`, `m2_lower > 1.6 * m1`, `(fluxratio IS NULL OR fluxratio < 0.05)`)
     so equal-mass inner triples are ruled out by mass/luminosity alone!
3. Enriches with `gaiadr4.nss_two_body_orbit` and `gaiadr4.gaia_source` on ARI Heidelberg.
4. Scrubs against `dr4_official_bh_two_body_orbit.parquet` (126 DPAC BH rows) and
   `RvCombinedOrbitalSolutions.parquet`.
"""

from __future__ import annotations

import io
import json
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am

OUT_DIR = am.ROOT / "data" / "wave1b"
RAW_DIR = OUT_DIR / "raw"
RAW_DIR.mkdir(parents=True, exist_ok=True)

ARI = "https://gaia.ari.uni-heidelberg.de/tap/sync"
CDN = "https://cdn.gea.esac.esa.int/"

ORB_COLS = (
    "source_id, solution_id, solution_type, period, period_error, eccentricity, eccentricity_error, "
    "inclination, inclination_error, semi_major_axis, a_thiele_innes, b_thiele_innes, "
    "f_thiele_innes, g_thiele_innes, t_periastron, significance, gof, mass_function, "
    "semi_amplitude_primary, semi_amplitude_primary_error, center_of_mass_velocity, "
    "rv_n_good_obs_primary, flags AS orb_flags"
)

SRC_COLS = (
    "source_id, ra, dec, parallax, parallax_error, parallax_over_error, "
    "pmra, pmdec, phot_g_mean_mag, bp_rp, ruwe, ipd_frac_multi_peak, "
    "blended, unreliable_astrometry, radial_velocity, radial_velocity_error, "
    "rv_nb_transits, rv_renormalised_gof, rv_assumed_sb2, fraction_double_lined, "
    "teff, logg, mh, ag, ebpminrp, l, b, phot_variable_flag"
)


def tap_df(sql: str, label: str, timeout: int = 90) -> pd.DataFrame:
    for attempt in range(3):
        try:
            body, dt = am.tap_sync_query(ARI, sql, fmt="csv", timeout=timeout, retries=1)
            df = pd.read_csv(io.StringIO(body.decode("utf-8", errors="replace")))
            print(f"  [OK] {label}: {len(df)} rows ({dt:.1f}s)", file=sys.stderr)
            return df
        except Exception as exc:
            print(f"  [retry {attempt+1}/3] {label}: {str(exc)[:140]}", file=sys.stderr)
            if "Temporary failure in name resolution" in str(exc):
                raise
            time.sleep(3 * (attempt + 1))
    raise RuntimeError(f"Failed TAP query: {label}")


def fetch_by_ids(table: str, cols: str, ids: list[int], tag: str, chunk_size: int = 120) -> pd.DataFrame:
    uniq = list(dict.fromkeys(int(x) for x in ids))
    parts: list[pd.DataFrame] = []
    for i in range(0, len(uniq), chunk_size):
        chunk = uniq[i : i + chunk_size]
        cp = RAW_DIR / f"exp_{tag}_{i}_{i+len(chunk)}.parquet"
        if cp.exists():
            df = pd.read_parquet(cp)
            print(f"  [CACHE] {cp.name}: {len(df)} rows", file=sys.stderr)
        else:
            id_csv = ",".join(str(x) for x in chunk)
            df = tap_df(f"SELECT {cols} FROM {table} WHERE source_id IN ({id_csv})", f"{tag}_{i}_{i+len(chunk)}")
            df.to_parquet(cp, index=False)
            time.sleep(0.4)
        if len(df):
            parts.append(df)
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()


def main() -> None:
    # 1. Fetch DPAC PV RvCombinedOrbitalSolutions for novelty scrub
    rv_pv_path = OUT_DIR / "dr4_pv_rv_combined_orbits.parquet"
    if not rv_pv_path.exists():
        url = CDN + "Gaia/gdr4/Performance_verification/RvCombinedOrbitalSolutions/data/RvCombinedOrbitalSolutions.parquet"
        r = requests.get(url, timeout=45)
        r.raise_for_status()
        df_rvpv = pd.read_parquet(io.BytesIO(r.content))
        df_rvpv.to_parquet(rv_pv_path, index=False)
        am.log_provenance(url, "Wave1B: DPAC PV RvCombinedOrbitalSolutions", rv_pv_path, len(r.content), am.sha256_bytes(r.content))
        print(f"1) Saved RvCombinedOrbitalSolutions: {len(df_rvpv)} rows", file=sys.stderr)
    else:
        df_rvpv = pd.read_parquet(rv_pv_path)
        print(f"1) Cached RvCombinedOrbitalSolutions: {len(df_rvpv)} rows", file=sys.stderr)

    # 2. Query expanded dark AstroSpectroSB1 (m2_lower >= 1.35) + MS-Orbital (m1 <= 1.25, m2_lower >= 1.60)
    m_sb1_path = RAW_DIR / "exp_masses_sb1_dark.parquet"
    if m_sb1_path.exists():
        m_sb1 = pd.read_parquet(m_sb1_path)
    else:
        sql_sb1 = (
            "SELECT source_id, solution_id AS mass_solution_id, m1, m1_lower, m1_upper, "
            "m2, m2_lower, m2_upper, fluxratio, fluxratio_upper, combination_method, flag AS mass_flag "
            "FROM gaiadr4.nss_masses "
            "WHERE combination_method = 'ASTROSPECTROSB1_M1' "
            "AND m1 <= 1.8 AND m2_lower >= 1.35 AND m2_lower > 1.2 * m1 "
            "AND (fluxratio IS NULL OR fluxratio < 0.08)"
        )
        m_sb1 = tap_df(sql_sb1, "nss_masses_sb1_dark")
        m_sb1.to_parquet(m_sb1_path, index=False)

    m_orb_path = RAW_DIR / "exp_masses_ms_orb_dark.parquet"
    if m_orb_path.exists():
        m_orb = pd.read_parquet(m_orb_path)
    else:
        sql_orb = (
            "SELECT source_id, solution_id AS mass_solution_id, m1, m1_lower, m1_upper, "
            "m2, m2_lower, m2_upper, fluxratio, fluxratio_upper, combination_method, flag AS mass_flag "
            "FROM gaiadr4.nss_masses "
            "WHERE combination_method IN ('ORBITAL_M1', 'ORBITAL_SB1_M1', 'ORBITAL_LIA_M1') "
            "AND m1 <= 1.25 AND m2_lower >= 1.60 AND m2_lower > 1.6 * m1 "
            "AND (fluxratio IS NULL OR fluxratio < 0.05)"
        )
        m_orb = tap_df(sql_orb, "nss_masses_ms_orb_dark")
        m_orb.to_parquet(m_orb_path, index=False)

    m_all = pd.concat([m_sb1.assign(exp_lane="ASTROSPECTROSB1_DARK"), m_orb.assign(exp_lane="MS_ORBITAL_DARK")], ignore_index=True)
    m_all["source_id"] = pd.to_numeric(m_all["source_id"], errors="coerce").astype("int64")
    m_all = m_all.sort_values(["exp_lane", "m2_lower"], ascending=[True, False]).drop_duplicates("source_id", keep="first")

    # Scrub official DPAC BH table
    bh = pd.read_parquet(OUT_DIR / "dr4_official_bh_two_body_orbit.parquet")
    bh_ids = set(bh["source_id"].astype("int64"))
    rvpv_ids = set(pd.to_numeric(df_rvpv["source_id"], errors="coerce").dropna().astype("int64")) if "source_id" in df_rvpv.columns else set()
    m_all["in_dpac_bh_table"] = m_all["source_id"].isin(bh_ids)
    m_all["in_dpac_rv_pv"] = m_all["source_id"].isin(rvpv_ids)

    novel_ids = m_all.loc[~m_all["in_dpac_bh_table"], "source_id"].tolist()
    print(f"2) Total expanded masses: {len(m_all)} (SB1={len(m_sb1)}, MS-Orb={len(m_orb)}) | Novel (not in BhTwoBodyOrbit): {len(novel_ids)}", file=sys.stderr)

    # Enrich novel IDs with orbit + source
    o_df = fetch_by_ids("gaiadr4.nss_two_body_orbit", ORB_COLS, novel_ids, "orb", chunk_size=120)
    s_df = fetch_by_ids("gaiadr4.gaia_source", SRC_COLS, novel_ids, "src", chunk_size=120)

    sol_prio = {"AstroSpectroSB1": 0, "Orbital": 1, "OrbitalAlternative": 2, "SB1": 3, "OrbitalPoorlyConstrained": 4}
    o_df["source_id"] = pd.to_numeric(o_df["source_id"], errors="coerce").astype("int64")
    o_df["_sr"] = o_df["solution_type"].map(lambda s: sol_prio.get(str(s), 5))
    o_df = o_df.sort_values(["_sr", "significance"], ascending=[True, False]).drop_duplicates("source_id", keep="first").drop(columns=["_sr"])
    o_df = o_df.rename(columns={"solution_id": "orb_solution_id"})

    s_df["source_id"] = pd.to_numeric(s_df["source_id"], errors="coerce").astype("int64")
    s_df = s_df.drop_duplicates("source_id", keep="first")

    merged = m_all[~m_all["in_dpac_bh_table"]].merge(o_df, on="source_id", how="inner").merge(s_df, on="source_id", how="inner")
    plx = pd.to_numeric(merged["parallax"], errors="coerce")
    merged["dist_pc"] = np.where(plx > 0, 1000.0 / plx, np.nan)
    ag = pd.to_numeric(merged["ag"], errors="coerce").fillna(0.0)
    ebp = pd.to_numeric(merged["ebpminrp"], errors="coerce").fillna(0.0)
    merged["abs_g0"] = merged["phot_g_mean_mag"] - 5.0 * np.log10(merged["dist_pc"] / 10.0) - ag
    merged["bp_rp0"] = merged["bp_rp"] - ebp

    out_path = OUT_DIR / "wave1b_expanded_novel_dark_remnants.parquet"
    merged.to_parquet(out_path, index=False)
    print(f"3) Saved {out_path.name}: {len(merged)} novel enriched dark compact-remnant candidates", file=sys.stderr)

    # Highlight GOLDEN MAIN-SEQUENCE / SUBGIANT candidates (logg > 3.6 or abs_g0 > 3.2), non-alias, clean flags
    def _clean_bool(col):
        if col not in merged.columns:
            return pd.Series(False, index=merged.index)
        s = merged[col]
        if pd.api.types.is_bool_dtype(s):
            return s.fillna(False)
        if pd.api.types.is_numeric_dtype(s):
            return s.fillna(0) != 0
        return s.astype(str).str.lower().isin({"true", "t", "1"})

    clean = merged[
        (~_clean_bool("blended"))
        & (~_clean_bool("unreliable_astrometry"))
        & (~_clean_bool("rv_assumed_sb2"))
        & (pd.to_numeric(merged["fraction_double_lined"], errors="coerce").fillna(0.0) <= 0.05)
        & (merged["gof"].fillna(99) < 4.0)
        & (merged["significance"].fillna(0) >= 12.0)
        & ((merged["logg"].fillna(0) > 3.6) | (merged["abs_g0"].fillna(-5) > 3.2))
        & ((merged["solution_type"] == "AstroSpectroSB1") | (merged["period"] > 140.0))
    ].sort_values(["solution_type", "m2_lower"], ascending=[True, False])

    print(f"\n=== GOLDEN NOVEL MAIN-SEQUENCE/SUBGIANT DARK REMNANTS ({len(clean)}) ===")
    cols = [
        "source_id", "solution_type", "dist_pc", "phot_g_mean_mag", "abs_g0", "teff", "logg",
        "period", "eccentricity", "m1", "m2", "m2_lower", "fluxratio", "significance", "gof",
        "semi_amplitude_primary", "rv_n_good_obs_primary", "in_dpac_rv_pv"
    ]
    print(clean[cols].head(45).to_string(index=False))


if __name__ == "__main__":
    main()
