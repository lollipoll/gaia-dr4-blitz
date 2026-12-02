"""Wave 1A Extension: RV Exoplanet True-Mass & Hidden-Star Impostor Screener.

Scans all confirmed RV minimum-mass (M sin i) exoplanets within 150 pc from our cached
NASA Exoplanet Archive table (`exoplanet_hosts_150pc.parquet`), computes the exact
predicted Gaia DR4 astrometric wobble amplitude alpha_pred (mas) for:
  - True edge-on planet (M2 = M sin i)
  - Face-on brown dwarf impostor (M2 = 20 M_Jup)
  - Face-on M-dwarf star impostor (M2 = 0.15 M_sun)
and flags every target where Gaia DR4 epoch astrometry will deliver a 100% self-contained
true-mass measurement OR expose a hidden face-on star masquerading as a planet!
"""

from __future__ import annotations

import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gaia_id_utils as gid

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
CACHE_DIR = ROOT / "data" / "caches"
MSUN_TO_MJUP = 1047.5655


def predicted_a0_mas(m1_msun: np.ndarray, m2_msun: np.ndarray, period_yr: np.ndarray, dist_pc: np.ndarray) -> np.ndarray:
    """Photocenter semi-major axis a0 (mas) for dark companion M2 orbiting primary M1."""
    a_tot_au = ((m1_msun + m2_msun) * (period_yr**2)) ** (1.0 / 3.0)
    a1_au = a_tot_au * (m2_msun / (m1_msun + m2_msun))
    return (a1_au / np.maximum(dist_pc, 0.1)) * 1000.0


def main() -> None:
    exo = pd.read_parquet(CACHE_DIR / "exoplanet_hosts_150pc.parquet")
    ruwe = pd.read_parquet(CACHE_DIR / "gaia_dr3_nearby_high_ruwe_100pc.parquet")

    # Exact nullable 64-bit integer parsing (NEVER float64!)
    exo["dr3_id"] = gid.extract_gaia_id_series(exo["gaia_dr3_id"])
    exo["dr3_id_str"] = gid.extract_gaia_id_str_series(exo["gaia_dr3_id"])

    # Select RV-only minimum-mass planets (Msini) with valid period, mass, distance
    is_msini = exo["pl_bmassprov"].astype(str).str.contains("Msini", case=False, na=False)
    valid = (
        is_msini
        & exo["pl_orbper"].notna()
        & exo["pl_bmassj"].notna()
        & exo["sy_dist"].notna()
        & (exo["pl_orbper"] >= 30.0)  # astrometrically accessible periods (>= 30 d)
    )
    rv_df = exo[valid].copy().reset_index(drop=True)
    m1 = rv_df["st_mass"].fillna(1.0).to_numpy(dtype=float)
    m2_min = rv_df["pl_bmassj"].to_numpy(dtype=float) / MSUN_TO_MJUP
    p_yr = rv_df["pl_orbper"].to_numpy(dtype=float) / 365.25
    dist = rv_df["sy_dist"].to_numpy(dtype=float)

    rv_df["a0_if_edge_on_mas"] = predicted_a0_mas(m1, m2_min, p_yr, dist)
    rv_df["a0_if_20mj_bd_mas"] = predicted_a0_mas(m1, np.full_like(m1, 20.0 / MSUN_TO_MJUP), p_yr, dist)
    rv_df["a0_if_0p15msun_star_mas"] = predicted_a0_mas(m1, np.full_like(m1, 0.15), p_yr, dist)

    # DR4 astrometric sensitivity threshold (~0.06 mas over 66 months for bright nearby stars)
    rv_df["within_100pc"] = rv_df["sy_dist"] < 100.0
    rv_df["dr4_true_mass_measurable"] = (rv_df["a0_if_edge_on_mas"] >= 0.06) & (rv_df["pl_orbper"] <= 8000.0)
    rv_df["dr4_impostor_testable"] = (rv_df["a0_if_0p15msun_star_mas"] >= 0.25) & (rv_df["pl_orbper"] <= 8000.0)

    # Merge DR3 RUWE using exact nullable Int64 keys (ZERO float coercion!)
    ruwe_sub = ruwe[["source_id", "ruwe", "non_single_star", "astrometric_excess_noise_sig"]].copy()
    ruwe_sub["source_id"] = ruwe_sub["source_id"].astype("Int64")
    rv_df = rv_df.merge(
        ruwe_sub,
        left_on="dr3_id",
        right_on="source_id",
        how="left",
    )
    rv_df["already_high_ruwe_dr3"] = rv_df["ruwe"].notna()
    # Prioritize <100 pc first, then already high RUWE, then largest predicted astrometric wobble
    rv_df = rv_df.sort_values(
        ["within_100pc", "already_high_ruwe_dr3", "a0_if_edge_on_mas"],
        ascending=[False, False, False],
    ).reset_index(drop=True)

    p_out = CACHE_DIR / "wave1a_rv_msini_watchlist.parquet"
    rv_df.to_parquet(p_out, index=False)

    n_total = int(len(rv_df))
    n_true_mass = int(rv_df["dr4_true_mass_measurable"].sum())
    n_impostor = int(rv_df["dr4_impostor_testable"].sum())
    n_high_ruwe = int(rv_df["already_high_ruwe_dr3"].sum())

    print(f"RV M*sin(i) Planets (d <= 150 pc, P >= 30 d): {n_total} total")
    print(f"  -> DR4 True 3D Mass Directly Measurable (a0 >= 0.06 mas): {n_true_mass} planets!")
    print(f"  -> DR4 Hidden-Star Impostor Testable (a0_star >= 0.25 mas): {n_impostor} planets!")
    print(f"  -> ALREADY showing elevated DR3 RUWE > 1.4 (Day-1 Impostor VIPs!): {n_high_ruwe} planets!")
    cols = ["pl_name", "sy_dist", "pl_orbper", "pl_bmassj", "a0_if_edge_on_mas", "a0_if_0p15msun_star_mas", "ruwe", "non_single_star"]
    print("\nTop 12 Prime Day-1 RV True-Mass / Impostor Targets:")
    print(rv_df[cols].head(12).to_string(index=False))

    summary = {
        "utc": datetime.now(timezone.utc).isoformat(),
        "n_rv_msini_total": n_total,
        "n_dr4_true_mass_measurable": n_true_mass,
        "n_dr4_impostor_testable": n_impostor,
        "n_already_high_ruwe_dr3": n_high_ruwe,
        "file": str(p_out),
        "top_15": rv_df[cols].head(15).to_dict(orient="records"),
    }
    out_json = ROOT / "logs" / "wave1a_rv_impostor_prep.json"
    out_json.write_text(json.dumps(summary, indent=2, default=str) + "\n", encoding="utf-8")
    print(f"\nSaved -> {p_out} and {out_json}")


if __name__ == "__main__":
    main()
