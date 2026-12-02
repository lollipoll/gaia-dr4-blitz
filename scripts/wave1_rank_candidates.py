"""Wave 1 Candidate Triage & DR3->DR4 Diff Ranker (Prong 1A Exoplanets + Prong 1B Black Holes).

Joins live Gaia DR4 NSS / acceleration / source tables against our pre-cached
external hit-lists (NASA Exoplanet Archive, TESS TOIs, DR3 high-RUWE, DR3 RV-variables,
DR3 NSS baseline, and Day-1 arXiv novelty blocklist) to rank highest-priority targets
for DataLink epoch-astrometry retrieval and Skeptic vetting.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import astrometric_orbit_engine as eng
import gaia_id_utils as gid

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
CACHE_DIR = ROOT / "data" / "caches"


def _safe_float(val: object, default: float = float("nan")) -> float:
    """Convert scalar (including pandas pd.NA / None / masked values) safely to Python float."""
    if val is None:
        return default
    try:
        if pd.isna(val):
            return default
    except Exception:
        pass
    try:
        return float(val)  # type: ignore[arg-type]
    except Exception:
        return default


def load_blocklists() -> tuple[set[int], set[int]]:
    """Return (day1_announced_source_ids, dr3_nss_source_ids)."""
    day1: set[int] = set()
    p_day1 = CACHE_DIR / "day1_announced_source_ids.json"
    if p_day1.exists():
        data = json.loads(p_day1.read_text(encoding="utf-8"))
        day1 = {int(x) for x in data.get("source_ids", [])}

    dr3_nss: set[int] = set()
    p_nss = CACHE_DIR / "gaia_dr3_nss_baseline.parquet"
    if p_nss.exists():
        df = pd.read_parquet(p_nss, columns=["source_id"])
        dr3_nss = set(df["source_id"].dropna().astype(np.int64).tolist())
    return day1, dr3_nss


def estimate_primary_mass_msun(abs_g: float, bp_rp: float) -> float:
    """Rough main-sequence / subgiant primary mass estimate (M_sun) for initial triage."""
    if not np.isfinite(abs_g):
        return 1.0
    # Giant branch guard: very bright & red stars are typically ~0.8-2.0 Msun giants
    if abs_g < 2.5 and np.isfinite(bp_rp) and bp_rp > 1.1:
        return 1.1
    grid_mg = np.array([-2.0, 0.0, 1.3, 2.6, 3.5, 4.65, 5.9, 7.6, 9.1, 11.2, 13.2])
    grid_m = np.array([5.5, 2.8, 2.0, 1.5, 1.25, 1.0, 0.8, 0.6, 0.4, 0.2, 0.1])
    mg_clamped = float(np.clip(abs_g, grid_mg[0], grid_mg[-1]))
    return float(np.interp(mg_clamped, grid_mg, grid_m))


def compute_habitable_zone_metrics(
    abs_g: float,
    bp_rp: float,
    m1_msun: float,
    m2_msun: float,
    period_yr: float,
    ecc: float = 0.0,
) -> dict[str, float | bool | str]:
    """Kopparapu et al. (2013, ApJ 765, 131) Habitable Zone & equilibrium temperature evaluator."""
    if not all(np.isfinite([abs_g, m1_msun, m2_msun, period_yr])) or period_yr <= 0:
        return {"a_planet_au": float("nan"), "t_eq_k": float("nan"), "insolation_searth": float("nan"), "in_optimistic_hz": False, "in_conservative_hz": False, "hz_status": "UNKNOWN"}

    c = float(bp_rp) if np.isfinite(bp_rp) else 0.82
    # Empirical Gaia DR3 BP-RP -> Teff (K) and bolometric correction BC_G (Andrae+2018 / Pecaut & Mamajek)
    grid_c = np.array([0.30, 0.55, 0.82, 1.05, 1.40, 1.85, 2.30, 2.80, 3.30])
    grid_teff = np.array([7200.0, 6500.0, 5772.0, 5150.0, 4400.0, 3850.0, 3450.0, 3150.0, 2900.0])
    grid_bcg = np.array([0.04, 0.07, 0.07, -0.05, -0.35, -0.82, -1.45, -2.15, -2.85])
    teff = float(np.interp(np.clip(c, grid_c[0], grid_c[-1]), grid_c, grid_teff))
    bc_g = float(np.interp(np.clip(c, grid_c[0], grid_c[-1]), grid_c, grid_bcg))

    # M_bol_sun = 4.74 -> L_star / L_sun
    m_bol = abs_g + bc_g
    l_star = 10.0 ** (-0.4 * (m_bol - 4.74))

    # Kopparapu et al. (2013) Table 3 effective insolation boundaries (T* = Teff - 5780 K)
    t_star = np.clip(teff - 5780.0, -3180.0, 1420.0)
    def seff(s0: float, a: float, b: float, cc: float, d: float) -> float:
        return s0 + a * t_star + b * (t_star**2) + cc * (t_star**3) + d * (t_star**4)

    s_recent_venus = seff(1.7763, 1.4335e-4, 3.3954e-9, -7.6364e-12, -1.1950e-15)
    s_runaway_gh = seff(1.0385, 1.2456e-4, 1.4612e-8, -7.6345e-12, -1.7511e-15)
    s_max_gh = seff(0.3507, 5.9578e-5, 1.6707e-9, -3.0058e-12, -5.1925e-16)
    s_early_mars = seff(0.3207, 5.4471e-5, 1.5275e-9, -2.1709e-12, -3.8282e-16)

    hz_opt_in = math.sqrt(l_star / max(s_recent_venus, 1e-4))
    hz_cons_in = math.sqrt(l_star / max(s_runaway_gh, 1e-4))
    hz_cons_out = math.sqrt(l_star / max(s_max_gh, 1e-4))
    hz_opt_out = math.sqrt(l_star / max(s_early_mars, 1e-4))

    a_p = ((max(m1_msun + m2_msun, 0.05)) * (period_yr**2)) ** (1.0 / 3.0)
    e_val = float(np.clip(ecc, 0.0, 0.95)) if np.isfinite(ecc) else 0.0
    r_peri = a_p * (1.0 - e_val)
    r_apo = a_p * (1.0 + e_val)
    insol = l_star / max(a_p * a_p, 1e-6)
    # Equilibrium temperature (Bond albedo A_B = 0.30, full redistribution): T_eq = 255 K * (S/S_earth)^(1/4)
    t_eq_k = 254.8 * (insol ** 0.25)

    in_cons = bool(hz_cons_in <= a_p <= hz_cons_out)
    in_opt = bool(hz_opt_in <= a_p <= hz_opt_out)
    crosses = bool((r_peri <= hz_opt_out) and (r_apo >= hz_opt_in) and not in_opt)
    if in_cons:
        status = "CONSERVATIVE_HZ"
    elif in_opt:
        status = "OPTIMISTIC_HZ"
    elif crosses:
        status = "HZ_CROSSING"
    else:
        status = "OUTSIDE_HZ"

    return {
        "teff_est_k": round(teff, 0),
        "l_star_lsun": round(l_star, 4),
        "a_planet_au": round(a_p, 3),
        "hz_opt_in_au": round(hz_opt_in, 3),
        "hz_opt_out_au": round(hz_opt_out, 3),
        "insolation_searth": round(insol, 3),
        "t_eq_k": round(t_eq_k, 1),
        "in_conservative_hz": in_cons,
        "in_optimistic_hz": in_opt,
        "hz_status": status,
    }


def score_dr4_orbital_table(df: pd.DataFrame) -> pd.DataFrame:
    """Compute Campbell a0, dark companion mass M2, novelty flags, and Prong 1A / 1B priority."""
    day1_ids, dr3_nss_ids = load_blocklists()
    out = df.copy()
    if len(out) == 0:
        return out
    sid_series = gid.extract_gaia_id_series(out["source_id"])
    valid_sid = sid_series.notna()
    if not bool(valid_sid.all()):
        out = out.loc[valid_sid].copy()
        sid_series = sid_series.loc[valid_sid]
    out["source_id"] = sid_series.astype("int64")
    out["in_day1_arxiv"] = out["source_id"].isin(day1_ids)
    out["was_in_dr3_nss"] = out["source_id"].isin(dr3_nss_ids)

    a0_list, inc_list, m1_list, m2_msun_list, m2_mjup_list, f_m_list = [], [], [], [], [], []
    a_au_list, teq_list, insol_list, hz_stat_list, in_hz_list = [], [], [], [], []
    for row in out.itertuples(index=False):
        plx = _safe_float(getattr(row, "parallax", np.nan))
        gmag = _safe_float(getattr(row, "phot_g_mean_mag", np.nan))
        bprp = _safe_float(getattr(row, "bp_rp", np.nan))
        period_d = _safe_float(getattr(row, "period", np.nan))
        ecc = _safe_float(getattr(row, "eccentricity", 0.0), default=0.0)
        A = _safe_float(getattr(row, "a_thiele_innes", np.nan))
        B = _safe_float(getattr(row, "b_thiele_innes", np.nan))
        F = _safe_float(getattr(row, "f_thiele_innes", np.nan))
        G = _safe_float(getattr(row, "g_thiele_innes", np.nan))

        if all(np.isfinite([plx, period_d, A, B, F, G])) and plx > 0 and period_d > 0:
            dist_pc = 1000.0 / plx
            abs_g = gmag - (5.0 * math.log10(dist_pc) - 5.0) if np.isfinite(gmag) else np.nan
            m1 = estimate_primary_mass_msun(abs_g, bprp)
            camp = eng.thiele_innes_to_campbell(A, B, F, G)
            dm = eng.solve_dark_companion_mass(m1, camp["a0_mas"], plx, period_d / 365.25)
            hz = compute_habitable_zone_metrics(abs_g, bprp, m1, dm["m2_msun"], period_d / 365.25, ecc=ecc)
            a0_list.append(camp["a0_mas"])
            inc_list.append(camp["inc_deg"])
            m1_list.append(m1)
            m2_msun_list.append(dm["m2_msun"])
            m2_mjup_list.append(dm["m2_mjup"])
            f_m_list.append(dm["mass_function_msun"])
            a_au_list.append(hz["a_planet_au"])
            teq_list.append(hz["t_eq_k"])
            insol_list.append(hz["insolation_searth"])
            hz_stat_list.append(hz["hz_status"])
            in_hz_list.append(bool(hz["in_optimistic_hz"]))
        else:
            a0_list.append(np.nan)
            inc_list.append(np.nan)
            m1_list.append(np.nan)
            m2_msun_list.append(np.nan)
            m2_mjup_list.append(np.nan)
            f_m_list.append(np.nan)
            a_au_list.append(np.nan)
            teq_list.append(np.nan)
            insol_list.append(np.nan)
            hz_stat_list.append("UNKNOWN")
            in_hz_list.append(False)

    out["a0_mas"] = a0_list
    out["inc_deg"] = inc_list
    out["m1_est_msun"] = m1_list
    out["m2_dark_msun"] = m2_msun_list
    out["m2_dark_mjup"] = m2_mjup_list
    out["mass_func_msun"] = f_m_list
    out["a_planet_au"] = a_au_list
    out["t_eq_k"] = teq_list
    out["insolation_searth"] = insol_list
    out["hz_status"] = hz_stat_list
    out["in_habitable_zone"] = in_hz_list

    # Flag Prong 1A (nearby substellar/exoplanet) & Prong 1B (mass-gap / BH dark companion)
    plx_num = pd.to_numeric(out["parallax"], errors="coerce")
    m2_mj_num = pd.to_numeric(out["m2_dark_mjup"], errors="coerce")
    m2_ms_num = pd.to_numeric(out["m2_dark_msun"], errors="coerce")
    out["prong_1a_planet_cand"] = (
        (~out["in_day1_arxiv"])
        & (plx_num > 10.0)
        & (m2_mj_num >= 0.5)
        & (m2_mj_num <= 20.0)
    ).fillna(False).astype(bool)
    out["prong_1a_hz_giant"] = (out["prong_1a_planet_cand"] & out["in_habitable_zone"]).fillna(False).astype(bool)
    out["prong_1b_bh_cand"] = (
        (~out["in_day1_arxiv"])
        & (~out["was_in_dr3_nss"])
        & (m2_ms_num >= 1.8)
    ).fillna(False).astype(bool)
    return out
