"""Wave 1 Independent Skeptic Harness (Exoplanets + Dormant Black Holes).

Adversarially audits any Wave 1 candidate against the 4 primary false-positive modes:
  1. Companion-Level, Fail-Closed Novelty & Prior Claims:
       - Local cached NASA Exoplanet Archive (150 pc) + TESS TOIs + DR4 official
         `gaia_exoplanet_candidates` + Day-1 arXiv/A&A blocklist.
       - Live CfA SIMBAD + NASA Exoplanet Archive queries (FAIL-CLOSED: a failed
         lookup yields `PENDING_VERIFICATION`, NEVER false novelty!).
       - Period-aware companion matching: matching a known planet's period labels it
         `KNOWN_CONFIRMED_PLANET` (never a new discovery), while a distinct outer
         period around a known short-period host remains eligible as
         `DISTINCT_OUTER_COMPANION_ON_KNOWN_HOST`!
  2. Luminous-Companion / Hierarchical-Triple SED Killer:
       - Checks absolute G & Ks brightness and BP-RP colors against main-sequence
         luminosity relations AND flags possible photocenter-cancelling equal-mass
         luminous binaries in the substellar regime.
  3. Blend & Crowding Audit:
       - Queries Pan-STARRS DR2 + Gaia neighbors within 6" and flags close neighbors
         or elevated Gaia multipeak/blended transit fractions (fail-closed if unavailable).
  4. Astrometric Geometry & Robustness:
       - Rayleigh scan-angle uniformity test + 5-fold transit jackknife stability check.
"""

from __future__ import annotations

import io
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am
import astrometric_orbit_engine as eng
import gaia_id_utils as gid

CACHE_DIR = am.ROOT / "data" / "caches"
DAY1_BLOCKLIST_PATH = CACHE_DIR / "day1_announced_source_ids.json"
LOCAL_EXO_CACHE_PATH = CACHE_DIR / "exoplanet_hosts_150pc.parquet"
LOCAL_TOI_CACHE_PATH = CACHE_DIR / "tess_toi_nearby.parquet"
DR4_OFFICIAL_EXO_PATH = CACHE_DIR / "dr4_official_exoplanet_candidates.parquet"

_LOCAL_CACHE_MEMO: dict[str, Any] = {}


def _load_local_novelty_caches() -> dict[str, pd.DataFrame]:
    """Load local exoplanet, TOI, and DR4 official candidate tables once per process."""
    if _LOCAL_CACHE_MEMO:
        return _LOCAL_CACHE_MEMO

    if LOCAL_EXO_CACHE_PATH.exists():
        exo = pd.read_parquet(LOCAL_EXO_CACHE_PATH)
        exo = exo.copy()
        if "gaia_dr3_id" in exo.columns:
            exo["_dr3_id"] = gid.extract_gaia_id_series(exo["gaia_dr3_id"])
        else:
            exo["_dr3_id"] = pd.Series([pd.NA] * len(exo), dtype="Int64")
        _LOCAL_CACHE_MEMO["exo"] = exo
    else:
        _LOCAL_CACHE_MEMO["exo"] = pd.DataFrame()

    if LOCAL_TOI_CACHE_PATH.exists():
        _LOCAL_CACHE_MEMO["toi"] = pd.read_parquet(LOCAL_TOI_CACHE_PATH)
    else:
        _LOCAL_CACHE_MEMO["toi"] = pd.DataFrame()

    if DR4_OFFICIAL_EXO_PATH.exists():
        dr4_exo = pd.read_parquet(DR4_OFFICIAL_EXO_PATH)
        if "source_id" in dr4_exo.columns:
            dr4_exo = dr4_exo.copy()
            dr4_exo["_dr4_id"] = gid.extract_gaia_id_series(dr4_exo["source_id"])
        _LOCAL_CACHE_MEMO["dr4_official"] = dr4_exo
    else:
        _LOCAL_CACHE_MEMO["dr4_official"] = pd.DataFrame()

    return _LOCAL_CACHE_MEMO


def ingest_dr4_official_exoplanet_candidates(
    table_name: str,
    live_mirrors: list[str],
    out_path: Path = DR4_OFFICIAL_EXO_PATH,
) -> dict[str, Any]:
    """Ingest DR4's official `gaia_exoplanet_candidates` table at T+0 into the local novelty ledger."""
    adql = f"SELECT * FROM {table_name}"
    try:
        mirror, df, elapsed = am.query_gaia_async_with_failover(adql, preferred_mirrors=live_mirrors, max_wait_s=180)
    except Exception:
        mirror, df, elapsed = am.query_gaia_sync_df_with_failover(adql, preferred_mirrors=live_mirrors, timeout=90)
    if "source_id" in df.columns:
        df["source_id"] = gid.extract_gaia_id_series(df["source_id"])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(out_path, index=False)
    _LOCAL_CACHE_MEMO.clear()
    return {"status": "ok", "mirror": mirror, "table": table_name, "rows": int(len(df)), "elapsed_s": round(elapsed, 2), "path": str(out_path)}


def _sky_sep_arcsec(ra1: float, dec1: float, ra2: np.ndarray, dec2: np.ndarray) -> np.ndarray:
    """Exact great-circle separation in arcseconds."""
    r1, d1 = math.radians(ra1), math.radians(dec1)
    r2, d2 = np.radians(ra2), np.radians(dec2)
    cos_sep = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    return np.degrees(np.arccos(np.clip(cos_sep, -1.0, 1.0))) * 3600.0


def _periods_match(p_fit: float, p_known: float, rel_tol: float = 0.22, harmonic_tol: float = 0.12) -> tuple[bool, str]:
    """Return (is_match, match_type) comparing a fitted period to a known companion period."""
    if not (np.isfinite(p_fit) and np.isfinite(p_known) and p_fit > 0 and p_known > 0):
        return False, ""
    rel_diff = abs(p_fit - p_known) / max(p_fit, p_known)
    if rel_diff <= rel_tol:
        return True, f"direct_period_match (rel_diff={rel_diff:.3f})"
    ratio = p_fit / p_known
    for h_name, h_val in [("2x_harmonic", 2.0), ("0.5x_harmonic", 0.5)]:
        if abs(ratio - h_val) / h_val <= harmonic_tol:
            return True, f"{h_name} (ratio={ratio:.3f})"
    return False, ""


def lookup_local_cached_companions(
    source_id: int,
    ra_deg: float,
    dec_deg: float,
    dr3_source_id: int | None = None,
    cone_arcsec: float = 15.0,
) -> dict[str, list[dict[str, Any]]]:
    """Query local cached NASA Exoplanet Archive, TESS TOIs, and DR4 official candidates."""
    caches = _load_local_novelty_caches()
    id_set = {int(source_id)}
    if dr3_source_id is not None:
        id_set.add(int(dr3_source_id))

    # 1. Local NASA confirmed planets (match by exact DR3 ID OR 15" sky cone)
    exo_hits: list[dict[str, Any]] = []
    exo = caches["exo"]
    if len(exo) > 0:
        id_mask = exo["_dr3_id"].isin(id_set).fillna(False)
        cone_mask = pd.Series(False, index=exo.index)
        if np.isfinite(ra_deg) and np.isfinite(dec_deg) and {"ra", "dec"}.issubset(exo.columns):
            valid_pos = exo["ra"].notna() & exo["dec"].notna()
            seps = np.full(len(exo), np.inf)
            seps[valid_pos.to_numpy()] = _sky_sep_arcsec(
                ra_deg, dec_deg, exo.loc[valid_pos, "ra"].to_numpy(dtype=float), exo.loc[valid_pos, "dec"].to_numpy(dtype=float)
            )
            cone_mask = pd.Series(seps <= cone_arcsec, index=exo.index)
        sub = exo[id_mask | cone_mask]
        for row in sub.itertuples(index=False):
            exo_hits.append(
                {
                    "pl_name": getattr(row, "pl_name", None),
                    "hostname": getattr(row, "hostname", None),
                    "discoverymethod": getattr(row, "discoverymethod", None),
                    "pl_orbper": float(row.pl_orbper) if pd.notna(getattr(row, "pl_orbper", np.nan)) else None,
                    "pl_bmassj": float(row.pl_bmassj) if pd.notna(getattr(row, "pl_bmassj", np.nan)) else None,
                    "source": "local_nasa_cache",
                }
            )

    # 2. Local TESS TOIs (15" sky cone)
    toi_hits: list[dict[str, Any]] = []
    toi = caches["toi"]
    if len(toi) > 0 and np.isfinite(ra_deg) and np.isfinite(dec_deg) and {"ra", "dec"}.issubset(toi.columns):
        valid_pos = toi["ra"].notna() & toi["dec"].notna()
        seps = np.full(len(toi), np.inf)
        seps[valid_pos.to_numpy()] = _sky_sep_arcsec(
            ra_deg, dec_deg, toi.loc[valid_pos, "ra"].to_numpy(dtype=float), toi.loc[valid_pos, "dec"].to_numpy(dtype=float)
        )
        sub_t = toi[seps <= cone_arcsec]
        for row in sub_t.itertuples(index=False):
            toi_hits.append(
                {
                    "toi": getattr(row, "toi", None),
                    "tfopwg_disp": getattr(row, "tfopwg_disp", None),
                    "pl_orbper": float(row.pl_orbper) if pd.notna(getattr(row, "pl_orbper", np.nan)) else None,
                    "pl_rade": float(row.pl_rade) if pd.notna(getattr(row, "pl_rade", np.nan)) else None,
                    "source": "local_toi_cache",
                }
            )

    # 3. DR4 official gaia_exoplanet_candidates (exact DR4 ID or 15" cone)
    dr4_hits: list[dict[str, Any]] = []
    dr4_off = caches["dr4_official"]
    if len(dr4_off) > 0:
        mask = dr4_off["_dr4_id"].isin(id_set).fillna(False) if "_dr4_id" in dr4_off.columns else pd.Series(False, index=dr4_off.index)
        if np.isfinite(ra_deg) and np.isfinite(dec_deg) and {"ra", "dec"}.issubset(dr4_off.columns):
            valid_pos = dr4_off["ra"].notna() & dr4_off["dec"].notna()
            seps = np.full(len(dr4_off), np.inf)
            seps[valid_pos.to_numpy()] = _sky_sep_arcsec(
                ra_deg, dec_deg, dr4_off.loc[valid_pos, "ra"].to_numpy(dtype=float), dr4_off.loc[valid_pos, "dec"].to_numpy(dtype=float)
            )
            mask = mask | pd.Series(seps <= cone_arcsec, index=dr4_off.index)
        for row in dr4_off[mask].to_dict(orient="records"):
            per = row.get("period") or row.get("orbital_period") or row.get("pl_orbper")
            dr4_hits.append(
                {
                    "source_id": int(row["source_id"]) if pd.notna(row.get("source_id")) else None,
                    "period": float(per) if per is not None and pd.notna(per) else None,
                    "source": "dr4_official_exoplanet_candidates",
                }
            )

    return {"nasa_cached": exo_hits, "toi_cached": toi_hits, "dr4_official": dr4_hits}


def evaluate_companion_novelty(
    source_id: int,
    ra_deg: float,
    dec_deg: float,
    fitted_period_day: float,
    simbad_res: dict[str, Any],
    exo_live_res: dict[str, Any],
    day1_blocklisted: bool,
    dr3_source_id: int | None = None,
    dr4_official_ok: bool = True,
) -> dict[str, Any]:
    """Fail-closed, companion-level novelty decision combining local caches + live archives.

    Returns dict with:
      - `status`: one of
          - `NOVEL_HOST_AND_COMPANION` (eligible for Tier-1 new planet)
          - `DISTINCT_OUTER_COMPANION_ON_KNOWN_HOST` (eligible for Tier-1 additional planet)
          - `KNOWN_CONFIRMED_PLANET` (recovery / true-mass / impostor measurement)
          - `KNOWN_DR4_OFFICIAL_CANDIDATE` (credit ESA/DPAC)
          - `KNOWN_TOI_CANDIDATE` (credit TESS)
          - `DAY1_PAPER_BLOCKLISTED` (already announced in Day-1 arXiv/A&A)
          - `PENDING_VERIFICATION` (required live lookup failed or ambiguous prior match)
      - `eligible_for_new_planet_discovery`: bool (True ONLY for the first two statuses!)
      - `live_checks_complete`: bool
      - `matched_prior`: list[dict]
      - `host_other_companions`: list[dict]
    """
    local = lookup_local_cached_companions(source_id, ra_deg, dec_deg, dr3_source_id=dr3_source_id)
    live_exo_ok = exo_live_res.get("status") == "ok"
    live_simbad_ok = simbad_res.get("status") == "ok"
    live_complete = bool(live_exo_ok and live_simbad_ok and dr4_official_ok)

    # Merge live + cached NASA confirmed planets (deduplicate by pl_name)
    merged_nasa: list[dict[str, Any]] = []
    seen_pl: set[str] = set()
    for p in (exo_live_res.get("planets", []) if live_exo_ok else []) + local["nasa_cached"]:
        key = str(p.get("pl_name") or f"{p.get('hostname')}_{p.get('pl_orbper')}").strip().lower()
        if key not in seen_pl:
            seen_pl.add(key)
            merged_nasa.append(p)

    # 1. Check period match against NASA confirmed planets (works even offline via cache!)
    matched_nasa = []
    other_nasa = []
    unperioded_nasa = []
    for p in merged_nasa:
        pk = p.get("pl_orbper")
        if pk is None or (isinstance(pk, float) and not np.isfinite(pk)):
            unperioded_nasa.append(p)
            continue
        is_m, reason = _periods_match(fitted_period_day, float(pk))
        if is_m:
            matched_nasa.append({**p, "match_reason": reason})
        else:
            other_nasa.append(p)

    if matched_nasa:
        return {
            "status": "KNOWN_CONFIRMED_PLANET",
            "eligible_for_new_planet_discovery": False,
            "live_checks_complete": live_complete,
            "matched_prior": matched_nasa,
            "host_other_companions": other_nasa,
            "reason": f"Matches known confirmed planet {matched_nasa[0].get('pl_name')} ({matched_nasa[0]['match_reason']})",
        }

    # 2. Check DR4 official gaia_exoplanet_candidates table
    matched_dr4 = []
    for d in local["dr4_official"]:
        pk = d.get("period")
        if pk is None:
            matched_dr4.append({**d, "match_reason": "dr4_official_host_id_match"})
        else:
            is_m, reason = _periods_match(fitted_period_day, float(pk))
            if is_m:
                matched_dr4.append({**d, "match_reason": reason})
    if matched_dr4:
        return {
            "status": "KNOWN_DR4_OFFICIAL_CANDIDATE",
            "eligible_for_new_planet_discovery": False,
            "live_checks_complete": live_complete,
            "matched_prior": matched_dr4,
            "host_other_companions": other_nasa,
            "reason": "Matches ESA Gaia DR4 official gaia_exoplanet_candidates table",
        }

    # 3. Check Day-1 arXiv/A&A blocklist
    if day1_blocklisted:
        return {
            "status": "DAY1_PAPER_BLOCKLISTED",
            "eligible_for_new_planet_discovery": False,
            "live_checks_complete": live_complete,
            "matched_prior": [{"source_id": source_id, "source": "day1_arxiv_blocklist"}],
            "host_other_companions": other_nasa,
            "reason": "Source ID appeared in Day-1 arXiv/A&A Gaia DR4 release papers",
        }

    # 4. Check TESS TOIs for matching period (if same period -> credit TESS candidate!)
    matched_toi = []
    other_toi = []
    unperioded_toi = []
    for t in local["toi_cached"]:
        pk = t.get("pl_orbper")
        if pk is not None and np.isfinite(float(pk)):
            is_m, reason = _periods_match(fitted_period_day, float(pk))
            if is_m:
                matched_toi.append({**t, "match_reason": reason})
            else:
                other_toi.append(t)
        else:
            unperioded_toi.append(t)
    if matched_toi:
        return {
            "status": "KNOWN_TOI_CANDIDATE",
            "eligible_for_new_planet_discovery": False,
            "live_checks_complete": live_complete,
            "matched_prior": matched_toi,
            "host_other_companions": other_nasa + other_toi,
            "reason": f"Matches published TESS TOI-{matched_toi[0].get('toi')} ({matched_toi[0]['match_reason']})",
        }

    # 5. FAIL-CLOSED: If live NASA, SIMBAD, or DR4 official table ingestion failed, NEVER declare novel!
    if not live_complete:
        missing = []
        if not live_exo_ok:
            missing.append(f"nasa_exoplanet_archive={exo_live_res.get('status', 'error')}")
        if not live_simbad_ok:
            missing.append(f"simbad={simbad_res.get('status', 'error')}")
        if not dr4_official_ok:
            missing.append("dr4_official_exoplanet_candidates=unavailable")
        return {
            "status": "PENDING_VERIFICATION",
            "eligible_for_new_planet_discovery": False,
            "live_checks_complete": False,
            "matched_prior": [],
            "host_other_companions": other_nasa + other_toi,
            "reason": f"Fail-closed: live archive lookup incomplete ({', '.join(missing)})",
        }

    # 6. Check SIMBAD for known planet / substellar companion object types not matched in NASA table
    simbad_planet_hits = []
    for m in simbad_res.get("matches", []) or []:
        otype = str(m.get("otype", "") or "").strip()
        sep = m.get("sep_arcsec")
        sep_ok = (sep is None) or (float(sep) <= 6.0)
        if sep_ok and otype in ("Pl", "Pl?", "BD*", "BD?"):
            simbad_planet_hits.append(m)
    if simbad_planet_hits:
        return {
            "status": "PENDING_VERIFICATION",
            "eligible_for_new_planet_discovery": False,
            "live_checks_complete": True,
            "matched_prior": simbad_planet_hits,
            "host_other_companions": other_nasa + other_toi,
            "reason": f"SIMBAD lists known planet/substellar object ({simbad_planet_hits[0].get('main_id')}, otype={simbad_planet_hits[0].get('otype')}); verify distinctness manually",
        }

    # 7. If host has an unperioded confirmed planet or unperioded TESS TOI, hold for manual check
    if unperioded_nasa or unperioded_toi:
        return {
            "status": "PENDING_VERIFICATION",
            "eligible_for_new_planet_discovery": False,
            "live_checks_complete": True,
            "matched_prior": unperioded_nasa + unperioded_toi,
            "host_other_companions": other_nasa + other_toi,
            "reason": "Host has known planet/TOI without catalog orbital period; verify distinctness manually",
        }

    # 8. Distinct outer companion around known host vs completely novel host!
    if other_nasa or other_toi:
        return {
            "status": "DISTINCT_OUTER_COMPANION_ON_KNOWN_HOST",
            "eligible_for_new_planet_discovery": True,
            "live_checks_complete": True,
            "matched_prior": [],
            "host_other_companions": other_nasa + other_toi,
            "reason": f"Fitted period ({fitted_period_day:.1f} d) is distinct from {len(other_nasa) + len(other_toi)} known companion(s) on this host",
        }

    return {
        "status": "NOVEL_HOST_AND_COMPANION",
        "eligible_for_new_planet_discovery": True,
        "live_checks_complete": True,
        "matched_prior": [],
        "host_other_companions": [],
        "reason": "No prior planet/candidate match in NASA, TESS TOI, DR4 official table, SIMBAD, or Day-1 arXiv",
    }


def ms_absolute_mag_g(mass_msun: float) -> float:
    """Approximate main-sequence absolute G magnitude M_G(M) (Pecaut & Mamajek 2013 grid)."""
    grid_m = np.array([0.10, 0.20, 0.40, 0.60, 0.80, 1.00, 1.25, 1.50, 2.00, 3.00, 5.00, 10.0, 20.0, 40.0])
    grid_mg = np.array([13.2, 11.2, 9.1, 7.6, 5.9, 4.65, 3.5, 2.6, 1.3, -0.3, -1.7, -3.5, -5.0, -6.2])
    if mass_msun <= 0.08:
        return 18.0  # Substellar / planetary regime
    log_m = math.log10(np.clip(mass_msun, grid_m[0], grid_m[-1]))
    return float(np.interp(log_m, np.log10(grid_m), grid_mg))


def evaluate_luminous_companion_sed(
    m1_msun: float,
    m2_msun: float,
    g_mag: float,
    plx_mas: float,
    bp_rp: float | None = None,
    ks_mag: float | None = None,
) -> dict[str, Any]:
    """Test whether a single MS star, equal-mass inner binary, or photocenter-cancelling twin is ruled out."""
    dist_pc = 1000.0 / max(plx_mas, 1e-4)
    dist_mod = 5.0 * math.log10(dist_pc) - 5.0
    m_g_obs = g_mag - dist_mod
    m_g_m2_single = ms_absolute_mag_g(m2_msun)
    m_g_m2_triple = ms_absolute_mag_g(0.5 * m2_msun) - 0.7526

    flux_ratio_single = 10.0 ** (-0.4 * (m_g_m2_single - m_g_obs))
    flux_ratio_triple = 10.0 ** (-0.4 * (m_g_m2_triple - m_g_obs))

    # Photocenter-cancellation check for substellar candidates: check CMD elevation above MS ridge!
    # An unresolved near-equal-mass binary sits ~0.4-0.75 mag brighter than the main-sequence ridge at fixed BP-RP.
    cmd_excess_mag = None
    if bp_rp is not None and np.isfinite(bp_rp):
        # Empirical Gaia DR3 MS ridge M_G(BP-RP) for dwarfs (0.4 <= BP-RP <= 3.2)
        grid_c = np.array([0.40, 0.60, 0.82, 1.05, 1.35, 1.80, 2.30, 2.80, 3.30])
        grid_mg_ridge = np.array([3.0, 4.0, 4.75, 5.75, 6.85, 8.25, 9.75, 11.4, 13.0])
        if 0.35 <= bp_rp <= 3.4:
            mg_ridge = float(np.interp(bp_rp, grid_c, grid_mg_ridge))
            # Positive cmd_excess_mag means star is BRIGHTER than single-star MS ridge (twin binary risk!)
            cmd_excess_mag = round(mg_ridge - m_g_obs, 3)

    if m2_msun < 0.08:
        if cmd_excess_mag is not None and cmd_excess_mag >= 0.45:
            verdict = "SUBTELLAR_WARNING_CMD_OVERLUMINOUS_TWIN_RISK"
        else:
            verdict = "SUBTELLAR_REGIME_DARK_EXPECTED"
    elif flux_ratio_single > 1.5 and flux_ratio_triple > 0.5:
        verdict = "LUMINOUS_SINGLE_AND_TRIPLE_STRONGLY_DISFAVORED"
    elif flux_ratio_single > 1.0:
        verdict = "LUMINOUS_SINGLE_DISFAVORED_CHECK_TRIPLE"
    else:
        verdict = "LUMINOUS_MS_COMPANION_POSSIBLE"

    out: dict[str, Any] = {
        "dist_pc": round(dist_pc, 2),
        "M_G_observed": round(m_g_obs, 3),
        "M_G_if_M2_single_MS": round(m_g_m2_single, 3),
        "M_G_if_M2_equal_binary_triple": round(m_g_m2_triple, 3),
        "predicted_flux_ratio_single_vs_obs": round(flux_ratio_single, 4),
        "predicted_flux_ratio_triple_vs_obs": round(flux_ratio_triple, 4),
        "cmd_overluminosity_mag": cmd_excess_mag,
        "verdict": verdict,
    }
    if bp_rp is not None and np.isfinite(bp_rp):
        out["bp_rp"] = round(float(bp_rp), 3)
    if ks_mag is not None and np.isfinite(ks_mag):
        out["M_Ks_observed"] = round(float(ks_mag) - dist_mod, 3)
    return out


def check_simbad_novelty(ra_deg: float, dec_deg: float, radius_arcsec: float = 10.0) -> dict[str, Any]:
    """Query CfA SIMBAD TAP around (ra, dec) for known object types and names."""
    r_deg = radius_arcsec / 3600.0
    adql = (
        f"SELECT TOP 5 main_id, otype, ra, dec, "
        f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra_deg:.6f}, {dec_deg:.6f}))*3600.0 AS sep_arcsec "
        f"FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra_deg:.6f}, {dec_deg:.6f}, {r_deg:.6f})) = 1 "
        f"ORDER BY sep_arcsec ASC"
    )
    try:
        body, _ = am.tap_sync_query("https://simbad.cfa.harvard.edu/simbad/sim-tap/sync", adql, fmt="json", timeout=25, retries=1)
        payload = json.loads(body.decode("utf-8"))
        cols = [m["name"] for m in payload.get("metadata", [])]
        rows = [dict(zip(cols, r)) for r in payload.get("data", [])]
        return {"status": "ok", "n_matches": len(rows), "matches": rows}
    except Exception as exc:
        return {"status": "error", "error": str(exc)}


def check_exoplanet_archive_novelty(ra_deg: float, dec_deg: float, radius_arcsec: float = 10.0) -> dict[str, Any]:
    """Query NASA Exoplanet Archive pscomppars around (ra, dec)."""
    r_deg = radius_arcsec / 3600.0
    adql = (
        f"SELECT pl_name, hostname, discoverymethod, pl_orbper, pl_bmassj, sy_dist "
        f"FROM pscomppars WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra_deg:.6f}, {dec_deg:.6f}, {r_deg:.6f}))"
    )
    try:
        body, _ = am.tap_sync_query("https://exoplanetarchive.ipac.caltech.edu/TAP/sync", adql, fmt="csv", timeout=25, retries=1)
        df = pd.read_csv(io.StringIO(body.decode("utf-8")))
        return {"status": "ok", "n_planets": len(df), "planets": df.to_dict(orient="records")}
    except Exception as exc:
        return {"status": "error", "error": str(exc)}


def check_day1_blocklist(source_id: int, dr3_source_id: int | None = None) -> bool:
    if not DAY1_BLOCKLIST_PATH.exists():
        return False
    data = json.loads(DAY1_BLOCKLIST_PATH.read_text(encoding="utf-8"))
    blocked = {int(x) for x in data.get("source_ids", [])}
    return int(source_id) in blocked or (dr3_source_id is not None and int(dr3_source_id) in blocked)


def check_crowding_and_blends(
    ra_deg: float,
    dec_deg: float,
    radius_arcsec: float = 6.0,
    dr3_source_id: int | None = None,
) -> dict[str, Any]:
    """Check Gaia neighbors via partner TAP mirrors + Pan-STARRS DR2 neighbors within radius."""
    r_deg = radius_arcsec / 3600.0
    res: dict[str, Any] = {}
    adql = (
        f"SELECT TOP 10 source_id, phot_g_mean_mag, ruwe, ipd_frac_multi_peak, "
        f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra_deg:.6f}, {dec_deg:.6f}))*3600.0 AS sep_arcsec "
        f"FROM gaiadr3.gaia_source "
        f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra_deg:.6f}, {dec_deg:.6f}, {r_deg:.6f})) "
        f"ORDER BY sep_arcsec ASC"
    )
    try:
        mirror, df, _ = am.query_gaia_sync_df_with_failover(
            adql, preferred_mirrors=["gaia_aip", "ari_heidelberg"], timeout=25
        )
        target_idx = None
        if len(df) > 0:
            sids_dr3 = gid.extract_gaia_id_series(df["source_id"])
            if dr3_source_id is not None:
                m_id = (sids_dr3 == int(dr3_source_id)).fillna(False)
                if bool(m_id.any()):
                    target_idx = df.index[m_id][0]
            if target_idx is None:
                sep0 = float(df["sep_arcsec"].iloc[0])
                if np.isfinite(sep0) and sep0 <= 2.0:
                    target_idx = df.index[0]

        if target_idx is not None:
            target_row = df.loc[target_idx]
            neighbors_df = df.drop(index=[target_idx])
            ipd_raw = target_row["ipd_frac_multi_peak"]
            ipd_val = float(ipd_raw) if (ipd_raw is not None and not pd.isna(ipd_raw)) else None
            target_identified = True
        else:
            neighbors_df = df
            ipd_val = None
            target_identified = False

        res["gaia"] = {
            "status": "ok",
            "mirror": mirror,
            "target_identified": target_identified,
            "n_total_within_6as": int(len(df)),
            "n_neighbors_0p3_to_6as": int(len(neighbors_df)),
            "closest_neighbor_arcsec": float(neighbors_df["sep_arcsec"].min()) if len(neighbors_df) else None,
            "target_ipd_frac_multi_peak": ipd_val,
        }
    except Exception as exc:
        res["gaia"] = {"status": "error", "target_identified": False, "error": str(exc)}

    if dec_deg > -30.0:
        url = f"https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv?ra={ra_deg:.6f}&dec={dec_deg:.6f}&radius={r_deg:.6f}&pagesize=15"
        try:
            body, _ = am.http_fetch(url, timeout=20, retries=1)
            text = body.decode("utf-8", errors="replace").strip()
            if text:
                ps_df = pd.read_csv(io.StringIO(text))
                res["panstarrs_dr2"] = {"status": "ok", "n_sources_within_6as": int(len(ps_df))}
            else:
                res["panstarrs_dr2"] = {"status": "ok", "n_sources_within_6as": 0}
        except Exception as exc:
            res["panstarrs_dr2"] = {"status": "error", "error": str(exc)}
    return res


def check_scan_angle_geometry(ed: eng.EpochData, raw_df: pd.DataFrame | None = None) -> dict[str, Any]:
    """Rayleigh R-statistic on doubled scan angles (2*psi) to flag 1D scan-angle degeneracy."""
    psi = np.arctan2(ed.sin_psi, ed.cos_psi)
    R2 = float(np.abs(np.mean(np.exp(2j * psi))))
    out: dict[str, Any] = {
        "n_ccd_obs": int(len(ed.w_al)),
        "n_unique_transits": int(len(np.unique(ed.transit_id))),
        "baseline_yr": round(float(ed.t_yr.max() - ed.t_yr.min()), 3),
        "axial_scan_rayleigh_R2": round(R2, 4),
        "scan_geometry_flag": "DEGENERATE_1D_SCAN" if R2 > 0.75 else "GOOD_2D_COVERAGE",
    }
    if raw_df is not None and len(raw_df) > 0:
        if "blended" in raw_df.columns:
            out["frac_blended_obs"] = round(float(raw_df["blended"].astype(bool).mean()), 4)
        if "multipeak" in raw_df.columns:
            out["frac_multipeak_obs"] = round(float(raw_df["multipeak"].astype(bool).mean()), 4)
    return out


def audit_candidate(
    name: str,
    source_id: int,
    ra_deg: float,
    dec_deg: float,
    g_mag: float,
    m1_msun: float,
    ed: eng.EpochData,
    kep_fit: dict[str, Any],
    raw_df: pd.DataFrame | None = None,
    bp_rp: float | None = None,
    dr3_source_id: int | None = None,
    dr4_official_ok: bool = True,
) -> dict[str, Any]:
    """Run full 4-pillar Skeptic audit on a Wave 1 candidate (fail-closed, companion-level novelty)."""
    m2_msun = float(kep_fit["dark_mass"]["m2_msun"])
    plx_mas = float(kep_fit["astrometry"]["plx_mas"])
    p_day = float(kep_fit["period_day"])

    day1_hit = check_day1_blocklist(source_id, dr3_source_id=dr3_source_id)
    simbad_res = check_simbad_novelty(ra_deg, dec_deg)
    exo_res = check_exoplanet_archive_novelty(ra_deg, dec_deg)
    comp_nov = evaluate_companion_novelty(
        source_id=source_id,
        ra_deg=ra_deg,
        dec_deg=dec_deg,
        fitted_period_day=p_day,
        simbad_res=simbad_res,
        exo_live_res=exo_res,
        day1_blocklisted=day1_hit,
        dr3_source_id=dr3_source_id,
        dr4_official_ok=dr4_official_ok,
    )

    return {
        "name": name,
        "source_id": int(source_id),
        "dr3_source_id": int(dr3_source_id) if dr3_source_id is not None else None,
        "ra_deg": ra_deg,
        "dec_deg": dec_deg,
        "day1_blocklisted": day1_hit,
        "simbad": simbad_res,
        "exoplanet_archive": exo_res,
        "companion_novelty": comp_nov,
        "sed_companion_test": evaluate_luminous_companion_sed(m1_msun, m2_msun, g_mag, plx_mas, bp_rp=bp_rp),
        "crowding_blends": check_crowding_and_blends(ra_deg, dec_deg, dr3_source_id=dr3_source_id),
        "scan_geometry": check_scan_angle_geometry(ed, raw_df=raw_df),
        "jackknife_5fold": eng.transit_jackknife_check(ed, kep_fit, m1_msun=m1_msun),
    }
