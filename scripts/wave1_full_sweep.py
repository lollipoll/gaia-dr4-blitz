"""Wave 1 Full-Width Discovery Sweep, Priority Sniper Strikes & Batched Epoch-Astrometry Pipeline (Gaia DR4).

P0-Hardened for Dec 2, 2026 Launch (Planets-First Land Rush Mode by default, with --prong {1a,1b,both}):
  1. Auto-discovers live `gaiadr4` mirrors (partner-first for TAP, ESA ESAC for DataLink) + reads `dr4_schema_map.json`.
  2. Ingests DR4's official `gaia_exoplanet_candidates` table at T+0 into the local novelty ledger.
  3. Maps exact 64-bit DR3 sniper IDs through `gaiadr4.dr3_neighbourhood` (logging exact/reassigned/ambiguous/unmatched).
  4. Runs Priority Sniper Strikes + (unless `--sniper-only`) full-width sky sweeps with overflow checks.
  5. Batch-downloads validated DR4 epoch astrometry via `/data-server/data` (25 IDs/request — 25x fewer HTTP calls!).
  6. Refits in parallel (<=4 workers, 1 BLAS thread/worker) with fail-closed, companion-level novelty and enforced Skeptic gates.

Usage:
  python scripts/wave1_full_sweep.py --mode dry-run
  python scripts/wave1_full_sweep.py --mode live --prong 1a --max-datalink 60
  python scripts/wave1_full_sweep.py --mode live --prong both --sniper-only --max-datalink 40
"""

from __future__ import annotations

import os

for _blas_var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_blas_var] = "1"

import argparse
import json
import sys
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from astropy.table import Table

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am
import astrometric_orbit_engine as eng
import gaia_id_utils as gid
import generate_candidate_dossier as dossier_gen
import wave1_archival_rv as rv_lookup
import wave1_launch_sweep as probe_mod
import wave1_rank_candidates as ranker
import wave1_skeptic as skep

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
WAVE1_DIR = ROOT / "data" / "wave1"
CACHE_DIR = ROOT / "data" / "caches"


def _extract_sniper_source_ids() -> tuple[list[int], list[int]]:
    """Return deduplicated exact 64-bit int (sniper_1a_dr3_ids, sniper_1b_dr3_ids) from cached VIP tables."""
    ids_1a: list[int] = []
    seen_1a: set[int] = set()

    def _add(ids: list[int], target: list[int], seen: set[int]) -> None:
        for val in ids:
            iv = int(val)
            if iv not in seen:
                seen.add(iv)
                target.append(iv)

    for fname, col_candidates, limit, filter_100pc in [
        ("wave1a_confirmed_exo_ruwe_vip.parquet", ("source_id", "dr3_id"), 250, False),
        ("wave1a_tess_ruwe_vip.parquet", ("gaia_source_id", "source_id"), 250, False),
        ("wave1a_rv_msini_watchlist.parquet", ("dr3_id", "source_id"), 400, True),
    ]:
        p = CACHE_DIR / fname
        if not p.exists():
            continue
        df = pd.read_parquet(p)
        if filter_100pc and "sy_dist" in df.columns:
            df = df[df["sy_dist"] < 100.0]
        col = next((c for c in col_candidates if c in df.columns), None)
        if col is None:
            continue
        vals = gid.exact_int_ids(df[col], limit=limit)
        _add(vals, ids_1a, seen_1a)

    ids_1b: list[int] = []
    seen_1b: set[int] = set()
    p_1b = CACHE_DIR / "wave1b_bh_sniper_list.parquet"
    if p_1b.exists():
        df_1b = pd.read_parquet(p_1b)
        if "significance" in df_1b.columns:
            df_1b = df_1b.sort_values("significance", ascending=False)
        vals = gid.exact_int_ids(df_1b["source_id"], limit=600)
        _add(vals, ids_1b, seen_1b)

    return ids_1a, ids_1b


def _orbit_select_clause(smap: dict[str, Any]) -> tuple[str, str, str]:
    """Return (source_tbl, orbit_tbl, canonical SELECT column projection) using schema map."""
    src_tbl = smap["tables"]["gaia_source"]
    orb_tbl = smap["tables"]["nss_two_body_orbit"]
    sc = smap["columns"]["gaia_source"]
    oc = smap["columns"]["nss_two_body_orbit"]
    select_cols = (
        f"o.{oc['source_id']} AS source_id, "
        f"g.{sc['ra']} AS ra, g.{sc['dec']} AS dec, "
        f"g.{sc['parallax']} AS parallax, g.{sc['parallax_error']} AS parallax_error, "
        f"g.{sc['phot_g_mean_mag']} AS phot_g_mean_mag, g.{sc['bp_rp']} AS bp_rp, "
        f"o.{oc['period']} AS period, o.{oc['eccentricity']} AS eccentricity, "
        f"o.{oc['a_thiele_innes']} AS a_thiele_innes, o.{oc['b_thiele_innes']} AS b_thiele_innes, "
        f"o.{oc['f_thiele_innes']} AS f_thiele_innes, o.{oc['g_thiele_innes']} AS g_thiele_innes, "
        f"o.{oc['significance']} AS significance"
    )
    return src_tbl, orb_tbl, select_cols


def _dedup_orbit_solutions(df: pd.DataFrame) -> pd.DataFrame:
    """Deduplicate by (source_id, rounded period) so multi-companion solutions on one star are preserved."""
    if len(df) == 0:
        return df
    out = df.copy()
    out["_p_key"] = out["period"].round(1) if "period" in out.columns else 0.0
    out = out.drop_duplicates(subset=["source_id", "_p_key"]).drop(columns=["_p_key"]).reset_index(drop=True)
    return out


def _query_sniper_batch(
    source_ids: list[int],
    smap: dict[str, Any],
    live_mirrors: list[str],
    chunk_size: int = 250,
) -> pd.DataFrame:
    """Run fast indexed `source_id IN (...)` lookups against DR4 orbit table in polite chunks."""
    if not source_ids:
        return pd.DataFrame()
    src_tbl, orb_tbl, select_cols = _orbit_select_clause(smap)
    sc = smap["columns"]["gaia_source"]
    oc = smap["columns"]["nss_two_body_orbit"]
    frames: list[pd.DataFrame] = []
    for i in range(0, len(source_ids), chunk_size):
        chunk = source_ids[i : i + chunk_size]
        id_list = gid.format_adql_id_list(chunk)
        adql = (
            f"SELECT {select_cols} "
            f"FROM {orb_tbl} AS o JOIN {src_tbl} AS g ON o.{oc['source_id']} = g.{sc['source_id']} "
            f"WHERE o.{oc['source_id']} IN ({id_list}) AND o.{oc['a_thiele_innes']} IS NOT NULL"
        )
        try:
            _, df_chunk, _ = am.query_gaia_sync_df_with_failover(adql, preferred_mirrors=live_mirrors, timeout=75)
            if len(df_chunk) > 0:
                frames.append(df_chunk)
        except Exception:
            try:
                _, df_chunk, _ = am.query_gaia_async_with_failover(adql, preferred_mirrors=live_mirrors, max_wait_s=180)
                if len(df_chunk) > 0:
                    frames.append(df_chunk)
            except Exception as exc:
                print(f"  [WARN sniper chunk {i}-{i+len(chunk)}]: {exc}")
        time.sleep(0.25)
    if not frames:
        return pd.DataFrame()
    return _dedup_orbit_solutions(pd.concat(frames, ignore_index=True))


def _compute_fit_period_bounds(p_guess: float) -> tuple[float, float]:
    """Return guaranteed-valid (p_min_day, p_max_day) with p_min_day < p_max_day for any seed period."""
    if not np.isfinite(p_guess) or p_guess <= 0.0:
        return 40.0, 6000.0
    if p_guess < 15.0:
        p_lo = max(2.0, p_guess * 0.4)
        p_hi = max(p_lo * 2.5, min(8000.0, p_guess * 4.0))
        return float(p_lo), float(p_hi)
    p_lo = min(4000.0, max(30.0, p_guess * 0.25))
    p_hi = min(8000.0, max(p_lo * 1.5, p_guess * 4.0))
    if p_lo >= p_hi:
        p_lo, p_hi = 40.0, 8000.0
    return float(p_lo), float(p_hi)


def _check_jackknife_stable(audit: dict[str, Any]) -> tuple[bool, str]:
    jk = audit.get("jackknife_5fold", {})
    n_folds = int(jk.get("n_folds", 5) or 0)
    try:
        m2_min = float(jk.get("m2_msun_min", float("nan")))
        m2_max = float(jk.get("m2_msun_max", float("nan")))
        p_min = float(jk.get("period_day_min", float("nan")))
        p_max = float(jk.get("period_day_max", float("nan")))
    except Exception:
        return False, "5-fold jackknife returned non-numeric bounds"
    if n_folds < 4:
        return False, f"5-fold jackknife had too few folds ({n_folds} < 4)"
    if not all(np.isfinite([m2_min, m2_max, p_min, p_max])):
        return False, "5-fold jackknife produced non-finite bounds"
    if m2_min <= 0 or (m2_max / m2_min) > 2.5 or p_min <= 0 or (p_max / p_min) > 1.8:
        return False, f"5-fold jackknife unstable (M2 ratio={m2_max/max(m2_min,1e-9):.2f}, P ratio={p_max/max(p_min,1e-9):.2f})"
    return True, ""


def _evaluate_planet_tier(
    dchi2: float,
    dchi2_vs_acc: float,
    kep: dict[str, Any],
    audit: dict[str, Any],
) -> tuple[str, list[str]]:
    """Fail-closed, finite-checked, companion-level, Skeptic-enforced tiering for Prong 1A planets."""
    reasons: list[str] = []
    nov = audit.get("companion_novelty", {})
    nov_status = str(nov.get("status", "PENDING_VERIFICATION"))
    try:
        m2_mj = float(kep["dark_mass"]["m2_mjup"])
        p_day = float(kep.get("period_day", float("nan")))
        plx_mas = float(kep.get("astrometry", {}).get("plx_mas", 10.0))
    except Exception:
        return "REJECTED_NONFINITE", ["Non-numeric Keplerian fit values"]

    if not all(np.isfinite([dchi2, dchi2_vs_acc, m2_mj, p_day, plx_mas])) or m2_mj <= 0.0 or p_day <= 0.0 or plx_mas <= 0.0:
        return "REJECTED_NONFINITE", [
            f"Non-finite or non-physical fit parameters (dChi2={dchi2}, dChi2_vs_acc={dchi2_vs_acc}, M2={m2_mj}, P={p_day}, plx={plx_mas})"
        ]

    scan = audit.get("scan_geometry", {})
    scan_ok = scan.get("scan_geometry_flag") == "GOOD_2D_COVERAGE"
    jk_ok, jk_msg = _check_jackknife_stable(audit)

    # 1. Companion-level novelty status first (with signal & quality checks enforced!)
    if nov_status == "KNOWN_CONFIRMED_PLANET":
        if dchi2 <= 100.0:
            return "KNOWN_PLANET_WEAK_OR_UNDETECTED", [f"Known host/period but weak signal (dChi2={dchi2:.1f} <= 100)"]
        # Check if a previously RV-only M*sin(i) planet turns out to be a stellar-mass impostor (>=50 MJ)!
        if m2_mj >= 50.0 and dchi2_vs_acc >= 25.0 and scan_ok and jk_ok:
            return "IMPOSTOR_DEMOTION_CANDIDATE", [f"Known RV planet has true astrometric mass {m2_mj:.1f} M_Jup (>=50 M_Jup)"]
        return "KNOWN_PLANET_RECOVERY", [nov.get("reason", "Matches known confirmed planet")]
    if nov_status == "KNOWN_DR4_OFFICIAL_CANDIDATE":
        return "DR4_OFFICIAL_RECOVERY", [nov.get("reason", "Matches DR4 official exoplanet table")]
    if nov_status == "KNOWN_TOI_CANDIDATE":
        if m2_mj <= 20.0 and dchi2 > 100.0 and dchi2_vs_acc >= 25.0 and scan_ok and jk_ok:
            return "TOI_MASS_CONFIRMATION_CANDIDATE", [nov.get("reason", "Matches published TESS TOI")]
        return "KNOWN_TOI_RECOVERY", [nov.get("reason", "Matches published TESS TOI")]
    if nov_status == "DAY1_PAPER_BLOCKLISTED":
        return "REJECTED_DAY1_BLOCKLIST", [nov.get("reason", "Day-1 paper blocklisted")]

    # 2. Basic physical & statistical signal checks
    if dchi2 <= 100.0:
        return "REJECTED", [f"dChi2={dchi2:.1f} <= 100"]
    if m2_mj > 20.0:
        return "REJECTED_MASS_TOO_HIGH", [f"Dark M2={m2_mj:.1f} M_Jup > 20 M_Jup"]
    if dchi2_vs_acc < 25.0:
        return "SIDELINED_NEEDS_FOLLOWUP", [f"Orbit does not decisively beat 7-param acceleration (dChi2_vs_acc={dchi2_vs_acc:.1f} < 25)"]

    if not scan_ok:
        return "REJECTED_SCAN_DEGENERATE", [f"Scan geometry flag={scan.get('scan_geometry_flag')}"]

    # 3. Fail-closed check on live archive verification (novelty + crowding with identified target)
    gaia_crowd = audit.get("crowding_blends", {}).get("gaia", {})
    n_tot_6as = int(gaia_crowd.get("n_total_within_6as", 0) or 0)
    target_ident = gaia_crowd.get("target_identified", n_tot_6as >= 1)
    gaia_crowd_ok = (gaia_crowd.get("status") == "ok") and n_tot_6as >= 1 and bool(target_ident)
    if nov_status == "PENDING_VERIFICATION" or not nov.get("eligible_for_new_planet_discovery", False):
        return "PENDING_VERIFICATION", [nov.get("reason", "Live novelty verification incomplete")]
    if not gaia_crowd_ok:
        return "PENDING_VERIFICATION", [
            f"Fail-closed: Gaia crowding lookup incomplete or target not identified (status={gaia_crowd.get('status')}, n={n_tot_6as}, target_id={target_ident}, err={gaia_crowd.get('error', '')})"
        ]

    # 4. Enforce jackknife stability, blend/crowding, and CMD twin-binary warnings
    if not jk_ok:
        reasons.append(jk_msg)

    frac_blended = float(scan.get("frac_blended_obs", 0.0) or 0.0)
    frac_multi = float(scan.get("frac_multipeak_obs", 0.0) or 0.0)
    ipd_mp = gaia_crowd.get("target_ipd_frac_multi_peak")
    if frac_blended > 0.15 or frac_multi > 0.15 or (ipd_mp is not None and np.isfinite(float(ipd_mp)) and float(ipd_mp) > 10.0):
        reasons.append(f"Elevated blend/multipeak risk (blended={frac_blended:.2f}, multipeak={frac_multi:.2f}, ipd_mp={ipd_mp})")

    closest_nb = gaia_crowd.get("closest_neighbor_arcsec")
    if closest_nb is not None and np.isfinite(float(closest_nb)) and float(closest_nb) < 1.5:
        reasons.append(f"Close Gaia neighbor at {float(closest_nb):.2f} arcsec")

    sed_v = str(audit.get("sed_companion_test", {}).get("verdict", ""))
    if sed_v == "SUBTELLAR_WARNING_CMD_OVERLUMINOUS_TWIN_RISK":
        reasons.append("Host sits >=0.45 mag above MS ridge (equal-mass luminous binary photocenter-cancellation risk)")

    if reasons:
        return "SIDELINED_NEEDS_FOLLOWUP", reasons

    return "TIER_1_PLANET_CANDIDATE", [nov.get("reason", "Passed all P0 Skeptic & novelty gates")]


def _sync_existing_dossier_on_demotion(label: str, result: dict[str, Any]) -> None:
    """If a previous dossier exists for `label` and a new run demotes it, update its record.json atomically."""
    rec_path = ROOT / "candidates" / label / "record.json"
    if not rec_path.exists():
        return
    updated = dict(result)
    updated["demoted_utc"] = datetime.now(timezone.utc).isoformat()
    tmp_p = rec_path.with_name(f".{rec_path.name}.tmp.{os.getpid()}")
    tmp_p.write_text(json.dumps(updated, indent=2, default=str) + "\n", encoding="utf-8")
    os.replace(tmp_p, rec_path)


def _refit_and_audit_worker(task: dict[str, Any]) -> dict[str, Any]:
    """Worker function (runs in <=4 processes, 1 BLAS thread each) to refit DR4 epoch XML + run full Skeptic audit."""
    sid = int(task["source_id"])
    dr3_sid = int(task["dr3_source_id"]) if task.get("dr3_source_id") is not None else None
    xml_path = Path(task["xml_path"])
    try:
        tbl = Table.read(xml_path, format="votable")
        probe_mod.validate_epoch_astrometry_table(tbl, expected_source_id=sid)
        df = probe_mod._table_to_normalized_df(tbl)
        sid_series = gid.extract_gaia_id_series(df["source_id"])
        raw_sub = df.loc[(sid_series == sid).fillna(False)].copy()
        ed = eng.load_source_from_gaiasupdate(raw_sub, sid)
        ss = eng.fit_single_star(ed)
        acc = eng.fit_acceleration(ed)
        p_guess = float(task.get("period_day", 500.0))
        p_lo, p_hi = _compute_fit_period_bounds(p_guess)
        m1 = float(task.get("m1_est_msun", 1.0))
        kep = eng.fit_keplerian_orbit(ed, m1_msun=m1, p_min_day=p_lo, p_max_day=p_hi)
        ra0 = float(raw_sub["ra0"].iloc[0]) if "ra0" in raw_sub.columns and pd.notna(raw_sub["ra0"].iloc[0]) else float(task["ra"])
        dec0 = float(raw_sub["dec0"].iloc[0]) if "dec0" in raw_sub.columns and pd.notna(raw_sub["dec0"].iloc[0]) else float(task["dec"])
        g_mag = (
            float(np.nanmedian(raw_sub["g_mag"].to_numpy(dtype=float)))
            if "g_mag" in raw_sub.columns and np.any(np.isfinite(raw_sub["g_mag"].to_numpy(dtype=float)))
            else float(task.get("phot_g_mean_mag", 12.0))
        )
        bp_rp_val = task.get("bp_rp")
        bp_rp = float(bp_rp_val) if bp_rp_val is not None and not pd.isna(bp_rp_val) and np.isfinite(float(bp_rp_val)) else None

        dchi2 = float(ss["chi2"] - kep["chi2"])
        dchi2_vs_acc = float(acc["chi2"] - kep["chi2"])
        m2_mj = float(kep["dark_mass"]["m2_mjup"])
        prong = task["prong"]
        scan_fast = skep.check_scan_angle_geometry(ed, raw_df=raw_sub)
        scan_ok = scan_fast["scan_geometry_flag"] == "GOOD_2D_COVERAGE"

        # Fast-path local rejection for non-sniper, non-control 1A stars that clearly fail numerical gates
        fast_reject_1a = (
            prong == "1A_PLANET"
            and not bool(task.get("is_sniper", False))
            and not bool(task.get("is_control", False))
            and (
                not all(np.isfinite([dchi2, dchi2_vs_acc, m2_mj]))
                or dchi2 <= 100.0
                or m2_mj <= 0.0
                or m2_mj > 20.0
                or not scan_ok
            )
        )

        if fast_reject_1a:
            audit = {
                "name": task["label"],
                "source_id": sid,
                "dr3_source_id": dr3_sid,
                "ra_deg": ra0,
                "dec_deg": dec0,
                "day1_blocklisted": skep.check_day1_blocklist(sid, dr3_source_id=dr3_sid),
                "simbad": {"status": "skipped_fast_reject"},
                "exoplanet_archive": {"status": "skipped_fast_reject"},
                "companion_novelty": {"status": "SKIPPED_FAST_REJECT", "eligible_for_new_planet_discovery": False},
                "sed_companion_test": skep.evaluate_luminous_companion_sed(m1, float(kep["dark_mass"]["m2_msun"]), g_mag, float(kep["astrometry"]["plx_mas"]), bp_rp=bp_rp),
                "crowding_blends": {"gaia": {"status": "skipped_fast_reject"}},
                "scan_geometry": scan_fast,
                "jackknife_5fold": {"n_folds": 0, "skipped_fast_reject": True},
            }
            rv_info: dict[str, Any] = {"status": "skipped_fast_reject", "sources": {}}
        else:
            audit = skep.audit_candidate(
                name=task["label"],
                source_id=sid,
                ra_deg=ra0,
                dec_deg=dec0,
                g_mag=g_mag,
                m1_msun=m1,
                ed=ed,
                kep_fit=kep,
                raw_df=raw_sub,
                bp_rp=bp_rp,
                dr3_source_id=dr3_sid,
                dr4_official_ok=bool(task.get("dr4_official_ok", True)),
            )
            rv_info = rv_lookup.lookup_archival_rvs(sid, ra0, dec0, radius_arcsec=10.0, dr3_source_id=dr3_sid)

        simbad_ok = audit["simbad"].get("status") == "ok"
        novel_simbad = simbad_ok and (
            audit["simbad"].get("n_matches", 0) == 0
            or not any(m.get("otype") in ("Pl", "Pl?", "BH", "BH?", "X") for m in audit["simbad"].get("matches", []))
        )
        sed_v = audit["sed_companion_test"]["verdict"]

        tier_reasons: list[str] = []
        if prong == "1A_PLANET":
            tier, tier_reasons = _evaluate_planet_tier(dchi2, dchi2_vs_acc, kep, audit)
        elif prong == "1B_BH":
            tier = "REJECTED"
            m2_ms = float(kep["dark_mass"]["m2_msun"])
            if np.isfinite(dchi2) and np.isfinite(m2_ms) and dchi2 > 100.0 and scan_ok and not audit["day1_blocklisted"] and m2_ms >= 1.8:
                if not simbad_ok:
                    tier = "PENDING_VERIFICATION"
                    tier_reasons = ["Fail-closed: SIMBAD lookup failed"]
                elif sed_v == "LUMINOUS_SINGLE_AND_TRIPLE_STRONGLY_DISFAVORED" and novel_simbad:
                    tier = "TIER_1_BH_CANDIDATE"
                    tier_reasons = ["Passed 1B SED triple killer + SIMBAD novelty"]
                elif sed_v != "LUMINOUS_MS_COMPANION_POSSIBLE":
                    tier = "TIER_2_COMPACT_CANDIDATE"
                    tier_reasons = [f"SED verdict={sed_v}"]
        else:
            tier = "REJECTED"

        # Supplementary jitter-calibrated dChi2 diagnostic (non-gating)
        sig_eff = np.sqrt(ed.err_al**2 + float(kep.get("jitter_al_mas", 0.0)) ** 2)
        chi2_ss_jit = float(np.sum((ss["resid_mas"] / sig_eff) ** 2))
        chi2_kep_jit = float(np.sum((kep["resid_mas"] / sig_eff) ** 2))
        dchi2_jit = chi2_ss_jit - chi2_kep_jit

        result = {
            "task_key": task.get("task_key"),
            "pass_id": task.get("pass_id"),
            "source_branch": task.get("source_branch"),
            "source_id": sid,
            "dr3_source_id": dr3_sid,
            "prong": prong,
            "is_sniper_vip": bool(task.get("is_sniper", False)),
            "is_control": bool(task.get("is_control", False)),
            "tier": tier,
            "tier_reasons": tier_reasons,
            "label": task["label"],
            "catalog_period_day": p_guess if np.isfinite(p_guess) else None,
            "fit_bounds": {"p_min_day": p_lo, "p_max_day": p_hi},
            "ra_deg": ra0,
            "dec_deg": dec0,
            "g_mag": g_mag,
            "bp_rp": bp_rp,
            "m1_msun": m1,
            "delta_chi2": round(dchi2, 1) if np.isfinite(dchi2) else None,
            "delta_chi2_jitter_calibrated": round(dchi2_jit, 1) if np.isfinite(dchi2_jit) else None,
            "delta_chi2_vs_acc": round(dchi2_vs_acc, 1) if np.isfinite(dchi2_vs_acc) else None,
            "substellar_boundary_13_20mj": bool(np.isfinite(m2_mj) and 13.0 < m2_mj <= 20.0),
            "single_star_red_chi2": round(ss["red_chi2"], 2) if np.isfinite(ss["red_chi2"]) else None,
            "keplerian_red_chi2": round(kep["red_chi2"], 2) if np.isfinite(kep["red_chi2"]) else None,
            "keplerian": {k: v for k, v in kep.items() if k not in ("resid_mas", "orb_al_mas")},
            "acceleration": acc,
            "skeptic_audit": audit,
            "archival_rvs": rv_info,
            "xml_path": str(xml_path),
        }
        if tier.startswith(("TIER_", "IMPOSTOR_", "TOI_MASS_CONFIRMATION")):
            dossier_gen.write_wave1_candidate_dossier(result, ed, ss, kep)
        else:
            _sync_existing_dossier_on_demotion(task["label"], result)
        return result
    except Exception as exc:
        return {
            "task_key": task.get("task_key"),
            "pass_id": task.get("pass_id"),
            "source_branch": task.get("source_branch"),
            "source_id": sid,
            "dr3_source_id": dr3_sid,
            "prong": task["prong"],
            "label": task.get("label", str(sid)),
            "tier": "ERROR",
            "error": str(exc),
        }


def run_dry_run_on_prerelease(quiet: bool = False) -> None:
    """End-to-end full-sweep dry run using ESA's official 12-source DR4 pre-release XML."""
    print("=== Wave 1 Full-Width Sweep DRY RUN (ESA DR4 Pre-Release, Fail-Closed P0) ===")
    xml_path = ROOT / "data" / "prerelease" / "gaia-dr4-prerelease-epoch-astrometry_2026-06-26" / "GAIA_DR4_PRERELEASE_EPOCH_ASTROMETRY_RAW.xml"
    tasks = [
        {"source_id": 4318465066420528000, "dr3_source_id": 4318465066420528000, "prong": "1B_BH", "label": "PRERELEASE_BH3_TEST", "m1_est_msun": 0.76, "period_day": 4200.0, "xml_path": str(xml_path)},
        {"source_id": 1457486023639239296, "dr3_source_id": 1457486023639239296, "prong": "1A_PLANET", "label": "PRERELEASE_GAIA4_TEST", "m1_est_msun": 0.644, "period_day": 580.0, "xml_path": str(xml_path)},
    ]
    results = []
    with ProcessPoolExecutor(max_workers=2) as pool:
        futs = [pool.submit(_refit_and_audit_worker, t) for t in tasks]
        for f in as_completed(futs):
            r = f.result()
            results.append(r)
            if not quiet or str(r.get("tier", "")).startswith("TIER_"):
                print(f"  [{r.get('tier')}] {r.get('label')} (sid={r.get('source_id')}, dChi2={r.get('delta_chi2')}, reasons={r.get('tier_reasons')})")
    out = WAVE1_DIR / "dry_run_full_sweep_results.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(results, indent=2, default=str) + "\n", encoding="utf-8")
    counts = Counter(r.get("tier", "UNKNOWN") for r in results)
    print(f"Dry-run sweep verified ({dict(counts)}) -> {out}")


def _query_full_100pc_with_partitioning(
    smap: dict[str, Any],
    live_mirrors: list[str],
    row_cap: int = 150000,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Query ALL DR4 2-body orbits within 100 pc with COUNT(*) completeness check & parallax-shell partitioning."""
    src_tbl, orb_tbl, select_cols = _orbit_select_clause(smap)
    sc = smap["columns"]["gaia_source"]
    oc = smap["columns"]["nss_two_body_orbit"]
    base_where = f"g.{sc['parallax']} > 10.0 AND o.{oc['a_thiele_innes']} IS NOT NULL AND o.{oc['significance']} > 5.0"

    expected_rows: int | None = None
    try:
        cnt_adql = (
            f"SELECT COUNT(*) AS n_rows "
            f"FROM {orb_tbl} AS o JOIN {src_tbl} AS g ON o.{oc['source_id']} = g.{sc['source_id']} "
            f"WHERE {base_where}"
        )
        _, cdf, _ = am.query_gaia_sync_df_with_failover(cnt_adql, preferred_mirrors=live_mirrors, timeout=60)
        if len(cdf) > 0:
            expected_rows = int(cdf.iloc[0, 0])
    except Exception:
        expected_rows = None

    if expected_rows is not None and expected_rows <= row_cap:
        adql = (
            f"SELECT {select_cols} "
            f"FROM {orb_tbl} AS o JOIN {src_tbl} AS g ON o.{oc['source_id']} = g.{sc['source_id']} "
            f"WHERE {base_where}"
        )
        _, df, _ = am.query_gaia_async_with_failover(adql, preferred_mirrors=live_mirrors, max_wait_s=300)
        return _dedup_orbit_solutions(df), {
            "expected_rows": expected_rows,
            "fetched_rows": int(len(df)),
            "partitioned": False,
            "complete": int(len(df)) >= expected_rows,
        }

    # Partition by parallax shells so we NEVER silently truncate the 100 pc sky!
    shells = [(50.0, 10000.0), (30.0, 50.0), (20.0, 30.0), (15.0, 20.0), (12.0, 15.0), (10.0, 12.0)]
    parts: list[pd.DataFrame] = []
    shell_meta: list[dict[str, Any]] = []
    for plx_lo, plx_hi in shells:
        adql_sh = (
            f"SELECT TOP {row_cap} {select_cols} "
            f"FROM {orb_tbl} AS o JOIN {src_tbl} AS g ON o.{oc['source_id']} = g.{sc['source_id']} "
            f"WHERE g.{sc['parallax']} > {plx_lo} AND g.{sc['parallax']} <= {plx_hi} "
            f"AND o.{oc['a_thiele_innes']} IS NOT NULL AND o.{oc['significance']} > 5.0"
        )
        try:
            _, df_sh, _ = am.query_gaia_async_with_failover(adql_sh, preferred_mirrors=live_mirrors, max_wait_s=240)
            parts.append(df_sh)
            shell_meta.append({"plx_range": [plx_lo, plx_hi], "rows": int(len(df_sh)), "hit_cap": len(df_sh) >= row_cap})
        except Exception as exc:
            shell_meta.append({"plx_range": [plx_lo, plx_hi], "error": str(exc)[:160]})
        time.sleep(0.3)

    merged = _dedup_orbit_solutions(pd.concat(parts, ignore_index=True)) if parts else pd.DataFrame()
    return merged, {
        "expected_rows": expected_rows,
        "fetched_rows": int(len(merged)),
        "partitioned": True,
        "shells": shell_meta,
        "complete": all(not s.get("hit_cap") and "error" not in s for s in shell_meta),
    }


def _query_nearby_accel_direct_targets(
    smap: dict[str, Any],
    live_mirrors: list[str],
    sniper_dr4_ids: list[int],
    already_selected_ids: set[int],
    limit: int = 30,
    sniper_only: bool = False,
    has_ipd_col: bool = True,
) -> pd.DataFrame:
    """Query `nss_acceleration_astro` within 50 pc (or indexed sniper IDs when `sniper_only=True`).

    Targets long-period cold Jupiters (P ~ 4-10 yr) where DPAC fitted an acceleration rather than
    a closed 2-body orbit, prioritizing overlap with our confirmed/TOI/RV-trend sniper list.
    """
    acc_tbl = smap["tables"].get("nss_acceleration")
    src_tbl = smap["tables"]["gaia_source"]
    sc = smap["columns"]["gaia_source"]
    if not acc_tbl or limit <= 0:
        return pd.DataFrame()

    ipd_sel = f"g.{sc['ipd_frac_multi_peak']} AS ipd_frac_multi_peak, " if has_ipd_col and "ipd_frac_multi_peak" in sc else ""
    ipd_where = (
        f"AND (g.{sc['ipd_frac_multi_peak']} IS NULL OR g.{sc['ipd_frac_multi_peak']} <= 2) "
        if has_ipd_col and "ipd_frac_multi_peak" in sc
        else ""
    )

    if sniper_only:
        if not sniper_dr4_ids:
            return pd.DataFrame()
        frames: list[pd.DataFrame] = []
        for i in range(0, len(sniper_dr4_ids), 250):
            chunk = sniper_dr4_ids[i : i + 250]
            id_list = gid.format_adql_id_list(chunk)
            adql = (
                f"SELECT a.source_id, g.{sc['ra']} AS ra, g.{sc['dec']} AS dec, "
                f"g.{sc['parallax']} AS parallax, g.{sc['parallax_error']} AS parallax_error, "
                f"g.{sc['phot_g_mean_mag']} AS phot_g_mean_mag, g.{sc['bp_rp']} AS bp_rp, "
                f"{ipd_sel}a.significance "
                f"FROM {acc_tbl} AS a JOIN {src_tbl} AS g ON a.source_id = g.{sc['source_id']} "
                f"WHERE a.source_id IN ({id_list}) AND g.{sc['parallax']} > 10.0 {ipd_where}AND a.significance > 5.0"
            )
            try:
                _, df_c, _ = am.query_gaia_sync_df_with_failover(adql, preferred_mirrors=live_mirrors, timeout=75)
                if len(df_c) > 0:
                    frames.append(df_c)
            except Exception as exc:
                print(f"  [WARN sniper accel chunk {i}-{i+len(chunk)}]: {exc}")
            time.sleep(0.2)
        df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    else:
        adql = (
            f"SELECT TOP 2000 a.source_id, g.{sc['ra']} AS ra, g.{sc['dec']} AS dec, "
            f"g.{sc['parallax']} AS parallax, g.{sc['parallax_error']} AS parallax_error, "
            f"g.{sc['phot_g_mean_mag']} AS phot_g_mean_mag, g.{sc['bp_rp']} AS bp_rp, "
            f"{ipd_sel}a.significance "
            f"FROM {acc_tbl} AS a JOIN {src_tbl} AS g ON a.source_id = g.{sc['source_id']} "
            f"WHERE g.{sc['parallax']} > 20.0 AND g.{sc['phot_g_mean_mag']} < 13.5 "
            f"{ipd_where}AND a.significance > 6.0 "
            f"ORDER BY a.significance DESC"
        )
        try:
            _, df, _ = am.query_gaia_sync_df_with_failover(adql, preferred_mirrors=live_mirrors, timeout=75)
        except Exception:
            try:
                _, df, _ = am.query_gaia_async_with_failover(adql, preferred_mirrors=live_mirrors, max_wait_s=180)
            except Exception as exc:
                print(f"  [WARN non-NSS acceleration query failed]: {exc}")
                return pd.DataFrame()

    if len(df) == 0:
        return df

    df = df.copy()
    df["source_id"] = gid.extract_gaia_id_series(df["source_id"])
    df = df[df["source_id"].notna()].copy()
    df["source_id"] = df["source_id"].astype("int64")
    df = df[~df["source_id"].isin(already_selected_ids)].drop_duplicates(subset=["source_id"]).copy()
    if len(df) == 0:
        return df

    sniper_set = set(int(x) for x in sniper_dr4_ids)
    df["_is_sniper"] = df["source_id"].isin(sniper_set)
    df["_source_branch"] = "ACCEL_DIRECT"
    m1_list = []
    for r in df.itertuples(index=False):
        plx = ranker._safe_float(getattr(r, "parallax", np.nan))
        gmag = ranker._safe_float(getattr(r, "phot_g_mean_mag", np.nan))
        bprp = ranker._safe_float(getattr(r, "bp_rp", np.nan))
        dist_pc = 1000.0 / max(plx, 0.1) if np.isfinite(plx) and plx > 0 else 50.0
        abs_g = gmag - (5.0 * np.log10(dist_pc) - 5.0) if np.isfinite(gmag) else np.nan
        m1_list.append(ranker.estimate_primary_mass_msun(abs_g, bprp))
    df["m1_est_msun"] = m1_list
    df["period"] = 1800.0  # broad long-period search window (450-7200 d)
    df = df.sort_values(["_is_sniper", "parallax", "significance"], ascending=[False, False, False]).head(limit).reset_index(drop=True)
    return df


def _allocate_slots(n_1a_avail: int, n_1b_avail: int, max_datalink: int, prong: str) -> tuple[int, int]:
    """Allocate DataLink slots with planets-first default and dynamic spillover when prong=='both'."""
    if prong == "1a":
        return min(n_1a_avail, max_datalink), 0
    if prong == "1b":
        return 0, min(n_1b_avail, max_datalink)
    # Dynamic spillover: give 1A 60% initial share (min 2) and spill unused slots either way
    target_1a = max(2, int(round(max_datalink * 0.6)))
    target_1b = max_datalink - target_1a
    take_1a = min(n_1a_avail, target_1a)
    take_1b = min(n_1b_avail, target_1b)
    rem = max_datalink - (take_1a + take_1b)
    if rem > 0 and n_1a_avail > take_1a:
        add_1a = min(rem, n_1a_avail - take_1a)
        take_1a += add_1a
        rem -= add_1a
    if rem > 0 and n_1b_avail > take_1b:
        take_1b += min(rem, n_1b_avail - take_1b)
    return take_1a, take_1b


def _make_task_key(prong_tag: str, source_branch: str, sid: int, period_day: float | None) -> str:
    """Immutable input-task key combining prong, branch class, DR4 source_id, and catalog seed period."""
    branch_cls = "ACCEL" if str(source_branch).upper() == "ACCEL_DIRECT" else "ORBIT"
    if branch_cls == "ACCEL" or period_day is None or not np.isfinite(float(period_day)):
        return f"{prong_tag}:{branch_cls}:{int(sid)}:ACCEL"
    return f"{prong_tag}:{branch_cls}:{int(sid)}:P{round(float(period_day), 1):.1f}"


def _make_candidate_label(
    prefix: str,
    prong_tag: str,
    sid: int,
    source_branch: str,
    period_day: float | None,
    used_labels: set[str],
) -> str:
    """Unique, collision-free candidate directory label including catalog seed period or ACCEL tag."""
    if str(source_branch).upper() == "ACCEL_DIRECT" or period_day is None or not np.isfinite(float(period_day)):
        base = f"{prefix}_{prong_tag}_{int(sid)}_ACCEL"
    else:
        base = f"{prefix}_{prong_tag}_{int(sid)}_P{int(round(float(period_day)))}d"
    cand = base
    n = 2
    while cand in used_labels:
        cand = f"{base}_{n}"
        n += 1
    used_labels.add(cand)
    return cand


def _load_previously_audited_keys(
    wave1_dir: Path = WAVE1_DIR,
) -> tuple[set[str], set[int], set[tuple[int, int]], set[int]]:
    """Collect immutable completed task keys, terminal missing-DataLink IDs, and legacy keys from prior passes.

    Uses the NEWEST recorded disposition for each `task_key` across chronological passes so a later
    re-run/error is never hidden by an older pass. Excludes PENDING_VERIFICATION and ERROR so transient
    failures remain retryable.
    """
    retryable_tiers = {"PENDING_VERIFICATION", "ERROR", "UNKNOWN", ""}
    latest_status_by_key: dict[str, str] = {}
    terminal_missing_sids: set[int] = set()
    legacy_pairs: set[tuple[int, int]] = set()
    legacy_accel_sids: set[int] = set()
    if not wave1_dir.exists():
        return set(), terminal_missing_sids, legacy_pairs, legacy_accel_sids

    for p in sorted(wave1_dir.glob("wave1_live_results_*.json")):
        try:
            payload = json.loads(p.read_text(encoding="utf-8"))
            arr = payload.get("results", []) if isinstance(payload, dict) else payload
        except Exception:
            continue
        if isinstance(payload, dict):
            for msid in payload.get("funnel", {}).get("datalink_terminal_missing_sids", []) or []:
                parsed = gid.parse_gaia_source_id(msid)
                if parsed is not None:
                    terminal_missing_sids.add(int(parsed))
        for rec in arr:
            tier = str(rec.get("tier", ""))
            tk = rec.get("task_key")
            if tk:
                latest_status_by_key[str(tk)] = tier
                continue
            # Legacy manifests without task_key
            if tier in retryable_tiers:
                continue
            sid = gid.parse_gaia_source_id(rec.get("source_id"))
            if sid is None:
                continue
            p_day = rec.get("keplerian", {}).get("period_day")
            if p_day is not None and np.isfinite(float(p_day)):
                legacy_pairs.add((int(sid), int(round(float(p_day)))))
            if str(rec.get("source_branch", "")).upper() == "ACCEL_DIRECT":
                legacy_accel_sids.add(int(sid))

    completed_keys = {tk for tk, tier in latest_status_by_key.items() if tier not in retryable_tiers}
    return completed_keys, terminal_missing_sids, legacy_pairs, legacy_accel_sids


def _is_row_previously_audited(
    sid: int,
    period_day: float | None,
    completed_keys: set[str],
    terminal_missing_sids: set[int],
    legacy_pairs: set[tuple[int, int]],
    legacy_accel_sids: set[int],
    prong_tag: str = "1A_PLANET",
    source_branch: str = "FULL_2BODY",
) -> bool:
    if int(sid) in terminal_missing_sids:
        return True
    tk = _make_task_key(prong_tag, source_branch, sid, period_day)
    if tk in completed_keys:
        return True
    # Legacy fallback ONLY when no task_key matched
    is_accel = str(source_branch).upper() == "ACCEL_DIRECT"
    if is_accel:
        return int(sid) in legacy_accel_sids
    if period_day is not None and np.isfinite(float(period_day)):
        p_val = float(period_day)
        for a_sid, a_per in legacy_pairs:
            if a_sid == int(sid) and abs(a_per - p_val) / max(a_per, p_val, 1.0) <= 0.10:
                return True
    return False


def _prioritize_unclaimed_planet_pool(
    pool_df: pd.DataFrame,
    dr4_to_dr3: dict[int, int] | None = None,
    max_controls: int = 2,
) -> tuple[pd.DataFrame, dict[str, int]]:
    """Prioritize genuinely unclaimed companions ahead of DR4 official & already-confirmed periods.

    Keeps up to `max_controls` known/official systems at the front as live calibration canaries
    (preferring Gaia-4 if present), then places all novel/distinct-outer-period candidates before
    remaining known/official rows.
    """
    if len(pool_df) == 0:
        return pool_df, {"novel_candidates": 0, "known_or_official_deprioritized": 0, "controls_kept": 0}

    caches = skep._load_local_novelty_caches()
    dr4_off = caches.get("dr4_official", pd.DataFrame())
    exo_df = caches.get("exo", pd.DataFrame())

    # Index official DR4 candidates by source_id -> list[period_or_None]
    off_periods: dict[int, list[float | None]] = {}
    if len(dr4_off) > 0 and "_dr4_id" in dr4_off.columns:
        per_col = next((c for c in ("period", "orbital_period", "pl_orbper") if c in dr4_off.columns), None)
        per_vals = dr4_off[per_col].tolist() if per_col else [None] * len(dr4_off)
        for sid_v, pv in zip(dr4_off["_dr4_id"].tolist(), per_vals):
            if pd.isna(sid_v):
                continue
            pf = float(pv) if pv is not None and pd.notna(pv) and np.isfinite(float(pv)) else None
            off_periods.setdefault(int(sid_v), []).append(pf)

    # Index confirmed NASA planets by DR3 source_id -> list[period_or_None]
    exo_periods: dict[int, list[float | None]] = {}
    if len(exo_df) > 0 and "_dr3_id" in exo_df.columns:
        per_vals = exo_df["pl_orbper"].tolist() if "pl_orbper" in exo_df.columns else [None] * len(exo_df)
        for sid_v, pv in zip(exo_df["_dr3_id"].tolist(), per_vals):
            if pd.isna(sid_v):
                continue
            pf = float(pv) if pv is not None and pd.notna(pv) and np.isfinite(float(pv)) else None
            exo_periods.setdefault(int(sid_v), []).append(pf)

    dr4_to_dr3 = dr4_to_dr3 or {}
    gaia4_dr3 = 1457486023639239296
    novel_idx: list[int] = []
    known_idx: list[int] = []
    gaia4_idx: list[int] = []
    impostor_idx: list[int] = []
    for idx, row in pool_df.iterrows():
        sid = int(row["source_id"])
        dr3_sid = int(dr4_to_dr3.get(sid, sid))
        p_val = ranker._safe_float(row.get("period", np.nan))
        branch = str(row.get("_source_branch", ""))
        if branch == "SNIPER_IMPOSTOR":
            impostor_idx.append(idx)
            continue

        claimed = False
        if sid in off_periods:
            for pk in off_periods[sid]:
                if pk is None or not np.isfinite(p_val):
                    claimed = True
                    break
                is_m, _ = skep._periods_match(p_val, pk)
                if is_m:
                    claimed = True
                    break

        if not claimed and dr3_sid in exo_periods and np.isfinite(p_val):
            for pk in exo_periods[dr3_sid]:
                if pk is not None:
                    is_m, _ = skep._periods_match(p_val, pk)
                    if is_m:
                        claimed = True
                        break

        if claimed:
            if sid == gaia4_dr3 or dr3_sid == gaia4_dr3:
                gaia4_idx.append(idx)
            else:
                known_idx.append(idx)
        else:
            novel_idx.append(idx)

    known_ordered = gaia4_idx + known_idx
    controls_take = known_ordered[: max(0, int(max_controls))]
    deprioritized = known_ordered[max(0, int(max_controls)) :]
    ordered_idx = controls_take + novel_idx + impostor_idx + deprioritized
    control_set = set(controls_take)
    out = pool_df.loc[ordered_idx].copy()
    out["_is_control"] = [idx in control_set for idx in ordered_idx]
    out = out.reset_index(drop=True)
    return out, {
        "novel_candidates": len(novel_idx),
        "impostor_candidates_queued": len(impostor_idx),
        "known_or_official_deprioritized": len(deprioritized),
        "controls_kept": len(controls_take),
    }


def _load_catalog_meta(path: Path) -> dict[str, Any]:
    if path.exists():
        try:
            return json.loads(path.read_text(encoding="utf-8"))
        except Exception:
            pass
    return {}


def _save_catalog_meta(path: Path, meta: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp.{os.getpid()}")
    tmp.write_text(json.dumps(meta, indent=2, default=str) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def _atomic_write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp.{os.getpid()}")
    tmp.write_text(json.dumps(payload, indent=2, default=str) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def run_live_dr4_sweep(
    max_datalink: int = 60,
    sniper_only: bool = False,
    prong: str = "1a",
    batch_size: int = 25,
    quiet: bool = False,
    reuse_catalog: bool = False,
    skip_audited: bool = False,
    max_controls: int | None = None,
) -> None:
    WAVE1_DIR.mkdir(parents=True, exist_ok=True)
    pass_id = f"{datetime.now(timezone.utc).strftime('%Y%m%d_%H%M%S')}_{os.getpid()}"
    out_manifest = WAVE1_DIR / f"wave1_live_results_{pass_id}.json"
    cat_meta_path = WAVE1_DIR / "dr4_catalog_meta.json"
    cat_meta = _load_catalog_meta(cat_meta_path)

    probe_path = WAVE1_DIR / "dr4_schema_probe.json"
    probe: dict[str, Any] = {}
    if reuse_catalog and probe_path.exists():
        try:
            cand_probe = json.loads(probe_path.read_text(encoding="utf-8"))
            if cand_probe.get("schema") == "gaiadr4" and cand_probe.get("live_dr4_mirrors"):
                probe = cand_probe
        except Exception:
            probe = {}
    if not probe:
        probe = probe_mod.run_probe(schema_name="gaiadr4")
    live = probe.get("live_dr4_mirrors", [])
    if not live:
        print("Gaia DR4 is not live yet on any mirror. Run --mode dry-run before Dec 2 12:00 CET.")
        sys.exit(2)

    smap = probe_mod.load_schema_map()
    if not probe.get("schema_diff", {}).get("schema_ok", False):
        print(f"Schema mismatch detected! Inspect {probe_mod.SCHEMA_DIFF_PATH} and update {probe_mod.SCHEMA_MAP_PATH}.")
        sys.exit(3)

    src_tbl, orb_tbl, select_cols = _orbit_select_clause(smap)
    sc = smap["columns"]["gaia_source"]
    oc = smap["columns"]["nss_two_body_orbit"]
    print(
        f"Live DR4 Mirrors (partner-first): {live} | pass_id={pass_id} | prong={prong} | "
        f"reuse_catalog={reuse_catalog} | skip_audited={skip_audited} | source={src_tbl} | orbit={orb_tbl}"
    )

    # Phase 1b: Ingest official DR4 gaia_exoplanet_candidates table into novelty ledger
    off_exo_tbl = smap["tables"].get("gaia_exoplanet_candidates")
    off_exo_present_on_mirror = bool(probe.get("schema_diff", {}).get("table_matches", {}).get("gaia_exoplanet_candidates"))
    off_exo_status: dict[str, Any] = {"status": "not_advertised"}
    dr4_official_ok = not off_exo_present_on_mirror  # If mirror advertises it, require successful ingestion!
    if reuse_catalog and skep.DR4_OFFICIAL_EXO_PATH.exists():
        df_off_cached = pd.read_parquet(skep.DR4_OFFICIAL_EXO_PATH)
        off_exo_status = {"status": "cached", "rows": int(len(df_off_cached)), "path": str(skep.DR4_OFFICIAL_EXO_PATH)}
        dr4_official_ok = True
        print(f"  Reusing cached DR4 official exoplanet table: {len(df_off_cached)} rows")
    elif off_exo_tbl and off_exo_present_on_mirror:
        try:
            off_exo_status = skep.ingest_dr4_official_exoplanet_candidates(off_exo_tbl, live)
            dr4_official_ok = True
            print(f"  Ingested DR4 official exoplanet table ({off_exo_tbl}): {off_exo_status['rows']} rows from {off_exo_status['mirror']}")
        except Exception as exc:
            off_exo_status = {"status": "error", "error": str(exc)[:200]}
            dr4_official_ok = False
            print(f"  [WARN] Could not ingest {off_exo_tbl}: {exc} (novelty will fail-closed to PENDING_VERIFICATION)")

    # Phase 2: Exact DR3->DR4 Identity Mapping & Priority Sniper Strikes
    dr3_ids_1a, dr3_ids_1b = _extract_sniper_source_ids()
    run_1a = prong in ("1a", "both")
    run_1b = prong in ("1b", "both")

    req_dr3 = (dr3_ids_1a if run_1a else []) + (dr3_ids_1b if run_1b else [])
    nb_tbl = smap["tables"].get("dr3_neighbourhood")
    ledger_path = WAVE1_DIR / "dr3_to_dr4_identity_ledger.json"
    dr3_to_dr4: dict[int, int] = {}
    dr4_to_dr3: dict[int, int] = {}
    id_res: dict[str, Any] = {"counts": {}, "ambiguous_queue": [], "identity_fallback": False}
    if reuse_catalog and ledger_path.exists():
        try:
            led = json.loads(ledger_path.read_text(encoding="utf-8"))
            if not led.get("query_errors"):
                id_res = {"counts": led.get("counts", {}), "ambiguous_queue": led.get("ambiguous_queue", []), "identity_fallback": False}
                dr3_to_dr4 = {int(k): int(v) for k, v in led.get("mapping", {}).items()}
                dr4_to_dr3 = {int(v): int(k) for k, v in dr3_to_dr4.items()}
                print(f"  Reusing cached DR3->DR4 identity ledger ({len(dr3_to_dr4)} mapped IDs)")
        except Exception:
            dr3_to_dr4 = {}
    if not dr3_to_dr4 and nb_tbl and probe.get("schema_diff", {}).get("table_matches", {}).get("dr3_neighbourhood") and req_dr3:
        print(f"Mapping {len(set(req_dr3))} DR3 sniper IDs through {nb_tbl}...")
        id_res = gid.resolve_dr3_to_dr4_neighbourhood(
            req_dr3, nb_tbl, live, am.query_gaia_sync_df_with_failover
        )
        dr3_to_dr4 = id_res["mapping"]
        dr4_to_dr3 = id_res["dr4_to_dr3"]
        _atomic_write_json(
            ledger_path,
            {
                "utc": datetime.now(timezone.utc).isoformat(),
                "counts": id_res["counts"],
                "mapping": {str(k): int(v) for k, v in dr3_to_dr4.items()},
                "ambiguous_queue": id_res["ambiguous_queue"],
                "query_errors": id_res["query_errors"],
            },
        )
        print(f"  DR3->DR4 identity outcomes: {id_res['counts']} (ambiguous/unmatched queued: {len(id_res['ambiguous_queue'])})")
    elif not dr3_to_dr4:
        print("  [WARN] dr3_neighbourhood table unavailable; falling back to direct ID lookup (dr3_source_id NOT verified)")
        dr3_to_dr4 = {int(x): int(x) for x in req_dr3}
        dr4_to_dr3 = {}  # Do NOT claim unverified DR4 IDs are DR3 IDs!
        id_res["identity_fallback"] = True

    dr4_ids_1a = list(dict.fromkeys(dr3_to_dr4[x] for x in dr3_ids_1a if x in dr3_to_dr4)) if run_1a else []
    dr4_ids_1b = list(dict.fromkeys(dr3_to_dr4[x] for x in dr3_ids_1b if x in dr3_to_dr4)) if run_1b else []

    snip_1a_path = WAVE1_DIR / "dr4_sniper_1a_scored.parquet"
    snip_1b_path = WAVE1_DIR / "dr4_sniper_1b_scored.parquet"
    can_reuse_snip_1a = (not run_1a) or snip_1a_path.exists() or bool(cat_meta.get("sniper_1a", {}).get("empty_ok"))
    can_reuse_snip_1b = (not run_1b) or snip_1b_path.exists() or bool(cat_meta.get("sniper_1b", {}).get("empty_ok"))
    if reuse_catalog and can_reuse_snip_1a and can_reuse_snip_1b:
        scored_snip_1a = pd.read_parquet(snip_1a_path) if (run_1a and snip_1a_path.exists()) else pd.DataFrame()
        scored_snip_1b = pd.read_parquet(snip_1b_path) if (run_1b and snip_1b_path.exists()) else pd.DataFrame()
        print(f"  Reusing cached Sniper orbit hits: 1A={len(scored_snip_1a)}, 1B={len(scored_snip_1b)}")
    else:
        print(f"Phase 2 Priority Sniper Strikes: querying {len(dr4_ids_1a)} Prong-1A DR4 IDs + {len(dr4_ids_1b)} Prong-1B DR4 IDs...")
        df_snip_1a = _query_sniper_batch(dr4_ids_1a, smap, live) if run_1a else pd.DataFrame()
        df_snip_1b = _query_sniper_batch(dr4_ids_1b, smap, live) if run_1b else pd.DataFrame()
        scored_snip_1a = ranker.score_dr4_orbital_table(df_snip_1a) if len(df_snip_1a) else pd.DataFrame()
        scored_snip_1b = ranker.score_dr4_orbital_table(df_snip_1b) if len(df_snip_1b) else pd.DataFrame()
        if run_1a:
            if len(scored_snip_1a):
                scored_snip_1a.to_parquet(snip_1a_path, index=False)
            elif snip_1a_path.exists():
                snip_1a_path.unlink()
            cat_meta["sniper_1a"] = {"utc": datetime.now(timezone.utc).isoformat(), "rows": int(len(scored_snip_1a)), "empty_ok": len(scored_snip_1a) == 0}
        if run_1b:
            if len(scored_snip_1b):
                scored_snip_1b.to_parquet(snip_1b_path, index=False)
            elif snip_1b_path.exists():
                snip_1b_path.unlink()
            cat_meta["sniper_1b"] = {"utc": datetime.now(timezone.utc).isoformat(), "rows": int(len(scored_snip_1b)), "empty_ok": len(scored_snip_1b) == 0}
        _save_catalog_meta(cat_meta_path, cat_meta)
        print(f"  Sniper orbit hits: 1A={len(scored_snip_1a)}, 1B={len(scored_snip_1b)}")

    # Phase 3: Full-Width Sky Sweeps (unless --sniper-only) with COUNT(*) completeness + parallax partitioning
    scored_1a = pd.DataFrame()
    scored_1b = pd.DataFrame()
    full_1a_completeness: dict[str, Any] = {}
    overflow_warnings: list[str] = []
    full_1a_path = WAVE1_DIR / "dr4_full_100pc_orbits_scored.parquet"
    full_1b_path = WAVE1_DIR / "dr4_full_bh_orbits_scored.parquet"
    if not sniper_only:
        if run_1a:
            prev_full_1a_meta = cat_meta.get("full_1a", {})
            if reuse_catalog and (full_1a_path.exists() or prev_full_1a_meta.get("empty_ok")):
                scored_1a = pd.read_parquet(full_1a_path) if full_1a_path.exists() else pd.DataFrame()
                full_1a_completeness = {
                    "cached": True,
                    "fetched_rows": int(len(scored_1a)),
                    "complete": bool(prev_full_1a_meta.get("complete", False)),
                    "expected_rows": prev_full_1a_meta.get("expected_rows"),
                }
                if not full_1a_completeness["complete"]:
                    overflow_warnings.append(f"1A_100pc cached catalog was incomplete: {prev_full_1a_meta}")
                print(f"  Reusing cached Full <100pc orbits: {len(scored_1a)} rows (complete={full_1a_completeness['complete']})")
            else:
                df_1a, full_1a_completeness = _query_full_100pc_with_partitioning(smap, live, row_cap=150000)
                if not full_1a_completeness.get("complete", True):
                    overflow_warnings.append(f"1A_100pc incomplete: {full_1a_completeness}")
                scored_1a = ranker.score_dr4_orbital_table(df_1a) if len(df_1a) else pd.DataFrame()
                if len(scored_1a):
                    scored_1a.to_parquet(full_1a_path, index=False)
                elif full_1a_path.exists():
                    full_1a_path.unlink()
                cat_meta["full_1a"] = {
                    **full_1a_completeness,
                    "utc": datetime.now(timezone.utc).isoformat(),
                    "empty_ok": len(scored_1a) == 0 and bool(full_1a_completeness.get("complete", False)),
                }
                _save_catalog_meta(cat_meta_path, cat_meta)

        if run_1b:
            prev_full_1b_meta = cat_meta.get("full_1b", {})
            if reuse_catalog and (full_1b_path.exists() or prev_full_1b_meta.get("empty_ok")):
                scored_1b = pd.read_parquet(full_1b_path) if full_1b_path.exists() else pd.DataFrame()
                print(f"  Reusing cached Full 1B BH orbits: {len(scored_1b)} rows")
            else:
                adql_bh = (
                    f"SELECT TOP 200000 {select_cols} "
                    f"FROM {orb_tbl} AS o JOIN {src_tbl} AS g ON o.{oc['source_id']} = g.{sc['source_id']} "
                    f"WHERE g.{sc['parallax']} > 0.25 AND g.{sc['parallax_over_error']} > 5.0 "
                    f"AND o.{oc['a_thiele_innes']} IS NOT NULL AND o.{oc['period']} > 50.0 AND o.{oc['significance']} > 8.0"
                )
                _, df_1b, _ = am.query_gaia_async_with_failover(adql_bh, preferred_mirrors=live, max_wait_s=300)
                bh_complete = len(df_1b) < 200000
                if not bh_complete:
                    overflow_warnings.append("1B_BH hit TOP 200000 cap — partition by parallax/sky for complete coverage!")
                scored_1b = ranker.score_dr4_orbital_table(_dedup_orbit_solutions(df_1b)) if len(df_1b) else pd.DataFrame()
                if len(scored_1b):
                    scored_1b.to_parquet(full_1b_path, index=False)
                cat_meta["full_1b"] = {"utc": datetime.now(timezone.utc).isoformat(), "rows": int(len(scored_1b)), "complete": bh_complete, "empty_ok": len(scored_1b) == 0}
                _save_catalog_meta(cat_meta_path, cat_meta)

    # Combine Sniper VIPs + Full-Sky top hits (+ up to 5 high-mass RV impostor sniper hits!)
    shortlist_1a_parts = []
    if run_1a and len(scored_snip_1a):
        s1a = scored_snip_1a[(~scored_snip_1a["in_day1_arxiv"]) & (scored_snip_1a["parallax"] > 10.0) & (scored_snip_1a["m2_dark_mjup"] <= 30.0)].copy()
        s1a["_is_sniper"] = True
        s1a["_source_branch"] = "SNIPER_2BODY"
        shortlist_1a_parts.append(s1a.sort_values("significance", ascending=False))
        # Dedicated RV-Impostor Demotion reserve: known RV/confirmed sniper stars with M2 >= 45 MJ!
        s1a_imp = scored_snip_1a[(~scored_snip_1a["in_day1_arxiv"]) & (scored_snip_1a["parallax"] > 10.0) & (scored_snip_1a["m2_dark_mjup"] >= 45.0)].copy()
        if len(s1a_imp):
            s1a_imp["_is_sniper"] = True
            s1a_imp["_source_branch"] = "SNIPER_IMPOSTOR"
            shortlist_1a_parts.append(s1a_imp.sort_values("significance", ascending=False).head(5))
    if run_1a and len(scored_1a):
        f1a = scored_1a[scored_1a["prong_1a_planet_cand"]].copy()
        f1a["_is_sniper"] = False
        f1a["_source_branch"] = "FULL_2BODY"
        shortlist_1a_parts.append(f1a.sort_values(["significance", "parallax"], ascending=[False, False]))
    pool_1a_2body = (
        _dedup_orbit_solutions(pd.concat(shortlist_1a_parts, ignore_index=True))
        if shortlist_1a_parts
        else pd.DataFrame()
    )

    # Phase 3b: Non-NSS / Acceleration Direct-Epoch Planet Branch (<50 pc clean accelerators, or indexed sniper-only)
    accel_direct_df = pd.DataFrame()
    accel_path = WAVE1_DIR / "dr4_nearby_50pc_accel_direct_candidates.parquet"
    miss_gs_cols = set(probe.get("schema_diff", {}).get("missing_columns", {}).get("gaia_source", {}).keys())
    has_ipd_col = "ipd_frac_multi_peak" not in miss_gs_cols
    if run_1a and probe.get("schema_diff", {}).get("table_matches", {}).get("nss_acceleration"):
        already_1a_ids = set(pool_1a_2body["source_id"].astype("int64").tolist()) if len(pool_1a_2body) else set()
        prev_acc_meta = cat_meta.get("accel_1a", {})
        if reuse_catalog and not sniper_only and (accel_path.exists() or prev_acc_meta.get("empty_ok")):
            accel_direct_df = pd.read_parquet(accel_path) if accel_path.exists() else pd.DataFrame()
            if len(accel_direct_df) and already_1a_ids:
                accel_direct_df = accel_direct_df[~accel_direct_df["source_id"].astype("int64").isin(already_1a_ids)].reset_index(drop=True)
            print(f"  Reusing cached non-NSS acceleration (<50 pc) branch: {len(accel_direct_df)} targets")
        else:
            accel_reserve = max(4, int(round(max_datalink * 0.20)))
            accel_direct_df = _query_nearby_accel_direct_targets(
                smap,
                live,
                dr4_ids_1a,
                already_1a_ids,
                limit=max(accel_reserve * 2, 120),
                sniper_only=sniper_only,
                has_ipd_col=has_ipd_col,
            )
            if not sniper_only:
                if len(accel_direct_df):
                    accel_direct_df.to_parquet(accel_path, index=False)
                elif accel_path.exists():
                    accel_path.unlink()
                cat_meta["accel_1a"] = {"utc": datetime.now(timezone.utc).isoformat(), "rows": int(len(accel_direct_df)), "empty_ok": len(accel_direct_df) == 0}
                _save_catalog_meta(cat_meta_path, cat_meta)
            if len(accel_direct_df):
                print(f"  Non-NSS acceleration planet branch shortlisted: {len(accel_direct_df)} clean targets (sniper_only={sniper_only})")

    # Pre-DataLink Novelty Prioritization: keep up to 2 live controls in Pass 1, push already-official DPAC
    # and already-confirmed matching periods behind genuinely unclaimed candidates!
    eff_controls = (0 if skip_audited else 2) if max_controls is None else max(0, int(max_controls))
    pool_1a_2body, pre_dl_novelty = _prioritize_unclaimed_planet_pool(
        pool_1a_2body, dr4_to_dr3=dr4_to_dr3, max_controls=eff_controls
    )
    if run_1a and len(pool_1a_2body):
        print(
            f"  Pre-DataLink 1A novelty prioritization: novel={pre_dl_novelty['novel_candidates']}, "
            f"impostors={pre_dl_novelty.get('impostor_candidates_queued', 0)}, "
            f"live_controls={pre_dl_novelty['controls_kept']}, "
            f"official_or_known_deprioritized={pre_dl_novelty['known_or_official_deprioritized']}"
        )

    shortlist_1b_parts = []
    if run_1b and len(scored_snip_1b):
        s1b = scored_snip_1b[(~scored_snip_1b["in_day1_arxiv"]) & (scored_snip_1b["m2_dark_msun"] >= 1.5)].copy()
        s1b["_is_sniper"] = True
        s1b["_source_branch"] = "SNIPER_2BODY"
        shortlist_1b_parts.append(s1b.sort_values("m2_dark_msun", ascending=False))
    if run_1b and len(scored_1b):
        f1b = scored_1b[scored_1b["prong_1b_bh_cand"]].copy()
        f1b["_is_sniper"] = False
        f1b["_source_branch"] = "FULL_2BODY"
        shortlist_1b_parts.append(f1b.sort_values("m2_dark_msun", ascending=False))
    pool_1b = (
        _dedup_orbit_solutions(pd.concat(shortlist_1b_parts, ignore_index=True))
        if shortlist_1b_parts
        else pd.DataFrame()
    )

    # Multi-pass support (--skip-audited): skip immutable input task_keys completed or missing in prior passes!
    skipped_audited_counts = {"1a_2body": 0, "1a_accel": 0, "1b": 0}
    if skip_audited:
        completed_keys, terminal_missing_sids, legacy_pairs, legacy_accel_sids = _load_previously_audited_keys(WAVE1_DIR)
        if len(pool_1a_2body):
            keep_mask = [
                not _is_row_previously_audited(
                    int(r.source_id),
                    ranker._safe_float(getattr(r, "period", np.nan)),
                    completed_keys,
                    terminal_missing_sids,
                    legacy_pairs,
                    legacy_accel_sids,
                    prong_tag="1A_PLANET",
                    source_branch=str(getattr(r, "_source_branch", "FULL_2BODY")),
                )
                for r in pool_1a_2body.itertuples(index=False)
            ]
            skipped_audited_counts["1a_2body"] = int(len(pool_1a_2body) - sum(keep_mask))
            pool_1a_2body = pool_1a_2body[keep_mask].reset_index(drop=True)
        if len(accel_direct_df):
            keep_mask = [
                not _is_row_previously_audited(
                    int(r.source_id),
                    None,
                    completed_keys,
                    terminal_missing_sids,
                    legacy_pairs,
                    legacy_accel_sids,
                    prong_tag="1A_PLANET",
                    source_branch="ACCEL_DIRECT",
                )
                for r in accel_direct_df.itertuples(index=False)
            ]
            skipped_audited_counts["1a_accel"] = int(len(accel_direct_df) - sum(keep_mask))
            accel_direct_df = accel_direct_df[keep_mask].reset_index(drop=True)
        if len(pool_1b):
            keep_mask = [
                not _is_row_previously_audited(
                    int(r.source_id),
                    ranker._safe_float(getattr(r, "period", np.nan)),
                    completed_keys,
                    terminal_missing_sids,
                    legacy_pairs,
                    legacy_accel_sids,
                    prong_tag="1B_BH",
                    source_branch=str(getattr(r, "_source_branch", "FULL_2BODY")),
                )
                for r in pool_1b.itertuples(index=False)
            ]
            skipped_audited_counts["1b"] = int(len(pool_1b) - sum(keep_mask))
            pool_1b = pool_1b[keep_mask].reset_index(drop=True)
        print(f"  Multi-pass skip-audited: skipped={skipped_audited_counts} | remaining 1A={len(pool_1a_2body)} 2-body + {len(accel_direct_df)} accel")

    total_1a_avail = len(pool_1a_2body) + len(accel_direct_df)
    cap_1a, cap_1b = _allocate_slots(total_1a_avail, len(pool_1b), max_datalink, prong=prong)
    if cap_1a > 0 and len(accel_direct_df) > 0:
        n_acc_take = min(len(accel_direct_df), max(min(len(accel_direct_df), int(round(cap_1a * 0.20))), cap_1a - len(pool_1a_2body)))
        n_2b_take = min(len(pool_1a_2body), cap_1a - n_acc_take)
        top_1a = pd.concat([pool_1a_2body.head(n_2b_take), accel_direct_df.head(n_acc_take)], ignore_index=True)
    else:
        top_1a = pool_1a_2body.head(cap_1a)
    top_1b = pool_1b.head(cap_1b)
    print(f"Shortlisted {len(top_1a)} Prong-1A ({len(pool_1a_2body)} 2-body / {len(accel_direct_df)} accel-direct pool) + {len(top_1b)} Prong-1B candidates for batched DataLink retrieval.")

    # Phase 4: Batched, Validated ESA DataLink Retrieval (25 IDs per HTTP request!)
    all_target_sids = list(dict.fromkeys(
        [int(r.source_id) for r in top_1a.itertuples(index=False)]
        + [int(r.source_id) for r in top_1b.itertuples(index=False)]
    ))
    dl_report = probe_mod.fetch_dr4_epoch_astrometry_batch(
        all_target_sids,
        WAVE1_DIR / "datalink",
        batch_size=batch_size,
        quiet=quiet,
    )
    print(f"  Batched DataLink summary: {dl_report['counts']}")

    datalink_failures = {
        str(sid): rec for sid, rec in dl_report["outcomes"].items()
        if rec.get("status") not in ("CACHED_VALID", "DOWNLOADED_VALID")
    }
    datalink_terminal_missing_sids = [
        int(sid) for sid, rec in dl_report["outcomes"].items()
        if rec.get("status") == "MISSING_PRODUCT"
    ]

    tasks = []
    used_labels: set[str] = set()
    for prong_tag, df_top in [("1A_PLANET", top_1a), ("1B_BH", top_1b)]:
        for row in df_top.to_dict(orient="records"):
            sid = int(row["source_id"])
            outcome = dl_report["outcomes"].get(sid, {})
            if outcome.get("status") not in ("CACHED_VALID", "DOWNLOADED_VALID"):
                continue
            is_snip = bool(row.get("_is_sniper", False))
            prefix = "SNIPER" if is_snip else "W1"
            branch = str(row.get("_source_branch", "FULL_2BODY"))
            p_seed = ranker._safe_float(row.get("period", 500.0), default=500.0)
            bp_rp_v = ranker._safe_float(row.get("bp_rp", np.nan))
            label = _make_candidate_label(prefix, prong_tag, sid, branch, p_seed, used_labels)
            task_key = _make_task_key(prong_tag, branch, sid, p_seed)
            tasks.append(
                {
                    "pass_id": pass_id,
                    "task_key": task_key,
                    "source_branch": branch,
                    "source_id": sid,
                    "dr3_source_id": dr4_to_dr3.get(sid),
                    "prong": prong_tag,
                    "is_sniper": is_snip,
                    "is_control": bool(row.get("_is_control", False)),
                    "dr4_official_ok": dr4_official_ok,
                    "label": label,
                    "ra": ranker._safe_float(row.get("ra", np.nan)),
                    "dec": ranker._safe_float(row.get("dec", np.nan)),
                    "phot_g_mean_mag": ranker._safe_float(row.get("phot_g_mean_mag", 12.0), default=12.0),
                    "bp_rp": bp_rp_v if np.isfinite(bp_rp_v) else None,
                    "m1_est_msun": ranker._safe_float(row.get("m1_est_msun", 1.0), default=1.0),
                    "period_day": p_seed,
                    "xml_path": outcome["xml_path"],
                }
            )

    def _build_payload(cur_results: list[dict[str, Any]], status_str: str) -> dict[str, Any]:
        counts_now = Counter(r.get("tier", "UNKNOWN") for r in cur_results)
        err_cnt = int(counts_now.get("ERROR", 0))
        ok_cnt = int(len(cur_results) - err_cnt)
        # Count remaining unseen tasks honestly (subtracting only successfully dispatched/terminal items)
        dispatched_1a_ok = sum(1 for r in cur_results if r.get("prong") == "1A_PLANET" and r.get("tier") not in ("ERROR", "PENDING_VERIFICATION"))
        missing_1a = sum(1 for sid in [int(r.source_id) for r in top_1a.itertuples(index=False)] if sid in datalink_terminal_missing_sids)
        rem_1a = max(0, total_1a_avail - (dispatched_1a_ok + missing_1a))
        ctrl_results = [
            {"label": r.get("label"), "tier": r.get("tier"), "delta_chi2": r.get("delta_chi2"), "period_day": r.get("keplerian", {}).get("period_day")}
            for r in cur_results
            if r.get("is_control")
        ]
        return {
            "pass_id": pass_id,
            "status": status_str,
            "utc": datetime.now(timezone.utc).isoformat(),
            "config": {
                "prong": prong,
                "sniper_only": sniper_only,
                "max_datalink": max_datalink,
                "batch_size": batch_size,
                "reuse_catalog": reuse_catalog,
                "skip_audited": skip_audited,
                "max_controls": eff_controls,
            },
            "funnel": {
                "sniper_dr3_requested_1a": len(dr3_ids_1a) if run_1a else 0,
                "sniper_dr3_requested_1b": len(dr3_ids_1b) if run_1b else 0,
                "dr3_to_dr4_outcomes": id_res.get("counts", {}),
                "dr3_identity_fallback": bool(id_res.get("identity_fallback", False)),
                "dr4_official_exoplanets": off_exo_status,
                "dr4_official_ok": dr4_official_ok,
                "sniper_orbit_hits_1a": int(len(scored_snip_1a)),
                "sniper_orbit_hits_1b": int(len(scored_snip_1b)),
                "full_orbit_hits_1a": int(len(scored_1a)),
                "full_orbit_hits_1b": int(len(scored_1b)),
                "full_1a_completeness": full_1a_completeness,
                "pre_datalink_1a_novelty": pre_dl_novelty,
                "skipped_previously_audited": skipped_audited_counts,
                "remaining_pool_1a_after_pass": rem_1a,
                "shortlisted_1a": int(len(top_1a)),
                "shortlisted_1b": int(len(top_1b)),
                "datalink_outcomes": dl_report["counts"],
                "datalink_failures": datalink_failures,
                "datalink_terminal_missing_sids": datalink_terminal_missing_sids,
                "dispatched_tasks": int(len(tasks)),
                "fitted_total": int(len(cur_results)),
                "fitted_ok_total": ok_cnt,
                "worker_error_total": err_cnt,
                "tier_counts": dict(counts_now),
                "live_control_check": ctrl_results,
                "overflow_warnings": overflow_warnings,
            },
            "results": cur_results,
        }

    # Fail loudly if we shortlisted stars but ZERO DataLink products succeeded!
    if len(all_target_sids) > 0 and len(tasks) == 0:
        _atomic_write_json(out_manifest, _build_payload([], "DATALINK_UNAVAILABLE"))
        print(f"ERROR: 0/{len(all_target_sids)} DataLink epoch products retrieved (manifest -> {out_manifest}).")
        sys.exit(4)

    results: list[dict[str, Any]] = []
    _atomic_write_json(out_manifest, _build_payload(results, "RUNNING"))
    with ProcessPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(_refit_and_audit_worker, t) for t in tasks]
        for f in as_completed(futs):
            r = f.result()
            results.append(r)
            # Atomic incremental checkpoint so a timeout NEVER loses finished fits!
            _atomic_write_json(out_manifest, _build_payload(results, "RUNNING"))
            tier = str(r.get("tier", ""))
            if not quiet or tier.startswith(("TIER_", "IMPOSTOR_", "TOI_MASS_CONFIRMATION")):
                print(f"  [{tier}] {r.get('label')} dChi2={r.get('delta_chi2')} ({'; '.join(r.get('tier_reasons', []))[:100]})")

    final_payload = _build_payload(results, "DONE")
    _atomic_write_json(out_manifest, final_payload)
    print(f"Wave 1 live sweep complete ({final_payload['funnel']['tier_counts']}) -> {out_manifest}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Wave 1 Full-Width Discovery Sweep + Priority Sniper Strikes")
    parser.add_argument("--mode", choices=["dry-run", "live"], default="dry-run")
    parser.add_argument("--prong", choices=["1a", "1b", "both"], default="1a", help="Science prong to run (default: 1a planets-first)")
    parser.add_argument("--max-datalink", type=int, default=60, help="Max sources to fetch via batched ESA DataLink")
    parser.add_argument("--batch-size", type=int, default=25, help="Source IDs per ESA /data-server/data request (<=45)")
    parser.add_argument("--sniper-only", action="store_true", help="Run only fast indexed Priority Sniper VIP queries")
    parser.add_argument("--reuse-catalog", action="store_true", help="Reuse local Pass-1 scored Parquet catalogs instead of re-querying TAP")
    parser.add_argument("--skip-audited", action="store_true", help="Skip targets already completed in prior live passes (for Pass 2, 3, 4+)")
    parser.add_argument("--max-controls", type=int, default=None, help="Live known/official calibration controls to keep at front (default: 2 on Pass 1, 0 with --skip-audited)")
    parser.add_argument("--quiet", action="store_true", help="Print only summary lines and Tier-1/notable hits")
    args = parser.parse_args()
    if args.mode == "dry-run":
        run_dry_run_on_prerelease(quiet=args.quiet)
    else:
        run_live_dr4_sweep(
            max_datalink=args.max_datalink,
            sniper_only=args.sniper_only,
            prong=args.prong,
            batch_size=args.batch_size,
            quiet=args.quiet,
            reuse_catalog=args.reuse_catalog,
            skip_audited=args.skip_audited,
            max_controls=args.max_controls,
        )


if __name__ == "__main__":
    main()
