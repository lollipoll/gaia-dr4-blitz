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
    os.environ.setdefault(_blas_var, "1")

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


def _evaluate_planet_tier(
    dchi2: float,
    dchi2_vs_acc: float,
    kep: dict[str, Any],
    audit: dict[str, Any],
) -> tuple[str, list[str]]:
    """Fail-closed, companion-level, Skeptic-enforced tiering for Prong 1A planets."""
    reasons: list[str] = []
    nov = audit.get("companion_novelty", {})
    nov_status = str(nov.get("status", "PENDING_VERIFICATION"))
    m2_mj = float(kep["dark_mass"]["m2_mjup"])

    # 1. Companion-level novelty status first
    if nov_status == "KNOWN_CONFIRMED_PLANET":
        # Check if a previously RV-only M*sin(i) planet turns out to be a stellar-mass impostor (>50 MJ)!
        if m2_mj >= 50.0 and dchi2 > 100.0:
            return "IMPOSTOR_DEMOTION_CANDIDATE", [f"Known RV planet has true astrometric mass {m2_mj:.1f} M_Jup (>=50 M_Jup)"]
        return "KNOWN_PLANET_RECOVERY", [nov.get("reason", "Matches known confirmed planet")]
    if nov_status == "KNOWN_DR4_OFFICIAL_CANDIDATE":
        return "DR4_OFFICIAL_RECOVERY", [nov.get("reason", "Matches DR4 official exoplanet table")]
    if nov_status == "KNOWN_TOI_CANDIDATE":
        if m2_mj <= 20.0 and dchi2 > 100.0:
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

    scan = audit.get("scan_geometry", {})
    if scan.get("scan_geometry_flag") != "GOOD_2D_COVERAGE":
        return "REJECTED_SCAN_DEGENERATE", [f"Scan geometry flag={scan.get('scan_geometry_flag')}"]

    # 3. Fail-closed check on live archive verification (novelty + crowding)
    gaia_crowd = audit.get("crowding_blends", {}).get("gaia", {})
    gaia_crowd_ok = gaia_crowd.get("status") == "ok" or ("error" not in gaia_crowd and "n_total_within_6as" in gaia_crowd)
    if nov_status == "PENDING_VERIFICATION" or not nov.get("eligible_for_new_planet_discovery", False):
        return "PENDING_VERIFICATION", [nov.get("reason", "Live novelty verification incomplete")]
    if not gaia_crowd_ok:
        return "PENDING_VERIFICATION", [f"Fail-closed: Gaia crowding lookup incomplete ({gaia_crowd.get('error', 'unknown')})"]

    # 4. Enforce jackknife stability, blend/crowding, and CMD twin-binary warnings
    jk = audit.get("jackknife_5fold", {})
    m2_min = float(jk.get("m2_msun_min", 0.0))
    m2_max = float(jk.get("m2_msun_max", 0.0))
    p_min = float(jk.get("period_day_min", 0.0))
    p_max = float(jk.get("period_day_max", 0.0))
    if m2_min <= 0 or (m2_max / m2_min) > 2.5 or p_min <= 0 or (p_max / p_min) > 1.8:
        reasons.append(f"5-fold jackknife unstable (M2 ratio={m2_max/max(m2_min,1e-9):.2f}, P ratio={p_max/max(p_min,1e-9):.2f})")

    frac_blended = float(scan.get("frac_blended_obs", 0.0) or 0.0)
    frac_multi = float(scan.get("frac_multipeak_obs", 0.0) or 0.0)
    ipd_mp = gaia_crowd.get("target_ipd_frac_multi_peak")
    if frac_blended > 0.15 or frac_multi > 0.15 or (ipd_mp is not None and float(ipd_mp) > 10.0):
        reasons.append(f"Elevated blend/multipeak risk (blended={frac_blended:.2f}, multipeak={frac_multi:.2f}, ipd_mp={ipd_mp})")

    closest_nb = gaia_crowd.get("closest_neighbor_arcsec")
    if closest_nb is not None and float(closest_nb) < 1.5:
        reasons.append(f"Close Gaia neighbor at {float(closest_nb):.2f} arcsec")

    sed_v = str(audit.get("sed_companion_test", {}).get("verdict", ""))
    if sed_v == "SUBTELLAR_WARNING_CMD_OVERLUMINOUS_TWIN_RISK":
        reasons.append("Host sits >=0.45 mag above MS ridge (equal-mass luminous binary photocenter-cancellation risk)")

    if reasons:
        return "SIDELINED_NEEDS_FOLLOWUP", reasons

    return "TIER_1_PLANET_CANDIDATE", [nov.get("reason", "Passed all P0 Skeptic & novelty gates")]


def _refit_and_audit_worker(task: dict[str, Any]) -> dict[str, Any]:
    """Worker function (runs in <=4 processes, 1 BLAS thread each) to refit DR4 epoch XML + run full Skeptic audit."""
    sid = int(task["source_id"])
    dr3_sid = int(task["dr3_source_id"]) if task.get("dr3_source_id") is not None else None
    xml_path = Path(task["xml_path"])
    try:
        tbl = Table.read(xml_path, format="votable")
        probe_mod.validate_epoch_astrometry_table(tbl, expected_source_id=sid)
        df = tbl.to_pandas()
        raw_sub = df[df["source_id"].astype("int64") == sid]
        ed = eng.load_source_from_gaiasupdate(df, sid)
        ss = eng.fit_single_star(ed)
        acc = eng.fit_acceleration(ed)
        p_guess = float(task.get("period_day", 500.0))
        p_lo = max(30.0, p_guess * 0.25) if np.isfinite(p_guess) else 40.0
        p_hi = min(8000.0, p_guess * 4.0) if np.isfinite(p_guess) else 6000.0
        m1 = float(task.get("m1_est_msun", 1.0))
        kep = eng.fit_keplerian_orbit(ed, m1_msun=m1, p_min_day=p_lo, p_max_day=p_hi)
        ra0 = float(raw_sub["ra0"].iloc[0]) if "ra0" in raw_sub.columns else float(task["ra"])
        dec0 = float(raw_sub["dec0"].iloc[0]) if "dec0" in raw_sub.columns else float(task["dec"])
        g_mag = (
            float(np.nanmedian(raw_sub["g_mag"].to_numpy(dtype=float)))
            if "g_mag" in raw_sub.columns
            else float(task.get("phot_g_mean_mag", 12.0))
        )
        bp_rp_val = task.get("bp_rp")
        bp_rp = float(bp_rp_val) if bp_rp_val is not None and np.isfinite(float(bp_rp_val)) else None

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
        )
        rv_info = rv_lookup.lookup_archival_rvs(sid, ra0, dec0, radius_arcsec=10.0)

        dchi2 = float(ss["chi2"] - kep["chi2"])
        dchi2_vs_acc = float(acc["chi2"] - kep["chi2"])
        scan_ok = audit["scan_geometry"]["scan_geometry_flag"] == "GOOD_2D_COVERAGE"
        simbad_ok = audit["simbad"].get("status") == "ok"
        novel_simbad = simbad_ok and (
            audit["simbad"].get("n_matches", 0) == 0
            or not any(m.get("otype") in ("Pl", "BH", "BH?", "X") for m in audit["simbad"].get("matches", []))
        )
        sed_v = audit["sed_companion_test"]["verdict"]
        prong = task["prong"]

        tier_reasons: list[str] = []
        if prong == "1A_PLANET":
            tier, tier_reasons = _evaluate_planet_tier(dchi2, dchi2_vs_acc, kep, audit)
        elif prong == "1B_BH":
            tier = "REJECTED"
            if dchi2 > 100.0 and scan_ok and not audit["day1_blocklisted"] and kep["dark_mass"]["m2_msun"] >= 1.8:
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

        result = {
            "source_id": sid,
            "dr3_source_id": dr3_sid,
            "prong": prong,
            "is_sniper_vip": bool(task.get("is_sniper", False)),
            "tier": tier,
            "tier_reasons": tier_reasons,
            "label": task["label"],
            "ra_deg": ra0,
            "dec_deg": dec0,
            "g_mag": g_mag,
            "bp_rp": bp_rp,
            "m1_msun": m1,
            "delta_chi2": round(dchi2, 1),
            "delta_chi2_vs_acc": round(dchi2_vs_acc, 1),
            "substellar_boundary_13_20mj": bool(13.0 < float(kep["dark_mass"]["m2_mjup"]) <= 20.0),
            "single_star_red_chi2": round(ss["red_chi2"], 2),
            "keplerian_red_chi2": round(kep["red_chi2"], 2),
            "keplerian": {k: v for k, v in kep.items() if k not in ("resid_mas", "orb_al_mas")},
            "acceleration": acc,
            "skeptic_audit": audit,
            "archival_rvs": rv_info,
            "xml_path": str(xml_path),
        }
        if tier.startswith(("TIER_", "IMPOSTOR_", "TOI_MASS_CONFIRMATION")):
            dossier_gen.write_wave1_candidate_dossier(result, ed, ss, kep)
        return result
    except Exception as exc:
        return {"source_id": sid, "dr3_source_id": dr3_sid, "prong": task["prong"], "label": task.get("label", str(sid)), "tier": "ERROR", "error": str(exc)}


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
) -> pd.DataFrame:
    """Query `nss_acceleration_astro` within 50 pc (clean nearby stars without a 2-body NSS row yet).

    Targets long-period cold Jupiters (P ~ 4-10 yr) where DPAC fitted an acceleration rather than
    a closed 2-body orbit, prioritizing overlap with our confirmed/TOI/RV-trend sniper list.
    """
    acc_tbl = smap["tables"].get("nss_acceleration")
    src_tbl = smap["tables"]["gaia_source"]
    sc = smap["columns"]["gaia_source"]
    if not acc_tbl or limit <= 0:
        return pd.DataFrame()

    adql = (
        f"SELECT TOP 2000 a.source_id, g.{sc['ra']} AS ra, g.{sc['dec']} AS dec, "
        f"g.{sc['parallax']} AS parallax, g.{sc['parallax_error']} AS parallax_error, "
        f"g.{sc['phot_g_mean_mag']} AS phot_g_mean_mag, g.{sc['bp_rp']} AS bp_rp, "
        f"g.{sc['ipd_frac_multi_peak']} AS ipd_frac_multi_peak, a.significance "
        f"FROM {acc_tbl} AS a JOIN {src_tbl} AS g ON a.source_id = g.{sc['source_id']} "
        f"WHERE g.{sc['parallax']} > 20.0 AND g.{sc['phot_g_mean_mag']} < 13.5 "
        f"AND (g.{sc['ipd_frac_multi_peak']} IS NULL OR g.{sc['ipd_frac_multi_peak']} <= 2) "
        f"AND a.significance > 6.0 "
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
    # Estimate primary mass & use broad period guess (1800 d -> searches 450-7200 d)
    m1_list = []
    for r in df.itertuples(index=False):
        plx = float(r.parallax)
        dist_pc = 1000.0 / max(plx, 0.1)
        abs_g = float(r.phot_g_mean_mag) - (5.0 * np.log10(dist_pc) - 5.0)
        bprp = float(r.bp_rp) if pd.notna(r.bp_rp) else np.nan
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


def _load_previously_audited_keys(wave1_dir: Path = WAVE1_DIR) -> tuple[set[tuple[int, int]], set[int]]:
    """Collect (source_id, rounded_period_day) and source_id keys already completed in prior live passes.

    Excludes PENDING_VERIFICATION and ERROR records so transient archive failures are retried automatically.
    """
    retryable_tiers = {"PENDING_VERIFICATION", "ERROR", "UNKNOWN", ""}
    audited_pairs: set[tuple[int, int]] = set()
    audited_accel_sids: set[int] = set()
    if not wave1_dir.exists():
        return audited_pairs, audited_accel_sids

    for p in sorted(wave1_dir.glob("wave1_live_results_*.json")):
        try:
            payload = json.loads(p.read_text(encoding="utf-8"))
            arr = payload.get("results", []) if isinstance(payload, dict) else payload
        except Exception:
            continue
        for rec in arr:
            tier = str(rec.get("tier", ""))
            if tier in retryable_tiers:
                continue
            sid = gid.parse_gaia_source_id(rec.get("source_id"))
            if sid is None:
                continue
            p_day = rec.get("keplerian", {}).get("period_day")
            if p_day is not None and np.isfinite(float(p_day)):
                audited_pairs.add((int(sid), int(round(float(p_day)))))
            audited_accel_sids.add(int(sid))
    return audited_pairs, audited_accel_sids


def _is_row_previously_audited(
    sid: int,
    period_day: float | None,
    audited_pairs: set[tuple[int, int]],
    audited_accel_sids: set[int],
    is_accel_branch: bool = False,
) -> bool:
    if is_accel_branch:
        return int(sid) in audited_accel_sids
    if period_day is None or not np.isfinite(float(period_day)):
        return int(sid) in audited_accel_sids
    p_val = float(period_day)
    for a_sid, a_per in audited_pairs:
        if a_sid != int(sid):
            continue
        if abs(a_per - p_val) / max(a_per, p_val, 1.0) <= 0.15:
            return True
    return False


def _prioritize_unclaimed_planet_pool(
    pool_df: pd.DataFrame,
    dr4_to_dr3: dict[int, int] | None = None,
    max_controls: int = 2,
) -> tuple[pd.DataFrame, dict[str, int]]:
    """Prioritize genuinely unclaimed companions ahead of DR4 official & already-confirmed periods.

    Keeps up to `max_controls` known/official systems at the front as live calibration canaries,
    then places all novel/distinct-outer-period candidates before remaining known/official rows so
    Pass 1 DataLink slots aren't consumed re-fitting DPAC's already-published official table.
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
    novel_idx: list[int] = []
    known_idx: list[int] = []
    for idx, row in pool_df.iterrows():
        sid = int(row["source_id"])
        dr3_sid = int(dr4_to_dr3.get(sid, sid))
        p_val = float(row["period"]) if pd.notna(row.get("period", np.nan)) else float("nan")
        claimed = False

        # Match against DR4 official exoplanet table (companion-period aware when period exists)
        if sid in off_periods:
            for pk in off_periods[sid]:
                if pk is None or not np.isfinite(p_val):
                    claimed = True
                    break
                is_m, _ = skep._periods_match(p_val, pk)
                if is_m:
                    claimed = True
                    break

        # Match against confirmed NASA planets (companion-period aware — preserves distinct outer planets!)
        if not claimed and dr3_sid in exo_periods and np.isfinite(p_val):
            for pk in exo_periods[dr3_sid]:
                if pk is not None:
                    is_m, _ = skep._periods_match(p_val, pk)
                    if is_m:
                        claimed = True
                        break

        if claimed:
            known_idx.append(idx)
        else:
            novel_idx.append(idx)

    controls_take = known_idx[: max(0, int(max_controls))]
    deprioritized = known_idx[max(0, int(max_controls)) :]
    ordered_idx = controls_take + novel_idx + deprioritized
    out = pool_df.loc[ordered_idx].reset_index(drop=True)
    return out, {
        "novel_candidates": len(novel_idx),
        "known_or_official_deprioritized": len(deprioritized),
        "controls_kept": len(controls_take),
    }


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
    probe_path = WAVE1_DIR / "dr4_schema_probe.json"
    if reuse_catalog and probe_path.exists():
        probe = json.loads(probe_path.read_text(encoding="utf-8"))
        live = probe.get("live_dr4_mirrors", [])
        if not live:
            probe = probe_mod.run_probe()
            live = probe.get("live_dr4_mirrors", [])
    else:
        probe = probe_mod.run_probe()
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
        f"Live DR4 Mirrors (partner-first): {live} | prong={prong} | reuse_catalog={reuse_catalog} | "
        f"skip_audited={skip_audited} | source={src_tbl} | orbit={orb_tbl}"
    )

    # Phase 1b: Ingest official DR4 gaia_exoplanet_candidates table into novelty ledger
    off_exo_tbl = smap["tables"].get("gaia_exoplanet_candidates")
    off_exo_status: dict[str, Any] = {"status": "skipped"}
    if reuse_catalog and skep.DR4_OFFICIAL_EXO_PATH.exists():
        df_off_cached = pd.read_parquet(skep.DR4_OFFICIAL_EXO_PATH)
        off_exo_status = {"status": "cached", "rows": int(len(df_off_cached)), "path": str(skep.DR4_OFFICIAL_EXO_PATH)}
        print(f"  Reusing cached DR4 official exoplanet table: {len(df_off_cached)} rows")
    elif off_exo_tbl and probe.get("schema_diff", {}).get("table_matches", {}).get("gaia_exoplanet_candidates"):
        try:
            off_exo_status = skep.ingest_dr4_official_exoplanet_candidates(off_exo_tbl, live)
            print(f"  Ingested DR4 official exoplanet table ({off_exo_tbl}): {off_exo_status['rows']} rows from {off_exo_status['mirror']}")
        except Exception as exc:
            off_exo_status = {"status": "error", "error": str(exc)[:200]}
            print(f"  [WARN] Could not ingest {off_exo_tbl}: {exc}")

    # Phase 2: Exact DR3->DR4 Identity Mapping & Priority Sniper Strikes
    dr3_ids_1a, dr3_ids_1b = _extract_sniper_source_ids()
    run_1a = prong in ("1a", "both")
    run_1b = prong in ("1b", "both")

    req_dr3 = (dr3_ids_1a if run_1a else []) + (dr3_ids_1b if run_1b else [])
    nb_tbl = smap["tables"].get("dr3_neighbourhood")
    ledger_path = WAVE1_DIR / "dr3_to_dr4_identity_ledger.json"
    dr3_to_dr4: dict[int, int] = {}
    dr4_to_dr3: dict[int, int] = {}
    id_res: dict[str, Any] = {"counts": {}, "ambiguous_queue": []}
    if reuse_catalog and ledger_path.exists():
        try:
            led = json.loads(ledger_path.read_text(encoding="utf-8"))
            id_res = {"counts": led.get("counts", {}), "ambiguous_queue": led.get("ambiguous_queue", [])}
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
        ledger_path.write_text(
            json.dumps(
                {
                    "counts": id_res["counts"],
                    "mapping": {str(k): int(v) for k, v in dr3_to_dr4.items()},
                    "ambiguous_queue": id_res["ambiguous_queue"],
                    "query_errors": id_res["query_errors"],
                },
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )
        print(f"  DR3->DR4 identity outcomes: {id_res['counts']} (ambiguous/unmatched queued: {len(id_res['ambiguous_queue'])})")
    elif not dr3_to_dr4:
        print("  [WARN] dr3_neighbourhood table unavailable; falling back to direct ID lookup (flagging for manual DR4 ID check)")
        dr3_to_dr4 = {int(x): int(x) for x in req_dr3}
        dr4_to_dr3 = dict(dr3_to_dr4)

    dr4_ids_1a = list(dict.fromkeys(dr3_to_dr4[x] for x in dr3_ids_1a if x in dr3_to_dr4)) if run_1a else []
    dr4_ids_1b = list(dict.fromkeys(dr3_to_dr4[x] for x in dr3_ids_1b if x in dr3_to_dr4)) if run_1b else []

    snip_1a_path = WAVE1_DIR / "dr4_sniper_1a_scored.parquet"
    snip_1b_path = WAVE1_DIR / "dr4_sniper_1b_scored.parquet"
    if reuse_catalog and ((not run_1a) or snip_1a_path.exists()) and ((not run_1b) or snip_1b_path.exists()):
        scored_snip_1a = pd.read_parquet(snip_1a_path) if (run_1a and snip_1a_path.exists()) else pd.DataFrame()
        scored_snip_1b = pd.read_parquet(snip_1b_path) if (run_1b and snip_1b_path.exists()) else pd.DataFrame()
        print(f"  Reusing cached Sniper orbit hits: 1A={len(scored_snip_1a)}, 1B={len(scored_snip_1b)}")
    else:
        print(f"Phase 2 Priority Sniper Strikes: querying {len(dr4_ids_1a)} Prong-1A DR4 IDs + {len(dr4_ids_1b)} Prong-1B DR4 IDs...")
        df_snip_1a = _query_sniper_batch(dr4_ids_1a, smap, live) if run_1a else pd.DataFrame()
        df_snip_1b = _query_sniper_batch(dr4_ids_1b, smap, live) if run_1b else pd.DataFrame()
        scored_snip_1a = ranker.score_dr4_orbital_table(df_snip_1a) if len(df_snip_1a) else pd.DataFrame()
        scored_snip_1b = ranker.score_dr4_orbital_table(df_snip_1b) if len(df_snip_1b) else pd.DataFrame()
        if len(scored_snip_1a):
            scored_snip_1a.to_parquet(snip_1a_path, index=False)
        if len(scored_snip_1b):
            scored_snip_1b.to_parquet(snip_1b_path, index=False)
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
            if reuse_catalog and full_1a_path.exists():
                scored_1a = pd.read_parquet(full_1a_path)
                full_1a_completeness = {"cached": True, "fetched_rows": int(len(scored_1a)), "complete": True}
                print(f"  Reusing cached Full <100pc orbits: {len(scored_1a)} rows")
            else:
                df_1a, full_1a_completeness = _query_full_100pc_with_partitioning(smap, live, row_cap=150000)
                if not full_1a_completeness.get("complete", True):
                    overflow_warnings.append(f"1A_100pc incomplete: {full_1a_completeness}")
                scored_1a = ranker.score_dr4_orbital_table(df_1a) if len(df_1a) else pd.DataFrame()
                if len(scored_1a):
                    scored_1a.to_parquet(full_1a_path, index=False)

        if run_1b:
            if reuse_catalog and full_1b_path.exists():
                scored_1b = pd.read_parquet(full_1b_path)
                print(f"  Reusing cached Full 1B BH orbits: {len(scored_1b)} rows")
            else:
                adql_bh = (
                    f"SELECT TOP 200000 {select_cols} "
                    f"FROM {orb_tbl} AS o JOIN {src_tbl} AS g ON o.{oc['source_id']} = g.{sc['source_id']} "
                    f"WHERE g.{sc['parallax']} > 0.25 AND g.{sc['parallax_over_error']} > 5.0 "
                    f"AND o.{oc['a_thiele_innes']} IS NOT NULL AND o.{oc['period']} > 50.0 AND o.{oc['significance']} > 8.0"
                )
                _, df_1b, _ = am.query_gaia_async_with_failover(adql_bh, preferred_mirrors=live, max_wait_s=300)
                if len(df_1b) >= 200000:
                    overflow_warnings.append("1B_BH hit TOP 200000 cap — partition by parallax/sky for complete coverage!")
                scored_1b = ranker.score_dr4_orbital_table(_dedup_orbit_solutions(df_1b))
                scored_1b.to_parquet(full_1b_path, index=False)

    # Combine Sniper VIPs + Full-Sky top hits (ranked by significance, keeping <100pc for 1A)
    shortlist_1a_parts = []
    if run_1a and len(scored_snip_1a):
        s1a = scored_snip_1a[(~scored_snip_1a["in_day1_arxiv"]) & (scored_snip_1a["parallax"] > 10.0) & (scored_snip_1a["m2_dark_mjup"] <= 30.0)].copy()
        s1a["_is_sniper"] = True
        s1a["_source_branch"] = "SNIPER_2BODY"
        shortlist_1a_parts.append(s1a.sort_values("significance", ascending=False))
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

    # Phase 3b: Non-NSS / Acceleration Direct-Epoch Planet Branch (<50 pc clean accelerators without 2-body NSS row!)
    accel_direct_df = pd.DataFrame()
    accel_path = WAVE1_DIR / "dr4_nearby_50pc_accel_direct_candidates.parquet"
    if run_1a and probe.get("schema_diff", {}).get("table_matches", {}).get("nss_acceleration"):
        if reuse_catalog and accel_path.exists():
            accel_direct_df = pd.read_parquet(accel_path)
            print(f"  Reusing cached non-NSS acceleration (<50 pc) branch: {len(accel_direct_df)} targets")
        else:
            already_1a_ids = set(pool_1a_2body["source_id"].astype("int64").tolist()) if len(pool_1a_2body) else set()
            accel_reserve = max(4, int(round(max_datalink * 0.20)))
            accel_direct_df = _query_nearby_accel_direct_targets(
                smap, live, dr4_ids_1a, already_1a_ids, limit=max(accel_reserve * 2, 120)
            )
            if len(accel_direct_df):
                accel_direct_df.to_parquet(accel_path, index=False)
                print(f"  Non-NSS acceleration (<50 pc) planet branch shortlisted: {len(accel_direct_df)} clean targets")

    # Pre-DataLink Novelty Prioritization: keep up to 2 live controls in Pass 1, push already-official DPAC
    # and already-confirmed matching periods behind genuinely unclaimed candidates!
    eff_controls = (0 if skip_audited else 2) if max_controls is None else max(0, int(max_controls))
    pool_1a_2body, pre_dl_novelty = _prioritize_unclaimed_planet_pool(
        pool_1a_2body, dr4_to_dr3=dr4_to_dr3, max_controls=eff_controls
    )
    if run_1a and len(pool_1a_2body):
        print(
            f"  Pre-DataLink 1A novelty prioritization: novel={pre_dl_novelty['novel_candidates']}, "
            f"live_controls={pre_dl_novelty['controls_kept']}, "
            f"official_or_known_deprioritized={pre_dl_novelty['known_or_official_deprioritized']}"
        )

    shortlist_1b_parts = []
    if run_1b and len(scored_snip_1b):
        s1b = scored_snip_1b[(~scored_snip_1b["in_day1_arxiv"]) & (scored_snip_1b["m2_dark_msun"] >= 1.5)].copy()
        s1b["_is_sniper"] = True
        shortlist_1b_parts.append(s1b.sort_values("m2_dark_msun", ascending=False))
    if run_1b and len(scored_1b):
        f1b = scored_1b[scored_1b["prong_1b_bh_cand"]].copy()
        f1b["_is_sniper"] = False
        shortlist_1b_parts.append(f1b.sort_values("m2_dark_msun", ascending=False))
    pool_1b = (
        _dedup_orbit_solutions(pd.concat(shortlist_1b_parts, ignore_index=True))
        if shortlist_1b_parts
        else pd.DataFrame()
    )

    # Multi-pass support (--skip-audited): skip targets already completed in prior live passes!
    skipped_audited_counts = {"1a_2body": 0, "1a_accel": 0, "1b": 0}
    if skip_audited:
        audited_pairs, audited_accel_sids = _load_previously_audited_keys(WAVE1_DIR)
        if len(pool_1a_2body):
            keep_mask = [
                not _is_row_previously_audited(int(r.source_id), float(r.period), audited_pairs, audited_accel_sids, False)
                for r in pool_1a_2body.itertuples(index=False)
            ]
            skipped_audited_counts["1a_2body"] = int(len(pool_1a_2body) - sum(keep_mask))
            pool_1a_2body = pool_1a_2body[keep_mask].reset_index(drop=True)
        if len(accel_direct_df):
            keep_mask = [
                not _is_row_previously_audited(int(r.source_id), None, audited_pairs, audited_accel_sids, True)
                for r in accel_direct_df.itertuples(index=False)
            ]
            skipped_audited_counts["1a_accel"] = int(len(accel_direct_df) - sum(keep_mask))
            accel_direct_df = accel_direct_df[keep_mask].reset_index(drop=True)
        if len(pool_1b):
            keep_mask = [
                not _is_row_previously_audited(int(r.source_id), float(r.period), audited_pairs, audited_accel_sids, False)
                for r in pool_1b.itertuples(index=False)
            ]
            skipped_audited_counts["1b"] = int(len(pool_1b) - sum(keep_mask))
            pool_1b = pool_1b[keep_mask].reset_index(drop=True)
        print(f"  Multi-pass skip-audited: skipped={skipped_audited_counts} | remaining 1A={len(pool_1a_2body)} 2-body + {len(accel_direct_df)} accel")

    total_1a_avail = len(pool_1a_2body) + len(accel_direct_df)
    cap_1a, cap_1b = _allocate_slots(total_1a_avail, len(pool_1b), max_datalink, prong=prong)
    # Allocate up to 20% of 1A slots to non-NSS accelerators (plus spillover if 2-body pool is smaller than cap_1a)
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

    tasks = []
    for prong_tag, df_top in [("1A_PLANET", top_1a), ("1B_BH", top_1b)]:
        for row in df_top.to_dict(orient="records"):
            sid = int(row["source_id"])
            outcome = dl_report["outcomes"].get(sid, {})
            if outcome.get("status") not in ("CACHED_VALID", "DOWNLOADED_VALID"):
                continue
            is_snip = bool(row.get("_is_sniper", False))
            prefix = "SNIPER" if is_snip else "W1"
            bp_rp_v = row.get("bp_rp")
            tasks.append(
                {
                    "source_id": sid,
                    "dr3_source_id": dr4_to_dr3.get(sid),
                    "prong": prong_tag,
                    "is_sniper": is_snip,
                    "label": f"{prefix}_{prong_tag}_{sid}",
                    "ra": float(row["ra"]),
                    "dec": float(row["dec"]),
                    "phot_g_mean_mag": float(row["phot_g_mean_mag"]),
                    "bp_rp": float(bp_rp_v) if bp_rp_v is not None and pd.notna(bp_rp_v) else None,
                    "m1_est_msun": float(row["m1_est_msun"]),
                    "period_day": float(row["period"]),
                    "xml_path": outcome["xml_path"],
                }
            )

    results = []
    with ProcessPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(_refit_and_audit_worker, t) for t in tasks]
        for f in as_completed(futs):
            r = f.result()
            results.append(r)
            tier = str(r.get("tier", ""))
            if not quiet or tier.startswith(("TIER_", "IMPOSTOR_", "TOI_MASS_CONFIRMATION")):
                print(f"  [{tier}] {r.get('label')} dChi2={r.get('delta_chi2')} ({'; '.join(r.get('tier_reasons', []))[:100]})")

    counts = Counter(r.get("tier", "UNKNOWN") for r in results)
    run_payload = {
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
            "dr4_official_exoplanets": off_exo_status,
            "sniper_orbit_hits_1a": int(len(scored_snip_1a)),
            "sniper_orbit_hits_1b": int(len(scored_snip_1b)),
            "full_orbit_hits_1a": int(len(scored_1a)),
            "full_orbit_hits_1b": int(len(scored_1b)),
            "pre_datalink_1a_novelty": pre_dl_novelty,
            "skipped_previously_audited": skipped_audited_counts,
            "remaining_pool_1a_after_pass": max(0, len(pool_1a_2body) + len(accel_direct_df) - len(top_1a)),
            "shortlisted_1a": int(len(top_1a)),
            "shortlisted_1b": int(len(top_1b)),
            "datalink_outcomes": dl_report["counts"],
            "fitted_total": int(len(results)),
            "tier_counts": dict(counts),
            "overflow_warnings": overflow_warnings,
        },
        "results": results,
    }
    ts = datetime.now(timezone.utc).strftime("%Y%m%d_%H%M")
    out = WAVE1_DIR / f"wave1_live_results_{ts}.json"
    out.write_text(json.dumps(run_payload, indent=2, default=str) + "\n", encoding="utf-8")
    print(f"Wave 1 live sweep complete ({dict(counts)}) -> {out}")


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
