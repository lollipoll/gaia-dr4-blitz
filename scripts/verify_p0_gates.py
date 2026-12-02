"""P0 Pre-Launch Acceptance Test Suite for Gaia DR4 Planet Blitz.

Verifies every P0 repair end-to-end:
  1. Exact 64-bit Gaia source_id integrity (0 float64 truncations, exact 83 VIP join, float rejection).
  2. DR3 -> DR4 neighbourhood mapping (exact match, reassigned unique, ambiguous split, unmatched).
  3. DataLink VOTable validator, ZIP/batch slicing, atomic cache + checksum tamper detection,
     and rejection of HTML error pages, DataLink links-manifest XMLs, and truncated files.
  4. Companion-level, fail-closed novelty & Skeptic-enforced tiering:
       - Gaia-4b offline -> KNOWN_PLANET_RECOVERY (NEVER TIER_1)
       - Unknown star offline -> PENDING_VERIFICATION (NEVER TIER_1)
       - Known inner-planet host + distinct outer orbit (online) -> DISTINCT_OUTER_COMPANION_ON_KNOWN_HOST (eligible!)
       - Known host + matching period -> KNOWN_CONFIRMED_PLANET
       - CMD overluminous twin risk -> SIDELINED_NEEDS_FOLLOWUP
  5. Optional `--live-network` rehearsal probing real live TAP mirrors (Gaia@AIP & ARI Heidelberg via PyVO)
     and verifying NASA Exoplanet Archive + CfA SIMBAD reachability.
"""

from __future__ import annotations

import argparse
import io
import json
import sys
import tempfile
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.table import Table

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
sys.path.insert(0, str(ROOT / "scripts"))

import archive_mirrors as am
import astrometric_orbit_engine as eng
import gaia_id_utils as gid
import joint_astro_rv_fitter as jfit
import publish_release_kit as pub
import stage1_to_stage2_packager as pkg
import wave1_full_sweep as w1
import wave1_launch_sweep as probe_mod
import wave1_rank_candidates as ranker
import wave1_skeptic as skep


def test_exact_64bit_ids() -> dict:
    # 1. Float inputs must be rejected loudly
    try:
        gid.parse_gaia_source_id(1614731957531452416.0)
        raise AssertionError("Expected TypeError for float64 Gaia source_id!")
    except TypeError:
        pass

    # 2. Exact iot Dra ID round-trip
    iot_dra = gid.parse_gaia_source_id("Gaia DR3 1614731957531452544")
    assert iot_dra == 1614731957531452544, f"Corrupted ID: {iot_dra}"

    # 3. Verify rebuilt caches have zero altered IDs & exact 83 intersection
    exo = pd.read_parquet(ROOT / "data/caches/exoplanet_hosts_150pc.parquet")
    ruwe = pd.read_parquet(ROOT / "data/caches/gaia_dr3_nearby_high_ruwe_100pc.parquet")
    vip = pd.read_parquet(ROOT / "data/caches/wave1a_confirmed_exo_ruwe_vip.parquet")
    rv = pd.read_parquet(ROOT / "data/caches/wave1a_rv_msini_watchlist.parquet")

    assert not pd.api.types.is_float_dtype(vip["dr3_id"].dtype), f"vip.dr3_id is float: {vip['dr3_id'].dtype}"
    assert not pd.api.types.is_float_dtype(rv["dr3_id"].dtype), f"rv.dr3_id is float: {rv['dr3_id'].dtype}"
    exact_confirmed = set(gid.exact_int_ids(exo["gaia_dr3_id"]))
    exact_vip = set(ruwe["source_id"].astype("int64").tolist()) & exact_confirmed
    assert len(exact_vip) == 83, f"Expected 83 exact VIPs, got {len(exact_vip)}"
    assert set(vip["dr3_id"].astype("int64").tolist()) == exact_vip, "VIP parquet does not match exact intersection!"

    # 4. Verify live sniper extractor returns exact IDs and respects <100 pc
    ids_1a, ids_1b = w1._extract_sniper_source_ids()
    assert iot_dra in ids_1a, "Exact iot Dra ID missing from 1A sniper IDs!"
    assert 1614731957531452416 not in ids_1a, "Corrupted float ID still present in 1A sniper IDs!"
    return {"status": "PASS", "exact_vip_ids": len(exact_vip), "sniper_1a_ids": len(ids_1a), "sniper_1b_ids": len(ids_1b)}


def test_dr3_neighbourhood_mapper() -> dict:
    fake_nb = pd.DataFrame(
        [
            # Exact match
            {"dr3_source_id": 1457486023639239296, "dr4_source_id": 1457486023639239296, "angular_distance": 5.0, "magnitude_difference": 0.01},
            # Reassigned unique DR4 ID
            {"dr3_source_id": 1614731957531452544, "dr4_source_id": 1614731957531452999, "angular_distance": 12.0, "magnitude_difference": 0.05},
            # Ambiguous split into two comparable counterparts
            {"dr3_source_id": 4318465066420528000, "dr4_source_id": 4318465066420528001, "angular_distance": 45.0, "magnitude_difference": 0.1},
            {"dr3_source_id": 4318465066420528000, "dr4_source_id": 4318465066420528002, "angular_distance": 60.0, "magnitude_difference": 0.2},
        ]
    )

    def mock_query(adql, preferred_mirrors=None, timeout=75):
        return "mock_mirror", fake_nb, 0.01

    res = gid.resolve_dr3_to_dr4_neighbourhood(
        [1457486023639239296, 1614731957531452544, 4318465066420528000, 999999999999999999],
        "gaiadr4.dr3_neighbourhood",
        ["mock_mirror"],
        mock_query,
    )
    assert res["counts"]["EXACT_ID_MATCH"] == 1
    assert res["counts"]["REASSIGNED_UNIQUE"] == 1
    assert res["counts"]["AMBIGUOUS_SPLIT"] == 1
    assert res["counts"]["UNMATCHED"] == 1
    assert res["mapping"][1614731957531452544] == 1614731957531452999
    assert 4318465066420528000 not in res["mapping"]
    return {"status": "PASS", "counts": res["counts"]}


def test_datalink_validation_and_atomic_cache() -> dict:
    # 1. HTML maintenance page / truncated XML / empty bytes rejected (never swallow AssertionError!)
    for bad_name, bad_bytes in [
        ("html", b"<!doctype html><html><body>Maintenance until Dec 2</body></html>"),
        ("truncated", b"<?xml version='1.0'?><VOTABLE"),
        ("empty", b""),
    ]:
        rejected = False
        try:
            probe_mod._extract_votable_payloads_from_bytes(bad_bytes)
            if bad_name == "truncated":
                Table.read(io.BytesIO(bad_bytes), format="votable")
        except AssertionError:
            raise
        except Exception:
            rejected = True
        assert rejected, f"Expected rejection for malformed payload: {bad_name}"

    # 1b. Table missing obs_time_tcb or containing all-NaN measurements MUST be rejected!
    bad_no_time = Table(
        {
            "source_id": [1457486023639239296] * 6,
            "transit_id": list(range(6)),
            "centroid_pos_al": [np.nan] * 6,
            "centroid_pos_error_al": [0.0] * 6,
        }
    )
    bad_rejected = False
    try:
        probe_mod.validate_epoch_astrometry_table(bad_no_time, expected_source_id=1457486023639239296)
    except ValueError:
        bad_rejected = True
    assert bad_rejected, "Table missing obs_time_tcb / all-NaN AL was NOT rejected!"

    # 2. DataLink links-manifest VOTable (access_url / service_def) MUST be rejected!
    links_tbl = Table({"ID": ["Gaia DR4 123"], "access_url": ["https://gea.esac.esa.int/data-server/data?ID=123"], "service_def": ["epoch"]})
    try:
        probe_mod.validate_epoch_astrometry_table(links_tbl, expected_source_id=123)
        raise AssertionError("DataLink links manifest was NOT rejected!")
    except ValueError as exc:
        assert "links manifest" in str(exc).lower()

    # 3. Real ESA pre-release VOTable batch slicing + ZIP extraction + atomic cache + tamper check
    xml_path = ROOT / "data/prerelease/gaia-dr4-prerelease-epoch-astrometry_2026-06-26/GAIA_DR4_PRERELEASE_EPOCH_ASTROMETRY_RAW.xml"
    raw_bytes = xml_path.read_bytes()
    zbuf = io.BytesIO()
    with zipfile.ZipFile(zbuf, "w") as zf:
        zf.writestr("EPOCH_ASTROMETRY-batch.xml", raw_bytes)
    payloads = probe_mod._extract_votable_payloads_from_bytes(zbuf.getvalue())
    assert len(payloads) == 1
    gaia4_sid = 1457486023639239296
    sliced = probe_mod._serialize_single_source_votable(payloads[0][1], gaia4_sid)
    stbl = Table.read(io.BytesIO(sliced), format="votable")
    val = probe_mod.validate_epoch_astrometry_table(stbl, expected_source_id=gaia4_sid)
    assert val["n_obs"] > 100

    with tempfile.TemporaryDirectory() as td:
        out_xml = Path(td) / f"dr4_epoch_{gaia4_sid}.xml"
        probe_mod._atomic_write_validated_source_xml(sliced, out_xml, gaia4_sid, val, "test://local", 0.05)
        assert probe_mod.is_validated_epoch_cache(out_xml, gaia4_sid)
        assert not probe_mod.is_validated_epoch_cache(out_xml, 4318465066420528000)
        # Tamper with file -> cache must invalidate!
        out_xml.write_bytes(b"corrupted")
        assert not probe_mod.is_validated_epoch_cache(out_xml, gaia4_sid)

    return {"status": "PASS", "gaia4_validated_n_obs": val["n_obs"]}


def test_companion_level_fail_closed_novelty() -> dict:
    gaia4_sid = 1457486023639239296
    err_res = {"status": "error", "error": "offline"}
    ok_empty_simbad = {"status": "ok", "n_matches": 0, "matches": []}
    ok_empty_exo = {"status": "ok", "n_planets": 0, "planets": []}

    # Case A: Gaia-4b offline -> MUST be KNOWN_CONFIRMED_PLANET via local cache!
    nov_g4_off = skep.evaluate_companion_novelty(
        gaia4_sid, 209.5063, 31.6955, 578.96, err_res, err_res, False, dr3_source_id=gaia4_sid
    )
    assert nov_g4_off["status"] == "KNOWN_CONFIRMED_PLANET", f"Got {nov_g4_off}"
    assert not nov_g4_off["eligible_for_new_planet_discovery"]

    # Case B: Brand-new unknown star offline -> MUST fail closed to PENDING_VERIFICATION!
    nov_unk_off = skep.evaluate_companion_novelty(
        1111111111111111111, 10.0, 10.0, 700.0, err_res, err_res, False
    )
    assert nov_unk_off["status"] == "PENDING_VERIFICATION", f"Got {nov_unk_off}"
    assert not nov_unk_off["eligible_for_new_planet_discovery"]

    # Case C: Known short-period host (TOI-1758, P=20.7d) with distinct 900d outer planet (online) -> ELIGIBLE!
    toi1758_sid = 2232494455385669760
    ok_exo_toi1758 = {
        "status": "ok",
        "n_planets": 1,
        "planets": [{"pl_name": "TOI-1758 b", "hostname": "TOI-1758", "pl_orbper": 20.705}],
    }
    nov_outer = skep.evaluate_companion_novelty(
        toi1758_sid, 354.7416, 75.6852, 900.0, ok_empty_simbad, ok_exo_toi1758, False, dr3_source_id=toi1758_sid
    )
    assert nov_outer["status"] == "DISTINCT_OUTER_COMPANION_ON_KNOWN_HOST", f"Got {nov_outer}"
    assert nov_outer["eligible_for_new_planet_discovery"]

    # Case D: Same host, matching inner period (20.7d) -> KNOWN_CONFIRMED_PLANET
    nov_inner = skep.evaluate_companion_novelty(
        toi1758_sid, 354.7416, 75.6852, 20.5, ok_empty_simbad, ok_exo_toi1758, False, dr3_source_id=toi1758_sid
    )
    assert nov_inner["status"] == "KNOWN_CONFIRMED_PLANET", f"Got {nov_inner}"

    # Case E: Tier evaluator enforces acceleration beat, jackknife, crowding, and CMD twin warning!
    fake_kep = {
        "dark_mass": {"m2_mjup": 3.5, "m2_msun": 3.5 / 1047.5655},
        "period_day": 900.0,
        "astrometry": {"plx_mas": 25.0},
    }
    good_audit = {
        "companion_novelty": nov_outer,
        "scan_geometry": {"scan_geometry_flag": "GOOD_2D_COVERAGE", "frac_blended_obs": 0.0, "frac_multipeak_obs": 0.0},
        "crowding_blends": {"gaia": {"status": "ok", "target_identified": True, "n_total_within_6as": 1, "closest_neighbor_arcsec": None, "target_ipd_frac_multi_peak": 0}},
        "jackknife_5fold": {"n_folds": 5, "m2_msun_min": 0.0031, "m2_msun_max": 0.0037, "period_day_min": 880.0, "period_day_max": 925.0},
        "sed_companion_test": {"verdict": "SUBTELLAR_REGIME_DARK_EXPECTED"},
    }
    t_pass, _ = w1._evaluate_planet_tier(500.0, 200.0, fake_kep, good_audit)
    assert t_pass == "TIER_1_PLANET_CANDIDATE", f"Expected TIER_1, got {t_pass}"

    # NaN numerical outputs MUST NEVER fall through to TIER_1!
    nan_kep = {"dark_mass": {"m2_mjup": float("nan"), "m2_msun": float("nan")}, "period_day": 900.0, "astrometry": {"plx_mas": 25.0}}
    t_nan, _ = w1._evaluate_planet_tier(float("nan"), float("nan"), nan_kep, good_audit)
    assert t_nan == "REJECTED_NONFINITE", f"Expected REJECTED_NONFINITE for NaN fit, got {t_nan}"

    # SIMBAD explicit Pl match MUST route to PENDING_VERIFICATION (not NOVEL)!
    sim_pl = {"status": "ok", "n_matches": 1, "matches": [{"main_id": "TestStar b", "otype": "Pl", "sep_arcsec": 0.5}]}
    nov_sim_pl = skep.evaluate_companion_novelty(
        2222222222222222222, 10.0, 10.0, 700.0, sim_pl, ok_empty_exo, False
    )
    assert nov_sim_pl["status"] == "PENDING_VERIFICATION", f"SIMBAD Pl match was not held: {nov_sim_pl}"

    # Failed DR4 official table ingestion MUST fail closed to PENDING_VERIFICATION!
    nov_no_dr4_off = skep.evaluate_companion_novelty(
        2222222222222222223, 10.0, 10.0, 700.0, ok_empty_simbad, ok_empty_exo, False, dr4_official_ok=False
    )
    assert nov_no_dr4_off["status"] == "PENDING_VERIFICATION", f"Missing DR4 official table was not fail-closed: {nov_no_dr4_off}"

    # Empty DR3 crowding cone MUST NOT pass as vetted!
    empty_crowd_audit = json.loads(json.dumps(good_audit))
    empty_crowd_audit["crowding_blends"]["gaia"] = {"status": "ok", "target_identified": False, "n_total_within_6as": 0}
    t_ec, _ = w1._evaluate_planet_tier(500.0, 200.0, fake_kep, empty_crowd_audit)
    assert t_ec == "PENDING_VERIFICATION", f"Empty DR3 crowding cone passed tier gate: {t_ec}"

    # CMD overluminous twin warning must sideline!
    twin_audit = json.loads(json.dumps(good_audit))
    twin_audit["sed_companion_test"]["verdict"] = "SUBTELLAR_WARNING_CMD_OVERLUMINOUS_TWIN_RISK"
    t_twin, _ = w1._evaluate_planet_tier(500.0, 200.0, fake_kep, twin_audit)
    assert t_twin == "SIDELINED_NEEDS_FOLLOWUP", f"Expected SIDELINED for twin risk, got {t_twin}"

    # Acceleration non-beat must sideline!
    t_acc, _ = w1._evaluate_planet_tier(500.0, 10.0, fake_kep, good_audit)
    assert t_acc == "SIDELINED_NEEDS_FOLLOWUP", f"Expected SIDELINED for weak acc beat, got {t_acc}"

    return {"status": "PASS", "cases_verified": 11}


def test_audit_hardening_regressions() -> dict:
    """Verify all Astra Dec-1 pre-launch audit fixes (schema, pd.NA, multi-pass, merge, packager, strict replay)."""
    import subprocess

    # 1. Schema mapper MUST NOT fuzzy-map A/B/F Thiele-Innes onto G!
    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        orig_map_path = probe_mod.SCHEMA_MAP_PATH
        orig_diff_path = probe_mod.SCHEMA_DIFF_PATH
        try:
            probe_mod.SCHEMA_MAP_PATH = tdp / "map.json"
            probe_mod.SCHEMA_DIFF_PATH = tdp / "diff.md"
            fake_status = {
                "utc": "2026-12-02T11:00:00+00:00",
                "live_dr4_mirrors": ["mock_m"],
                "mirrors": {
                    "mock_m": {
                        "tables": ["gaiadr4.gaia_source", "gaiadr4.nss_two_body_orbit"],
                    }
                },
                "key_table_columns": {
                    "gaiadr4.gaia_source": [
                        "source_id", "ra", "dec", "parallax", "parallax_error",
                        "parallax_over_error", "phot_g_mean_mag", "bp_rp",
                    ],
                    "gaiadr4.nss_two_body_orbit": [
                        "source_id", "period", "eccentricity", "g_thiele_innes", "significance",
                    ],
                },
            }
            diff = probe_mod.build_schema_diff_and_update_map(fake_status)
            assert not diff["schema_ok"], f"Schema mapper falsely approved missing A/B/F Thiele-Innes! {diff}"
            smap_written = json.loads(probe_mod.SCHEMA_MAP_PATH.read_text(encoding="utf-8"))
            orb_cols = smap_written["columns"]["nss_two_body_orbit"]
            assert orb_cols["a_thiele_innes"] != "g_thiele_innes", "Fuzzy write corrupted a_thiele_innes -> g_thiele_innes!"
        finally:
            probe_mod.SCHEMA_MAP_PATH = orig_map_path
            probe_mod.SCHEMA_DIFF_PATH = orig_diff_path

    # 2. Ranker handles nullable pd.NA cleanly AND period bounds never invert!
    df_na = pd.DataFrame(
        {
            "source_id": pd.Series([1457486023639239296], dtype="Int64"),
            "parallax": pd.Series([20.0], dtype="Float64"),
            "phot_g_mean_mag": pd.Series([11.0], dtype="Float64"),
            "bp_rp": pd.Series([pd.NA], dtype="Float64"),
            "period": pd.Series([500.0], dtype="Float64"),
            "eccentricity": pd.Series([0.1], dtype="Float64"),
            "a_thiele_innes": pd.Series([0.2], dtype="Float64"),
            "b_thiele_innes": pd.Series([0.1], dtype="Float64"),
            "f_thiele_innes": pd.Series([-0.1], dtype="Float64"),
            "g_thiele_innes": pd.Series([0.2], dtype="Float64"),
            "significance": pd.Series([12.0], dtype="Float64"),
        }
    )
    scored_na = ranker.score_dr4_orbital_table(df_na)
    assert len(scored_na) == 1 and np.isfinite(scored_na["m2_dark_mjup"].iloc[0])
    for pg in (3.0, 5.0, 500.0, 40000.0, float("nan")):
        lo, hi = w1._compute_fit_period_bounds(pg)
        assert np.isfinite(lo) and np.isfinite(hi) and lo < hi, f"Invalid bounds for {pg}: ({lo}, {hi})"

    # 3. Multi-orbit labels on one star are unique & Pass 2 skip uses immutable input task_key!
    used_lbls: set[str] = set()
    l1 = w1._make_candidate_label("W1", "1A_PLANET", 123456789012345678, "FULL_2BODY", 100.0, used_lbls)
    l2 = w1._make_candidate_label("W1", "1A_PLANET", 123456789012345678, "FULL_2BODY", 180.0, used_lbls)
    assert l1 != l2, f"Two orbits on one star collided on label {l1}"
    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        tk_100 = w1._make_task_key("1A_PLANET", "FULL_2BODY", 123456789012345678, 100.0)
        tk_180 = w1._make_task_key("1A_PLANET", "FULL_2BODY", 123456789012345678, 180.0)
        (tdp / "wave1_live_results_20261202_110001_1.json").write_text(
            json.dumps(
                {
                    "funnel": {"datalink_terminal_missing_sids": [999999999999999111]},
                    "results": [
                        {"task_key": tk_100, "source_id": 123456789012345678, "tier": "REJECTED", "keplerian": {"period_day": 120.0}},
                        {"task_key": tk_180, "source_id": 123456789012345678, "tier": "REJECTED", "keplerian": {"period_day": 120.0}},
                    ],
                }
            ),
            encoding="utf-8",
        )
        ck, ms, lp, la = w1._load_previously_audited_keys(tdp)
        assert w1._is_row_previously_audited(123456789012345678, 100.0, ck, ms, lp, la, "1A_PLANET", "FULL_2BODY")
        assert w1._is_row_previously_audited(123456789012345678, 180.0, ck, ms, lp, la, "1A_PLANET", "FULL_2BODY")
        assert not w1._is_row_previously_audited(123456789012345678, 135.0, ck, ms, lp, la, "1A_PLANET", "FULL_2BODY")
        assert not w1._is_row_previously_audited(123456789012345678, None, ck, ms, lp, la, "1A_PLANET", "ACCEL_DIRECT")
        assert w1._is_row_previously_audited(999999999999999111, 400.0, ck, ms, lp, la, "1A_PLANET", "FULL_2BODY")

    # 4. DR3->DR4 many-to-one merge quarantine & QUERY_ERROR separation
    merge_nb = pd.DataFrame(
        [
            {"dr3_source_id": 111111111111111111, "dr4_source_id": 555555555555555555, "angular_distance": 10.0, "magnitude_difference": 0.05},
            {"dr3_source_id": 222222222222222222, "dr4_source_id": 555555555555555555, "angular_distance": 12.0, "magnitude_difference": 0.04},
        ]
    )
    mres = gid.resolve_dr3_to_dr4_neighbourhood(
        [111111111111111111, 222222222222222222], "gaiadr4.dr3_neighbourhood", ["mock"], lambda *a, **k: ("mock", merge_nb, 0.01)
    )
    assert mres["counts"]["AMBIGUOUS_MERGE"] == 2 and len(mres["mapping"]) == 0

    # 5. Packager guards: nonexistent manifest raises FileNotFoundError; live discovery without labels raises ValueError; confirmation keeps Host b
    nonexist_err = False
    try:
        pkg.load_tier1_records(manifest_path=Path("/tmp/does_not_exist_999999.json"), claim_mode="candidate")
    except FileNotFoundError:
        nonexist_err = True
    assert nonexist_err, "Nonexistent --manifest did not raise FileNotFoundError!"

    disc_guard = False
    try:
        pkg.load_tier1_records(include_demo=False, manifest_path=None, labels=None, claim_mode="discovery")
    except ValueError:
        disc_guard = True
    assert disc_guard, "Live discovery packaging allowed without explicit manifest & labels!"

    conf_rec = {
        "source_id": 1457486023639239296,
        "skeptic_audit": {
            "exoplanet_archive": {"planets": [{"hostname": "Gaia-4", "pl_name": "Gaia-4 b"}]},
            "companion_novelty": {"matched_prior": [{"hostname": "Gaia-4", "pl_name": "Gaia-4 b"}], "host_other_companions": []},
            "simbad": {"matches": []},
        },
    }
    assert pkg.resolve_official_planet_name(conf_rec, claim_mode="confirmation") == "Gaia-4 b"

    # 6. Strict replay.py fails on missing XML and tampered SHA256 (even under python -O!)
    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        fake_rec = {"label": "TEST_ONE", "source_id": 1457486023639239296, "m1_msun": 0.644, "keplerian": {"period_day": 579.0, "dark_mass": {"m2_mjup": 10.9}}}
        z_no_xml = pub.create_reproducibility_zip(
            tdp,
            [{"bytes": json.dumps(fake_rec).encode("utf-8"), "arcname": "data/TEST_ONE/record.json"}],
            expected_labels=["TEST_ONE"],
            strict=True,
        )
        ex_dir = tdp / "ex_no_xml"
        with zipfile.ZipFile(z_no_xml, "r") as zf:
            zf.extractall(ex_dir)
        proc = subprocess.run([sys.executable, "-O", "replay.py"], cwd=ex_dir, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        assert proc.returncode != 0, f"replay.py falsely passed with 0 XMLs! Output:\n{proc.stdout}"

        # Tamper SHA test: modify record.json after extraction
        (ex_dir / "data/TEST_ONE/record.json").write_text('{"tampered": true}\n', encoding="utf-8")
        proc_t = subprocess.run([sys.executable, "-O", "replay.py"], cwd=ex_dir, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        assert proc_t.returncode != 0 and "SHA-256 mismatch" in proc_t.stdout, f"replay.py failed to catch SHA tamper! Output:\n{proc_t.stdout}"

    # 7. RVData.from_bjd_csv rejects invalid unit!
    with tempfile.TemporaryDirectory() as td:
        bad_csv = Path(td) / "rv.csv"
        bad_csv.write_text("bjd,rv,e_rv\n2458000.0,10.0,1.0\n", encoding="utf-8")
        unit_rejected = False
        try:
            jfit.RVData.from_bjd_csv(bad_csv, unit="cm/s")
        except ValueError:
            unit_rejected = True
        assert unit_rejected, "RVData.from_bjd_csv silently accepted unsupported unit 'cm/s'!"

    return {"status": "PASS", "regressions_verified": 7}


def test_live_network_rehearsal() -> dict:
    """Verify partner-first PyVO TAP probing (Gaia@AIP + ARI on gaiadr3) + NASA + SIMBAD live."""
    dr3_probe = probe_mod.discover_dr4_mirror(schema_name="gaiadr3")
    live_dr3 = [k for k, v in dr3_probe.items() if v.get("canary_ok")]
    assert len(live_dr3) >= 1, f"No live Gaia DR3 TAP mirror passed canary: {dr3_probe}"

    # Verify Gaia-4b lookup on live NASA Exoplanet Archive + CfA SIMBAD
    exo_live = skep.check_exoplanet_archive_novelty(209.5063, 31.6955, radius_arcsec=10.0)
    assert exo_live["status"] == "ok" and exo_live["n_planets"] >= 1, f"NASA live check failed: {exo_live}"
    sim_live = skep.check_simbad_novelty(209.5063, 31.6955, radius_arcsec=10.0)
    assert sim_live["status"] == "ok" and sim_live["n_matches"] >= 1, f"SIMBAD live check failed: {sim_live}"

    # Verify exact DR2->DR3 neighbourhood query works on live partner mirror (rehearses DR3->DR4 mapper!)
    nb_res = gid.resolve_dr3_to_dr4_neighbourhood(
        [1457486023639239296, 1614731957531452544],
        "gaiadr3.dr2_neighbourhood",
        live_dr3,
        am.query_gaia_sync_df_with_failover,
        old_id_col="dr2_source_id",
        new_id_col="dr3_source_id",
    )
    assert nb_res["counts"]["EXACT_ID_MATCH"] + nb_res["counts"]["REASSIGNED_UNIQUE"] >= 1, f"Live neighbourhood check failed: {nb_res}"
    return {
        "status": "PASS",
        "live_dr3_mirrors_with_canary": live_dr3,
        "nasa_gaia4_planets": exo_live["n_planets"],
        "simbad_gaia4_matches": sim_live["n_matches"],
        "dr2_neighbourhood_rehearsal": nb_res.get("counts"),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify all P0 launch-blocker repairs")
    parser.add_argument("--live-network", action="store_true", help="Also run live network TAP/NASA/SIMBAD rehearsal")
    args = parser.parse_args()

    report = {
        "test_exact_64bit_ids": test_exact_64bit_ids(),
        "test_dr3_neighbourhood_mapper": test_dr3_neighbourhood_mapper(),
        "test_datalink_validation_and_atomic_cache": test_datalink_validation_and_atomic_cache(),
        "test_companion_level_fail_closed_novelty": test_companion_level_fail_closed_novelty(),
        "test_audit_hardening_regressions": test_audit_hardening_regressions(),
    }
    if args.live_network:
        report["test_live_network_rehearsal"] = test_live_network_rehearsal()

    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
