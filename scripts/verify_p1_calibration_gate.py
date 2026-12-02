"""P1 Scientific Calibration, 4-Instrument Gaia-4b Joint Fit, and Offline Replay Gate.

Verifies:
  1. All 9 non-benchmark stars in ESA's official DR4 pre-release epoch astrometry XML
     (measuring empirical null/background behavior without cherry-picking one quiet star).
  2. Synthetic injection-recovery & adversarial false-positive tests on real ESA scan cadences:
       - 0 MJ null
       - 1 MJ & 3 MJ at 2 AU (20 pc) and 5 MJ at 2.5 AU (50 pc)
       - Unclosed 15-yr quadratic drift (must fail dChi2_vs_acc >= 25 gate)
       - CMD-overluminous equal-mass binary (must fail SED twin-risk gate)
  3. Real 44-RV 4-instrument Gaia-4b joint astrometry + RV fit vs published 10.70 +/- 0.32 M_Jup
     (including linear-trend Delta-BIC check).
  4. Multi-companion Wilma registry + Packager ZIP + clean-directory offline `replay.py` test.
"""

from __future__ import annotations

import os

for _bv in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_bv, "1")

import json
import subprocess
import sys
import tempfile
import zipfile
from dataclasses import replace
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
from astropy.table import Table

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
sys.path.insert(0, str(ROOT / "scripts"))

import astrometric_orbit_engine as eng
import joint_astro_rv_fitter as jfit
import publish_release_kit as pub
import stage1_to_stage2_packager as pkg
import wave1_full_sweep as w1
import wave1_launch_sweep as probe_mod
import wave1_skeptic as skep

XML_PATH = ROOT / "data/prerelease/gaia-dr4-prerelease-epoch-astrometry_2026-06-26/GAIA_DR4_PRERELEASE_EPOCH_ASTROMETRY_RAW.xml"
GAIA4_RV_CSV = ROOT / "data/prerelease/Gaia4b_GummiHARPSN_HPF2026.csv"
BENCH_IDS = {4318465066420528000, 1457486023639239296, 3937211745905473024}


def run_all_non_benchmark_audit(df: Any) -> list[dict[str, Any]]:
    """Fit single-star, acceleration, and Keplerian models on ALL 9 non-benchmark pre-release stars."""
    sids = sorted(int(x) for x in df["source_id"].unique() if int(x) not in BENCH_IDS)
    rows = []
    for sid in sids:
        ed = eng.load_source_from_gaiasupdate(df, sid)
        ss = eng.fit_single_star(ed)
        acc = eng.fit_acceleration(ed)
        kep = eng.fit_keplerian_orbit(ed, m1_msun=1.0, p_min_day=40.0, p_max_day=3000.0)
        dchi2 = float(ss["chi2"] - kep["chi2"])
        dchi2_acc = float(acc["chi2"] - kep["chi2"])
        rows.append(
            {
                "source_id": sid,
                "n_transits": ss["n_transits"],
                "single_red_chi2": round(ss["red_chi2"], 3),
                "acc_red_chi2": round(acc["red_chi2"], 3),
                "kep_red_chi2": round(kep["red_chi2"], 3),
                "delta_chi2": round(dchi2, 2),
                "delta_chi2_vs_acc": round(dchi2_acc, 2),
                "period_day": round(kep["period_day"], 1),
                "m2_mjup": round(kep["dark_mass"]["m2_mjup"], 2),
                "m2_mjup_err": kep["uncertainties"]["m2_mjup_err"],
                "passes_dchi2_and_acc_gate": bool(dchi2 > 100.0 and dchi2_acc >= 25.0 and kep["dark_mass"]["m2_mjup"] <= 20.0),
            }
        )
    return rows


def run_injections_and_adversarial_tests(df: Any) -> dict[str, Any]:
    """Run synthetic planet injections + unclosed drift + twin-binary checks on real ESA scan geometry."""
    ref = eng.load_source_from_gaiasupdate(df, 4181040337841125632)
    plx_orig = eng.fit_single_star(ref)["params"]["plx_mas"]

    cases: dict[str, Any] = {}
    for label, dist_pc, a_au, mass_mj in [
        ("null_0mj_20pc", 20.0, 2.0, 0.0),
        ("planet_1mj_2au_20pc", 20.0, 2.0, 1.0),
        ("planet_3mj_2au_20pc", 20.0, 2.0, 3.0),
        ("planet_5mj_2p5au_50pc", 50.0, 2.5, 5.0),
    ]:
        plx_target = 1000.0 / dist_pc
        baseline = ref.w_al + (plx_target - plx_orig) * ref.f_plx
        if mass_mj > 0:
            m2_sun = mass_mj / eng.MSUN_TO_MJUP
            period_d = 365.25 * np.sqrt((a_au**3) / (1.0 + m2_sun))
            amp_mas = plx_target * a_au * m2_sun / (1.0 + m2_sun)
            phase = 2.0 * np.pi * ref.t_day / period_d + 0.4
            motion = amp_mas * (np.cos(phase) * ref.cos_psi + 0.5 * np.sin(phase) * ref.sin_psi)
        else:
            period_d = None
            motion = np.zeros_like(baseline)

        ed_inj = replace(ref, w_al=baseline + motion)
        ss = eng.fit_single_star(ed_inj)
        acc = eng.fit_acceleration(ed_inj)
        kep = eng.fit_keplerian_orbit(ed_inj, m1_msun=1.0, m1_err_msun=0.04, p_min_day=40.0, p_max_day=3000.0)
        dchi2 = float(ss["chi2"] - kep["chi2"])
        dchi2_acc = float(acc["chi2"] - kep["chi2"])
        cases[label] = {
            "injected_mass_mj": mass_mj,
            "injected_period_d": round(float(period_d), 2) if period_d else None,
            "recovered_period_d": round(kep["period_day"], 2),
            "period_err_d": kep["uncertainties"]["period_day_err"],
            "recovered_mass_mj": round(kep["dark_mass"]["m2_mjup"], 2),
            "mass_err_mj": kep["uncertainties"]["m2_mjup_err"],
            "delta_chi2": round(dchi2, 1),
            "delta_chi2_vs_acc": round(dchi2_acc, 1),
            "clears_signal_gate": bool(dchi2 > 100.0 and dchi2_acc >= 25.0),
        }

    # Adversarial 1: Unclosed pure quadratic drift (simulates very long-period binary trend!)
    drift_al = 0.5 * (0.20 * (ref.t_yr**2) * ref.sin_psi - 0.15 * (ref.t_yr**2) * ref.cos_psi)
    ed_drift = replace(ref, w_al=ref.w_al + drift_al)
    ss_d = eng.fit_single_star(ed_drift)
    acc_d = eng.fit_acceleration(ed_drift)
    kep_d = eng.fit_keplerian_orbit(ed_drift, m1_msun=1.0, p_min_day=40.0, p_max_day=3000.0)
    cases["adversarial_pure_quadratic_drift"] = {
        "delta_chi2_vs_single": round(float(ss_d["chi2"] - kep_d["chi2"]), 1),
        "delta_chi2_vs_acc": round(float(acc_d["chi2"] - kep_d["chi2"]), 1),
        "blocked_by_acc_gate": bool((acc_d["chi2"] - kep_d["chi2"]) < 25.0),
    }

    # Adversarial 2: Unresolved equal-mass solar twin (0.75 mag overluminous above MS ridge at BP-RP=0.82)
    sed_twin = skep.evaluate_luminous_companion_sed(1.0, 0.004, g_mag=7.0, plx_mas=25.0, bp_rp=0.82)
    cases["adversarial_equal_mass_twin_sed"] = {
        "cmd_overluminosity_mag": sed_twin["cmd_overluminosity_mag"],
        "verdict": sed_twin["verdict"],
        "flagged_twin_risk": sed_twin["verdict"] == "SUBTELLAR_WARNING_CMD_OVERLUMINOUS_TWIN_RISK",
    }

    assert not cases["null_0mj_20pc"]["clears_signal_gate"], "Null control cleared signal gate!"
    assert cases["planet_1mj_2au_20pc"]["clears_signal_gate"], "1 MJ 20 pc injection missed!"
    assert cases["planet_3mj_2au_20pc"]["clears_signal_gate"], "3 MJ 20 pc injection missed!"
    assert cases["planet_5mj_2p5au_50pc"]["clears_signal_gate"], "5 MJ 50 pc injection missed!"
    assert cases["adversarial_pure_quadratic_drift"]["blocked_by_acc_gate"], "Pure quadratic drift bypassed acc gate!"
    assert cases["adversarial_equal_mass_twin_sed"]["flagged_twin_risk"], "Equal-mass twin bypassed SED check!"
    return cases


def run_gaia4_real_4inst_joint_gate(df: Any) -> dict[str, Any]:
    """Verify 4-instrument real RV + DR4 epoch astrometry joint recovery of Gaia-4b."""
    ed = eng.load_source_from_gaiasupdate(df, 1457486023639239296)
    rv = jfit.RVData.from_bjd_csv(GAIA4_RV_CSV, unit="m/s")
    res_no_trend = jfit.fit_joint_astrometry_rv(ed, rv, m1_msun=0.644, m1_err_msun=0.02, p_min_day=40, p_max_day=3000, include_trend=False)
    res_trend = jfit.fit_joint_astrometry_rv(ed, rv, m1_msun=0.644, m1_err_msun=0.02, p_min_day=40, p_max_day=3000, include_trend=True)

    m2 = res_no_trend["dark_mass"]["m2_mjup"]
    m2_err = res_no_trend["uncertainties"]["m2_mjup_err"]
    # Published joint analysis (Kanodia+ 2026): 10.70 +/- 0.32 M_Jup
    z_score = abs(m2 - 10.70) / np.hypot(m2_err, 0.32)
    assert z_score < 2.0, f"Gaia-4b joint mass {m2:.2f} +/- {m2_err:.2f} deviates from 10.70 +/- 0.32 (z={z_score:.2f})"
    return {
        "status": "PASS",
        "published_m2_mjup": "10.70 +/- 0.32",
        "recovered_m2_mjup": f"{m2:.2f} +/- {m2_err:.2f}",
        "z_vs_published": round(float(z_score), 3),
        "period_day": f"{res_no_trend['period_day']:.2f} +/- {res_no_trend['uncertainties']['period_day_err']:.2f}",
        "ecc": f"{res_no_trend['ecc']:.3f} +/- {res_no_trend['uncertainties']['ecc_err']:.3f}",
        "inc_deg": f"{res_no_trend['inc_deg']:.2f} +/- {res_no_trend['uncertainties']['inc_deg_err']:.2f}",
        "instrument_gammas_kms": res_no_trend["instrument_gammas_kms"],
        "instrument_jitter_ms": res_no_trend["instrument_jitter_ms"],
        "bic_no_trend": round(res_no_trend["bic_total"], 2),
        "bic_with_trend": round(res_trend["bic_total"], 2),
        "trend_preferred": bool(res_trend["bic_total"] < res_no_trend["bic_total"] - 6.0),
    }


def run_packager_and_offline_replay_gate(df: Any) -> dict[str, Any]:
    """Verify companion-keyed Wilma registry, unique ZIP paths, and clean-dir offline replay.py."""
    gaia4_sid = 1457486023639239296
    ed = eng.load_source_from_gaiasupdate(df, gaia4_sid)
    kep = eng.fit_keplerian_orbit(ed, m1_msun=0.644, m1_err_msun=0.02, p_min_day=40, p_max_day=3000)

    # 1. Test companion-keyed Wilma registry gives TWO distinct nicknames to 2 planets on same star!
    test_reg: dict[str, Any] = {"planets": {}, "used_nicknames": [], "used_photos": [], "planet_batches_count": 0}
    rec_b = {"source_id": gaia4_sid, "delta_chi2": 1733.9, "keplerian": kep, "skeptic_audit": {"companion_novelty": {"host_other_companions": []}}}
    rec_c = {"source_id": gaia4_sid, "delta_chi2": 900.0, "keplerian": {**kep, "period_day": 1950.0, "period_yr": 5.34}, "skeptic_audit": {"companion_novelty": {"host_other_companions": [{"pl_name": "Gaia-4 b", "hostname": "Gaia-4"}]}}}
    hz = {"in_optimistic_hz": False, "t_eq_k": 210.0}
    n1, _ = pkg.assign_wilma_nickname(rec_b, hz, 240.0, test_reg)
    n2, _ = pkg.assign_wilma_nickname(rec_c, hz, 240.0, test_reg)
    assert n1 != n2 and len(test_reg["planets"]) == 2, f"Companion-keyed registry collision: {n1}, {n2}"
    assert pkg.resolve_official_planet_name(rec_c) == "Gaia-4 c"

    # 2. Build a real reproducibility ZIP with sliced single-source BINARY2 XML + record.json and run replay.py offline!
    sliced_xml = probe_mod._serialize_single_source_votable(XML_PATH.read_bytes(), gaia4_sid)

    with tempfile.TemporaryDirectory() as td:
        tdir = Path(td)
        cdir = tdir / "REPLAY_GAIA4_CTRL"
        cdir.mkdir()
        xml_p = cdir / f"dr4_epoch_{gaia4_sid}.xml"
        xml_p.write_bytes(sliced_xml)
        rec_payload = {
            "source_id": gaia4_sid,
            "label": "REPLAY_GAIA4_CTRL",
            "m1_msun": 0.644,
            "keplerian": {k: v for k, v in kep.items() if k not in ("resid_mas", "orb_al_mas")},
        }
        rec_p = cdir / "record.json"
        rec_p.write_text(json.dumps(rec_payload, indent=2), encoding="utf-8")

        out_dir = tdir / "bundle_out"
        out_dir.mkdir()
        zpath = pub.create_reproducibility_zip(
            out_dir,
            [
                {"src": str(rec_p), "arcname": "data/REPLAY_GAIA4_CTRL/record.json"},
                {"src": str(xml_p), "arcname": f"data/REPLAY_GAIA4_CTRL/{xml_p.name}"},
            ],
            include_code=True,
        )
        extract_dir = tdir / "extracted"
        with zipfile.ZipFile(zpath, "r") as zf:
            names = zf.namelist()
            zf.extractall(extract_dir)
        assert "replay.py" in names and "requirements.txt" in names and "SHA256_MANIFEST.json" in names
        assert "data/REPLAY_GAIA4_CTRL/record.json" in names

        proc = subprocess.run(
            [str(ROOT / ".venv/bin/python"), str(extract_dir / "replay.py")],
            cwd=str(extract_dir),
            capture_output=True,
            text=True,
            timeout=60,
            check=False,
        )
        assert proc.returncode == 0, f"Offline replay.py failed:\n{proc.stdout}\n{proc.stderr}"

    return {
        "status": "PASS",
        "two_companions_same_star_nicknames": [n1, n2],
        "resolved_next_letter": pkg.resolve_official_planet_name(rec_c),
        "zip_entries": len(names),
        "offline_replay_stdout": proc.stdout.strip().splitlines()[-1],
    }


def main() -> None:
    df = Table.read(XML_PATH, format="votable").to_pandas()
    report = {
        "utc": datetime.now(timezone.utc).isoformat(),
        "non_benchmark_9_stars": run_all_non_benchmark_audit(df),
        "injections_and_adversarial": run_injections_and_adversarial_tests(df),
        "gaia4_4inst_joint_rehearsal": run_gaia4_real_4inst_joint_gate(df),
        "packager_and_offline_replay": run_packager_and_offline_replay_gate(df),
    }
    out = ROOT / "logs/p1_calibration_gate.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))
    print(f"\nSaved P1 calibration gate report -> {out}")


if __name__ == "__main__":
    main()
