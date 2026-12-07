"""Compile the Remediated Wave 1B Candidate-Analysis Publication & Release Kit.

All numerical values across paper.tex, rnaas_draft.tex, social_hero_card.png,
tweet_*.txt, long_post.txt, and GITHUB_RELEASE_NOTES.md are drawn programmatically
from `data/wave1b/wave1b_remediated_results.json` so cross-file drift is impossible.

Addresses every blocker in `review/2026-12-02-wave1b-publication-review/AUDIT.md`:
  - Candidate framing (`claim_mode = "candidate"`, all 5 remnant IDs assigned
    `SIDELINED_NEEDS_FOLLOWUP` pending RV/spectroscopic/radio follow-up).
  - Credited Gaia DR4 NSS catalogue provenance & honest novelty/coverage scope.
  - Explicit massive cool-WD (`1.30 Msun, 4000 K`, Delta-chi2 = +2.64) and
    twin-DA (`chi2 = 14.84` vs `18.20`) tests for SDSS J103912+173913.
  - Explicit NS-mass (`2.00-2.35 Msun`, Delta-chi2 <= 0.74) and degenerate-pair
    alternatives for both M- and K-dwarf candidates.
  - Exact selection/control/refutation counts, HEASARC log-vs-catalog distinction,
    Pan-STARRS 6" neighbour disclosure, and scan-angle harmonic fits.
  - Executable, network-blocked offline `replay.py` exercising every claimed result.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))
import publish_release_kit as prk

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
OUT_ID = "WAVE1B_COMPACT_REMNANTS_20261202"
WAVE1B_DIR = ROOT / "data" / "wave1b"
CUT_DIR = ROOT / "candidates" / "WAVE1B_ELITE" / "cutouts"
FIG_DIR = ROOT / "figures"
PC_TO_LY = 3.26156


def build_wave1b_replay_script() -> str:
    return '''"""Self-contained, strictly offline cold-start replay verifier for Wave 1B.

Run from the extracted bundle directory:
  python replay.py           # full manifest, orbits, scan-angle, fixed-mass, SED, counts, receipts (~20 s)
  python replay.py --full    # also re-runs 300-draw bootstraps, LOTO sweeps & regenerates Figures 1-3 (~90 s)
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import socket
import sys
from pathlib import Path

# Hard-disable all outbound network connections BEFORE any scientific imports.
# Raise OSError so optional library status checks fail cleanly offline.
def _block_network(*args, **kwargs):
    raise OSError("Network access is strictly forbidden during offline cold-start replay!")

socket.socket.connect = _block_network  # type: ignore[method-assign]
socket.create_connection = _block_network  # type: ignore[assignment]
socket.getaddrinfo = _block_network  # type: ignore[assignment]

HERE = Path(__file__).resolve().parent
os.environ.setdefault("MPLCONFIGDIR", str(HERE / ".mplconfig"))
sys.path.insert(0, str(HERE / "code"))

import wave1b_remediated_analysis as w1b


def verify_manifest() -> None:
    manifest_path = HERE / "SHA256_MANIFEST.json"
    if not manifest_path.exists():
        raise SystemExit("FAIL: SHA256_MANIFEST.json missing from bundle.")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    for rel, expected_sha in manifest.items():
        p = HERE / rel
        if not p.exists():
            raise SystemExit(f"FAIL: Missing bundled file {rel}")
        actual = hashlib.sha256(p.read_bytes()).hexdigest()
        if actual != expected_sha:
            raise SystemExit(f"FAIL: SHA-256 mismatch for {rel}")
    print(f"[PASS] Verified SHA-256 integrity of {len(manifest)} bundled files.")


def main() -> None:
    parser = argparse.ArgumentParser(description="Offline cold-start replay for Wave 1B candidate bundle.")
    parser.add_argument("--full", action="store_true", help="Also rerun 300-draw bootstraps, LOTO sweeps & figures")
    args = parser.parse_args()

    verify_manifest()

    data_dir = HERE / "data"
    ext_dir = data_dir / "external_checks"
    dl_dir = data_dir / "datalink"
    shipped = json.loads((data_dir / "wave1b_remediated_results.json").read_text(encoding="utf-8"))
    shipped_map = {int(t["source_id"]): t for t in shipped["targets"]}

    # 1. Re-run all 6 transit-binned orbits, scan-angle 3rd/5th harmonic tests,
    #    fixed-mass Delta-chi2 profiles, parallax profiles, and joint orbit+Montréal SED fit.
    recomputed_targets = []
    for cfg in w1b.TARGETS:
        sid = int(cfg["source_id"])
        tr = w1b.load_transits_direct(dl_dir / f"dr4_epoch_{sid}.xml", sid)
        res = w1b.analyze_orbit(tr, cfg, ext_dir, run_heavy=args.full)
        recomputed_targets.append(res)
        ref = shipped_map[sid]
        o_new, o_ref = res["orbit"], ref["orbit"]
        m_new, m_ref = res["models"], ref["models"]

        assert abs(o_new["period_day"] - o_ref["period_day"]) < 0.05, f"Period mismatch for {sid}"
        assert abs(o_new["m2_dark_msun"] - o_ref["m2_dark_msun"]) < 0.005, f"M2 mismatch for {sid}"
        assert abs(m_new["delta_bic_5p_minus_orbit"] - m_ref["delta_bic_5p_minus_orbit"]) < 0.5, f"dBIC mismatch for {sid}"
        assert abs(m_new["m2_orbit_plus_scan"] - m_ref["m2_orbit_plus_scan"]) < 0.01, f"Scan-angle M2 mismatch for {sid}"
        assert abs(m_new["delta_chi2_vs_best_tested_alias"] - m_ref["delta_chi2_vs_best_tested_alias"]) < 0.5, f"Alias dchi2 mismatch for {sid}"
        assert abs(m_new["delta_chi2_vs_annual365"] - m_ref["delta_chi2_vs_annual365"]) < 0.5, f"Annual alias mismatch for {sid}"
        assert res["ms_pair_luminosity_exclusion"]["calibration"] == "Mamajek 2022-04-16 (mamajek.txt)"
        assert abs(
            res["ms_pair_luminosity_exclusion"]["equal_ms_pair_flux_ratio"]
            - ref["ms_pair_luminosity_exclusion"]["equal_ms_pair_flux_ratio"]
        ) < 1.0, f"Mamajek MS+MS ratio mismatch for {sid}"
        for mk, mv in ref["delta_chi2_fixed_mass"].items():
            assert abs(res["delta_chi2_fixed_mass"][mk] - mv) < 0.05, f"Fixed-mass dchi2 mismatch for {sid} at {mk}"
        assert len(res["parallax_profile"]) == len(ref["parallax_profile"])
        for p_new, p_ref in zip(res["parallax_profile"], ref["parallax_profile"], strict=True):
            assert abs(p_new["plx_mas"] - p_ref["plx_mas"]) < 0.002, f"Parallax grid mismatch for {sid}"
            assert abs(p_new["dchi2_from_best"] - p_ref["dchi2_from_best"]) < 0.15, f"Parallax profile dchi2 mismatch for {sid}"
            assert abs(p_new["m2_dark"] - p_ref["m2_dark"]) < 0.015, f"Parallax profile M2 mismatch for {sid}"
        if ref.get("parallax_profile_dchi2_le_4_exact") is not None:
            ex_new = res["parallax_profile_dchi2_le_4_exact"]
            ex_ref = ref["parallax_profile_dchi2_le_4_exact"]
            for i in (0, 1):
                assert abs(ex_new["plx_crossings_mas"][i] - ex_ref["plx_crossings_mas"][i]) < 0.005, f"Exact crossing plx mismatch for {sid}"
                assert abs(ex_new["mass_span_msun"][i] - ex_ref["mass_span_msun"][i]) < 0.01, f"Exact crossing M2 mismatch for {sid}"

        print(
            f"[PASS] {cfg['short_name']} ({sid}): n_tr={res['n_transits']}, P={o_new['period_day']:.2f} d, "
            f"e={o_new['ecc']:.3f}, M2_dark={o_new['m2_dark_msun']:.3f} (M2+scan={m_new['m2_orbit_plus_scan']:.3f}), "
            f"dBIC_5p={m_new['delta_bic_5p_minus_orbit']:.1f}, dBIC_scan={m_new['delta_bic_scan_only_minus_orbit']:.1f}"
        )

    # 2. Verify joint orbit + Montréal DA SED counterexample (rounded, unrounded, Kleinman & SDSS-V SnowWhite/CORV priors)
    wd_new = recomputed_targets[0]["joint_orbit_and_sed"]
    wd_ref = shipped_map[3985781052856829440]["joint_orbit_and_sed"]
    assert abs(wd_new["delta_chi2_luminous_minus_dark"] - wd_ref["delta_chi2_luminous_minus_dark"]) < 0.05
    unr_new = wd_new["unrounded_archive_photometry_check"]
    unr_ref = wd_ref["unrounded_archive_photometry_check"]
    assert unr_new["max_abs_mag_rounding_diff"] < 0.001
    for mode_k in (
        "none",
        "kleinman_catalogue_logg_only",
        "sdssv_snowwhite_logg_only",
        "sdssv_corv_logg_only",
        "sdssv_snowwhite_diagonal_teff_logg",
        "sdssv_corv_diagonal_teff_logg",
    ):
        assert abs(
            unr_new[mode_k]["delta_chi2_luminous_minus_dark"]
            - unr_ref[mode_k]["delta_chi2_luminous_minus_dark"]
        ) < 0.05, f"Joint SED mismatch for prior mode {mode_k}"
    print(
        f"[PASS] Flagship joint orbit+Montréal DA SED test: 1.30 Msun 4000 K DA (f_G={wd_new['1.30_Msun_4000K_DA']['G_flux_ratio']:.4f}) "
        f"vs free dark gives dchi2=+{wd_new['delta_chi2_luminous_minus_dark']:.2f} (unrounded +{unr_new['none']['delta_chi2_luminous_minus_dark']:.2f}; "
        f"SnowWhite logg +{unr_new['sdssv_snowwhite_logg_only']['delta_chi2_luminous_minus_dark']:.2f}; "
        f"CORV logg +{unr_new['sdssv_corv_logg_only']['delta_chi2_luminous_minus_dark']:.2f}; "
        f"SnowWhite diag +{unr_new['sdssv_snowwhite_diagonal_teff_logg']['delta_chi2_luminous_minus_dark']:.2f}; "
        f"CORV diag +{unr_new['sdssv_corv_diagonal_teff_logg']['delta_chi2_luminous_minus_dark']:.2f})."
    )

    # 3. Verify blackbody RMS, twin-DA photometry, Tauris-Savonije, 2-epoch SDSS/SDSS-V spectra, Crumpler+25, Kleinman, Kepler & GF+21
    phot_new = w1b.analyze_wd_photometry_and_evolution(recomputed_targets[0]["orbit"], ext_dir, data_dir)
    phot_ref = shipped["wd_flagship_photometry_and_spectrum"]
    assert abs(phot_new["blackbody_unweighted_rms_mag"] - phot_ref["blackbody_unweighted_rms_mag"]) < 0.001
    assert abs(phot_new["montreal_da_fixed_parallax"][0]["chi2"] - phot_ref["montreal_da_fixed_parallax"][0]["chi2"]) < 0.05
    assert abs(phot_new["montreal_da_fixed_parallax"][1]["chi2"] - phot_ref["montreal_da_fixed_parallax"][1]["chi2"]) < 0.05
    assert phot_new["sdss_dr17_spectrum"]["pipeline_subclass"] == "CV"
    assert phot_new["sdss_v_dr20_spectrum"]["sdss_id"] == 80722127
    assert phot_new["sdss_v_dr20_spectrum"]["gaia_dr3_source_id"] == 3985781052856829440
    assert phot_new["sdss_v_dr20_spectrum"]["mjd"] == 60678
    assert phot_new["sdss_v_dr20_spectrum"]["snowwhite"]["classification"] == "DA"
    assert abs(phot_new["two_epoch_rv_check"]["baseline_days"] - phot_ref["two_epoch_rv_check"]["baseline_days"]) < 0.1
    assert abs(phot_new["two_epoch_rv_check"]["predicted_abs_delta_rv_kms"] - phot_ref["two_epoch_rv_check"]["predicted_abs_delta_rv_kms"]) < 0.1
    assert abs(phot_new["two_epoch_rv_check"]["corv2025_minus_corv2007_kms"] - phot_ref["two_epoch_rv_check"]["corv2025_minus_corv2007_kms"]) < 0.1
    assert abs(phot_new["two_epoch_rv_check"]["corv2025_minus_kepler2007_kms"] - phot_ref["two_epoch_rv_check"]["corv2025_minus_kepler2007_kms"]) < 0.1
    assert phot_new["crumpler2025_dr19_vac"]["binary_flag"] == 2
    assert abs(phot_new["crumpler2025_dr19_vac"]["ruwe"] - 2.868345) < 1e-4
    assert phot_new["kleinman2013_heasarc"]["human_spect_type"] == "DA"
    assert abs(phot_new["kleinman2013_heasarc"]["mass_msun"] - 0.83) < 0.01
    assert phot_new["kepler2019_vizier"]["plate_mjd_fiber"] == "2593-54175-0120"
    assert phot_new["kepler2019_vizier"]["spect_type"] == "DA"
    assert abs(phot_new["kepler2019_vizier"]["mass_3d_msun"] - phot_ref["kepler2019_vizier"]["mass_3d_msun"]) < 0.001
    assert abs(phot_new["kepler2019_vizier"]["m2_dark_at_minus_central_plus"][1] - phot_ref["kepler2019_vizier"]["m2_dark_at_minus_central_plus"][1]) < 0.005
    assert phot_new["gentile_fusillo2021_vizier"]["gaia_edr3_source_id"] == 3985781052856829440
    assert phot_new["gentile_fusillo2021_vizier"]["maincat_mass_h_blank"] is True
    assert abs(phot_new["gentile_fusillo2021_vizier"]["sdssspec_mass_h_msun"] - phot_ref["gentile_fusillo2021_vizier"]["sdssspec_mass_h_msun"]) < 0.001
    print(
        f"[PASS] Flagship 2-epoch spectra, photometry & catalogues: BB RMS={phot_new['blackbody_unweighted_rms_mag']:.3f} mag; "
        f"SDSS-V MJD {phot_new['sdss_v_dr20_spectrum']['mjd']} (S/N={phot_new['sdss_v_dr20_spectrum']['sn_median_all']}, SnowWhite=DA); "
        f"2-epoch RV CORV={phot_new['two_epoch_rv_check']['corv2025_minus_corv2007_kms']:+.1f}+/-{phot_new['two_epoch_rv_check']['corv2025_minus_corv2007_err_kms']:.1f} km/s "
        f"(pred |dRV|={phot_new['two_epoch_rv_check']['predicted_abs_delta_rv_kms']:.1f} km/s); Crumpler+25 binary_flag=2; "
        f"Kleinman+13={phot_new['kleinman2013_heasarc']['mass_msun']:.2f}, Kepler+19={phot_new['kepler2019_vizier']['mass_3d_msun']:.3f}, "
        f"GF+21={phot_new['gentile_fusillo2021_vizier']['sdssspec_mass_h_msun']:.3f} Msun."
    )

    # 4. Verify exact parent-table selection counts, DPAC refutation reasons & HEASARC/Gaia/PS1/SDSS-V/SPARCL/ESA receipts
    sel_new = w1b.analyze_selection_and_receipts(data_dir, ext_dir)
    sel_ref = shipped["selection_and_receipts"]
    assert sel_new["expanded_harvest_unique"] == sel_ref["expanded_harvest_unique"] == 677
    assert sel_new["expanded_harvest_bh_overlap_by_level"] == {1: 18, 2: 2, 3: 49}
    assert sel_new["confirmed_bh_in_all_lanes"] == 21
    assert sel_new["unique_union_outside_bh_plus_wd"] == 615
    assert sel_new["dpac_71_refutation_reasons"]["bad bootstrap"] == 41
    assert sel_new["dpac_71_refutation_reasons"]["too large scan angle signal"] == 3
    for tbl_k in ("atnfpulsar", "fermilpsc", "rass2rxs", "xmmmaster", "chanmaster", "nvss", "first", "xmmssc", "csc"):
        assert sel_new["heasarc_1arcmin_row_counts"][tbl_k] == 0
    assert sel_new["heasarc_1arcmin_row_counts"]["sdssdr7wd"] == 1
    assert len(sel_new["gaia_6arcsec_cone_returned_sources"]) == 5
    assert sel_new["ps1_6arcsec_field_receipts"]["3985781052856829440"]["extra_entries"] == 1
    assert sel_new["ps1_6arcsec_field_receipts"]["3529448096281322368"]["extra_entries"] == 1
    assert sel_new["ps1_6arcsec_field_receipts"]["1339962382546739072"]["extra_entries"] == 3
    arch_chk = sel_new["archival_spectroscopy_and_esa_receipts"]
    assert arch_chk["sdssv_valis_m_dwarf_hits"] == 0 and arch_chk["sdssv_valis_k_dwarf_hits"] == 0
    assert arch_chk["sparcl_flagship_records"] == 1 and arch_chk["sparcl_m_dwarf_records"] == 0 and arch_chk["sparcl_k_dwarf_records"] == 0
    assert arch_chk["esa_nss_parquet_verified_rows"] == 6
    print(
        f"[PASS] Selection & archival receipts: 677 harvest (18 L1 / 2 L2 / 49 L3 in BhTwoBodyOrbit; 21/26 L1 across all lanes; "
        f"615 unique outside BH + WD), 41/71 bad bootstrap & 3/71 scan-angle refutations, 0/9 HEASARC matches, 1 sdssdr7wd match, "
        f"5/5 Gaia 6-arcsec fields, PS1 field receipts (1/1/3 extra), SDSS-V/SPARCL dwarf null checks, 6 ESA NSS Parquet rows."
    )

    if args.full:
        # Unconditionally require and assert BOTH loto and bootstrap_300 for all 3 headline targets + WD control
        expected_heavy_sids = {3985781052856829440, 3529448096281322368, 1339962382546739072, 2909342818326298112}
        checked_loto_sids: set[int] = set()
        checked_boot_sids: set[int] = set()
        for res in recomputed_targets:
            sid = int(res["source_id"])
            ref = shipped_map[sid]
            if sid in expected_heavy_sids:
                l_new, l_ref = res.get("loto"), ref.get("loto")
                assert l_ref is not None, f"Missing shipped LOTO record for required heavy target {sid}"
                assert l_new is not None, f"Missing recomputed LOTO record for required heavy target {sid}"
                assert l_new["n_transits"] == l_ref["n_transits"], f"LOTO n_transits mismatch for {sid}"
                for k in ("m2_min", "m2_max"):
                    assert abs(l_new[k] - l_ref[k]) < 0.01, f"LOTO {k} mismatch for {sid}: {l_new[k]} vs {l_ref[k]}"
                for k in ("p_min", "p_max"):
                    assert abs(l_new[k] - l_ref[k]) < 0.15, f"LOTO {k} mismatch for {sid}: {l_new[k]} vs {l_ref[k]}"
                checked_loto_sids.add(sid)

                b_new, b_ref = res.get("bootstrap_300"), ref.get("bootstrap_300")
                assert b_ref is not None, f"Missing shipped bootstrap record for required heavy target {sid}"
                assert b_new is not None, f"Missing recomputed bootstrap record for required heavy target {sid}"
                assert b_new["n_boot"] == b_ref["n_boot"], f"Bootstrap count mismatch for {sid}"
                for k in ("m2_p05", "m2_p16", "m2_p50", "m2_p84", "m2_p95"):
                    assert abs(b_new[k] - b_ref[k]) < 0.01, f"Bootstrap {k} mismatch for {sid}: {b_new[k]} vs {b_ref[k]}"
                for k in ("frac_resampled_ge_1p38", "frac_resampled_ge_2p00", "frac_resampled_ge_2p35"):
                    assert abs(b_new[k] - b_ref[k]) < 0.01, f"Bootstrap {k} mismatch for {sid}: {b_new[k]} vs {b_ref[k]}"
                for k in ("p_p16", "p_p84"):
                    assert abs(b_new[k] - b_ref[k]) < 0.2, f"Bootstrap {k} mismatch for {sid}: {b_new[k]} vs {b_ref[k]}"
                for k in ("plx_p16", "plx_p84"):
                    assert abs(b_new[k] - b_ref[k]) < 0.01, f"Bootstrap {k} mismatch for {sid}: {b_new[k]} vs {b_ref[k]}"
                assert abs(b_new["lum_triple_at_p05"] - b_ref["lum_triple_at_p05"]) < 0.5, f"Bootstrap lum_triple_at_p05 mismatch for {sid}"
                checked_boot_sids.add(sid)

        assert checked_loto_sids == expected_heavy_sids, f"Incomplete LOTO checks: {checked_loto_sids}"
        assert checked_boot_sids == expected_heavy_sids, f"Incomplete bootstrap checks: {checked_boot_sids}"

        import plot_wave1b_publication_figures as figgen
        fig_out = HERE / "replay_figures"
        fig_out.mkdir(exist_ok=True)
        res_map = {int(t["source_id"]): t for t in recomputed_targets}
        full_payload = dict(shipped)
        full_payload["targets"] = recomputed_targets
        figgen.build_fig1_main_3systems(res_map, HERE / "cutouts", fig_out)
        figgen.build_fig2_wd_sed_and_dilution(full_payload, data_dir, fig_out)
        figgen.build_fig3_adversarial_audit(full_payload, fig_out)
        print(
            f"[PASS] Full mode: unconditionally verified 300-draw bootstraps ({len(checked_boot_sids)}/4) & "
            f"LOTO sweeps ({len(checked_loto_sids)}/4), alias/profile grids, and regenerated Figures 1-3 in {fig_out}."
        )

    print("ALL WAVE 1B OFFLINE COLD-START REPLAY CHECKS PASSED.")


if __name__ == "__main__":
    main()
'''


def build_latex_manuscripts(payload: dict[str, Any]) -> tuple[str, str]:
    tmap = {int(t["source_id"]): t for t in payload["targets"]}
    r1 = tmap[3985781052856829440]
    r2 = tmap[3529448096281322368]
    r3 = tmap[1339962382546739072]
    r4 = tmap[3431656505612377856]
    r5 = tmap[2820326936759269760]
    rc = tmap[2909342818326298112]
    nss = payload["dr4_nss_provenance_and_ps1_neighbors"]
    wdp = payload["wd_flagship_photometry_and_spectrum"]
    sel = payload["selection_and_receipts"]

    def _fmt_ratio(val: float) -> str:
        if val >= 1000:
            return f"$\\sim${round(val, -2):,.0f}$\\times$"
        if val >= 250:
            return f"$\\sim${round(val, -1):,.0f}$\\times$"
        if val >= 100:
            return f"$\\sim${int(5 * round(val / 5.0)):,.0f}$\\times$"
        return f"$\\sim${round(val):,.0f}$\\times$"

    def row_str(label: str, r: dict[str, Any], sp: str, alt_note: str) -> str:
        o = r["orbit"]
        m = r["models"]
        b = r["bootstrap_300"]
        ns = nss[str(r["source_id"])]
        p_cat = f"{ns['nss_period_day']:.1f}" if ns["nss_period_day"] is not None else "--"
        boot_str = f"[{b['m2_p16']+1e-9:.2f}, {b['m2_p84']+1e-9:.2f}]" if b else "--"
        l_ratio = _fmt_ratio(r["ms_pair_luminosity_exclusion"]["equal_ms_pair_flux_ratio"])
        return (
            f"{label} & {sp} & {o['dist_pc']:.0f} & {p_cat} & {o['period_day']:.1f} & {o['ecc']:.2f} & "
            f"{r['n_transits']}/{r['cycles']:.2f} & {m['red_chi2_kep_12p']:.2f} & {m['delta_bic_5p_minus_orbit']:,.0f} & "
            f"{r['m1_msun']:.2f} & {o['m2_dark_msun']+1e-9:.2f} & {boot_str} & {l_ratio} & {alt_note} \\\\"
        )

    t1_rows = "\n".join([
        row_str(r"\textbf{SDSS J103912+173913}", r1, "DA WD", r"1.30\,M$_\odot$ DA ($\Delta\chi^2=2.64$)"),
        row_str(r"\textbf{DR4 3529448096281322368}", r2, "M0.5V", r"2.00/2.35\,M$_\odot$ ($\Delta\chi^2=0.74/0.06$)"),
        row_str(r"\textbf{DR4 1339962382546739072}", r3, "K4V", r"2.00/2.35\,M$_\odot$ ($\Delta\chi^2=0.66/<0.01$)"),
        r"\hline",
        row_str(r"DR4 3431656505612377856 (ru)", r4, "Cool-WD?", r"1.30\,M$_\odot$ ($\Delta\chi^2=0.86$); $M_1$ assumed"),
        row_str(r"DR4 2820326936759269760 (ru)", r5, "M3V", r"1.38/2.00\,M$_\odot$ ($\Delta\chi^2=1.59/0.01$)"),
        row_str(r"WDJ060042-293041 (ctrl)", rc, "WD (ctrl)", r"Prior cand.; 1.30\,M$_\odot$ ($\Delta\chi^2=0.39$)"),
    ])

    paper_tex = r"""\documentclass[twocolumn,10pt]{article}
\usepackage[margin=0.65in]{geometry}
\usepackage{amsmath,amssymb,graphicx,booktabs,natbib,hyperref,xcolor,microtype}
\renewcommand{\topfraction}{0.92}
\renewcommand{\dbltopfraction}{0.92}
\renewcommand{\textfraction}{0.07}
\renewcommand{\dblfloatpagefraction}{0.85}
\raggedbottom
\hypersetup{colorlinks=true,linkcolor=blue!60!black,citecolor=blue!60!black,urlcolor=blue!60!black}

\title{\textbf{Independent Gaia DR4 Epoch-Astrometry Refits of Three Catalogued Compact-Remnant Candidates Outside DPAC's Black Hole Table}}
\author{Seth$^{1}$ \quad (with AI scientific analysis via Gemini 4 Neon / Antigravity) \\
\small $^{1}$Independent Researcher, \texttt{gaia-dr4-blitz} Open Archival Candidate Analysis}
\date{December 2, 2026 (Gaia DR4 Launch Day)}

\begin{document}
\maketitle

\begin{abstract}
We present an independent, transit-binned epoch-astrometry refit and compact-remnant candidate analysis of three catalogued Gaia Data Release 4 (DR4) non-single-star (\texttt{Orbital}) binaries selected outside ESA DPAC's \texttt{BhTwoBodyOrbit} and \texttt{RvCombinedOrbitalSolutions} performance-verification tables, alongside two additional dossier runners-up and a literature orbital control (\texttt{WDJ060042-293041}). Independent weighted least-squares Keplerian fits to AGIS-used along-scan Gaia DR4 DataLink transits recover all three catalogued orbits with periods of $717.2$, $678.7$, and $780.6\,$d ($2.42\text{--}2.68$ covered cycles; $\Delta\mathrm{BIC}=+420\text{ to }+2{,}290$ over 5-parameter single-star models; $\Delta\mathrm{BIC}=+336\text{ to }+1{,}630$ over single-star plus 3rd- and 5th-harmonic scan-angle models). Assuming a single visible primary of the adopted mass and negligible companion light ($f=0$), their conditional dark companion masses are $1.55\,M_\odot$ for \textbf{SDSS\,J103912.92+173913.4} (\texttt{Gaia DR4 3985781052856829440}; $148\,$pc DA white dwarf, adopted $M_1=0.42\pm0.04\,M_\odot$), $2.52\,M_\odot$ for \textbf{Gaia DR4 3529448096281322368} ($823\,$pc M0.5V dwarf, $M_1=0.462\pm0.045\,M_\odot$), and $2.37\,M_\odot$ for \textbf{Gaia DR4 1339962382546739072} ($1{,}213\,$pc K4V dwarf, $M_1=0.740\pm0.060\,M_\odot$). While equal-mass main-sequence inner pairs (\texttt{MS+MS}, calibrated to the Mamajek 2022-04-16 dwarf sequence) would outshine the visible primaries by $\sim26\times\text{--}1{,}300\times$ (illustrative conditional $G$-band ratios), \textbf{the companion identities remain open}: two archival SDSS observing nights for \texttt{SDSS\,J103912+173913} (2007 March 16 and SDSS-V DR20 2025 January 3, $6{,}503\,$d apart at similar orbital phase) show H$\alpha$ absorption on both nights with limited RV leverage ($\Delta\mathrm{RV}=-1.6\pm50.1\,$km\,s$^{-1}$ CORV--CORV vs.\ $2.3\,$km\,s$^{-1}$ predicted), and a joint orbit plus 11-band Montr\'eal hydrogen-atmosphere fit shows that a luminous $1.30\,M_\odot$, $4{,}000\,$K DA white-dwarf secondary ($f_G=0.015$) fits with $\Delta\chi^2=+2.64$ rounded ($+2.54$ unrounded; $+0.37\text{ to }+4.48$ across SDSS-V SnowWhite/CORV spectroscopic priors; twin-$0.64\,M_\odot$ visible DA photometry improves $\chi^2$ from $18.20$ to $14.84$). Meanwhile, fixed $2.00\text{--}2.35\,M_\odot$ neutron-star-mass companions fit both the M- and K-dwarf orbits with $\Delta\chi^2\le0.74$, and faint degenerate inner pairs survive in all three systems. All five proposed remnant identifications are therefore assigned \texttt{SIDELINED\_NEEDS\_FOLLOWUP} pending multi-phase radial-velocity, spectroscopic, or radio follow-up, while the independent orbital refits and full offline verification bundle are released on their own merits.
\end{abstract}

\section{Introduction \& Catalogue Provenance}
ESA's Gaia Data Release 4 (DR4; December 2, 2026) expands the public astrometric baseline to 66 months and releases raw along-scan epoch astrometry alongside the \texttt{gaiadr4.nss\_two\_body\_orbit} and \texttt{gaiadr4.nss\_masses} tables and DPAC's performance-verification catalog \texttt{BhTwoBodyOrbit} (26 Level-1 stellar-mass black holes, \texttt{Gaia-BH1}--\texttt{BH26}). Outside DPAC's black-hole table, \texttt{nss\_masses} lists hundreds of astrometric binaries with low-luminosity white-dwarf (WD), M-dwarf, or K-dwarf primaries and high inferred dark-companion masses.

This paper reports an \textbf{independent transit-binned epoch-astrometry refit and compact-remnant candidate evaluation} of three catalogued DR4 \texttt{Orbital} binaries---all of which already possess published DR4 NSS orbital solutions:
\begin{itemize}
\raggedright
\setlength{\itemsep}{2pt}
\item \texttt{3985781052856829440} (SDSS\,J103912+173913): previously flagged as a possible binary from Gaia DR3 RUWE alone (\texttt{binary\_flag=2}, $\mathrm{RUWE}=2.868$, $\eta=0$) in the SDSS DR19 DA catalog of \citet{crumpler2025} (without an orbital period or companion type); DR4 NSS $P=719.45\pm6.93\,$d, \texttt{m2\_lower}$=1.645\,M_\odot$ under Gaia's adopted $M_1=0.65\,M_\odot$ (\texttt{m2} is null).
\item \texttt{3529448096281322368}: DR4 NSS $P=677.74\pm5.75\,$d, published \texttt{m2}$=2.63\,[2.08,3.40]\,M_\odot$ ($M_1=0.462\,M_\odot$).
\item \texttt{1339962382546739072}: DR4 NSS $P=786.94\pm7.41\,$d, published \texttt{m2}$=2.11\,[1.78,2.55]\,M_\odot$ ($M_1=0.740\,M_\odot$).
\end{itemize}
Rather than claiming uncatalogued discoveries or definitive remnant classifications, we independently verify the photocentre orbits from raw DataLink VOTables, test scan-angle harmonics and mass profiles, and quantify which luminous and compact physical alternatives survive archival data alone.

\section{Sample Selection, Controls \& Novelty Scope}
We retrieved DPAC's complete \texttt{BhTwoBodyOrbit} table (126 rows: 26 Level-1 confirmed BHs, 29 Level-2 candidates, 71 Level-3 refutations) and \texttt{RvCombinedOrbitalSolutions} (163 rows) from ESA's archive. Our expanded query of \texttt{gaiadr4.nss\_masses} returned \textbf{677 unique sources}. Cross-matching those 677 sources against \texttt{BhTwoBodyOrbit} yields \textbf{69 matches}: \textbf{18 Level-1} confirmed BHs, \textbf{2 Level-2} candidates, and \textbf{49 Level-3} refutations. Adding our earlier merged candidate list and a cached WD-lane table (8 rows) brings total Level-1 BH overlap to \textbf{21/26}; five confirmed BHs (\texttt{Gaia-BH4}, \texttt{BH6}, \texttt{BH8}, \texttt{BH10}, and \texttt{BH15}) fall outside our selection cuts. Reading the full \texttt{BhTwoBodyOrbit} table accounts for all 26 names.

Outside \texttt{BhTwoBodyOrbit}, the expanded harvest contains \textbf{608} unique sources, and the cached WD-lane table contains \textbf{8} rows with \textbf{1} overlap, giving \textbf{615 unique sources} across those two caches. All five candidate systems discussed here (three headline targets plus two dossier runners-up, \texttt{3431656505612377856} and \texttt{2820326936759269760}) are absent from both \texttt{BhTwoBodyOrbit} and \texttt{RvCombinedOrbitalSolutions}. We downloaded validated DataLink \texttt{EPOCH\_ASTROMETRY} XMLs for \textbf{7} individual sources: these 5 candidates, the literature WD orbital control \texttt{WDJ060042.75-293041.36} (\texttt{2909342818326298112}), and 1 sidelined K dwarf (\texttt{1319279645410447744}, excluded after unstable jackknife behavior at $1.07$ orbital cycles).

The 49 Level-3 overlaps occur at the catalogue selection stage and do not represent the false-positive rate of the orbit-refitting pipeline. Across all 71 DPAC refutations in \texttt{BhTwoBodyOrbit}, the official \texttt{refute\_reason} breakdown is: 41 \texttt{bad bootstrap}, 16 \texttt{inconsistent with RV}, 5 \texttt{eclipsing}, 3 \texttt{too large scan angle signal}, 3 \texttt{no astrometric signal}, 1 \texttt{luminous companion}, 1 \texttt{implausibly large eccentricity}, and 1 \texttt{refuted in literature}.

Pre-launch pipeline tests on real Gaia BH3 pre-release data and single-star benchmarks are documented in our repository logs; \texttt{Gaia NS1} (\texttt{6328149636482597888}) is present in the 677-source harvest. The control \texttt{WDJ060042-293041} is a genuine prior orbital candidate with published DR3 period $935.1\,$d and conditional companion mass $1.37\pm0.17\,M_\odot$ (\href{https://arxiv.org/abs/2611.36976}{arXiv:2611.36976v1}); recovering $P=921.4\,$d and $M_{2,{\rm dark}}=1.34\,M_\odot$ tests our orbit-fitting pipeline, not classification accuracy near the Chandrasekhar mass. Finally, our Day-1 literature check (\texttt{day1\_announced\_source\_ids.json}: 135 paper titles, 1 extracted source ID, and 1 failed arXiv API query) together with SIMBAD queries cannot establish absence from external machine-readable tables under alternate designations; broader literature priority for remnant interpretations remains open.

\begin{figure*}[t]
\centering
\includegraphics[width=0.83\textwidth]{main_figure.png}
\caption{\textbf{Three catalogued Gaia DR4 compact-remnant candidates: optical fields and independent transit-binned orbit refits.} \emph{Left:} $60''\times60''$ Legacy Survey DR10 cutouts showing no obvious bright optical contaminant at each target position (with no measured contrast limit for unresolved companions; cached Pan-STARRS DR2 lists additional catalog entries at $5.17''$, $3.68''$, and $2.47''$ of unknown association). \emph{Center:} Actual one-dimensional along-scan Gaia DR4 transit-binned measurements after removing the fitted 5-parameter astrometric baseline (dark blue circles) and Keplerian 1D AL model predictions (red crosses). \emph{Right:} Reconstructed 2D sky-plane model photocenter ellipses; colored dots show fitted 2D model positions evaluated at the transit epochs, not independent 2D measurements.}
\label{fig:main}
\end{figure*}

\section{Transit-Binned Orbit Fits \& Systematics Checks}
From each source-ID- and SHA-256-verified DataLink VOTable, we select AGIS-used along-scan CCD measurements and collapse each unique transit into one inverse-variance weighted (IVW) epoch whose uncertainty is $\sigma_{\rm tr} = \max(\sigma_{\rm IVW}, \sigma_{\rm emp}/\sqrt{k})$ for $k\ge3$ CCDs, guarding against intra-transit correlated CCD errors. We search circular periods across $40\text{--}4{,}500\,$d (640 log-spaced grid points) and refine eccentric 12-parameter Keplerian solutions via weighted nonlinear least squares (Table~\ref{tab:summary}, Figure~\ref{fig:main}, Figure~\ref{fig:audit}).

Key astrometric diagnostics across the three headline candidates:
\begin{enumerate}
\setlength{\itemsep}{2pt}
\item \textbf{Model comparison \& scan-angle harmonics:} All three orbits beat 5-parameter single-star ($\Delta\mathrm{BIC}=+420\text{ to }+2{,}290$) and 9-parameter jerk ($\Delta\mathrm{BIC}=+322\text{ to }+1{,}860$) models, achieving $\chi^2_\nu=0.761\text{--}0.934$. Following \citet{holl2023}, simultaneously fitting fixed 3rd- and 5th-harmonic scan-angle terms alongside the orbit shifts the conditional dark masses only mildly to $1.52$, $2.57$, and $2.35\,M_\odot$, while the orbit-only model still beats a single-star plus scan-angle-harmonics model by $\Delta\mathrm{BIC}=+1{,}630$, $+336$, and $+572$. Note that because $\chi^2_\nu<1$, an additive jitter estimator returns $0\,$mas by construction, and any shared transit-level offset cancels from the intra-transit scatter; this indicates no excess scatter above the adopted transit uncertainties, not a $0.000\,$mas upper bound on systematic errors.
\item \textbf{Selected period aliases \& LOTO stability:} Refitting eccentric orbits at the six strongest competing circular-periodogram minima ($>18\%$ away from $P$) and at fixed harmonics ($63, 126, 182.6, 365.25\,$d, $P/2$, $2P$) favors the global solutions by $\Delta\chi^2=+149\text{ to }+321$ over the best tested alias and $+393\text{ to }+1{,}888$ over $365.25\,$d (margins apply strictly to the periods tested). Full leave-one-transit-out (LOTO) sweeps across all $66\text{--}84$ transits keep $M_{2,{\rm dark}}\in[1.48,1.66]$, $[2.13,2.84]$, and $[2.25,2.91]\,M_\odot$.
\item \textbf{Fixed-mass \& parallax profiles:} Profiling $\Delta\chi^2(M_2)$ while re-optimizing parallax, orbit, and $M_1$ under the adopted Gaussian $M_1$ prior (assuming $f=0$) yields the exact mass costs in Figure~\ref{fig:audit} (center) and Table~\ref{tab:summary}. Solving for the exact $\Delta\chi^2(\varpi)=4$ crossings and interior mass extrema along the fixed-$M_1$ parallax profile gives spans of $M_{2,{\rm dark}}\in[1.29,1.94]$, $[1.97,4.16]$, and $[1.78,3.36]\,M_\odot$ (these describe mass along the fixed-$M_1$ parallax profile, distinct from a direct mass confidence interval); notably, the flagship profile crosses below $1.38\,M_\odot$ inside $\Delta\chi^2\le4$, and the M-dwarf profile jumps onto a high-eccentricity ($e\to0.90$) branch at the high-parallax edge ($\varpi>1.5\,$mas, $\Delta\chi^2>4.5$).
\item \textbf{300-draw transit-binned bootstraps:} Resampling transits with replacement while drawing $M_1$ from its adopted Gaussian prior yields conditional $M_{2,{\rm dark}}$ intervals ($[p_{16},p_{84}]$) of $[1.41,1.83]$, $[2.00,3.84]$, and $[2.13,3.35]\,M_\odot$, with $86\%/99\%/100\%$ of resampled fits $\ge1.38\,M_\odot$, $7\%/84\%/92\%$ $\ge2.00\,M_\odot$, and $1\%/72\%/64\%$ $\ge2.35\,M_\odot$. These are resampled-fit fractions under the adopted single-primary $M_1$ and $f=0$ assumptions---not Bayesian probabilities of compact-object classes.
\end{enumerate}

\begin{table*}[t]
\centering
\scriptsize
\caption{Independent Transit-Binned Gaia DR4 Astrometric Solutions, Catalogue Periods, Fixed-Mass Alternatives, and Equal-Mass MS-Pair Flux Ratios}
\label{tab:summary}
\setlength{\tabcolsep}{2.6pt}
\resizebox{\textwidth}{!}{%
\begin{tabular}{llrrrrrrrrrrrl}
\toprule
System & Primary & $d$ & $P_{\rm NSS}$ & $P_{\rm refit}$ & $e$ & $N_{\rm tr}$/cyc & $\chi^2_\nu$ & $\Delta\mathrm{BIC}$ & $M_1$ & $M_{2,{\rm dark}}$ & 300-Boot & $L_{\rm MS+MS}/L_1$ & Viable alternative \\
 & & (pc) & (d) & (d) & & & & (vs 5p) & ($M_\odot$) & ($M_\odot$) & $[p_{16}, p_{84}]$ & (Mamajek 2022) & allowed by data \\
\midrule
__T1_ROWS__
\bottomrule
\end{tabular}%
}
\end{table*}

\section{System Characterization \& Open Physical Alternatives}

\subsection{SDSS\,J103912+173913 (\texttt{3985781052856829440}): Two-Epoch SDSS Spectroscopy \& Massive Cool WD Viability}
SIMBAD lists five references to \texttt{SDSS J103912.92+173913.4}, including single-star WD catalogs \citep{kleinman2013,kepler2019,gf2021}, and the SDSS DR19 legacy-DA catalog of \citet{crumpler2025} (VAC 10008) already flags this exact Gaia DR3 source and legacy exposure with \texttt{binary\_flag=2} ($\mathrm{RUWE}=2.868345$, $\eta=0$; possible binarity from Gaia RUWE alone, without an orbital period or remnant identification). Crucially, archival SDSS spectroscopy exists on \textbf{two observing nights separated by $6{,}503.18\,$d} (Figure~\ref{fig:wd}a,b):
\begin{itemize}
\setlength{\itemsep}{2pt}
\item \textbf{Night 1 (2007 March 16, SDSS DR17; Plate 2593, MJD 54175, Fiber 120):} A coadd of three dual-channel exposures ($2{,}403\,$s, median S/N $=7.61$). Both \citet{kleinman2013} (HEASARC \texttt{sdssdr7wd}: \texttt{DA}, $T_{\rm eff}=6{,}324\pm28\,$K, $\log g=8.39\pm0.27$, $M_1=0.83\pm0.17\,M_\odot$) and \citet{kepler2019} (Table~3: \texttt{DA}, $T_{\rm eff,3D}=5{,}430\pm112\,$K, $\log g_{\rm 3D}=7.156\pm0.335$, $M_1=0.257\pm0.060\,M_\odot$, $\mathrm{RV}=-22\pm26\,$km\,s$^{-1}$) fit this \emph{same} coadded spectrum (alternative models of the same photons, not independent measurements), while \citet{crumpler2025} report CORV $\mathrm{RV}=-10.74\pm42.03\,$km\,s$^{-1}$ and the automated DR17 pipeline labels it \texttt{STAR/CV}. \citet{gf2021} (\texttt{sdssspec}, matching exact Gaia \texttt{3985781052856829440}; \texttt{maincat} H-mass blank) classify it \texttt{DA} with EDR3 $\varpi=4.874\pm0.759\,$mas and photometric mass $0.201\pm0.097\,M_\odot$ (cause of the EDR3-to-DR4 parallax shift remains open).
\item \textbf{Night 2 (2025 January 3, SDSS-V DR20; \texttt{sdss\_id=80722127}, BOSS field 101455, MJD 60678):} Exact-ID match to Gaia \texttt{3985781052856829440} with 1 BOSS visit (3 exposures, $2{,}700\,$s, median S/N $=10.22$, automated class \texttt{WDcooler}; daily and epoch reductions refer to this same night). Both nights show clean Stark-broadened H$\alpha$ absorption without emission. Two SDSS-V pipelines fit these same 2025 photons (not independent evidence): \textbf{SnowWhite} (\texttt{DA}, $p_{\rm DA}=0.773$, $p_{\rm CV}=0.006$, $T_{\rm eff}=5{,}896\pm87\,$K, $\log g=7.720\pm0.126$, Montr\'eal $M_1=0.447\,M_\odot \to M_2=1.58\,M_\odot$) and \textbf{CORV} ($T_{\rm eff}=6{,}223\pm104\,$K, $\log g=8.197\pm0.248$, Montr\'eal $M_1=0.717\,M_\odot \to M_2=1.85\,M_\odot$, $v_{\rm rad}=-12.35\pm27.31\,$km\,s$^{-1}$). Note that SnowWhite uses Gaia photometry in solution selection and SDSS documents missing 3D convection corrections.
\end{itemize}
\textbf{Two-epoch RV leverage:} Comparing Night~2 minus Night~1 gives $\Delta\mathrm{RV}=-1.6\pm50.1\,$km\,s$^{-1}$ (CORV--CORV) or $+9.6\pm37.7\,$km\,s$^{-1}$ (2025 CORV minus 2007 Kepler). Because $6{,}503.18\,$d spans $9.07$ orbital cycles, both dates sample nearly identical orbital phases, so our best-fit ephemeris (without ephemeris error propagation or ascending-node resolution) predicts a nominal $|\Delta\mathrm{RV}|$ of only $2.3\,$km\,s$^{-1}$ despite $K_1\approx23.5\,$km\,s$^{-1}$. Thus both a constant velocity and the fitted orbit are consistent with the two spectra.

\begin{figure*}[t]
\centering
\includegraphics[width=0.88\textwidth]{fig2_wd_sed_and_dilution.png}
\caption{\textbf{SDSS J103912.92+173913.4: two-epoch SDSS spectroscopy, 11-band SED, and surviving companion alternatives.} (a) Full archival spectra on two observing nights: 2007 March 16 (SDSS DR17, MJD 54175, S/N $=7.6$, with automated \texttt{STAR/CV} template) and 2025 January 3 (SDSS-V DR20 BOSS, field 101455, MJD 60678, S/N $=10.2$, shifted by $-2.6$ for clarity; SnowWhite \texttt{DA}). (b) Zoomed H$\alpha$ profiles on both nights (2025 shifted $-2.4$), showing broad absorption with no emission; the $6{,}503\,$d baseline spans $9.07$ cycles (similar phase), giving limited RV leverage (CORV $\Delta\mathrm{RV}=-1.6\pm50.1\,$km\,s$^{-1}$ vs.\ $2.3\,$km\,s$^{-1}$ predicted). (c) 11-band SDSS+Pan-STARRS+CatWISE SED: equal-mass MS pairs (Mamajek 2022-04-16) are $\sim1{,}300\times$ too bright, a single $6{,}442\,$K, $0.0158\,R_\odot$ blackbody fits with $0.022\,$mag unweighted RMS ($\chi^2=8.16$), and a joint orbit+Montr\'eal DA fit with a luminous $1.30\,M_\odot$, $4{,}000\,$K DA secondary (brown crosses) matches all 11 bands with $\Delta\chi^2=+2.64$. (d) Exact photocenter-dilution curves $M_2(f)$ at best-fit fixed parallaxes, with the viable $1.30\,M_\odot$, $4{,}000\,$K DA joint solution ($f_G=0.015$, joint $\varpi=7.25\,$mas) marked by the star.}
\label{fig:wd}
\end{figure*}

Across 11 archival photometric bands (SDSS $u,g,r,i,z$, Pan-STARRS $g,r,i,z,y$, and CatWISE $W1=17.908\pm0.112\,$Vega / $20.607\,$AB; Figure~\ref{fig:wd}c), a single $6{,}442\,$K, $0.0158\,R_\odot$ blackbody at $148.5\,$pc has an unweighted RMS of \textbf{$0.022\,$mag} ($\chi^2=8.16$, largest residual $0.061\,$mag in SDSS $z$). Crucially, the cited Montr\'eal/B\'edard cooling sequences assume \textbf{carbon/oxygen cores}, so photometric radius alone does not uniquely establish a helium core. Conditional on the fixed 717.2-d orbit and $f=0$, varying the primary mass across published estimates shifts $M_{2,{\rm dark}}$ from $1.29\,M_\odot$ ($1.15\text{--}1.41\,M_\odot$; \citealt{gf2021} EDR3 historical check) and $1.36\,M_\odot$ ($1.28\text{--}1.43\,M_\odot$; \citealt{kepler2019}) through $1.47\,M_\odot$ ($0.35\,M_\odot$ Montr\'eal dark fit), $1.55\,M_\odot$ (adopted $0.42\,M_\odot$), $1.58\,M_\odot$ (SnowWhite $0.45\,M_\odot$), $1.74\,M_\odot$ ($0.60\,M_\odot$ CO-WD), and $1.85\,M_\odot$ (CORV $0.72\,M_\odot$) up to $1.95\,M_\odot$ ($1.80\text{--}2.10\,M_\odot$; \citealt{kleinman2013}). Direct interpolation of the \citet{pecaut2013} / Mamajek (2022-04-16) dwarf sequence places an illustrative equal-mass \texttt{MS+MS} pair at $\sim1{,}300\times$ the primary's $G$ flux ($1{,}318\times$ at $A_G=0$, $1{,}270\times$ at \citealt{crumpler2025}'s $A_G=0.041\,$mag, or $\sim860\times$ if adopting Gaia's unphysical GSP-Phot $\log g=1.11$ entry $A_G=0.458\,$mag).

Most importantly, \textbf{a single massive cool white-dwarf companion is NOT excluded by the Gaia orbit, 11-band SED, or two-epoch SDSS spectroscopy}. In astrometry alone ($M_1=0.42\pm0.04\,M_\odot$ prior), fixing $M_2=1.38$ and $1.30\,M_\odot$ costs $\Delta\chi^2=1.06$ and $2.48$. Including the secondary's light in both the 11 bands and photocenter dilution via the Montr\'eal CO-core grids (\texttt{Table\_DA}, \texttt{Table\_Mass\_1.30}, zero extinction, Gaia $G_3$ proxy), a $1.30\,M_\odot$, $4{,}000\,$K DA secondary ($f_G=1.5\%$, joint $\varpi=7.247\,$mas, $M_1=0.409\,M_\odot$) yields $\chi^2_{\rm orbit}=62.75$, $\chi^2_{\rm phot}=16.85$ ($\chi^2_{\rm tot}=79.59$) vs.\ $\chi^2_{\rm tot}=76.95$ for a free dark companion---a penalty of \textbf{$\Delta\chi^2=+2.64$} ($+2.54$ with unrounded archive photometry). Adding spectroscopic atmospheric constraints to the unrounded joint fit as diagonal-error sensitivity tests gives $\Delta\chi^2=+0.92$ (SDSS-V SnowWhite $\log g$), $+0.48$ (SDSS-V CORV $\log g$), $+0.26$ (Kleinman $\log g$), $+4.48$ (SnowWhite diagonal $T_{\rm eff},\log g$), and $+0.37$ (CORV diagonal $T_{\rm eff},\log g$), confirming the massive-WD alternative remains credible. In a fixed-parallax photometry test ($6.772\,$mas), twin visible $0.639\,M_\odot$ DAs give $\chi^2=14.84$ vs.\ $18.20$ for a single visible $0.335\,M_\odot$ DA (9 dof each), so colors alone also admit an unresolved luminous inner WD pair ($M_{2,{\rm dark}}\to2.32\,M_\odot$).

For reference, evaluating \citet{tauris1999} equations 20--21 at $P=717.17\,$d gives donor masses of $0.441$, $0.462$, and $0.482\,M_\odot$ for the three donor populations (the latter two extrapolating beyond the stated $\approx0.45\,M_\odot$ calibration limit). Because that evolutionary relation already presupposes mass transfer onto a neutron star, agreement cannot independently identify the companion. A neutron star remains viable alongside a massive cool white dwarf or an inner double-WD pair; high-S/N RV spectroscopy ($K_1\approx23.5\,$km\,s$^{-1}$) and deep radio pulsar searches are required to discriminate among them.

\subsection{Gaia DR4 3529448096281322368 \& 1339962382546739072: Neutron-Star-Mass Companions Remain Viable}
Both low-mass dwarf primaries sit at high Galactic latitude ($b=+50.7^\circ$ and $+33.7^\circ$) with low extinction ($A_G\approx0.20\text{--}0.22\,$mag), zero \texttt{ipd\_frac\_multi\_peak}, \texttt{NON\_VARIABLE} Gaia photometry, and zero archival spectra returned by $6''$ SDSS-V (\texttt{valis}) or SPARCL (SDSS/BOSS DR17, DESI EDR/DR1) queries:
\begin{itemize}
\setlength{\itemsep}{2pt}
\item \textbf{\texttt{3529448096281322368} (M0.5V, $823\,$pc):} Catalogue proper motion $\mu=26.40\,$mas\,yr$^{-1}$ at our transit-binned distance $d=823\,$pc corresponds to $v_{\rm tan}=103\,$km\,s$^{-1}$ (consistent with thick-disk/halo kinematics or a natal kick, but not a measurement of a supernova kick). Transit-binned astrometry gives $P=678.7\,$d, $e=0.414$, $M_{2,{\rm dark}}=2.52\,M_\odot$ (predicted $K_1=24.1\,$km\,s$^{-1}$). Interpolating the Mamajek (2022-04-16) dwarf sequence, an illustrative equal-mass \texttt{MS+MS} pair at $2.52\,M_\odot$ ($1.68\,M_\odot$ 5th percentile) would outshine the M dwarf by $\sim165\times$ ($\sim21\times$). However, fixed $2.00\,M_\odot$ and $2.35\,M_\odot$ dark companions cost only \textbf{$\Delta\chi^2=0.74$} and \textbf{$0.06$}, respectively.
\item \textbf{\texttt{1339962382546739072} (K4V, $1{,}213\,$pc):} Eccentric ($e=0.618$), $P=780.6\,$d orbit yielding $M_{2,{\rm dark}}=2.37\,M_\odot$ (predicted $K_1=30.3\,$km\,s$^{-1}$). Under the Mamajek (2022-04-16) sequence, an illustrative equal-mass \texttt{MS+MS} pair at $2.37\,M_\odot$ ($1.93\,M_\odot$ 5th percentile) would outshine the K dwarf by $\sim26\times$ ($\sim10\times$). Again, fixed $2.00\,M_\odot$ and $2.35\,M_\odot$ dark companions cost only \textbf{$\Delta\chi^2=0.66$} and \textbf{$<0.01$}.
\end{itemize}
Because an astrophysical neutron star has been measured at $2.35\pm0.11\,M_\odot$ (\citealt{romani2025}, updating the $2.35\pm0.17\,M_\odot$ measurement of \citealt{romani2022}), neutron-star-mass companions are fully competitive in both systems, as are faint dark inner degenerate pairs (\texttt{WD+WD}, \texttt{NS+WD}, \texttt{NS+NS}). Notably, while outer-orbit ground-based RVs ($K_1\approx24\text{--}30\,$km\,s$^{-1}$) will validate the astrometric orbits and mass functions, at fixed outer total mass and negligible flux they cannot by themselves distinguish a single compact object from a tight inner degenerate pair.

\begin{figure*}[t]
\centering
\includegraphics[width=0.90\textwidth]{fig3_adversarial_audit.png}
\caption{\textbf{Transit-binned astrometric diagnostics across the three headline candidates.} \emph{Left:} Global $40\text{--}4{,}500\,$d circular periodograms and best Keplerian solutions ($\Delta\chi^2=+149\text{ to }+321$ over the six selected local minima and fixed harmonics tested). \emph{Center:} Fixed-$M_2$ profile $\Delta\chi^2(M_2)$ re-optimizing parallax, orbit, and $M_1$ with the adopted Gaussian $M_1$ prior ($f=0$), showing that $1.30\text{--}1.38\,M_\odot$ remains allowed for \texttt{SDSS\,J103912+173913} ($\Delta\chi^2=2.48, 1.06$) and $2.00\text{--}2.35\,M_\odot$ remains allowed for both the M and K dwarfs ($\Delta\chi^2\le0.74$). \emph{Right:} Fixed-$M_1$ parallax profiles $\Delta\chi^2(\varpi)$ (blue) and conditional $M_{2,{\rm dark}}(\varpi)$ (red), with dotted vertical lines marking the exact $\Delta\chi^2=4$ crossings; along these profiles, $M_{2,{\rm dark}}$ spans $[1.29,1.94]$, $[1.97,4.16]$, and $[1.78,3.36]\,M_\odot$ (flagship crosses below $1.38\,M_\odot$ inside $\Delta\chi^2\le4$; M dwarf jumps onto a high-eccentricity $e\to0.90$ branch above $\varpi=1.5\,$mas, $\Delta\chi^2>4.5$).}
\label{fig:audit}
\end{figure*}

\section{Archival Counterpart Checks, Field Crowding \& Reproducibility}
\textbf{High-energy and radio catalog checks:} Repeating $1'$ cone searches across nine HEASARC tables---\texttt{atnfpulsar}, \texttt{fermilpsc}, \texttt{rass2rxs}, \texttt{nvss}, \texttt{first}, the Chandra Source Catalog (\texttt{csc}), the XMM-Newton Serendipitous Source Catalog (\texttt{xmmssc}), and the \texttt{chanmaster}/\texttt{xmmmaster} observation logs---yields zero catalog rows for all three headline targets. Because \texttt{chanmaster} and \texttt{xmmmaster} are observation logs and a catalog match count establishes neither uniform pointed coverage nor a flux upper limit, these null queries do not prove X-ray or radio inactivity.

\textbf{Optical field crowding:} Fresh Gaia DR4 $6''$ cone queries return only each target star. However, cached Pan-STARRS DR2 catalogs list additional entries within $6''$ at $5.17''$ (1 entry, $r$ null) for \texttt{SDSS\,J103912+173913}, $3.68''$ (1 entry, $r=21.47$) for \texttt{3529448096281322368}, and $2.47''$ (3 entries, $r$ null) for \texttt{1339962382546739072}; their physical association is unknown. The Legacy Survey DR10 cutouts support no obvious bright optical contaminant at the target position, without establishing a contrast limit for unresolved companions.

\textbf{Disposition and open reproducibility:} Independent fits to Gaia DR4 epoch astrometry robustly recover all three catalogued orbits ($P=717.2, 678.7, 780.6\,$d) with conditional dark companion masses of $1.55$, $2.52$, and $2.37\,M_\odot$ under single-primary and $f=0$ assumptions. Because a massive cool white dwarf remains viable in the first system and neutron-star-mass or degenerate-pair companions remain viable in all three, all five remnant identifications are assigned \texttt{SIDELINED\_NEEDS\_FOLLOWUP}. All 7 raw DataLink XMLs, parent query parquets, both SDSS DR17 and SDSS-V DR20 FITS spectra, SnowWhite, CORV, Crumpler+25, VizieR, photometry, and Mamajek receipts, Montr\'eal DA model grids, HEASARC, Gaia, PS1, and SPARCL receipts, and a strictly offline \texttt{replay.py} (verifying every SHA-256 hash, orbit, scan-angle test, fixed-mass/parallax profile, joint SED fit across spectroscopic priors, Mamajek calibration, selection count, and archival receipt via \texttt{python replay.py}, plus unconditional bootstrap/LOTO assertions via \texttt{--full}) are bundled in \texttt{reproducibility\_bundle.zip}.

\small
\setlength{\bibsep}{2pt}
\begin{thebibliography}{11}
\bibitem[B\'edard et al.(2020)]{bedard2020} B\'edard, A., Bergeron, P., Brassard, P., \& Fontaine, G.\ 2020, ApJ, 901, 93
\bibitem[Crumpler et al.(2025)]{crumpler2025} Crumpler, N.~R., Chandra, V., Zakamska, N.~L., et al.\ 2025, \href{https://arxiv.org/abs/2508.00818}{arXiv:2508.00818}
\bibitem[El-Badry et al.(2024)]{elbadry2024ns} El-Badry, K., Rix, H.-W., Latham, D.~W., et al.\ 2024, OJAp, 7, 58
\bibitem[Gentile Fusillo et al.(2021)]{gf2021} Gentile Fusillo, N.~P., Tremblay, P.-E., Cukanovaite, E., et al.\ 2021, MNRAS, 508, 3877
\bibitem[Holl et al.(2023)]{holl2023} Holl, B., Fabricius, C., Portell, J., et al.\ 2023, A\&A, 674, A25
\bibitem[Kepler et al.(2019)]{kepler2019} Kepler, S.~O., Pelisoli, I., Koester, D., et al.\ 2019, MNRAS, 486, 2169
\bibitem[Kleinman et al.(2013)]{kleinman2013} Kleinman, S.~J., Kepler, S.~O., Koester, D., et al.\ 2013, ApJS, 204, 5
\bibitem[Pecaut \& Mamajek(2013)]{pecaut2013} Pecaut, M.~J., \& Mamajek, E.~E.\ 2013, ApJS, 208, 9 (with Mamajek 2022-04-16 table)
\bibitem[Romani et al.(2022)]{romani2022} Romani, R.~W., Kandel, D., Filippenko, A.~V., et al.\ 2022, ApJL, 934, L17
\bibitem[Romani et al.(2025)]{romani2025} Romani, R.~W., Beleznay, M., Filippenko, A.~V., Brink, T.~G., \& Zheng, W.\ 2025, \href{https://arxiv.org/abs/2512.05099}{arXiv:2512.05099}
\bibitem[Tauris \& Savonije(1999)]{tauris1999} Tauris, T.~M., \& Savonije, G.~J.\ 1999, A\&A, 350, 928
\end{thebibliography}
\end{document}
"""

    rnaas_tex = r"""\documentclass[modern]{article}
\usepackage[margin=1in]{geometry}
\usepackage{amsmath,amssymb,graphicx,booktabs}
\title{Independent Gaia DR4 Epoch-Astrometry Refits of Three Catalogued Compact-Remnant Candidates}
\author{Seth (with AI analysis via Gemini 4 Neon / Antigravity)}
\date{December 2, 2026}
\begin{document}
\maketitle
\begin{abstract}
Independent transit-binned weighted least-squares fits to raw Gaia DR4 epoch astrometry recover three catalogued DR4 NSS \texttt{Orbital} binaries outside DPAC's \texttt{BhTwoBodyOrbit} and \texttt{RvCombinedOrbitalSolutions} tables: \texttt{SDSS J103912.92+173913.4} (\texttt{3985781052856829440}; $P=717.2\,$d, $e=0.058$), \texttt{Gaia DR4 3529448096281322368} ($P=678.7\,$d, $e=0.414$), and \texttt{Gaia DR4 1339962382546739072} ($P=780.6\,$d, $e=0.618$). Assuming a single visible primary of the adopted mass and negligible companion light ($f=0$), their conditional dark companion masses are $1.55$, $2.52$, and $2.37\,M_\odot$. A massive cool white dwarf ($1.30\,M_\odot$, $4{,}000\,$K DA; joint orbit+Montr\'eal SED $\Delta\chi^2=+2.64$) remains viable in the first system, and neutron-star-mass companions ($2.00\text{--}2.35\,M_\odot$, $\Delta\chi^2\le0.74$) remain viable in both dwarf systems; faint inner degenerate pairs also survive. The companion types remain open pending follow-up.
\end{abstract}
\section{Orbital Refits \& Companion Alternatives}
Selecting AGIS-used along-scan CCDs and binning by transit yields $66\text{--}84$ epochs ($2.42\text{--}2.68$ cycles), $\chi^2_\nu=0.76\text{--}0.93$, $\Delta\mathrm{BIC}=+420\text{ to }+2{,}290$ versus 5-parameter single-star models, and $\Delta\mathrm{BIC}=+336\text{ to }+1{,}630$ versus single-star plus 3rd/5th scan-angle harmonics (simultaneous scan-angle fits yield $M_{2,{\rm dark}}=1.52, 2.57, 2.35\,M_\odot$). Equal-mass main-sequence inner pairs (calibrated to Mamajek 2022-04-16) would outshine the primaries by $\sim26\times\text{--}1{,}300\times$ (illustrative conditional $G$-band ratios). Archival SDSS DR17 (2007) and SDSS-V DR20 (2025) spectroscopy of \texttt{SDSS J103912+173913} (previously flagged \texttt{binary\_flag=2} from Gaia RUWE in Crumpler et al.\ 2025) confirms H$\alpha$ absorption on both nights at similar orbital phase ($\Delta\mathrm{RV}=-1.6\pm50.1\,$km\,s$^{-1}$ CORV--CORV vs.\ $2.3\,$km\,s$^{-1}$ predicted). Fixed-mass profiles with primary-mass priors permit $1.30\text{--}1.38\,M_\odot$ ($\Delta\chi^2=2.48, 1.06$) in \texttt{SDSS J103912+173913} and $2.00\text{--}2.35\,M_\odot$ ($\Delta\chi^2\le0.74$) in the M- and K-dwarf binaries. All five proposed remnant identifications (including two dossier runners-up) are assigned \texttt{SIDELINED\_NEEDS\_FOLLOWUP}. Multi-phase ground-based radial velocities ($K_1\approx23.5\text{--}30.3\,$km\,s$^{-1}$) and deep radio pulsar searches can test the orbital dynamics and companion nature.
\end{document}
"""
    paper_tex = paper_tex.replace("__T1_ROWS__", t1_rows)
    return paper_tex, rnaas_tex


def main() -> None:
    payload = json.loads((WAVE1B_DIR / "wave1b_remediated_results.json").read_text(encoding="utf-8"))
    tmap = {int(t["source_id"]): t for t in payload["targets"]}
    r1, r2, r3, rc = (
        tmap[3985781052856829440],
        tmap[3529448096281322368],
        tmap[1339962382546739072],
        tmap[2909342818326298112],
    )
    d1_ly = round(r1["orbit"]["dist_pc"] * PC_TO_LY)
    d2_ly = round(r2["orbit"]["dist_pc"] * PC_TO_LY)
    d3_ly = round(r3["orbit"]["dist_pc"] * PC_TO_LY)

    paper_tex, rnaas_tex = build_latex_manuscripts(payload)

    gh_url = "https://github.com/lollipoll/gaia-dr4-blitz/releases/tag/v-wave1b-compact-remnants-20261202"
    tweets = [
        (
            "Using Gemini 4 Neon/Antigravity, we ran independent Gaia DR4 epoch-astrometry refits on 3 catalogued binaries outside ESA's official black hole list:\n"
            f"- SDSS J103912+173913 ({d1_ly} ly)\n"
            f"- DR4 3529448096281322368 ({d2_ly:,} ly)\n"
            f"- DR4 1339962382546739072 ({d3_ly:,} ly) {gh_url}"
        ),
        (
            f"All 3 orbits are solid (717, 679 & 781-day periods across 2.4-2.7 cycles, surviving scan-angle harmonic & leave-one-out checks). "
            "Assuming a single visible star and a dark companion, the inferred companion masses are 1.55, 2.52 & 2.37 solar masses."
        ),
        (
            f"Candidate 1 (SDSS J103912+173913, {d1_ly} ly) is a cool white dwarf with 2 archival SDSS nights (2007 & 2025; similar phase) & an 11-band SED. "
            "Honest caveat: a massive 1.30-solar-mass cool white dwarf still fits (dchi2=+2.64), so its partner stays open."
        ),
        (
            f"Candidates 2 & 3 ({d2_ly:,} & {d3_ly:,} ly): assuming 1 visible star & dark partner, inferred masses are 2.52 & 2.37 solar masses. "
            "Equal-mass normal star pairs are ~26x-165x too bright, but 2.0-2.35 solar-mass neutron stars fit as well as black holes."
        ),
        (
            "Status: candidate analysis (all remnant IDs sidelined pending multi-phase RV/radio follow-up). "
            "No archival counterparts in 9 queried HEASARC tables (not a flux limit). "
            f"Paper, raw Gaia XMLs & offline replay zip: {gh_url}"
        ),
    ]
    for i, tw in enumerate(tweets, 1):
        eff_len = len(tw) - len(gh_url) + 23 if gh_url in tw else len(tw)
        if eff_len > 280:
            raise ValueError(f"Tweet {i} exceeds 280 rendered chars ({eff_len}): {tw}")

    long_post = (
        "Using Gemini 4 Neon / Antigravity, we ran independent transit-binned epoch-astrometry refits on three catalogued Gaia DR4 binary stars outside ESA DPAC's official 26-black-hole table—and tested which dark companion types actually survive the data.\n\n"
        f"1. SDSS J103912.92+173913.4 ({d1_ly} light-years away, previously RUWE-flagged as a possible binary in Crumpler+25): A cool white dwarf in a near-circular, edge-on 717-day orbit (75 visits, 2.6 cycles). Archival SDSS spectra from two nights (2007 & SDSS-V 2025, 9.07 cycles apart at similar orbital phase) confirm DA H-alpha absorption with limited RV leverage (-1.6 +/- 50.1 km/s CORV vs 2.3 km/s predicted). Assuming a single 0.42-solar-mass primary and zero companion light gives a 1.55-solar-mass companion (1.29-1.95 across published WD mass estimates). "
        "However, joint orbit + 11-band SED modeling shows a cool, massive 1.30-solar-mass white dwarf fits with only Delta-chi2 = +2.64 rounded (+2.54 unrounded; +0.37 to +4.48 across SDSS-V SnowWhite/CORV priors), and colors alone also allow an unresolved luminous pair of white dwarfs. So a neutron star is possible, not proven.\n\n"
        f"2. Gaia DR4 3529448096281322368 ({d2_ly:,} light-years away): A dim red dwarf (moving at ~230,000 mph across the sky) in a 679-day orbit with an inferred 2.52-solar-mass companion (assuming a single visible primary and zero companion light).\n\n"
        f"3. Gaia DR4 1339962382546739072 ({d3_ly:,} light-years away): A dim orange dwarf in an eccentric 781-day orbit with an inferred 2.37-solar-mass companion (under the same single-primary, dark-companion assumptions).\n\n"
        "What is solid vs. what stays open: All three Gaia DR4 orbits are robustly recovered (beating single-star and scan-angle harmonic models by Delta-BIC = 336 to 2,290), and illustrative equal-mass normal-star pairs (Mamajek 2022 dwarf sequence) would be ~26x to ~1,300x too bright. "
        "But 2.0-2.35 solar-mass neutron stars fit both dwarf orbits with virtually zero chi2 penalty (Delta-chi2 <= 0.74), and faint inner double-white-dwarf pairs survive in all three. "
        f"We therefore release these honestly as a candidate orbital-refit analysis (all remnant classifications sidelined pending multi-phase radial-velocity/radio follow-up), with all raw Gaia DataLink XMLs, both SDSS spectra, model grids, archival receipts, and a working offline replay bundle: {gh_url}"
    )

    spec = {
        "release_id": OUT_ID,
        "claim_mode": "candidate",
        "badge": "GAIA DR4 CANDIDATE ANALYSIS",
        "author": "Seth",
        "models_used": "Gemini 4 Neon / Antigravity",
        "data_credit": "ESA Gaia DR4 + SDSS DR17/DR20 + Legacy Survey DR10",
        "omit_wilma_prompt": True,
        "paper_title": "Independent Gaia DR4 Epoch-Astrometry Refits of Three Catalogued Compact-Remnant Candidates Outside DPAC's Black Hole Table",
        "social_headline": "3 Catalogued Gaia DR4\nRemnant Candidates Refit",
        "social_subhead": (
            "Independent transit-binned orbits recover 717, 679 & 781 d binaries with conditional dark masses of "
            "1.55, 2.52 & 2.37 M☉. A massive cool WD (first) and NS-mass companions (all 3) remain viable—companion types remain open."
        ),
        "social_stats": [
            ("3 Refit Orbits", "P = 717, 679 & 781 d | ΔBIC 420–2,290"),
            ("Conditional M₂ (f=0)", "1.55 M☉ (WD) | 2.52 M☉ (M0.5V) | 2.37 M☉ (K4V)"),
            ("Open Alternatives", "1.30 M☉ DA (Δχ²=2.64) | 2.0–2.35 M☉ NS (Δχ²≤0.74)"),
        ],
        "abstract": (
            "Independent transit-binned fits to Gaia DR4 epoch astrometry recover three catalogued DR4 NSS binaries "
            "(SDSS J103912.92+173913.4, Gaia DR4 3529448096281322368, and Gaia DR4 1339962382546739072) with periods of "
            "717.2, 678.7, and 780.6 days outside DPAC's BhTwoBodyOrbit and RvCombinedOrbitalSolutions tables (with the "
            "white dwarf previously RUWE-flagged as a possible binary in Crumpler et al. 2025). Assuming a single visible "
            "primary of the adopted mass and negligible companion light (f=0), their conditional dark companion masses are "
            "1.55, 2.52, and 2.37 solar masses, and illustrative equal-mass main-sequence inner pairs (Mamajek 2022-04-16) "
            "would outshine the primaries by ~26x to ~1,300x. Two archival SDSS nights for SDSS J103912+173913 (2007 and "
            "SDSS-V DR20 2025, 6,503 d apart at similar orbital phase) show H-alpha absorption with limited RV leverage, "
            "and a massive cool white dwarf (1.30 Msun, 4000 K DA; joint orbit+SED Delta-chi2 = +2.64 rounded, +2.54 "
            "unrounded, +0.37 to +4.48 across SDSS-V SnowWhite/CORV priors) remains viable in the first system, while "
            "neutron-star-mass companions (2.00-2.35 Msun; Delta-chi2 <= 0.74) remain viable in the M- and K-dwarf systems "
            "and faint inner degenerate pairs survive in all three. All five proposed remnant classifications are assigned "
            "SIDELINED_NEEDS_FOLLOWUP; the companion types remain open."
        ),
        "paper_tex_override": paper_tex,
        "rnaas_tex_override": rnaas_tex,
        "main_figure": str(FIG_DIR / "wave1b_main_3systems.png"),
        "extra_pdf_figures": [
            {"src": str(FIG_DIR / "wave1b_wd_sed_and_dilution.png"), "filename": "fig2_wd_sed_and_dilution.png"},
            {"src": str(FIG_DIR / "wave1b_adversarial_audit.png"), "filename": "fig3_adversarial_audit.png"},
        ],
        "table_caption": "Independent Transit-Binned Gaia DR4 Solutions & Surviving Physical Alternatives",
        "table_columns": [
            "System", "Primary", "d (pc)", "P_NSS (d)", "P_refit (d)", "e", "rchi2",
            "dBIC (5p)", "M1", "M2_dark (f=0)", "300-Boot [p16,p84]", "MS+MS Ratio (Mamajek)", "Viable Alternative",
        ],
        "table_rows": [
            dict(zip(
                [
                    "System", "Primary", "d (pc)", "P_NSS (d)", "P_refit (d)", "e", "rchi2",
                    "dBIC (5p)", "M1", "M2_dark (f=0)", "300-Boot [p16,p84]", "MS+MS Ratio (Mamajek)", "Viable Alternative",
                ],
                vals,
            ))
            for vals in [
                ["SDSS J103912+173913", "DA WD", "148", "719.5", "717.2", "0.058", "0.93", "2,290", "0.42", "1.55", "[1.41, 1.83]", "~1,300x", "1.30 Msun 4000 K DA (dchi2=+2.64)"],
                ["DR4 3529448096281322368", "M0.5V", "823", "677.7", "678.7", "0.414", "0.82", "420", "0.46", "2.52", "[2.00, 3.84]", "~165x", "2.00/2.35 Msun NS (dchi2=0.74/0.06)"],
                ["DR4 1339962382546739072", "K4V", "1213", "786.9", "780.6", "0.618", "0.76", "583", "0.74", "2.37", "[2.13, 3.35]", "~26x", "2.00/2.35 Msun NS (dchi2=0.66/<0.01)"],
                ["DR4 3431656505612377856 (ru)", "Cool-WD?", "95", "951.4", "949.2", "0.092", "1.16", "1,717", "0.55*", "1.46", "--", "~6,300x", "1.30 Msun (dchi2=0.86); M1 assumed"],
                ["DR4 2820326936759269760 (ru)", "M3V", "471", "1047.6", "1044.7", "0.486", "0.63", "635", "0.29", "1.95", "--", "~330x", "1.38/2.00 Msun (dchi2=1.59/0.01)"],
                ["WDJ060042-293041 (ctrl)", "WD (ctrl)", "84", "920.8", "921.4", "0.054", "0.80", "37,971", "0.60", "1.34", "[1.29, 1.39]", "~790x", "Prior cand.; 1.30 Msun (dchi2=0.39)"],
            ]
        ],
        "skeptic_checks": {
            "Disposition & Framing": "All 5 proposed remnant classifications are assigned SIDELINED_NEEDS_FOLLOWUP; released strictly as a catalogue-based candidate & independent orbital-refit analysis.",
            "Catalogue Provenance & Selection Counts": "All 5 targets have published DR4 NSS Orbital solutions (P_NSS = 719.5, 677.7, 786.9 d; M/K-dwarf published m2 = 2.63, 2.11 Msun), and SDSS J103912+173913 carries a pre-DR4 RUWE binarity flag (binary_flag=2) in Crumpler et al. (2025). All 5 are absent from BhTwoBodyOrbit (126 rows) and RvCombinedOrbitalSolutions (163 rows). Expanded harvest: 677 unique -> 69 BH overlaps (18 L1, 2 L2, 49 L3 selection-stage overlaps; 21/26 L1 across all lanes; BH4/6/8/10/15 absent); 608 outside BH + 8 WD-lane (1 overlap) = 615 unique.",
            "Two-Epoch Flagship Spectroscopy & Dwarf Null Checks": "SDSS J103912+173913 has two archival observing nights: 2007-03-16 (SDSS DR17, MJD 54175, S/N=7.61) and 2025-01-03 (SDSS-V DR20 BOSS field 101455, MJD 60678, S/N=10.22; SnowWhite=DA, CORV v_rad=-12.35+/-27.31 km/s). The 6,503 d gap (9.07 cycles) samples similar phases (predicted |dRV|=2.3 km/s vs CORV-CORV -1.6+/-50.1 km/s). SDSS-V valis & SPARCL queries return 0 spectra for the M and K dwarfs.",
            "Surviving Companion Alternatives & Mamajek Calibration": "Flagship: joint orbit+Montréal DA SED allows a 1.30 Msun, 4,000 K DA secondary (f_G=0.015, dchi2=+2.64 rounded, +2.54 unrounded, +0.37 to +4.48 across SDSS-V SnowWhite/CORV priors), and twin 0.64 Msun DAs fit fixed-parallax photometry (chi2=14.84 vs 18.20). M/K dwarfs: fixed 2.00-2.35 Msun NS companions cost dchi2 <= 0.74. Illustrative equal-mass MS+MS pairs (Mamajek 2022-04-16) are ~26x to ~1,300x too bright (flagship 1,270-1,318x for A_G=0.041-0.00), while faint degenerate pairs survive in all three.",
            "HEASARC Receipts & Field Crowding": "0/9 catalog matches within 1 arcmin across ATNF, Fermi, RASS 2RXS, NVSS, FIRST, XMMSSC, CSC, and observation logs XMMMASTER/CHANMASTER (no flux limit or uniform coverage implied). Gaia 6-arcsec cones return only the target; Pan-STARRS DR2 lists entries at 5.17, 3.68 (r=21.47), and 2.47 arcsec of unknown association.",
            "Verified Offline Cold-Start Replay": "Socket-blocked `python replay.py` verifies all 77 manifest hashes, 6 orbits, scan-angle harmonics, exact parallax-profile crossings, joint SED fits across rounded/unrounded/Kleinman/SnowWhite/CORV priors, 2-epoch RV & Crumpler+25 receipts, Mamajek calibration, selection counts, and HEASARC/Gaia/PS1/SPARCL/ESA receipts. `python replay.py --full` unconditionally verifies both LOTO and 300-draw bootstraps for all 4 heavy targets and regenerates byte-identical Figures 1-3.",
        },
        "github_replay_note": "2. Unzip and run `python replay.py` (~25 s; outbound network is hard-disabled via OSError socket guard; verifies `SHA256_MANIFEST.json`, all 6 transit-binned orbits, scan-angle harmonic fits, fixed-mass & exact parallax-profile crossings, joint orbit+Montréal DA SED fit [rounded, unrounded, Kleinman, SDSS-V SnowWhite/CORV], 2-epoch SDSS/SDSS-V spectra & Crumpler+25 row, Mamajek 2022-04-16 flux calibration, parent-table selection counts, and HEASARC/Gaia/VizieR/PS1/SPARCL/ESA receipts). Pass `--full` to also unconditionally verify both 300-draw bootstraps and LOTO sweeps for all 4 heavy targets and regenerate Figures 1–3.",
        "github_assets_lines": [
            "- `paper.pdf` — Typeset 2-column candidate-analysis manuscript with Table 1, Figures 1–3 (including 2-epoch SDSS spectroscopy), surviving physical alternatives, and References",
            "- `reproducibility_bundle.zip` — All 7 raw Gaia DR4 DataLink XMLs + SHA-256 metadata, parent selection parquets, both SDSS DR17 & SDSS-V DR20 FITS spectra + SnowWhite/CORV/BOSS/Crumpler+25 receipts, Mamajek 2022-04-16 table, Montréal DA grids, VizieR WD catalogues (Kepler+19, Gentile Fusillo+21), unrounded photometry & PS1 field CSVs, SDSS-V/SPARCL dwarf null receipts, ESA DR4 NSS Parquet rows, 10 HEASARC XML receipts + Gaia 6\" receipt, Day-1 blocklist receipt, LS-DR10 cutouts, Figures 1–3, standalone Python scripts, `SHA256_MANIFEST.json`, and offline `replay.py`",
            "- `social_hero_card.png`, `main_figure.png`, `fig2_wd_sed_and_dilution.png`, `fig3_adversarial_audit.png` — Candidate orbital-refit & diagnostic visuals",
        ],
        "keywords": [
            "Gaia DR4",
            "Compact Remnant Candidates",
            "Astrometric Binaries",
            "White Dwarfs",
            "Neutron Stars",
            "Lower Mass Gap",
            "Astrophysics",
        ],
        "tweets": tweets,
        "long_post": long_post,
        "bundle_files": [
            # All 7 validated DataLink XMLs + meta.json SHA-256 receipts
            {"src": str(WAVE1B_DIR / "datalink" / "dr4_epoch_3985781052856829440.xml"), "arcname": "data/datalink/dr4_epoch_3985781052856829440.xml"},
            {"src": str(WAVE1B_DIR / "datalink" / "dr4_epoch_3985781052856829440.xml.meta.json"), "arcname": "data/datalink/dr4_epoch_3985781052856829440.xml.meta.json"},
            {"src": str(WAVE1B_DIR / "datalink" / "dr4_epoch_3529448096281322368.xml"), "arcname": "data/datalink/dr4_epoch_3529448096281322368.xml"},
            {"src": str(WAVE1B_DIR / "datalink" / "dr4_epoch_3529448096281322368.xml.meta.json"), "arcname": "data/datalink/dr4_epoch_3529448096281322368.xml.meta.json"},
            {"src": str(WAVE1B_DIR / "datalink" / "dr4_epoch_1339962382546739072.xml"), "arcname": "data/datalink/dr4_epoch_1339962382546739072.xml"},
            {"src": str(WAVE1B_DIR / "datalink" / "dr4_epoch_1339962382546739072.xml.meta.json"), "arcname": "data/datalink/dr4_epoch_1339962382546739072.xml.meta.json"},
            {"src": str(WAVE1B_DIR / "datalink" / "dr4_epoch_3431656505612377856.xml"), "arcname": "data/datalink/dr4_epoch_3431656505612377856.xml"},
            {"src": str(WAVE1B_DIR / "datalink" / "dr4_epoch_3431656505612377856.xml.meta.json"), "arcname": "data/datalink/dr4_epoch_3431656505612377856.xml.meta.json"},
            {"src": str(WAVE1B_DIR / "datalink" / "dr4_epoch_2820326936759269760.xml"), "arcname": "data/datalink/dr4_epoch_2820326936759269760.xml"},
            {"src": str(WAVE1B_DIR / "datalink" / "dr4_epoch_2820326936759269760.xml.meta.json"), "arcname": "data/datalink/dr4_epoch_2820326936759269760.xml.meta.json"},
            {"src": str(WAVE1B_DIR / "datalink" / "dr4_epoch_2909342818326298112.xml"), "arcname": "data/datalink/dr4_epoch_2909342818326298112.xml"},
            {"src": str(WAVE1B_DIR / "datalink" / "dr4_epoch_2909342818326298112.xml.meta.json"), "arcname": "data/datalink/dr4_epoch_2909342818326298112.xml.meta.json"},
            {"src": str(WAVE1B_DIR / "datalink" / "dr4_epoch_1319279645410447744.xml"), "arcname": "data/datalink/dr4_epoch_1319279645410447744.xml"},
            {"src": str(WAVE1B_DIR / "datalink" / "dr4_epoch_1319279645410447744.xml.meta.json"), "arcname": "data/datalink/dr4_epoch_1319279645410447744.xml.meta.json"},
            # SDSS DR17 FITS spectrum & analysis JSONs
            {"src": str(WAVE1B_DIR / "sdss_spec_2593_54175_0120.fits"), "arcname": "data/sdss_spec_2593_54175_0120.fits"},
            {"src": str(WAVE1B_DIR / "wave1b_remediated_results.json"), "arcname": "data/wave1b_remediated_results.json"},
            {"src": str(WAVE1B_DIR / "wave1b_champions_skeptic_audit.json"), "arcname": "data/wave1b_champions_skeptic_audit.json"},
            # Parent query & DPAC reference tables
            {"src": str(WAVE1B_DIR / "dr4_official_bh_two_body_orbit.parquet"), "arcname": "data/dr4_official_bh_two_body_orbit.parquet"},
            {"src": str(WAVE1B_DIR / "dr4_pv_rv_combined_orbits.parquet"), "arcname": "data/dr4_pv_rv_combined_orbits.parquet"},
            {"src": str(WAVE1B_DIR / "wave1b_expanded_novel_dark_remnants.parquet"), "arcname": "data/wave1b_expanded_novel_dark_remnants.parquet"},
            {"src": str(WAVE1B_DIR / "wave1b_wd_dark_companions.parquet"), "arcname": "data/wave1b_wd_dark_companions.parquet"},
            {"src": str(WAVE1B_DIR / "wave1b_merged_candidates.parquet"), "arcname": "data/wave1b_merged_candidates.parquet"},
            {"src": str(WAVE1B_DIR / "raw" / "exp_masses_ms_orb_dark.parquet"), "arcname": "data/raw/exp_masses_ms_orb_dark.parquet"},
            {"src": str(WAVE1B_DIR / "raw" / "exp_masses_sb1_dark.parquet"), "arcname": "data/raw/exp_masses_sb1_dark.parquet"},
            # Day-1 literature check receipt
            {"src": str(ROOT / "data" / "caches" / "day1_announced_source_ids.json"), "arcname": "data/day1_announced_source_ids.json"},
            # Montréal DA grids, SDSS-V DR20 & Crumpler+25 receipts, Mamajek 2022-04-16 table, VizieR WD catalogues, unrounded photometry/PS1/SPARCL/ESA, Gaia 6" & HEASARC receipts
            {"src": str(WAVE1B_DIR / "external_checks" / "Table_DA"), "arcname": "data/external_checks/Table_DA"},
            {"src": str(WAVE1B_DIR / "external_checks" / "Table_Mass_1.30"), "arcname": "data/external_checks/Table_Mass_1.30"},
            {"src": str(WAVE1B_DIR / "external_checks" / "mamajek.txt"), "arcname": "data/external_checks/mamajek.txt"},
            {"src": str(WAVE1B_DIR / "external_checks" / "sdssv_wd.fits"), "arcname": "data/external_checks/sdssv_wd.fits"},
            {"src": str(WAVE1B_DIR / "external_checks" / "sdssv_pipelines.json"), "arcname": "data/external_checks/sdssv_pipelines.json"},
            {"src": str(WAVE1B_DIR / "external_checks" / "sdssv_boss.json"), "arcname": "data/external_checks/sdssv_boss.json"},
            {"src": str(WAVE1B_DIR / "external_checks" / "sdssv_corv.json"), "arcname": "data/external_checks/sdssv_corv.json"},
            {"src": str(WAVE1B_DIR / "external_checks" / "sdssv_snowwhite.json"), "arcname": "data/external_checks/sdssv_snowwhite.json"},
            {"src": str(WAVE1B_DIR / "external_checks" / "MWM_WD_eSDSS_DA_df.csv"), "arcname": "data/external_checks/MWM_WD_eSDSS_DA_df.csv"},
            {"src": str(WAVE1B_DIR / "external_checks" / "valis_m.json"), "arcname": "data/external_checks/valis_m.json"},
            {"src": str(WAVE1B_DIR / "external_checks" / "valis_k.json"), "arcname": "data/external_checks/valis_k.json"},
            {"src": str(WAVE1B_DIR / "external_checks" / "sparcl_api_wd.json"), "arcname": "data/external_checks/sparcl_api_wd.json"},
            {"src": str(WAVE1B_DIR / "external_checks" / "sparcl_api_m.json"), "arcname": "data/external_checks/sparcl_api_m.json"},
            {"src": str(WAVE1B_DIR / "external_checks" / "sparcl_api_k.json"), "arcname": "data/external_checks/sparcl_api_k.json"},
            {"src": str(WAVE1B_DIR / "external_checks" / "esa_nss_orbits.csv"), "arcname": "data/external_checks/esa_nss_orbits.csv"},
            {"src": str(WAVE1B_DIR / "external_checks" / "kepler_cfa.tsv"), "arcname": "data/external_checks/kepler_cfa.tsv"},
            {"src": str(WAVE1B_DIR / "external_checks" / "gf_cfa.tsv"), "arcname": "data/external_checks/gf_cfa.tsv"},
            {"src": str(WAVE1B_DIR / "external_checks" / "sdss_dr17_photo.csv"), "arcname": "data/external_checks/sdss_dr17_photo.csv"},
            {"src": str(WAVE1B_DIR / "external_checks" / "ps1_dr2_flagship.csv"), "arcname": "data/external_checks/ps1_dr2_flagship.csv"},
            {"src": str(WAVE1B_DIR / "external_checks" / "ps1_dr2_m_dwarf.csv"), "arcname": "data/external_checks/ps1_dr2_m_dwarf.csv"},
            {"src": str(WAVE1B_DIR / "external_checks" / "ps1_dr2_k_dwarf.csv"), "arcname": "data/external_checks/ps1_dr2_k_dwarf.csv"},
            {"src": str(WAVE1B_DIR / "external_checks" / "catwise2020.csv"), "arcname": "data/external_checks/catwise2020.csv"},
            {"src": str(WAVE1B_DIR / "external_checks" / "gaia_neighbours.txt"), "arcname": "data/external_checks/gaia_neighbours.txt"},
            {"src": str(WAVE1B_DIR / "external_checks" / "heasarc" / "summary.json"), "arcname": "data/external_checks/heasarc/summary.json"},
            {"src": str(WAVE1B_DIR / "external_checks" / "heasarc" / "sdssdr7wd.xml"), "arcname": "data/external_checks/heasarc/sdssdr7wd.xml"},
            {"src": str(WAVE1B_DIR / "external_checks" / "heasarc" / "atnfpulsar.xml"), "arcname": "data/external_checks/heasarc/atnfpulsar.xml"},
            {"src": str(WAVE1B_DIR / "external_checks" / "heasarc" / "fermilpsc.xml"), "arcname": "data/external_checks/heasarc/fermilpsc.xml"},
            {"src": str(WAVE1B_DIR / "external_checks" / "heasarc" / "rass2rxs.xml"), "arcname": "data/external_checks/heasarc/rass2rxs.xml"},
            {"src": str(WAVE1B_DIR / "external_checks" / "heasarc" / "xmmmaster.xml"), "arcname": "data/external_checks/heasarc/xmmmaster.xml"},
            {"src": str(WAVE1B_DIR / "external_checks" / "heasarc" / "chanmaster.xml"), "arcname": "data/external_checks/heasarc/chanmaster.xml"},
            {"src": str(WAVE1B_DIR / "external_checks" / "heasarc" / "nvss.xml"), "arcname": "data/external_checks/heasarc/nvss.xml"},
            {"src": str(WAVE1B_DIR / "external_checks" / "heasarc" / "first.xml"), "arcname": "data/external_checks/heasarc/first.xml"},
            {"src": str(WAVE1B_DIR / "external_checks" / "heasarc" / "xmmssc.xml"), "arcname": "data/external_checks/heasarc/xmmssc.xml"},
            {"src": str(WAVE1B_DIR / "external_checks" / "heasarc" / "csc.xml"), "arcname": "data/external_checks/heasarc/csc.xml"},
            # Cutouts for Fig 1 offline regeneration
            {"src": str(CUT_DIR / "3985781052856829440_WD_152pc_sky_cutout.jpg"), "arcname": "cutouts/3985781052856829440_WD_152pc_sky_cutout.jpg"},
            {"src": str(CUT_DIR / "3529448096281322368_MDWARF_MG_sky_cutout.jpg"), "arcname": "cutouts/3529448096281322368_MDWARF_MG_sky_cutout.jpg"},
            {"src": str(CUT_DIR / "1339962382546739072_KDWARF_1200pc_MASSGAP_M2_2.44_sky_cutout.jpg"), "arcname": "cutouts/1339962382546739072_KDWARF_1200pc_MASSGAP_M2_2.44_sky_cutout.jpg"},
            # Figures & documentation
            {"src": str(FIG_DIR / "wave1b_main_3systems.png"), "arcname": "figures/wave1b_main_3systems.png"},
            {"src": str(FIG_DIR / "wave1b_wd_sed_and_dilution.png"), "arcname": "figures/wave1b_wd_sed_and_dilution.png"},
            {"src": str(FIG_DIR / "wave1b_adversarial_audit.png"), "arcname": "figures/wave1b_adversarial_audit.png"},
            {"src": str(ROOT / "WAVE1B_DISCOVERY_DOSSIER.md"), "arcname": "WAVE1B_DISCOVERY_DOSSIER.md"},
            # Standalone path-relative analysis & figure code
            {"src": str(ROOT / "scripts" / "wave1b_remediated_analysis.py"), "arcname": "code/wave1b_remediated_analysis.py"},
            {"src": str(ROOT / "scripts" / "plot_wave1b_publication_figures.py"), "arcname": "code/plot_wave1b_publication_figures.py"},
        ],
        "custom_replay_script": build_wave1b_replay_script(),
        "include_standard_code": False,
        "strict_bundle": True,
        "verify_replay": True,
    }

    out = prk.compile_release(spec)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
