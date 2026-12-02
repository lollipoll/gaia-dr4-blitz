"""Wave 1 Positive-Control Gate on ESA's Official Gaia DR4 Pre-Release Epoch Astrometry.

Benchmarks:
1. Gaia BH3 (4318465066420528000): ~33 M_sun dormant black hole (Wave 1B benchmark)
2. Gaia-4b  (1457486023639239296): ~12 M_Jup astrometric exoplanet (Wave 1A benchmark)
3. HD 114762 (3937211745905473024): classic low-mass/substellar companion benchmark
4. Negative Control (single star from same DR4 file): verify no spurious Keplerian claim
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/home/seth/Astronomy/gaia-dr4-blitz/logs/mplconfig")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table

sys.path.insert(0, str(Path(__file__).resolve().parent))
import astrometric_orbit_engine as eng

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
XML_PATH = ROOT / "data" / "prerelease" / "gaia-dr4-prerelease-epoch-astrometry_2026-06-26" / "GAIA_DR4_PRERELEASE_EPOCH_ASTROMETRY_RAW.xml"

BENCHMARKS = [
    {
        "name": "Gaia BH3 (Wave 1B Black Hole Control)",
        "source_id": 4318465066420528000,
        "m1_msun": 0.76,
        "p_min": 500.0,
        "p_max": 6000.0,
        "published": {"period_day": 4253.0, "ecc": 0.729, "m2_msun": 32.7, "plx_mas": 1.679},
    },
    {
        "name": "Gaia-4b (Wave 1A Exoplanet Control)",
        "source_id": 1457486023639239296,
        "m1_msun": 0.644,
        "p_min": 100.0,
        "p_max": 2000.0,
        "published": {"period_day": 571.3, "ecc": 0.338, "m2_mjup": 11.8},
    },
    {
        "name": "HD 114762 (Companion Benchmark)",
        "source_id": 3937211745905473024,
        "m1_msun": 0.83,
        "p_min": 30.0,
        "p_max": 500.0,
        "published": {"period_day": 83.9, "ecc": 0.335},
    },
]


def main() -> None:
    print(f"Loading ESA DR4 pre-release VOTable: {XML_PATH}")
    df = Table.read(XML_PATH, format="votable").to_pandas()
    all_sids = sorted(int(x) for x in df["source_id"].unique())
    print(f"Loaded {len(df)} transit-CCD records across {len(all_sids)} sources.")

    # Pick a clean single-star negative control (lowest single-star reduced chi2 among non-benchmarks)
    bench_ids = {b["source_id"] for b in BENCHMARKS}
    neg_candidates = []
    for sid in all_sids:
        if sid in bench_ids:
            continue
        ed = eng.load_source_from_gaiasupdate(df, sid)
        ss = eng.fit_single_star(ed)
        neg_candidates.append((ss["red_chi2"], sid, ed, ss))
    neg_candidates.sort(key=lambda x: x[0])
    _, neg_sid, neg_ed, neg_ss = neg_candidates[0]

    report: dict = {"xml_path": str(XML_PATH), "benchmarks": [], "negative_control": {}}

    fig, axes = plt.subplots(2, 2, figsize=(13, 9), dpi=140)
    axes = axes.ravel()

    for idx, b in enumerate(BENCHMARKS):
        print(f"\n=== Fitting {b['name']} ({b['source_id']}) ===")
        ed = eng.load_source_from_gaiasupdate(df, b["source_id"])
        ss = eng.fit_single_star(ed)
        acc = eng.fit_acceleration(ed)
        kep = eng.fit_keplerian_orbit(ed, m1_msun=b["m1_msun"], p_min_day=b["p_min"], p_max_day=b["p_max"])
        jk = eng.transit_jackknife_check(ed, kep, m1_msun=b["m1_msun"])

        delta_chi2 = ss["chi2"] - kep["chi2"]
        entry = {
            "name": b["name"],
            "source_id": b["source_id"],
            "m1_msun": b["m1_msun"],
            "published": b["published"],
            "single_star": {k: v for k, v in ss.items() if k != "resid_mas"},
            "acceleration": acc,
            "keplerian": {k: v for k, v in kep.items() if k not in ("resid_mas", "orb_al_mas")},
            "delta_chi2_single_to_kep": float(delta_chi2),
            "jackknife_5fold": jk,
        }
        report["benchmarks"].append(entry)

        print(
            f"  Single-star red_chi2 = {ss['red_chi2']:.2f} (RMS={ss['rms_mas']:.3f} mas) "
            f"-> Keplerian red_chi2 = {kep['red_chi2']:.2f} (RMS={kep['rms_mas']:.3f} mas), "
            f"dChi2 = {delta_chi2:.1f}"
        )
        print(
            f"  Recovered: P = {kep['period_day']:.1f} d ({kep['period_yr']:.2f} yr), "
            f"e = {kep['ecc']:.3f}, plx = {kep['astrometry']['plx_mas']:.3f} mas, "
            f"a0 = {kep['campbell']['a0_mas']:.3f} mas, inc = {kep['campbell']['inc_deg']:.1f} deg"
        )
        print(
            f"  Dark M2 = {kep['dark_mass']['m2_msun']:.3f} M_sun ({kep['dark_mass']['m2_mjup']:.1f} M_Jup) "
            f"[5-fold jackknife: {jk['m2_msun_min']:.3f}–{jk['m2_msun_max']:.3f} M_sun]"
        )

        ax = axes[idx]
        ax.errorbar(ed.t_yr, ss["resid_mas"], yerr=ed.err_al, fmt=".", alpha=0.35, color="#cc4444", label=f"5-param resid (RMS={ss['rms_mas']:.2f} mas)")
        ax.errorbar(ed.t_yr, kep["resid_mas"], yerr=ed.err_al, fmt=".", alpha=0.55, color="#1f77b4", label=f"Keplerian resid (RMS={kep['rms_mas']:.3f} mas)")
        ax.axhline(0, color="black", lw=0.8, ls="--")
        ax.set_title(
            f"{b['name']}\nP={kep['period_day']:.1f}d, e={kep['ecc']:.2f}, "
            f"M2={kep['dark_mass']['m2_msun']:.2f} Msun ({kep['dark_mass']['m2_mjup']:.1f} MJ)",
            fontsize=9.5,
        )
        ax.set_xlabel("Relative Time [yr from J2017.5]")
        ax.set_ylabel("Along-Scan Residual [mas]")
        ax.legend(fontsize=8, loc="best")
        ax.grid(alpha=0.25)

    # Negative control check
    print(f"\n=== Negative Control Single Star ({neg_sid}) ===")
    neg_kep = eng.fit_keplerian_orbit(neg_ed, m1_msun=1.0, p_min_day=40.0, p_max_day=3000.0)
    neg_dchi2 = neg_ss["chi2"] - neg_kep["chi2"]
    report["negative_control"] = {
        "source_id": neg_sid,
        "single_star": {k: v for k, v in neg_ss.items() if k != "resid_mas"},
        "keplerian_red_chi2": neg_kep["red_chi2"],
        "delta_chi2_single_to_kep": float(neg_dchi2),
        "verdict": "PASS_SINGLE_STAR" if neg_ss["red_chi2"] < 2.5 and neg_dchi2 < 50.0 else "CHECK",
    }
    print(
        f"  Single-star red_chi2 = {neg_ss['red_chi2']:.2f} (RMS={neg_ss['rms_mas']:.3f} mas), "
        f"Keplerian dChi2 = {neg_dchi2:.1f} -> {report['negative_control']['verdict']}"
    )

    ax = axes[3]
    ax.errorbar(neg_ed.t_yr, neg_ss["resid_mas"], yerr=neg_ed.err_al, fmt=".", alpha=0.5, color="#2ca02c", label=f"5-param resid (RMS={neg_ss['rms_mas']:.3f} mas)")
    ax.axhline(0, color="black", lw=0.8, ls="--")
    ax.set_title(f"Negative Control Single Star ({neg_sid})\n5-param red_chi2={neg_ss['red_chi2']:.2f}, dChi2={neg_dchi2:.1f}", fontsize=9.5)
    ax.set_xlabel("Relative Time [yr from J2017.5]")
    ax.set_ylabel("Along-Scan Residual [mas]")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    fig.suptitle("Gaia DR4 Pre-Release Wave 1 Positive-Control Gate (Real ESA Epoch Astrometry)", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig_path = ROOT / "figures" / "wave1_positive_controls.png"
    fig.savefig(fig_path)

    out_json = ROOT / "logs" / "wave1_positive_control_gate.json"
    out_json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved gate report to {out_json} and figure to {fig_path}")


if __name__ == "__main__":
    main()
