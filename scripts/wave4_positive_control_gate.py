"""Wave 4 Positive-Control Gate: Astrometric Microlensing Injection-Recovery on Real ESA DR4 Data.

Injects synthetic isolated dark-lens microlensing events directly into the REAL Gaia DR4
pre-release epoch astrometry of clean single star `4181040337841125632` (preserving exact
real Gaia DR4 timestamps, scan angles, and per-CCD uncertainties):
  1. Control 4A — Isolated ~7 M_sun Rogue Black Hole (t_E=110 d, u0=0.40, theta_E=3.50 mas)
  2. Control 4B — Isolated ~1.5 M_sun Lone Neutron Star (t_E=55 d, u0=0.30, theta_E=1.20 mas)
  3. Control 4C — Null Control (zero lens: theta_E = 0.00 mas) -> verify zero false positive!
"""

from __future__ import annotations

import copy
import json
import math
import os
import sys
from datetime import datetime, timezone
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/home/seth/Astronomy/gaia-dr4-blitz/logs/mplconfig")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table

sys.path.insert(0, str(Path(__file__).resolve().parent))
import astrometric_orbit_engine as eng
import wave4_microlensing_engine as ml

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
XML_PATH = ROOT / "data" / "prerelease" / "gaia-dr4-prerelease-epoch-astrometry_2026-06-26" / "GAIA_DR4_PRERELEASE_EPOCH_ASTROMETRY_RAW.xml"
BASE_SINGLE_STAR_ID = 4181040337841125632


def inject_lens(ed_base: eng.EpochData, t0_day: float, t_e_day: float, u0: float, theta_e_mas: float, phi_deg: float) -> eng.EpochData:
    ed = copy.deepcopy(ed_base)
    if theta_e_mas > 0:
        de, dn = ml.microlensing_centroid_shift_2d(
            ed.t_day, t0_day=t0_day, t_e_day=t_e_day, u0=u0, theta_e_mas=theta_e_mas, phi_rel_rad=math.radians(phi_deg), u0_sign=1.0
        )
        ed.w_al = ed.w_al + (de * ed.sin_psi + dn * ed.cos_psi)
    return ed


def main() -> None:
    df = Table.read(XML_PATH, format="votable").to_pandas()
    ed_base = eng.load_source_from_gaiasupdate(df, BASE_SINGLE_STAR_ID)
    t_mid = float(np.median(ed_base.t_day))

    cases = [
        {"name": "Control 4A: Isolated Rogue Black Hole (~7 M_sun)", "t0": t_mid + 80.0, "te": 110.0, "u0": 0.40, "theta_e_true": 3.50, "phi_true": 62.0},
        {"name": "Control 4B: Isolated Lone Neutron Star (~1.5 M_sun)", "t0": t_mid - 140.0, "te": 55.0, "u0": 0.30, "theta_e_true": 1.20, "phi_true": 145.0},
        {"name": "Control 4C: Null Control (No Lens, theta_E = 0)", "t0": t_mid + 80.0, "te": 110.0, "u0": 0.40, "theta_e_true": 0.00, "phi_true": 0.0},
    ]

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8), dpi=140)
    results = []
    for idx, c in enumerate(cases):
        ed_inj = inject_lens(ed_base, c["t0"], c["te"], c["u0"], c["theta_e_true"], c["phi_true"])
        ss = eng.fit_single_star(ed_inj)
        fit = ml.fit_astrometric_microlensing(ed_inj, t0_day=c["t0"], t_e_day=c["te"], u0=c["u0"])
        mass_est = ml.estimate_lens_mass_msun(fit["theta_e_mas"], d_l_kpc=2.0, d_s_kpc=8.0)

        rec = {
            "name": c["name"],
            "injected": {k: c[k] for k in ("t0", "te", "u0", "theta_e_true", "phi_true")},
            "recovered": {k: v for k, v in fit.items() if k not in ("resid_mas", "lens_al_mas")},
            "mass_estimate": mass_est,
        }
        results.append(rec)
        print(f"\n=== {c['name']} ===")
        print(
            f"  True theta_E = {c['theta_e_true']:.2f} mas -> Recovered = {fit['theta_e_mas']:.3f} ± {fit['theta_e_err_mas']:.3f} mas "
            f"(SNR={fit['theta_e_snr']:.1f}, dChi2={fit['delta_chi2_vs_single']:.1f}, phi={fit['phi_rel_deg']:.1f} deg vs {c['phi_true']:.1f})"
        )
        print(f"  Fiducial M_L (DL=2, DS=8 kpc) = {mass_est['mass_fiducial_msun']:.2f} M_sun")

        ax = axes[idx]
        t_rel_d = ed_inj.t_day - c["t0"]
        ax.errorbar(t_rel_d, ss["resid_mas"], yerr=ed_inj.err_al, fmt=".", alpha=0.45, color="#cc4444", label=f"5-param resid (RMS={ss['rms_mas']:.3f} mas)")
        ax.errorbar(t_rel_d, fit["resid_mas"], yerr=ed_inj.err_al, fmt=".", alpha=0.65, color="#1f77b4", label=f"Lensing fit resid (RMS={fit['rms_mas']:.3f} mas)")
        ax.axvline(0, color="black", ls=":", lw=1.0, label="t0 (peak mag)")
        ax.axhline(0, color="gray", ls="--", lw=0.7)
        ax.set_title(
            f"{c['name']}\nTrue={c['theta_e_true']:.2f} mas | Rec={fit['theta_e_mas']:.2f}±{fit['theta_e_err_mas']:.2f} mas (dChi2={fit['delta_chi2_vs_single']:.0f})",
            fontsize=8.8,
        )
        ax.set_xlabel("Days from Photometric Peak (t - t0)")
        if idx == 0:
            ax.set_ylabel("Along-Scan Residual [mas]")
        ax.legend(fontsize=7.5, loc="best")
        ax.grid(alpha=0.25)

    r_bh, r_ns, r_null = results[0]["recovered"], results[1]["recovered"], results[2]["recovered"]
    gate_pass = bool(
        abs(r_bh["theta_e_mas"] - 3.50) < 0.25
        and r_bh["delta_chi2_vs_single"] > 1000
        and abs(r_ns["theta_e_mas"] - 1.20) < 0.20
        and r_ns["delta_chi2_vs_single"] > 100
        and r_null["delta_chi2_vs_single"] < 15.0
    )

    fig.suptitle("Wave 4 Positive-Control Gate: Astrometric Microlensing Recovery on Real ESA Gaia DR4 Scan Law", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig_path = ROOT / "figures" / "wave4_positive_controls.png"
    fig.savefig(fig_path)

    out_json = ROOT / "logs" / "wave4_positive_control_gate.json"
    out_json.write_text(
        json.dumps({"utc": datetime.now(timezone.utc).isoformat(), "base_source_id": BASE_SINGLE_STAR_ID, "gate_pass": gate_pass, "cases": results, "figure": str(fig_path)}, indent=2) + "\n",
        encoding="utf-8",
    )
    print(f"\nWave 4 Positive-Control Gate PASS={gate_pass} | Report: {out_json} | Figure: {fig_path}")


if __name__ == "__main__":
    main()
