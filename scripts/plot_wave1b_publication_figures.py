"""Generate Publication-Grade Figures 1-3 for the Remediated Wave 1B Candidate Paper.

Reads strictly from `wave1b_remediated_results.json`, the archival SDSS DR17 FITS
spectrum, and cached Legacy Survey DR10 optical cutouts using relative/CLI paths
so the script runs identically offline inside `reproducibility_bundle.zip`.

Produces:
  - wave1b_main_3systems.png        (Fig 1: 3x3 Cutouts + 1D AL Signal + Fitted 2D Model Orbit)
  - wave1b_wd_sed_and_dilution.png  (Fig 2: SDSS Spectrum + 11-Band SED w/ Viable Cool WD + Dilution)
  - wave1b_adversarial_audit.png    (Fig 3: 3x3 Periodograms + Fixed-M2 Profiles + Parallax Profiles)
"""

from __future__ import annotations

import argparse
import json
import math
import os
from pathlib import Path
from typing import Any

os.environ.setdefault("MPLCONFIGDIR", str(Path(__file__).resolve().parents[1] / "logs" / "mplconfig"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
from astropy.io import fits
from scipy.optimize import brentq


def solve_kepler(M: np.ndarray, ecc: float) -> np.ndarray:
    M = np.mod(M, 2.0 * np.pi)
    E = M + ecc * np.sin(M) + 0.5 * (ecc**2) * np.sin(2.0 * M)
    for _ in range(25):
        dE = -(E - ecc * np.sin(E) - M) / (1.0 - ecc * np.cos(E))
        E += dE
        if np.max(np.abs(dE)) < 1e-11:
            break
    return E


def solve_m2_flux(m1: float, fm: float, ff: float) -> float:
    def eq(m2: float) -> float:
        eta = m2 / (m1 + m2) - ff / (1.0 + ff)
        return -fm if eta <= 0 else (m1 + m2) * (eta**3) - fm

    hi = 50.0
    while eq(hi) < 0 and hi < 1e4:
        hi *= 2.0
    return float(brentq(eq, m1 * ff + 1e-4, hi))


def build_fig1_main_3systems(res_map: dict[int, dict[str, Any]], cutout_dir: Path, out_dir: Path) -> Path:
    specs = [
        (
            3985781052856829440,
            "SDSS J103912.92+173913.4\n(DA WD, 148 pc / 482 ly)",
            cutout_dir / "3985781052856829440_WD_152pc_sky_cutout.jpg",
            "DA WD + 1.55 M☉ Cand.",
            "#0077b6",
        ),
        (
            3529448096281322368,
            "Gaia DR4 3529448096281322368\n(M0.5V, 823 pc, v_tan = 103 km/s)",
            cutout_dir / "3529448096281322368_MDWARF_MG_sky_cutout.jpg",
            "M0.5V + 2.52 M☉ Cand.",
            "#d95f02",
        ),
        (
            1339962382546739072,
            "Gaia DR4 1339962382546739072\n(K4V, 1,213 pc, e = 0.62)",
            cutout_dir / "1339962382546739072_KDWARF_1200pc_MASSGAP_M2_2.44_sky_cutout.jpg",
            "K4V + 2.37 M☉ Cand.",
            "#7570b3",
        ),
    ]

    fig, axes = plt.subplots(3, 3, figsize=(13.8, 11.4), dpi=150, gridspec_kw={"width_ratios": [1.0, 1.55, 1.25]})
    fig.suptitle(
        "Three Catalogued Gaia DR4 Compact-Remnant Candidates: Optical Fields & Independent Transit-Binned Orbits",
        fontsize=12.6, fontweight="bold", y=0.985,
    )

    for row_i, (sid, title, cut_p, tag, accent) in enumerate(specs):
        r = res_map[sid]
        o = r["orbit"]
        m = r["models"]
        pd_ = r["plot_data"]
        t_yr = np.asarray(pd_["t_yr"])
        orb_obs = np.asarray(pd_["orb_obs_mas"])
        orb_mod = np.asarray(pd_["orb_model_mas"])
        err_al = np.asarray(pd_["err_al_mas"])

        # Col 0: Legacy Survey DR10 60" cutout
        ax0 = axes[row_i, 0]
        im = mpimg.imread(cut_p)
        ax0.imshow(im)
        h, w_im = im.shape[:2]
        gap, arm = 12, 26
        for (x0, x1, y0, y1) in [
            (w_im / 2 - arm, w_im / 2 - gap, h / 2, h / 2),
            (w_im / 2 + gap, w_im / 2 + arm, h / 2, h / 2),
            (w_im / 2, w_im / 2, h / 2 - arm, h / 2 - gap),
            (w_im / 2, w_im / 2, h / 2 + gap, h / 2 + arm),
        ]:
            ax0.plot([x0, x1], [y0, y1], color="cyan", lw=1.2, alpha=0.9)
        ax0.text(
            0.04, 0.94, "LS-DR10 (60\"×60\")", transform=ax0.transAxes, color="white", fontsize=8, va="top",
            bbox=dict(boxstyle="round,pad=0.2", facecolor="black", alpha=0.65, edgecolor="none"),
        )
        ax0.text(
            0.04, 0.06, tag, transform=ax0.transAxes, color="white", fontsize=8.3, fontweight="bold", va="bottom",
            bbox=dict(boxstyle="round,pad=0.22", facecolor=accent, alpha=0.88, edgecolor="none"),
        )
        ax0.set_xticks([]); ax0.set_yticks([])
        ax0.set_title(title, fontsize=9.4, fontweight="bold")

        # Col 1: 1D AL transit-binned measurements (baseline subtracted) vs Keplerian AL model
        ax1 = axes[row_i, 1]
        ax1.errorbar(
            t_yr, orb_obs, yerr=err_al, fmt="o", ms=4.3, lw=1.0, color="#1d3557", alpha=0.9,
            label="1D AL transits (5p baseline removed)",
        )
        ax1.scatter(t_yr, orb_mod, s=24, marker="x", color="#d62828", linewidths=1.4, zorder=5, label="Keplerian 1D AL model")
        ax1.axhline(0, color="gray", lw=0.7, ls="--")
        ax1.set_ylabel("Along-scan orbit (mas)", fontsize=9)
        if row_i == 2:
            ax1.set_xlabel("Time relative to J2017.5 TCB (yr)", fontsize=9)
        ax1.set_title(
            f"1D AL Transit-Binned Fit (n={r['n_transits']}): ΔBIC={m['delta_bic_5p_minus_orbit']:.0f}, rχ²={m['red_chi2_kep_12p']:.2f}",
            fontsize=9.1,
        )
        if row_i == 0:
            ax1.legend(fontsize=7.6, loc="upper right", framealpha=0.92)
        ax1.grid(alpha=0.22)

        # Col 2: Reconstructed 2D sky-plane model orbit (explicitly labeled as model positions at transit epochs)
        ax2 = axes[row_i, 2]
        ti = o["thiele_innes"]
        ecc = o["ecc"]
        E_g = np.linspace(0, 2 * np.pi, 300)
        X_g = np.cos(E_g) - ecc
        Y_g = math.sqrt(max(1e-12, 1.0 - ecc**2)) * np.sin(E_g)
        ra_g = ti["B"] * X_g + ti["G"] * Y_g
        dec_g = ti["A"] * X_g + ti["F"] * Y_g
        ax2.plot(ra_g, dec_g, "-", lw=2.0, color="#d62828", zorder=3)
        ax2.plot([0], [0], "+", ms=9, color="black", zorder=4)
        t_day = t_yr * 365.25
        M_t = 2 * np.pi * (t_day - o["tp_day_rel_j2017p5"]) / o["period_day"]
        E_t = solve_kepler(M_t, ecc)
        X_t = np.cos(E_t) - ecc
        Y_t = math.sqrt(max(1e-12, 1.0 - ecc**2)) * np.sin(E_t)
        sc = ax2.scatter(
            ti["B"] * X_t + ti["G"] * Y_t, ti["A"] * X_t + ti["F"] * Y_t,
            c=t_yr, cmap="viridis", s=24, zorder=5,
        )
        ax2.invert_xaxis()
        ax2.set_aspect("equal", adjustable="datalim")
        ax2.set_ylabel("Δδ (mas)", fontsize=9)
        if row_i == 2:
            ax2.set_xlabel("Δα* (mas, East left)", fontsize=9)
        ax2.set_title(
            f"Model 2D Orbit: P={o['period_day']:.1f}d, e={ecc:.2f}, i={o['inc_deg']:.1f}°, M₂={o['m2_dark_msun']:.2f} M☉",
            fontsize=8.9,
        )
        pos_xy = [(0.03, 0.04, "left", "bottom"), (0.03, 0.04, "left", "bottom"), (0.03, 0.96, "left", "top")][row_i]
        ax2.text(
            pos_xy[0], pos_xy[1], "Dots: fitted 2D model\nat transit epochs", transform=ax2.transAxes,
            ha=pos_xy[2], va=pos_xy[3], fontsize=7.0, color="#333333",
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white", alpha=0.88, edgecolor="#cccccc"),
        )
        cbar = plt.colorbar(sc, ax=ax2, fraction=0.046, pad=0.03)
        cbar.ax.tick_params(labelsize=7.5)
        if row_i == 1:
            cbar.set_label("t - J2017.5 (yr)", fontsize=8)
        ax2.grid(alpha=0.22)

    plt.tight_layout(rect=[0, 0, 1, 0.962])
    out_png = out_dir / "wave1b_main_3systems.png"
    fig.savefig(out_png, dpi=150, facecolor="white")
    plt.close(fig)
    print(f"Wrote {out_png}")
    return out_png


def build_fig2_wd_sed_and_dilution(payload: dict[str, Any], data_dir: Path, out_dir: Path) -> Path:
    res_map = {int(t["source_id"]): t for t in payload["targets"]}
    wd = res_map[3985781052856829440]
    wd_phot = payload["wd_flagship_photometry_and_spectrum"]
    joint = wd["joint_orbit_and_sed"]
    lum_wd = joint["1.30_Msun_4000K_DA"]
    dchi2_wd = joint["delta_chi2_luminous_minus_dark"]

    fig = plt.figure(figsize=(13.6, 8.9), dpi=150, facecolor="white")
    gs = fig.add_gridspec(2, 2, width_ratios=[1.22, 1.0], height_ratios=[1.05, 1.0], wspace=0.26, hspace=0.34)
    fig.suptitle(
        "SDSS J103912.92+173913.4: Two-Epoch SDSS Spectroscopy, 11-Band SED & Surviving Companion Alternatives",
        fontsize=12.1, fontweight="bold", y=0.98,
    )

    with fits.open(data_dir / "sdss_spec_2593_54175_0120.fits") as hdul:
        d1 = hdul[1].data
        wave1 = 10.0 ** d1["loglam"].astype(float)
        flux1 = d1["flux"].astype(float)
        ivar1 = d1["ivar"].astype(float)
        model1 = d1["model"].astype(float)
    m1 = ivar1 > 0
    sm1 = np.convolve(flux1, np.ones(7) / 7.0, mode="same")

    with fits.open(data_dir / "external_checks" / "sdssv_wd.fits") as hdul2:
        d2 = hdul2[1].data
        wave2 = 10.0 ** d2["loglam"].astype(float)
        flux2 = d2["flux"].astype(float)
        ivar2 = d2["ivar"].astype(float)
    m2 = ivar2 > 0
    sm2 = np.convolve(flux2, np.ones(7) / 7.0, mode="same")

    # Panel (a): Both observing nights over full optical range (SDSS-V shifted -2.2 for visual clarity)
    ax_sp = fig.add_subplot(gs[0, 0])
    off_a = 2.6
    ax_sp.plot(wave1[m1], flux1[m1], lw=0.38, alpha=0.28, color="gray")
    ax_sp.plot(wave1[m1], sm1[m1], lw=1.25, color="#1d3557", label="2007-03-16 SDSS DR17 (MJD 54175, S/N=7.6)")
    ax_sp.plot(wave1[m1], model1[m1], lw=0.85, color="#d62828", alpha=0.72, ls="--", label="DR17 auto template (STAR/CV)")
    ax_sp.plot(wave2[m2], flux2[m2] - off_a, lw=0.38, alpha=0.28, color="#2a9d8f")
    ax_sp.plot(wave2[m2], sm2[m2] - off_a, lw=1.25, color="#0077b6", label=f"2025-01-03 SDSS-V DR20 (MJD 60678, S/N=10.2, -{off_a:.1f})")
    for lam, nm, y_lbl in [(4103, "Hδ", 11.1), (4342, "Hγ", 11.1), (4863, "Hβ", 11.1), (6565, "Hα", 8.2)]:
        ax_sp.axvline(lam, color="#2a9d8f", lw=0.8, ls="--", alpha=0.65)
        ax_sp.text(lam, y_lbl, nm, fontsize=8.4, color="#2a9d8f", ha="center", fontweight="bold",
                   bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.85))
    ax_sp.set_xlim(3800, 9100); ax_sp.set_ylim(-0.2, 12.1)
    ax_sp.set_xlabel("Vacuum Wavelength (Å)", fontsize=9)
    ax_sp.set_ylabel(r"$F_\lambda$ ($10^{-17}$ erg s$^{-1}$ cm$^{-2}$ Å$^{-1}$)", fontsize=9)
    ax_sp.set_title("(a) Two-Night SDSS Spectroscopy (DA in 2007 & 2025; DR17 auto: CV)", fontsize=9.2, fontweight="bold")
    ax_sp.legend(fontsize=7.2, loc="upper right", framealpha=0.92)
    ax_sp.grid(alpha=0.2)

    # Panel (b): Two-epoch H-alpha line profile + RV leverage summary
    ax_ha = fig.add_subplot(gs[1, 0])
    off_b = 2.4
    z1 = (wave1 >= 6440) & (wave1 <= 6690) & m1
    z2 = (wave2 >= 6440) & (wave2 <= 6690) & m2
    ax_ha.plot(wave1[z1], flux1[z1], lw=0.65, alpha=0.38, color="#6c757d")
    ax_ha.plot(wave1[z1], np.convolve(flux1, np.ones(5) / 5.0, mode="same")[z1], lw=1.7, color="#1d3557", label="2007-03-16 DR17 (5-pix smooth)")
    ax_ha.plot(wave2[z2], flux2[z2] - off_b, lw=0.65, alpha=0.38, color="#5fa8d3")
    ax_ha.plot(wave2[z2], np.convolve(flux2, np.ones(5) / 5.0, mode="same")[z2] - off_b, lw=1.7, color="#0077b6", label=f"2025-01-03 DR20 BOSS (-{off_b:.1f})")
    ax_ha.axvline(6564.61, color="#d62828", ls="--", lw=1.1, label="Vacuum Hα (6564.6 Å)")
    rv_chk = wd_phot.get("two_epoch_rv_check")
    if rv_chk:
        rv_box = (
            f"Δt = {rv_chk['baseline_days']:,.0f} d ({rv_chk['orbital_cycles_elapsed']:.2f} cyc; similar phase)\n"
            f"CORV ΔRV = {rv_chk['corv2025_minus_corv2007_kms']:+.1f}±{rv_chk['corv2025_minus_corv2007_err_kms']:.1f} km/s\n"
            f"CORV−Kepler = {rv_chk['corv2025_minus_kepler2007_kms']:+.1f}±{rv_chk['corv2025_minus_kepler2007_err_kms']:.1f} km/s\n"
            f"Orbit pred. |ΔRV| = {rv_chk['predicted_abs_delta_rv_kms']:.1f} km/s"
        )
        ax_ha.text(
            0.02, 0.04, rv_box, transform=ax_ha.transAxes, ha="left", va="bottom", fontsize=7.0,
            bbox=dict(boxstyle="round,pad=0.28", facecolor="#f8f9fa", edgecolor="#cccccc", alpha=0.95),
        )
    ax_ha.set_xlim(6440, 6690); ax_ha.set_ylim(0.5, 7.6)
    ax_ha.set_xlabel("Vacuum Wavelength (Å)", fontsize=9)
    ax_ha.set_ylabel(r"$F_\lambda$ ($10^{-17}$ erg s$^{-1}$ cm$^{-2}$ Å$^{-1}$)", fontsize=9)
    ax_ha.set_title("(b) Two-Epoch Hα Absorption (No Emission; Similar Orbital Phase)", fontsize=9.2, fontweight="bold")
    ax_ha.legend(fontsize=7.3, loc="lower right", framealpha=0.92)
    ax_ha.grid(alpha=0.2)

    # Panel (c): 11-Band SED including BOTH ruled-out MS pairs AND viable 1.30 Msun 4000 K DA secondary!
    ax_sed = fig.add_subplot(gs[0, 1])
    h_cgs, c_cgs, k_cgs = 6.62607e-27, 2.99792458e10, 1.38065e-16
    pc_cm, rsun_cm = 3.08568e18, 6.957e10
    d_cm = 148.46 * pc_cm

    def bb_ab(lam_um: np.ndarray, teff: float, r_rsun: float) -> np.ndarray:
        lam_cm = lam_um * 1e-4
        nu = c_cgs / lam_cm
        B_nu = (2.0 * h_cgs * nu**3 / c_cgs**2) / (np.exp(h_cgs * nu / (k_cgs * teff)) - 1.0)
        fnu = math.pi * B_nu * ((r_rsun * rsun_cm) / d_cm) ** 2
        return -2.5 * np.log10(fnu / 3.631e-20)

    lam_grid = np.geomspace(0.32, 3.8, 250)
    bb_rms = wd_phot["blackbody_unweighted_rms_mag"]
    bb_chi2 = wd_phot["blackbody_chi2"]
    ax_sed.plot(
        lam_grid, bb_ab(lam_grid, 6442.0, 0.01583), "-", lw=1.9, color="#1d3557",
        label=f"Blackbody 6442 K, 0.0158 R☉ ({bb_rms:.3f} mag RMS; χ²={bb_chi2:.1f})",
    )
    ms_r = wd["ms_pair_luminosity_exclusion"]
    ax_sed.plot(
        lam_grid, bb_ab(lam_grid, 5100.0, 1.06), "--", lw=1.4, color="#d62828",
        label=f"Ruled-out 0.78+0.78 M☉ MS pair (~{round(ms_r['equal_ms_pair_flux_ratio'], -1):,.0f}× brighter; Mamajek)",
    )
    ax_sed.plot(
        lam_grid, bb_ab(lam_grid, 2900.0, 0.14), ":", lw=1.5, color="#f77f00",
        label="Ruled-out single 0.10 M☉ M6V star (IR excess)",
    )

    sdss_l = np.array([0.3551, 0.4686, 0.6165, 0.7481, 0.8931])
    sdss_m = np.array([20.195, 19.440, 19.098, 19.004, 18.948])
    sdss_e = np.array([0.044, 0.012, 0.012, 0.013, 0.035])
    ps1_l = np.array([0.4810, 0.6170, 0.7520, 0.8660, 0.9620])
    ps1_m = np.array([19.404, 19.088, 18.979, 19.001, 19.043])
    ps1_e = np.array([0.007, 0.009, 0.012, 0.006, 0.025])
    all_l = np.r_[sdss_l, ps1_l, 3.35]

    ax_sed.errorbar(sdss_l, sdss_m, yerr=sdss_e, fmt="o", ms=5.0, color="#0077b6", label="SDSS u,g,r,i,z (AB)")
    ax_sed.errorbar(ps1_l, ps1_m, yerr=ps1_e, fmt="s", ms=4.5, color="#2a9d8f", label="Pan-STARRS g,r,i,z,y (AB)")
    ax_sed.errorbar([3.35], [20.607], yerr=[0.112], fmt="D", ms=5.5, color="#6a4c93", label="CatWISE W1 (AB=20.61)")
    ax_sed.scatter(
        all_l, lum_wd["model_ab_mags"], marker="x", s=38, lw=1.3, color="#ab4b22", zorder=6,
        label=f"Viable 0.41+1.30 M☉ (4000 K) DA pair (Δχ²=+{dchi2_wd:.2f})",
    )

    ax_sed.set_xscale("log")
    ax_sed.set_xticks([0.35, 0.5, 0.8, 1.2, 2.0, 3.4])
    ax_sed.get_xaxis().set_major_formatter(mticker.FormatStrFormatter("%.2g"))
    ax_sed.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax_sed.invert_yaxis()
    ax_sed.set_ylim(21.8, 9.5)
    ax_sed.set_xlabel("Wavelength (μm)", fontsize=9)
    ax_sed.set_ylabel("AB Magnitude (brighter up)", fontsize=9)
    ax_sed.set_title("(c) 11-Band SED: MS Pairs Excluded, Massive Cool WD Viable", fontsize=9.6, fontweight="bold")
    ax_sed.legend(fontsize=6.7, loc="upper left", bbox_to_anchor=(0.01, 0.83), framealpha=0.94)
    ax_sed.grid(alpha=0.2)

    # Panel (d): Photocenter Dilution M2(f) with viable 1.30 Msun cool-WD point annotated
    ax_d = fig.add_subplot(gs[1, 1])
    f_grid = np.linspace(0.0, 0.35, 70)
    curves = [
        ("SDSS J103912+173913 (adopted M₁=0.42)", 3985781052856829440, "#0077b6"),
        ("Gaia DR4 3529448096281322368 (M0.5V, M₁=0.46)", 3529448096281322368, "#d95f02"),
        ("Gaia DR4 1339962382546739072 (K4V, M₁=0.74)", 1339962382546739072, "#7570b3"),
    ]
    for nm, sid, col in curves:
        r = res_map[sid]
        m2s = [solve_m2_flux(r["m1_msun"], r["orbit"]["f_m_msun"], float(ff)) for ff in f_grid]
        ax_d.plot(f_grid, m2s, lw=2.1, color=col, label=nm)

    # Mark the viable 1.30 Msun, 4000 K DA secondary (f_G = 0.0150, fitted at joint plx = 7.247 mas)
    ax_d.scatter([lum_wd["G_flux_ratio"]], [lum_wd["m2_msun"]], marker="*", s=130, color="#ab4b22", zorder=7,
                 label=f"Viable 1.30 M☉ 4000 K DA (f_G={lum_wd['G_flux_ratio']:.3f}, joint ϖ={lum_wd['plx_mas']:.2f}, Δχ²=+{dchi2_wd:.2f})")
    ax_d.axhline(1.38, color="gray", ls=":", lw=1.2, label=r"Single-WD limit ($M_{\rm Ch}=1.38\,M_\odot$)")
    ax_d.axhline(2.35, color="#2a9d8f", ls="-.", lw=1.2, label=r"Heavy pulsar PSR J0952$-$0607 ($2.35\,M_\odot$)")
    ax_d.axhline(2.76, color="#d62828", ls="--", lw=1.3, label=r"$2\,M_{\rm Ch}=2.76\,M_\odot$ reference")
    ax_d.set_xlim(-0.005, 0.35); ax_d.set_ylim(1.0, 5.2)
    ax_d.set_xlabel(r"Companion-to-Primary $G$-Band Flux Ratio $f = L_2 / L_1$", fontsize=9)
    ax_d.set_ylabel(r"Conditional Companion Mass $M_2$ ($M_\odot$)", fontsize=9)
    ax_d.set_title("(d) Photocenter Dilution M₂(f) & Surviving Dark/Faint Regimes", fontsize=9.6, fontweight="bold")
    ax_d.legend(fontsize=6.7, loc="upper left", framealpha=0.94)
    ax_d.grid(alpha=0.22)

    out_png = out_dir / "wave1b_wd_sed_and_dilution.png"
    fig.savefig(out_png, dpi=150, facecolor="white", bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {out_png}")
    return out_png


def build_fig3_adversarial_audit(payload: dict[str, Any], out_dir: Path) -> Path:
    res_map = {int(t["source_id"]): t for t in payload["targets"]}
    sids = [3985781052856829440, 3529448096281322368, 1339962382546739072]

    fig, axes = plt.subplots(3, 3, figsize=(15.4, 10.8), dpi=140, facecolor="white")
    fig.suptitle(
        "Transit-Binned Astrometric Diagnostics: Global Periodograms, Fixed-Mass Profiles (with M₁ Prior) & Parallax Profiles",
        fontsize=12.4, fontweight="bold", y=0.985,
    )

    for idx, sid in enumerate(sids):
        r = res_map[sid]
        o = r["orbit"]
        m = r["models"]
        pd_ = r["plot_data"]
        boot = r["bootstrap_300"]

        # Col 0: Global periodogram
        ax_p = axes[idx, 0]
        ax_p.semilogx(pd_["p_grid"], pd_["chi2_circ"], lw=1.2, color="#1d3557", label="Circular χ²(P)")
        ax_p.axvline(o["period_day"], color="#d62828", lw=1.4, ls="--",
                     label=f"Best P={o['period_day']:.1f}d (χ²={m['chi2_kep_12p']:.1f})")
        ax_p.axvline(365.25, color="gray", lw=0.9, ls=":", label=f"1 yr (χ²={m['annual_365d_chi2']:.0f})")
        ax_p.scatter([o["period_day"]], [m["chi2_kep_12p"]], color="#d62828", s=40, zorder=5)
        ax_p.set_ylabel("Transit-binned χ²", fontsize=9)
        ax_p.set_title(f"{r['short_name']} — Periodogram\n(Δχ² vs tested aliases = +{m['delta_chi2_vs_best_tested_alias']:.0f})", fontsize=9.2)
        ax_p.legend(fontsize=7.3, loc="upper right", framealpha=0.92)
        ax_p.grid(alpha=0.2)
        if idx == 2:
            ax_p.set_xlabel("Orbital Period (days)", fontsize=9)

        # Col 1: Fixed-M2 Delta-chi2 profile (re-optimizing plx, orbit, M1 with Gaussian M1 prior)
        ax_m = axes[idx, 1]
        dm_prof = r["dense_fixed_mass_profile"]
        ax_m.plot([x["m2_msun"] for x in dm_prof], [x["delta_chi2"] for x in dm_prof], "-", lw=1.8, color="#1d3557")
        fm_pts = r["delta_chi2_fixed_mass"]
        ax_m.scatter([float(k) for k in fm_pts], list(fm_pts.values()), s=42, color="#ab4b22", zorder=5)
        ax_m.axhline(4.0, color="gray", ls="--", lw=1.0, label="Δχ² = 4")
        ax_m.axvline(1.38, color="#666666", ls=":", lw=1.1, label="1.38 M☉ (M_Ch)")
        ax_m.axvline(2.35, color="#2a9d8f", ls="-.", lw=1.1, label="2.35 M☉ (PSR J0952)")
        ax_m.set_xlim(1.15, 3.20)
        ax_m.set_ylim(-0.6, 15.5)
        ax_m.set_ylabel("Profile Δχ² (M₁ prior, f=0)", fontsize=9)
        if idx == 0:
            ann = f"At 1.30 M☉: Δχ²={fm_pts['1.30']:.2f}\nAt 1.38 M☉: Δχ²={fm_pts['1.38']:.2f}"
        else:
            ann = f"At 2.00 M☉: Δχ²={fm_pts['2.00']:.2f}\nAt 2.35 M☉: Δχ²={fm_pts['2.35']:.2f}"
        ax_m.text(
            0.97, 0.94, ann, transform=ax_m.transAxes, ha="right", va="top", fontsize=7.8,
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#f8f9fa", edgecolor="#cccccc"),
        )
        ax_m.set_title(
            f"Fixed-M₂ Profile (Adopted M₁={r['m1_msun']:.3g}±{r['m1_err']:.3g})\n(Resampled ≥1.38 / ≥2.0: {100*boot['frac_resampled_ge_1p38']:.0f}% / {100*boot['frac_resampled_ge_2p00']:.0f}%)",
            fontsize=9.0,
        )
        if idx == 0:
            ax_m.legend(fontsize=7.2, loc="upper left", framealpha=0.92)
        ax_m.grid(alpha=0.2)
        if idx == 2:
            ax_m.set_xlabel("Fixed Dark Companion Mass M₂ (M☉)", fontsize=9)

        # Col 2: Parallax profile Δχ²(ϖ) and M2(ϖ) at fixed M1
        ax_x = axes[idx, 2]
        prof = r["parallax_profile"]
        plx_g = [p["plx_mas"] for p in prof]
        dc_g = [p["dchi2_from_best"] for p in prof]
        m2_g = [p["m2_dark"] for p in prof]
        ax_x.plot(plx_g, dc_g, "o-", ms=4.5, color="#1d3557", lw=1.5, label="Profile Δχ²(ϖ)")
        ax_x.axhline(4.0, color="gray", ls="--", lw=0.9, label="Δχ² = 4")
        ax_x.set_ylabel("Profile Δχ²", color="#1d3557", fontsize=9)
        ax_x2 = ax_x.twinx()
        ax_x2.plot(plx_g, m2_g, "s--", ms=4.2, color="#d62828", lw=1.3, label="M₂,dark(ϖ)")
        ax_x2.axhline(1.38, color="#e67e22", ls=":", lw=1.0, label="1.38 M☉")
        ax_x2.set_ylabel("Conditional M₂,dark (M☉)", color="#d62828", fontsize=9)
        exact_span = r.get("parallax_profile_dchi2_le_4_exact")
        if exact_span is not None:
            m2_lo, m2_hi = exact_span["mass_span_msun"]
            for px in exact_span["plx_crossings_mas"]:
                ax_x.axvline(px, color="#666666", ls=":", lw=0.8, alpha=0.65)
            span_lbl = f"Profile Δχ²≤4 span: M₂ ∈ [{m2_lo:.2f}, {m2_hi:.2f}] M☉"
        else:
            p2 = [p for p in prof if p["dchi2_from_best"] <= 4.0]
            m2_lo, m2_hi = min(p["m2_dark"] for p in p2), max(p["m2_dark"] for p in p2)
            span_lbl = f"Sampled Δχ²≤4 span: M₂ ∈ [{m2_lo:.2f}, {m2_hi:.2f}] M☉"
        note_extra = " (edge jump e→0.90)" if idx == 1 and max(p["ecc"] for p in prof) >= 0.85 else ""
        ax_x.set_title(f"Parallax Profile (fixed M₁){note_extra}\n{span_lbl}", fontsize=8.8)
        if idx == 0:
            h1, l1 = ax_x.get_legend_handles_labels()
            h2, l2 = ax_x2.get_legend_handles_labels()
            ax_x.legend(h1 + h2, l1 + l2, fontsize=6.7, loc="upper center", framealpha=0.90)
        ax_x.grid(alpha=0.2)
        if idx == 2:
            ax_x.set_xlabel("Fixed Parallax ϖ (mas)", fontsize=9)

    plt.tight_layout(rect=[0, 0, 1, 0.962])
    out_png = out_dir / "wave1b_adversarial_audit.png"
    fig.savefig(out_png, dpi=140, facecolor="white")
    plt.close(fig)
    print(f"Wrote {out_png}")
    return out_png


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate Wave 1B publication figures.")
    root = Path(__file__).resolve().parents[1]
    parser.add_argument("--data-dir", type=Path, default=root / "data" / "wave1b")
    parser.add_argument("--cutout-dir", type=Path, default=root / "candidates" / "WAVE1B_ELITE" / "cutouts")
    parser.add_argument("--out-dir", type=Path, default=root / "figures")
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    payload = json.loads((args.data_dir / "wave1b_remediated_results.json").read_text(encoding="utf-8"))
    res_map = {int(t["source_id"]): t for t in payload["targets"]}

    build_fig1_main_3systems(res_map, args.cutout_dir, args.out_dir)
    build_fig2_wd_sed_and_dilution(payload, args.data_dir, args.out_dir)
    build_fig3_adversarial_audit(payload, args.out_dir)


if __name__ == "__main__":
    main()
