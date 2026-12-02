"""Generate publication-ready Candidate Dossier (Markdown + Diagnostic Figure + Thread Card)."""

from __future__ import annotations

import json
import os
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

os.environ.setdefault("MPLCONFIGDIR", "/home/seth/Astronomy/gaia-dr4-blitz/logs/mplconfig")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
CAND_DIR = ROOT / "candidates"


def write_wave1_candidate_dossier(result: dict[str, Any], ed: Any, ss: dict[str, Any], kep: dict[str, Any]) -> Path:
    """Create candidates/<label>/ with figure, JSON record, technical dossier, and social thread card."""
    label = result["label"]
    cdir = CAND_DIR / label
    cdir.mkdir(parents=True, exist_ok=True)

    # 1. Save clean 2-panel diagnostic figure (AL residuals + phased sky orbit)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.8), dpi=150)
    ax1.errorbar(ed.t_yr, ss["resid_mas"], yerr=ed.err_al, fmt=".", alpha=0.35, color="#cc4444", label=f"5-param resid (RMS={ss['rms_mas']:.2f} mas)")
    ax1.errorbar(ed.t_yr, kep["resid_mas"], yerr=ed.err_al, fmt=".", alpha=0.65, color="#1f77b4", label=f"Keplerian resid (RMS={kep['rms_mas']:.3f} mas)")
    ax1.axhline(0, color="black", lw=0.8, ls="--")
    ax1.set_title(f"{label} — Gaia DR4 Along-Scan Residuals")
    ax1.set_xlabel("Relative Time [yr from J2017.5]")
    ax1.set_ylabel("Along-Scan Residual [mas]")
    ax1.legend(fontsize=8)
    ax1.grid(alpha=0.25)

    # Sky-plane model orbit trace (East vs North in mas)
    ti = kep["thiele_innes"]
    E_grid = np.linspace(0, 2 * np.pi, 300)
    ecc = kep["ecc"]
    X = np.cos(E_grid) - ecc
    Y = np.sqrt(max(1e-12, 1.0 - ecc * ecc)) * np.sin(E_grid)
    east = ti["B"] * X + ti["G"] * Y
    north = ti["A"] * X + ti["F"] * Y
    ax2.plot(east, north, color="#1f77b4", lw=2.0, label="Best-fit Photocenter Orbit")
    ax2.scatter([0], [0], marker="+", s=90, color="black", label="Barycenter")
    ax2.invert_xaxis()
    ax2.set_aspect("equal", adjustable="datalim")
    ax2.set_xlabel("Delta RA* (East) [mas]")
    ax2.set_ylabel("Delta Dec (North) [mas]")
    ax2.set_title(f"Sky Orbit: a0={kep['campbell']['a0_mas']:.2f} mas, i={kep['campbell']['inc_deg']:.1f} deg")
    ax2.legend(fontsize=8)
    ax2.grid(alpha=0.25)

    fig.suptitle(
        f"Gaia DR4 {result['source_id']} | P={kep['period_day']:.1f}d, e={ecc:.2f}, "
        f"M2={kep['dark_mass']['m2_msun']:.3f} Msun ({kep['dark_mass']['m2_mjup']:.1f} MJ)",
        fontsize=11,
        fontweight="bold",
    )
    fig.tight_layout()
    fig_path = cdir / f"{label}_orbit_diagnostic.png"
    fig.savefig(fig_path)
    plt.close(fig)

    # 2. Write structured JSON record
    (cdir / "record.json").write_text(json.dumps(result, indent=2, default=str) + "\n", encoding="utf-8")

    # 3. Write Technical Dossier (ready for RNAAS / Zenodo / follow-up outreach)
    audit = result["skeptic_audit"]
    dm = kep["dark_mass"]
    ast = kep["astrometry"]
    jk = audit["jackknife_5fold"]
    sed = audit["sed_companion_test"]
    md = f"""# Candidate Technical Dossier: `{label}`

- **Generated (UTC):** {datetime.now(timezone.utc).isoformat()}
- **Tier:** `{result['tier']}` (`{result['prong']}`)
- **Gaia `source_id`:** `{result['source_id']}`
- **ICRS Coordinates:** RA `{result['ra_deg']:.6f}°`, Dec `{result['dec_deg']:.6f}°` | $G = {result['g_mag']:.2f}$

## 1. Astrometric Orbital Solution (Gaia DR4 Epoch Astrometry)
| Parameter | Value | Notes |
| :--- | :--- | :--- |
| Orbital Period $P$ | `{kep['period_day']:.2f}` d (`{kep['period_yr']:.2f}` yr) | 5-fold jackknife: `{jk['period_day_min']:.1f}`–`{jk['period_day_max']:.1f}` d |
| Eccentricity $e$ | `{kep['ecc']:.3f}` | — |
| Parallax $\\varpi$ / Distance | `{ast['plx_mas']:.3f}` mas (`{1000.0/max(ast['plx_mas'],1e-4):.1f}` pc) | — |
| Photocenter Semi-major Axis $a_0$ | `{kep['campbell']['a0_mas']:.3f}` mas | 5-fold jackknife: `{jk['a0_mas_min']:.3f}`–`{jk['a0_mas_max']:.3f}` mas |
| Inclination $i$ | `{kep['campbell']['inc_deg']:.1f}°` | — |
| Assumed Primary Mass $M_1$ | `{result['m1_msun']:.2f}` $M_\\odot$ | — |
| Dark Companion Mass $M_2$ | **`{dm['m2_msun']:.3f}` $M_\\odot$ (`{dm['m2_mjup']:.1f}` $M_J$)** | 5-fold jackknife: `{jk['m2_msun_min']:.3f}`–`{jk['m2_msun_max']:.3f}` $M_\\odot$ |
| Fit Improvement $\\Delta\\chi^2$ | `{result['delta_chi2']:.1f}` | 5-param $\\chi^2_\\nu={result['single_star_red_chi2']}$ $\\rightarrow$ Kep $\\chi^2_\\nu={result['keplerian_red_chi2']}$ |

## 2. Independent Skeptic Audit
- **Day-1 arXiv Blocklist:** `{audit['day1_blocklisted']}`
- **SIMBAD Matches (10"):** `{audit['simbad'].get('n_matches')}`
- **NASA Exoplanet Archive Matches:** `{audit['exoplanet_archive'].get('n_planets')}`
- **SED Luminous-Companion / Triple Test:** `{sed['verdict']}` ($F_{{\\rm single}}/F_{{\\rm obs}}={sed['predicted_flux_ratio_single_vs_obs']}$, $F_{{\\rm triple}}/F_{{\\rm obs}}={sed['predicted_flux_ratio_triple_vs_obs']}$)
- **Scan-Angle Geometry:** `{audit['scan_geometry']['scan_geometry_flag']}` (Rayleigh $R_2 = {audit['scan_geometry']['axial_scan_rayleigh_R2']}$, $N_{{\\rm transits}} = {audit['scan_geometry']['n_unique_transits']}$)
- **Crowding / Blends:** `{audit['crowding_blends']}`

![Orbit Diagnostic]({fig_path.name})
"""
    dossier_path = cdir / "DOSSIER.md"
    dossier_path.write_text(md, encoding="utf-8")

    # 4. Write conservative, evidence-first social thread draft
    dist_ly = (1000.0 / max(ast["plx_mas"], 1e-4)) * 3.26156
    thread = (
        f"DRAFT THREAD CARD — {label} ({result['tier']})\n"
        f"Verify visual cutout + literature manually before posting!\n\n"
        f"1/ New Gaia DR4 candidate found via independent epoch-astrometry refit: "
        f"Gaia DR4 {result['source_id']} (~{dist_ly:.0f} light-years away, G={result['g_mag']:.2f}). "
        f"Best-fit orbit: P={kep['period_day']:.1f} d, e={kep['ecc']:.2f}, a0={kep['campbell']['a0_mas']:.2f} mas -> "
        f"inferred dark companion mass M2={dm['m2_msun']:.3f} Msun ({dm['m2_mjup']:.1f} M_Jup) "
        f"[5-fold jackknife: {jk['m2_msun_min']:.3f}-{jk['m2_msun_max']:.3f} Msun].\n\n"
        f"2/ Skeptic checks passed: dChi2={result['delta_chi2']:.0f} (5-param red_chi2 {result['single_star_red_chi2']} -> "
        f"{result['keplerian_red_chi2']}), 2D scan coverage R2={audit['scan_geometry']['axial_scan_rayleigh_R2']}, "
        f"SED companion test={sed['verdict']}. Full reproducible code & diagnostic plot attached.\n"
    )
    (cdir / "THREAD_DRAFT.txt").write_text(thread, encoding="utf-8")
    return dossier_path
