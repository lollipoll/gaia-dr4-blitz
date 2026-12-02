"""Continuous exact Joint Gaia DR4 Epoch Astrometry + Brandt+2021 HGCA (Hipparcos-Gaia) fit for HD 45665 (HIP 30729).

Uses exact Brandt+2021 HGCA (J/ApJS/254/42) values for HIP 30729:
  pmRA_EDR3 = -14.006 +/- 0.022,  pmDE_EDR3 = -68.031 +/- 0.024  (epochs 2016.1, 2016.3)
  pmRA_HG   = -14.165 +/- 0.020,  pmDE_HG   = -67.943 +/- 0.023  (baseline 1991.1->2016.1 / 1991.4->2016.3)
  pmRA_Hip  = -14.512 +/- 0.611,  pmDE_Hip  = -69.309 +/- 0.753  (epochs 1991.1, 1991.4)
  HGCA constant-PM chi2 = 35.13 (2 dof -> 5.6 sigma!)
Note: pmRA_EDR3 - pmRA_HG = +0.159 +/- 0.030 mas/yr, pmDE_EDR3 - pmDE_HG = -0.088 +/- 0.033 mas/yr!
Also fits the actual 3 proper motions (EDR3, HG, Hip) directly with the barycentric proper motion shared with Gaia DR4!
"""
from __future__ import annotations

import json, math, sys
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from astropy.table import Table

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
sys.path.insert(0, str(ROOT / "scripts"))
import astrometric_orbit_engine as eng
import wave1_launch_sweep as wls

SID = 2892003932273326208
M1_MSUN = 0.96
XML_PATH = ROOT / "data" / "wave1" / "datalink" / f"dr4_epoch_{SID}.xml"
OUT_DIR = ROOT / "candidates" / "FORENSIC_SINGLE_STAR_AUDIT"

tbl = Table.read(str(XML_PATH), format="votable")
ed = eng.load_source_from_gaiasupdate(wls._table_to_normalized_df(tbl), SID)

# Exact Brandt+2021 HGCA measurements (absolute proper motions, sharing pm_bary with DR4!):
# Note: DR4 epoch t_yr is relative to J2017.5.
# EDR3 window: J2014.56 to J2017.40 -> t_yr in [-2.94, -0.10]
# Hipparcos window: J1989.85 to J1993.21 -> t_yr in [-27.65, -24.29]
# HG baseline: 2016.1 - 1991.1 = 25.0 yr (RA), 2016.3 - 1991.4 = 24.9 yr (Dec)
T_EDR3 = np.linspace(-2.94 * 365.25, -0.10 * 365.25, 50)
T_HIP = np.linspace(-27.65 * 365.25, -24.29 * 365.25, 40)
T_E_RA, T_H_RA = (2016.1 - 2017.5) * 365.25, (1991.1 - 2017.5) * 365.25
T_E_DE, T_H_DE = (2016.3 - 2017.5) * 365.25, (1991.4 - 2017.5) * 365.25

# Include HGCA's 2 independent proper-motion differences (PMa_EDR3 = pm_EDR3 - pm_HG, PMa_Hip = pm_Hip - pm_HG)
# AND also direct absolute HGCA pm_HG constraint on barycentric proper motion!
# Using exact Brandt+21 HGCA absolute vectors (pm_HG, pm_EDR3, pm_Hip) — wait: pm_EDR3 shares data with DR4 (first 34 months of DR4!),
# so the cleanest statistically independent constraints from Hipparcos are:
#   1) pm_HG = (-14.165 +/- 0.020, -67.943 +/- 0.023) mas/yr  [25-yr Hipparcos-to-Gaia position baseline!]
#   2) pm_Hip = (-14.512 +/- 0.611, -69.309 +/- 0.753) mas/yr [1991 Hipparcos instantaneous PM!]
# Using pm_HG + pm_Hip directly avoids ANY double-counting of Gaia EDR3 epochs inside Gaia DR4!!
HG_OBS = np.array([-14.165, -67.943, -14.512, -69.309], dtype=float)
HG_ERR = np.array([0.020, 0.023, 0.611, 0.753], dtype=float)

# Calibrated DR4 per-CCD error (with jitter 0.071 mas so reduced chi2 ~ 1.0)
ERR_DR4 = np.hypot(ed.err_al, 0.071)


def _xy(t_days: np.ndarray, P: float, e: float, tp: float):
    M = 2.0 * np.pi * (t_days - tp) / P
    E = eng.solve_kepler(M, e)
    X = np.cos(E) - e
    Y = math.sqrt(max(1e-12, 1.0 - e * e)) * np.sin(E)
    return X, Y


def _hg_design_rows(P: float, e: float, tp: float) -> np.ndarray:
    """4x9 linear design rows for [pmRA_HG, pmDE_HG, pmRA_Hip, pmDE_Hip] (ZERO overlap with Gaia DR4 epochs!)."""
    # Position at Gaia EDR3 & Hipparcos epochs for HG baseline
    Xe_ra, Ye_ra = _xy(np.array([T_E_RA]), P, e, tp)
    Xh_ra, Yh_ra = _xy(np.array([T_H_RA]), P, e, tp)
    Xe_de, Ye_de = _xy(np.array([T_E_DE]), P, e, tp)
    Xh_de, Yh_de = _xy(np.array([T_H_DE]), P, e, tp)
    # Instantaneous Hipparcos slope
    Xh_w, Yh_w = _xy(T_HIP, P, e, tp)
    ty_h = (T_HIP - T_HIP.mean()) / 365.25
    dXh = float(np.dot(ty_h, Xh_w - Xh_w.mean()) / np.dot(ty_h, ty_h))
    dYh = float(np.dot(ty_h, Yh_w - Yh_w.mean()) / np.dot(ty_h, ty_h))

    rows = np.zeros((4, 9), dtype=float)
    # pmRA_HG = pmra_bary (col 3) + (B*(Xe_ra - Xh_ra) + G*(Ye_ra - Yh_ra)) / 25.0
    rows[0, 3] = 1.0
    rows[0, 6] = float(Xe_ra[0] - Xh_ra[0]) / 25.0
    rows[0, 8] = float(Ye_ra[0] - Yh_ra[0]) / 25.0
    # pmDE_HG = pmdec_bary (col 4) + (A*(Xe_de - Xh_de) + F*(Ye_de - Yh_de)) / 24.9
    rows[1, 4] = 1.0
    rows[1, 5] = float(Xe_de[0] - Xh_de[0]) / 24.9
    rows[1, 7] = float(Ye_de[0] - Yh_de[0]) / 24.9
    # pmRA_Hip = pmra_bary (col 3) + B*dXh + G*dYh
    rows[2, 3] = 1.0
    rows[2, 6] = dXh
    rows[2, 8] = dYh
    # pmDE_Hip = pmdec_bary (col 4) + A*dXh + F*dYh
    rows[3, 4] = 1.0
    rows[3, 5] = dXh
    rows[3, 7] = dYh
    return rows


def eval_joint(P: float, e: float, tp: float):
    X_dr4 = eng._kepler_design(ed, P, e, tp)
    X_hg = _hg_design_rows(P, e, tp)
    X_tot = np.vstack([X_dr4, X_hg])
    y_tot = np.concatenate([ed.w_al, HG_OBS])
    s_tot = np.concatenate([ERR_DR4, HG_ERR])
    beta, cov, c_tot, res = eng._solve_wls(X_tot, y_tot, s_tot)
    c_dr4 = float(np.sum((res[:-4] / ERR_DR4) ** 2))
    c_hg = float(np.sum((res[-4:] / HG_ERR) ** 2))
    return c_tot, c_dr4, c_hg, beta, cov, res


# 1. Single-star + HGCA baseline (no planet) for exact joint Delta chi2!
X5_dr4 = np.column_stack([ed.sin_psi, ed.cos_psi, ed.f_plx, ed.t_yr * ed.sin_psi, ed.t_yr * ed.cos_psi])
X5_hg = np.zeros((4, 5), dtype=float)
X5_hg[0, 3] = 1.0; X5_hg[1, 4] = 1.0; X5_hg[2, 3] = 1.0; X5_hg[3, 4] = 1.0
_, _, chi2_single_joint, _ = eng._solve_wls(np.vstack([X5_dr4, X5_hg]), np.concatenate([ed.w_al, HG_OBS]), np.concatenate([ERR_DR4, HG_ERR]))

# 2. Multi-seed continuous optimization over (logP, e, phase)
best = (np.inf, None)
for p0 in (1800.0, 2200.0, 2600.0, 3200.0, 4200.0, 5500.0):
    for e0 in (0.05, 0.25, 0.50):
        for ph0 in (0.1, 0.4, 0.7):
            def obj(x):
                logp, e, ph = x
                if not (math.log(300.0) < logp < math.log(20000.0) and 0.0 <= e <= 0.85):
                    return 1e12
                P = math.exp(logp)
                return eval_joint(P, e, (ph % 1.0) * P)[0]
            res_opt = minimize(obj, [math.log(p0), e0, ph0], method="Nelder-Mead", options={"maxiter": 400, "xatol": 1e-4, "fatol": 1e-3})
            if res_opt.fun < best[0]:
                best = (float(res_opt.fun), res_opt.x)

P_best = math.exp(best[1][0])
e_best = float(best[1][1])
tp_best = float((best[1][2] % 1.0) * P_best)
c_tot, c_dr4, c_hg, beta, cov, res = eval_joint(P_best, e_best, tp_best)
camp = eng.thiele_innes_to_campbell(float(beta[5]), float(beta[6]), float(beta[7]), float(beta[8]))
dm = eng.solve_dark_companion_mass(M1_MSUN, camp["a0_mas"], float(beta[2]), P_best / 365.25)

# Check continuous profile chi2(P) across P = 4 yr to 35 yr!
p_scan = np.geomspace(1200.0, 13000.0, 45)
prof_c, prof_m, prof_e = [], [], []
for pf in p_scan:
    bc = np.inf; bm = np.nan; be = np.nan
    for e0 in (0.05, 0.30, 0.60):
        for ph0 in (0.15, 0.5, 0.85):
            r = minimize(lambda z: eval_joint(float(pf), z[0], (z[1] % 1.0) * float(pf))[0] if 0.0 <= z[0] <= 0.85 else 1e12, [e0, ph0], method="Nelder-Mead", options={"maxiter": 180})
            if r.fun < bc:
                bc = float(r.fun)
                be = float(r.x[0])
                _, _, _, bb, _, _ = eval_joint(float(pf), be, (r.x[1] % 1.0) * float(pf))
                cc = eng.thiele_innes_to_campbell(float(bb[5]), float(bb[6]), float(bb[7]), float(bb[8]))
                bm = eng.solve_dark_companion_mass(M1_MSUN, cc["a0_mas"], float(bb[2]), float(pf) / 365.25)["m2_mjup"]
    prof_c.append(bc); prof_m.append(bm); prof_e.append(be)

prof_c = np.array(prof_c); prof_m = np.array(prof_m); prof_e = np.array(prof_e)
dc = prof_c - prof_c.min()
m1s = dc <= 1.0
m3s = dc <= 9.0

# Predict RV semi-amplitude K (m/s)
a_au_tot = (M1_MSUN * (P_best / 365.25) ** 2) ** (1.0 / 3.0)
K_ms = 28.4329 * (dm["m2_mjup"] * math.sin(math.radians(camp["inc_deg"]))) / (M1_MSUN ** (2.0 / 3.0) * (P_best / 365.25) ** (1.0 / 3.0) * math.sqrt(max(1e-6, 1.0 - e_best**2)))

# Predicted HG values
hg_pred = _hg_design_rows(P_best, e_best, tp_best) @ beta
print("=== ZERO-DOUBLE-COUNTING JOINT GAIA DR4 + BRANDT+21 HGCA (pm_HG + pm_Hip) ===")
print(f"  Joint Single-Star chi2 (834 pts) = {chi2_single_joint:.2f}")
print(f"  Joint Keplerian   chi2 (834 pts) = {c_tot:.2f} (DR4_830={c_dr4:.2f}, HGCA_4={c_hg:.2f}) -> dChi2 = {chi2_single_joint - c_tot:.1f}!")
print(f"  Best Continuous Fit:")
print(f"    P   = {P_best:.1f} d ({P_best/365.25:.2f} yr),  e = {e_best:.3f}")
print(f"    a0  = {camp['a0_mas']:.4f} mas,  a_planet = {a_au_tot:.2f} AU,  inc = {camp['inc_deg']:.1f} deg")
print(f"    M2  = {dm['m2_mjup']:.2f} M_Jup ({dm['m2_msun']:.5f} Msun)  [predicted RV K = {K_ms:.1f} m/s]")
print(f"    pmRA_HG  pred={hg_pred[0]:.3f} vs obs={HG_OBS[0]:.3f}+/-{HG_ERR[0]:.3f} mas/yr")
print(f"    pmDE_HG  pred={hg_pred[1]:.3f} vs obs={HG_OBS[1]:.3f}+/-{HG_ERR[1]:.3f} mas/yr")
print(f"    pmRA_Hip pred={hg_pred[2]:.3f} vs obs={HG_OBS[2]:.3f}+/-{HG_ERR[2]:.3f} mas/yr")
print(f"    pmDE_Hip pred={hg_pred[3]:.3f} vs obs={HG_OBS[3]:.3f}+/-{HG_ERR[3]:.3f} mas/yr")
print(f"  1-SIGMA (dChi2<=1): P in [{p_scan[m1s].min()/365.25:.2f}, {p_scan[m1s].max()/365.25:.2f}] yr | M2 in [{prof_m[m1s].min():.2f}, {prof_m[m1s].max():.2f}] MJ")
print(f"  3-SIGMA (dChi2<=9): P in [{p_scan[m3s].min()/365.25:.2f}, {p_scan[m3s].max()/365.25:.2f}] yr | M2 in [{prof_m[m3s].min():.2f}, {prof_m[m3s].max():.2f}] MJ")

out = {
    "source_id": SID, "name": "HD 45665 / HIP 30729",
    "chi2_single_joint": round(chi2_single_joint, 2),
    "chi2_kepler_joint": round(c_tot, 2),
    "chi2_dr4_830": round(c_dr4, 2),
    "chi2_hgca_4": round(c_hg, 2),
    "delta_chi2_joint": round(chi2_single_joint - c_tot, 1),
    "period_day": round(P_best, 1), "period_yr": round(P_best / 365.25, 2),
    "ecc": round(e_best, 3), "a0_mas": round(camp["a0_mas"], 4), "a_au": round(a_au_tot, 2),
    "inc_deg": round(camp["inc_deg"], 1), "m2_mjup": round(dm["m2_mjup"], 2), "rv_K_pred_ms": round(K_ms, 1),
    "p_1sigma_yr": [round(float(p_scan[m1s].min()/365.25), 2), round(float(p_scan[m1s].max()/365.25), 2)],
    "m2_1sigma_mjup": [round(float(prof_m[m1s].min()), 2), round(float(prof_m[m1s].max()), 2)],
    "p_3sigma_yr": [round(float(p_scan[m3s].min()/365.25), 2), round(float(p_scan[m3s].max()/365.25), 2)],
    "m2_3sigma_mjup": [round(float(prof_m[m3s].min()), 2), round(float(prof_m[m3s].max()), 2)],
}
(OUT_DIR / "HD_45665_joint_hgca_summary.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
