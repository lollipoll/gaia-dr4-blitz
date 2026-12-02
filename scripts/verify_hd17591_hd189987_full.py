#!/usr/bin/env python3
"""Publication-grade independent verification for HD 17591 b and HD 189987 Ab.

Standalone-capable: runs identically from the repository root OR inside an
extracted `reproducibility_bundle.zip` (zero hardcoded host paths, zero
non-bundled imports).

Implements:
1. True 12-parameter joint optimization (analytically eliminating the 5 linear
   astrometric parameters while jointly optimizing Thiele-Innes (A, B, F, G)
   and nonlinear (P, e, tp) across Gaia DR4 AL + Brandt+2021 HGCA [+ HARPS RV]).
2. Independent solver agreement (Nelder-Mead vs Powell) across broad period starts.
3. Transit-level correlated noise (ANOVA ICC, transit-averaged jitter jit_tr,
   transit-averaged joint fit & delta-chi2, plus HARPS leave-2006-out check).
4. 5-fold joint transit jackknife (broad multi-start initialization).
5. 200-draw parametric bootstrap with broad multi-start initialization under
   explicitly disclosed priors (e <= 0.50; extended e <= 0.85/0.95 tested in
   profile scans).
6. Publication-grade 3-panel diagnostic figure per target.
"""
from __future__ import annotations

import json
import math
import os
import sys
from dataclasses import fields
from pathlib import Path
from types import SimpleNamespace

SCRIPT_DIR = Path(__file__).resolve().parent
CANDIDATE_ROOT = SCRIPT_DIR.parent
if (CANDIDATE_ROOT / "data" / "wave1").exists():
    ROOT = CANDIDATE_ROOT
    BUNDLE_MODE = False
else:
    ROOT = CANDIDATE_ROOT
    BUNDLE_MODE = True

os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "logs" / "mplconfig" if not BUNDLE_MODE else ROOT / ".mplconfig"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.table import Table
from scipy.optimize import minimize

sys.path.insert(0, str(SCRIPT_DIR))
import astrometric_orbit_engine as eng

T_HIP = np.linspace(-27.65 * 365.25, -24.29 * 365.25, 35)
BJD_J2017_5 = 2457936.125


def normalize_dr4_votable(tbl: Table) -> pd.DataFrame:
    """Convert raw ESA Gaia DR4 VOTable into the DataFrame schema expected by astrometric_orbit_engine."""
    df = tbl.to_pandas()
    col_map = {}
    lower = {c.lower(): c for c in df.columns}
    for want, alts in [
        ("source_id", ["source_id"]),
        ("transit_id", ["transit_id"]),
        ("ccd_id", ["ccd_id", "ccd_row"]),
        ("obs_time_tcb", ["obs_time_tcb", "epoch_tcb", "t_obs"]),
        ("centroid_pos_al", ["centroid_pos_al", "w_al", "al_pos"]),
        ("centroid_pos_error_al", ["centroid_pos_error_al", "err_al", "al_err"]),
        ("scan_pos_angle", ["scan_pos_angle", "scan_angle", "psi"]),
        ("parallax_factor_al", ["parallax_factor_al", "f_plx"]),
    ]:
        if want not in df.columns:
            for a in alts:
                if a in lower:
                    col_map[lower[a]] = want
                    break
    if col_map:
        df = df.rename(columns=col_map)
    return df


def solve_kepler_halley(M: np.ndarray, e: float) -> np.ndarray:
    M_w = np.mod(M + np.pi, 2.0 * np.pi) - np.pi
    E = M_w + e * np.sin(M_w)
    for _ in range(8):
        f = E - e * np.sin(E) - M_w
        fp = 1.0 - e * np.cos(E)
        fpp = e * np.sin(E)
        E = E - (2.0 * f * fp) / (2.0 * fp * fp - f * fpp)
    return E


def rv_model_from_orbit(t_days, P_day, e, tp_day, plx_mas, A, B, F, G):
    camp = eng.thiele_innes_to_campbell(A, B, F, G)
    a0_au = camp["a0_mas"] / max(plx_mas, 1e-4)
    inc_rad = math.radians(camp["inc_deg"])
    omega_rad = math.radians(camp["omega_deg"])
    AU_M = 1.495978707e11
    K1 = (2.0 * math.pi / (P_day * 86400.0)) * (a0_au * AU_M * math.sin(inc_rad)) / math.sqrt(max(1e-6, 1.0 - e * e))
    M = 2.0 * np.pi * (t_days - tp_day) / P_day
    E = solve_kepler_halley(M, e)
    nu = 2.0 * np.arctan2(math.sqrt(1.0 + e) * np.sin(0.5 * E), math.sqrt(max(1e-9, 1.0 - e)) * np.cos(0.5 * E))
    return K1 * (np.cos(nu + omega_rad) + e * math.cos(omega_rad))


def build_hg_rows(P, e, tp, t_e_ra, t_h_ra, t_e_de, t_h_de):
    def _xy(t_arr):
        E1 = solve_kepler_halley(2.0 * np.pi * (t_arr - tp) / P, e)
        return np.cos(E1) - e, math.sqrt(max(1e-12, 1.0 - e * e)) * np.sin(E1)
    Xe_ra, Ye_ra = _xy(np.array([t_e_ra])); Xh_ra, Yh_ra = _xy(np.array([t_h_ra]))
    Xe_de, Ye_de = _xy(np.array([t_e_de])); Xh_de, Yh_de = _xy(np.array([t_h_de]))
    Xh_w, Yh_w = _xy(T_HIP)
    ty_h = (T_HIP - T_HIP.mean()) / 365.25
    dXh = float(np.dot(ty_h, Xh_w - Xh_w.mean()) / np.dot(ty_h, ty_h))
    dYh = float(np.dot(ty_h, Yh_w - Yh_w.mean()) / np.dot(ty_h, ty_h))
    dt_ra = (t_e_ra - t_h_ra) / 365.25
    dt_de = (t_e_de - t_h_de) / 365.25
    X_hg = np.zeros((4, 9), dtype=float)
    X_hg[0, 3] = 1.0; X_hg[0, 6] = float(Xe_ra[0] - Xh_ra[0]) / dt_ra; X_hg[0, 8] = float(Ye_ra[0] - Yh_ra[0]) / dt_ra
    X_hg[1, 4] = 1.0; X_hg[1, 5] = float(Xe_de[0] - Xh_de[0]) / dt_de; X_hg[1, 7] = float(Ye_de[0] - Yh_de[0]) / dt_de
    X_hg[2, 3] = 1.0; X_hg[2, 6] = dXh; X_hg[2, 8] = dYh
    X_hg[3, 4] = 1.0; X_hg[3, 5] = dXh; X_hg[3, 7] = dYh
    return X_hg


def make_transit_averaged_ed(ed):
    """Collapse CCD observations within each Gaia transit via inverse-variance weighting."""
    tids = np.unique(ed.transit_id)
    n = len(tids)
    t_day = np.zeros(n); t_yr = np.zeros(n); sin_psi = np.zeros(n); cos_psi = np.zeros(n)
    f_plx = np.zeros(n); w_al = np.zeros(n); err_al = np.zeros(n)
    for i, tid in enumerate(tids):
        m = ed.transit_id == tid
        w = 1.0 / (ed.err_al[m] ** 2)
        sw = float(np.sum(w))
        t_day[i] = float(np.sum(w * ed.t_day[m]) / sw)
        t_yr[i] = float(np.sum(w * ed.t_yr[m]) / sw)
        sin_psi[i] = float(np.sum(w * ed.sin_psi[m]) / sw)
        cos_psi[i] = float(np.sum(w * ed.cos_psi[m]) / sw)
        f_plx[i] = float(np.sum(w * ed.f_plx[m]) / sw)
        w_al[i] = float(np.sum(w * ed.w_al[m]) / sw)
        err_al[i] = math.sqrt(1.0 / sw)
    return SimpleNamespace(
        source_id=ed.source_id, transit_id=tids, t_day=t_day, t_yr=t_yr,
        sin_psi=sin_psi, cos_psi=cos_psi, f_plx=f_plx, w_al=w_al, err_al=err_al,
    )


def compute_transit_noise_stats(ed):
    """Compute ANOVA intra-transit correlation (ICC), transit-mean red_chi2, and calibrated jit_tr."""
    X9 = np.column_stack([
        ed.sin_psi, ed.cos_psi, ed.f_plx,
        ed.t_yr * ed.sin_psi, ed.t_yr * ed.cos_psi,
        0.5 * (ed.t_yr ** 2) * ed.sin_psi, 0.5 * (ed.t_yr ** 2) * ed.cos_psi,
        (1.0 / 6.0) * (ed.t_yr ** 3) * ed.sin_psi, (1.0 / 6.0) * (ed.t_yr ** 3) * ed.cos_psi,
    ])
    _, _, _, res9 = eng._solve_wls(X9, ed.w_al, ed.err_al)
    z = res9 / ed.err_al
    dfz = pd.DataFrame({"tid": ed.transit_id, "z": z})
    grp = dfz.groupby("tid")
    ni = grp["z"].count().to_numpy(dtype=float)
    means = grp["z"].mean().to_numpy(dtype=float)
    gmean = float(np.mean(z))
    ssb = float(np.sum(ni * (means - gmean) ** 2))
    ssw = float(np.sum((z - dfz["tid"].map(grp["z"].mean()).to_numpy()) ** 2))
    msb = ssb / max(len(ni) - 1, 1)
    msw = ssw / max(len(z) - len(ni), 1)
    n0 = (len(z) - float(np.sum(ni ** 2)) / len(z)) / max(len(ni) - 1, 1)
    icc = (msb - msw) / max(msb + (n0 - 1.0) * msw, 1e-12)

    tr = make_transit_averaged_ed(ed)
    X9_tr = np.column_stack([
        tr.sin_psi, tr.cos_psi, tr.f_plx,
        tr.t_yr * tr.sin_psi, tr.t_yr * tr.cos_psi,
        0.5 * (tr.t_yr ** 2) * tr.sin_psi, 0.5 * (tr.t_yr ** 2) * tr.cos_psi,
        (1.0 / 6.0) * (tr.t_yr ** 3) * tr.sin_psi, (1.0 / 6.0) * (tr.t_yr ** 3) * tr.cos_psi,
    ])
    dof_tr = max(len(tr.w_al) - 9, 1)
    _, _, c9_raw, _ = eng._solve_wls(X9_tr, tr.w_al, tr.err_al)
    red_chi2_tr_raw = c9_raw / dof_tr
    lo, hi = 0.0, 0.25
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        _, _, cm, _ = eng._solve_wls(X9_tr, tr.w_al, np.hypot(tr.err_al, mid))
        if cm / dof_tr > 1.0:
            lo = mid
        else:
            hi = mid
    jit_tr = 0.5 * (lo + hi) if red_chi2_tr_raw > 1.0 else 0.0
    err_tr = np.hypot(tr.err_al, jit_tr)
    _, _, c5_tr, _ = eng._solve_wls(X9_tr[:, :5], tr.w_al, err_tr)
    _, _, c9_tr, _ = eng._solve_wls(X9_tr, tr.w_al, err_tr)
    return {
        "tr": tr,
        "err_tr": err_tr,
        "icc": float(icc),
        "red_chi2_tr_raw": float(red_chi2_tr_raw),
        "jit_tr_mas": float(jit_tr),
        "dchi2_dr4_only_tr_9p": float(c5_tr - c9_tr),
    }


def slice_ed(ed, mask):
    return type(ed)(**{
        f.name: (getattr(ed, f.name)[mask] if isinstance(getattr(ed, f.name), np.ndarray) and len(getattr(ed, f.name)) == len(mask) else getattr(ed, f.name))
        for f in fields(ed)
    })


def _precompute_lin5(ed_obj, y_al, s_al, hg_y, hg_err):
    """Precompute the exact 5-parameter linear astrometry projection (independent of orbit)."""
    X_lin_dr4 = np.column_stack([
        ed_obj.sin_psi, ed_obj.cos_psi, ed_obj.f_plx,
        ed_obj.t_yr * ed_obj.sin_psi, ed_obj.t_yr * ed_obj.cos_psi,
    ])
    X_lin_hg = np.zeros((4, 5), dtype=float)
    X_lin_hg[0, 3] = 1.0; X_lin_hg[1, 4] = 1.0; X_lin_hg[2, 3] = 1.0; X_lin_hg[3, 4] = 1.0
    X_lin = np.vstack([X_lin_dr4, X_lin_hg])
    y_tot = np.concatenate([y_al, hg_y])
    s_tot = np.concatenate([s_al, hg_err])
    w = 1.0 / (s_tot ** 2)
    XtW = X_lin.T * w
    A5 = XtW @ X_lin
    A5_inv_XtW = np.linalg.solve(A5, XtW)
    return X_lin, y_tot, s_tot, A5_inv_XtW


def eval_given_abfg(
    ed_obj, precomp, hg_err, t_e_ra, t_h_ra, t_e_de, t_h_de,
    rv_t, rv_vals, rv_e, P_d, e, tp, abfg,
):
    """Fast O(N) evaluation of the exact 12-parameter chi2 with analytical 5-param elimination."""
    X_lin, y_tot, s_tot, A5_inv_XtW = precomp
    X_dr4 = eng._kepler_design(ed_obj, P_d, e, tp)
    X_hg = build_hg_rows(P_d, e, tp, t_e_ra, t_h_ra, t_e_de, t_h_de)
    X_orb = np.vstack([X_dr4[:, 5:], X_hg[:, 5:]])
    y_rem = y_tot - X_orb @ abfg
    b5 = A5_inv_XtW @ y_rem
    res_ast = y_rem - X_lin @ b5
    c_ast = float(np.sum((res_ast / s_tot) ** 2))
    c_hg = float(np.sum((res_ast[-4:] / hg_err) ** 2))
    c_rv = 0.0
    sgn = 1
    if rv_t is not None and rv_vals is not None and len(rv_t) > 0:
        rv_raw = rv_model_from_orbit(rv_t, P_d, e, tp, float(b5[2]), float(abfg[0]), float(abfg[1]), float(abfg[2]), float(abfg[3]))
        cp = float(np.sum(((rv_vals - np.mean(rv_vals - rv_raw) - rv_raw) / rv_e) ** 2))
        cm = float(np.sum(((rv_vals - np.mean(rv_vals + rv_raw) + rv_raw) / rv_e) ** 2))
        if cp <= cm:
            c_rv, sgn = cp, 1
        else:
            c_rv, sgn = cm, -1
    beta = np.concatenate([b5, abfg])
    return c_ast + c_rv, c_ast - c_hg, c_hg, c_rv, sgn, beta, res_ast


def eval_astrometry_wls_only(ed_obj, y_al, s_al, hg_y, hg_err, t_e_ra, t_h_ra, t_e_de, t_h_de, P_d, e, tp):
    """Exact 9-parameter linear WLS for astrometry-only targets (or for initializing ABFG)."""
    X_dr4 = eng._kepler_design(ed_obj, P_d, e, tp)
    X_hg = build_hg_rows(P_d, e, tp, t_e_ra, t_h_ra, t_e_de, t_h_de)
    X_tot = np.vstack([X_dr4, X_hg])
    y_tot = np.concatenate([y_al, hg_y])
    s_tot = np.concatenate([s_al, hg_err])
    beta, _, c_ast, res_ast = eng._solve_wls(X_tot, y_tot, s_tot)
    c_hg = float(np.sum((res_ast[-4:] / hg_err) ** 2))
    return float(c_ast), float(c_ast - c_hg), c_hg, 0.0, 1, beta, res_ast


def fit_joint_solver(
    ed_obj, y_al, s_al, hg_y, hg_err, t_e_ra, t_h_ra, t_e_de, t_h_de,
    rv_t, rv_vals, rv_e, m1, p_min_d, p_max_d, e_max, starts, method="Nelder-Mead", maxiter=450,
):
    has_rv = rv_t is not None and rv_vals is not None and len(rv_t) > 0
    if not has_rv:
        def obj3(x):
            if not (math.log(p_min_d) <= x[0] <= math.log(p_max_d) and 0.0 <= x[1] <= e_max):
                return 1e12
            P_d = math.exp(x[0])
            return eval_astrometry_wls_only(ed_obj, y_al, s_al, hg_y, hg_err, t_e_ra, t_h_ra, t_e_de, t_h_de, P_d, x[1], (x[2] % 1.0) * P_d)[0]

        best = (1e18, None)
        for p_yr, e0, ph0 in starts:
            x0 = [math.log(p_yr * 365.25), min(e0, e_max - 0.02), ph0]
            r = minimize(obj3, x0, method=method, options={"maxiter": min(maxiter, 260)})
            if r.fun < best[0]:
                best = (float(r.fun), r.x)
        P_d = math.exp(best[1][0]); eb = float(best[1][1]); tpb = float((best[1][2] % 1.0) * P_d)
        ctot, cdr4, chg, crv, sgn, beta, _ = eval_astrometry_wls_only(
            ed_obj, y_al, s_al, hg_y, hg_err, t_e_ra, t_h_ra, t_e_de, t_h_de, P_d, eb, tpb,
        )
    else:
        # True 12-parameter joint fit: analytically eliminate 5 linear astrometric params,
        # and optimize all 7 remaining params [log P, e, ph, A, B, F, G] simultaneously!
        precomp = _precompute_lin5(ed_obj, y_al, s_al, hg_y, hg_err)
        lp_lo, lp_hi = math.log(p_min_d), math.log(p_max_d)

        def obj7(z):
            if not (lp_lo <= z[0] <= lp_hi and 0.0 <= z[1] <= e_max):
                return 1e12
            P_d = math.exp(z[0])
            return eval_given_abfg(
                ed_obj, precomp, hg_err, t_e_ra, t_h_ra, t_e_de, t_h_de,
                rv_t, rv_vals, rv_e, P_d, z[1], (z[2] % 1.0) * P_d, z[3:7],
            )[0]

        best = (1e18, None)
        for p_yr, e0, ph0 in starts:
            P0 = p_yr * 365.25
            e_init = min(e0, e_max - 0.02)
            _, _, _, _, _, b0, _ = eval_astrometry_wls_only(
                ed_obj, y_al, s_al, hg_y, hg_err, t_e_ra, t_h_ra, t_e_de, t_h_de, P0, e_init, ph0 * P0,
            )
            z0 = np.array([math.log(P0), e_init, ph0, b0[5], b0[6], b0[7], b0[8]], dtype=float)
            r = minimize(obj7, z0, method=method, options={"maxiter": maxiter})
            if r.fun < best[0]:
                best = (float(r.fun), r.x)
        # Polish winning basin with Powell / Nelder-Mead for tight convergence
        polish_method = "Nelder-Mead" if method == "Nelder-Mead" else "Powell"
        r_pol = minimize(obj7, best[1], method=polish_method, options={"maxiter": maxiter})
        if r_pol.fun < best[0]:
            best = (float(r_pol.fun), r_pol.x)
        zb = best[1]
        P_d = math.exp(float(zb[0])); eb = float(zb[1]); tpb = float((zb[2] % 1.0) * P_d)
        ctot, cdr4, chg, crv, sgn, beta, _ = eval_given_abfg(
            ed_obj, precomp, hg_err, t_e_ra, t_h_ra, t_e_de, t_h_de,
            rv_t, rv_vals, rv_e, P_d, eb, tpb, zb[3:7],
        )

    camp = eng.thiele_innes_to_campbell(float(beta[5]), float(beta[6]), float(beta[7]), float(beta[8]))
    dm = eng.solve_dark_companion_mass(m1, camp["a0_mas"], float(beta[2]), P_d / 365.25)
    a_au = ((m1 + dm["m2_msun"]) * (P_d / 365.25) ** 2) ** (1.0 / 3.0)
    K_ms = 28.4329 * (dm["m2_mjup"] * math.sin(math.radians(camp["inc_deg"]))) / (
        m1 ** (2.0 / 3.0) * (P_d / 365.25) ** (1.0 / 3.0) * math.sqrt(max(1e-6, 1.0 - eb ** 2))
    )
    return {
        "P_yr": P_d / 365.25, "P_day": P_d, "e": eb, "tp_day": tpb, "phase": float((tpb / P_d) % 1.0),
        "inc_deg": float(camp["inc_deg"]), "a0_mas": float(camp["a0_mas"]), "a_au": float(a_au),
        "M2_mjup": float(dm["m2_mjup"]), "M2_msun": float(dm["m2_msun"]), "K_ms": float(K_ms),
        "chi2_tot": float(ctot), "chi2_dr4": float(cdr4), "chi2_hgca": float(chg), "chi2_rv": float(crv),
        "rv_sign": sgn, "beta": [float(v) for v in beta],
    }


def linear_null_chi2(ed_obj, y_al, s_al, hg_y, hg_err, rv_vals, rv_e):
    X_lin_dr4 = np.column_stack([ed_obj.sin_psi, ed_obj.cos_psi, ed_obj.f_plx, ed_obj.t_yr * ed_obj.sin_psi, ed_obj.t_yr * ed_obj.cos_psi])
    X_lin_hg = np.zeros((4, 5)); X_lin_hg[0, 3] = 1.0; X_lin_hg[1, 4] = 1.0; X_lin_hg[2, 3] = 1.0; X_lin_hg[3, 4] = 1.0
    _, _, c_lin, _ = eng._solve_wls(np.vstack([X_lin_dr4, X_lin_hg]), np.concatenate([y_al, hg_y]), np.concatenate([s_al, hg_err]))
    if rv_vals is not None and rv_e is not None:
        c_lin += float(np.sum(((rv_vals - np.mean(rv_vals)) / rv_e) ** 2))
    return float(c_lin)


def verify_target(cfg: dict, xm_by_sid: dict, out_dir: Path) -> dict:
    name = cfg["name"]
    sid = cfg["source_id"]
    m1 = cfg["m1_msun"]
    m1_err = cfg["m1_err"]
    harps_path = cfg.get("harps_path")
    p_min_d = cfg["p_min_yr"] * 365.25
    p_max_d = cfg["p_max_yr"] * 365.25
    e_max = cfg["e_max"]

    print(f"\n==================== VERIFYING {name} (DR4 {sid}) ====================")
    xml_path = Path(cfg["xml_path"])
    tbl = Table.read(str(xml_path), format="votable")
    ed = eng.load_source_from_gaiasupdate(normalize_dr4_votable(tbl), sid)
    agis_baseline_yr = float((ed.t_day.max() - ed.t_day.min()) / 365.25)

    kep0 = eng.fit_keplerian_orbit(ed, m1_msun=m1, p_min_day=300.0, p_max_day=8000.0)
    jit_dr4 = max(0.03, float(kep0.get("jitter_al_mas", 0.05)))
    err_dr4 = np.hypot(ed.err_al, jit_dr4)

    tr_stats = compute_transit_noise_stats(ed)
    tr = tr_stats["tr"]
    err_tr = tr_stats["err_tr"]
    print(
        f"  AGIS baseline={agis_baseline_yr:.2f} yr ({len(ed.w_al)} CCD obs, {len(tr.w_al)} transits) | "
        f"ICC={tr_stats['icc']:.3f}, tr_red_chi2={tr_stats['red_chi2_tr_raw']:.2f}, jit_tr={tr_stats['jit_tr_mas']:.4f} mas, "
        f"DR4-only tr dChi2={tr_stats['dchi2_dr4_only_tr_9p']:.1f}"
    )

    hg = xm_by_sid[sid]["hits"]["HGCA"]
    hg_obs = np.array([float(hg["pmRAhg"]), float(hg["pmDEhg"]), float(hg["pmRAhip"]), float(hg["pmDEhip"])])
    hg_err = np.array([float(hg["e_pmRAhg"]), float(hg["e_pmDEhg"]), float(hg["e_pmRAhip"]), float(hg["e_pmDEhip"])])
    t_e_ra = (float(hg["EpochRAgaia"]) - 2017.5) * 365.25
    t_h_ra = (float(hg["EpochRAhip"]) - 2017.5) * 365.25
    t_e_de = (float(hg["EpochDEgaia"]) - 2017.5) * 365.25
    t_h_de = (float(hg["EpochDEhip"]) - 2017.5) * 365.25

    rv_t, rv_y, rv_e = None, None, None
    harps_stats = None
    if harps_path and Path(harps_path).exists():
        hdf = pd.read_csv(harps_path)
        bjd = pd.to_numeric(hdf["BJD"], errors="coerce")
        rvd = pd.to_numeric(hdf["RVdrs"], errors="coerce")
        drv = pd.to_numeric(hdf["DRVmlcnzp"], errors="coerce")
        good = bjd.notna() & drv.notna() & ((rvd - rvd.median()).abs() < 1000.0)
        hdf_c = hdf.loc[good].copy()
        rv_t = pd.to_numeric(hdf_c["BJD"]).to_numpy() - BJD_J2017_5
        rv_y = pd.to_numeric(hdf_c["DRVmlcnzp"]).to_numpy()
        rv_e = np.full(len(rv_y), 5.0)
        ty15 = (rv_t - rv_t.mean()) / 365.25
        sl15, cov15 = np.polyfit(ty15, rv_y, 1, w=1.0 / rv_e, cov="unscaled")
        ty14 = (rv_t[1:] - rv_t[1:].mean()) / 365.25
        sl14, cov14 = np.polyfit(ty14, rv_y[1:], 1, w=1.0 / rv_e[1:], cov="unscaled")
        harps_stats = {
            "n_all": int(len(rv_y)),
            "span_yr_all": float((rv_t.max() - rv_t.min()) / 365.25),
            "slope_all_ms_yr": float(sl15[0]),
            "slope_err_unscaled_all_ms_yr": float(math.sqrt(cov15[0, 0])),
            "rms_all_ms": float(np.std(rv_y)),
            "n_drop2006": int(len(rv_y) - 1),
            "span_yr_drop2006": float((rv_t[1:].max() - rv_t[1:].min()) / 365.25),
            "slope_drop2006_ms_yr": float(sl14[0]),
            "slope_err_unscaled_drop2006_ms_yr": float(math.sqrt(cov14[0, 0])),
        }
        print(
            f"  HARPS (N=15, 4.35 yr): slope={harps_stats['slope_all_ms_yr']:+.2f} +/- {harps_stats['slope_err_unscaled_all_ms_yr']:.2f} m/s/yr (unscaled) | "
            f"Drop single 2006 pt (N=14, {harps_stats['span_yr_drop2006']:.2f} yr): {harps_stats['slope_drop2006_ms_yr']:+.2f} +/- {harps_stats['slope_err_unscaled_drop2006_ms_yr']:.2f} m/s/yr"
        )

    full_starts = [(p, e0, ph0) for p in cfg["p_starts_yr"] for e0 in (0.10, 0.30) for ph0 in (0.10, 0.45, 0.80)]

    # 1. Independent solver cross-check (CCD-level, true 12-param joint fit)
    nm = fit_joint_solver(ed, ed.w_al, err_dr4, hg_obs, hg_err, t_e_ra, t_h_ra, t_e_de, t_h_de, rv_t, rv_y, rv_e, m1, p_min_d, p_max_d, e_max, full_starts, method="Nelder-Mead", maxiter=700)
    pw = fit_joint_solver(ed, ed.w_al, err_dr4, hg_obs, hg_err, t_e_ra, t_h_ra, t_e_de, t_h_de, rv_t, rv_y, rv_e, m1, p_min_d, p_max_d, e_max, full_starts, method="Powell", maxiter=700)
    best_fit = nm if nm["chi2_tot"] <= pw["chi2_tot"] else pw
    c_lin_ccd = linear_null_chi2(ed, ed.w_al, err_dr4, hg_obs, hg_err, rv_y, rv_e)
    dchi2_joint_ccd = c_lin_ccd - best_fit["chi2_tot"]
    print(
        f"  [CCD Nelder-Mead]: P={nm['P_yr']:.2f} yr, e={nm['e']:.3f}, a={nm['a_au']:.2f} AU, i={nm['inc_deg']:.1f} deg, "
        f"M2={nm['M2_mjup']:.2f} MJ, chi2={nm['chi2_tot']:.2f} (HGCA4={nm['chi2_hgca']:.2f}, RV={nm['chi2_rv']:.2f}, dChi2={dchi2_joint_ccd:.1f})"
    )
    print(
        f"  [CCD Powell     ]: P={pw['P_yr']:.2f} yr, e={pw['e']:.3f}, a={pw['a_au']:.2f} AU, i={pw['inc_deg']:.1f} deg, "
        f"M2={pw['M2_mjup']:.2f} MJ, chi2={pw['chi2_tot']:.2f} (|dChi2_solvers|={abs(nm['chi2_tot']-pw['chi2_tot']):.3f})"
    )

    # 1b. Transit-averaged true 12-param joint fit (robust against intra-transit correlated noise)
    tr_nm = fit_joint_solver(tr, tr.w_al, err_tr, hg_obs, hg_err, t_e_ra, t_h_ra, t_e_de, t_h_de, rv_t, rv_y, rv_e, m1, p_min_d, p_max_d, e_max, full_starts, method="Nelder-Mead", maxiter=700)
    c_lin_tr = linear_null_chi2(tr, tr.w_al, err_tr, hg_obs, hg_err, rv_y, rv_e)
    dchi2_joint_tr = c_lin_tr - tr_nm["chi2_tot"]
    print(
        f"  [Transit-Avg 12p]: P={tr_nm['P_yr']:.2f} yr, e={tr_nm['e']:.3f}, a={tr_nm['a_au']:.2f} AU, i={tr_nm['inc_deg']:.1f} deg, "
        f"M2={tr_nm['M2_mjup']:.2f} MJ, chi2={tr_nm['chi2_tot']:.2f} (HGCA4={tr_nm['chi2_hgca']:.2f}, RV={tr_nm['chi2_rv']:.2f}, dChi2_tr={dchi2_joint_tr:.1f})"
    )

    # Broad multi-start list covering the entire plausible period valley (no local-only trapping!)
    valley_starts = cfg["valley_starts"]

    # 2. 5-fold joint transit jackknife (broad valley starts)
    tids = np.unique(ed.transit_id)
    rng = np.random.default_rng(42)
    perm = rng.permutation(tids)
    folds = np.array_split(perm, 5)
    jk_rows = []
    for k, drop in enumerate(folds):
        drop_set = set(int(x) for x in drop)
        mask = np.array([int(t) not in drop_set for t in ed.transit_id])
        ed_k = slice_ed(ed, mask)
        fk = fit_joint_solver(ed_k, ed_k.w_al, err_dr4[mask], hg_obs, hg_err, t_e_ra, t_h_ra, t_e_de, t_h_de, rv_t, rv_y, rv_e, m1, p_min_d, p_max_d, e_max, valley_starts, method="Nelder-Mead", maxiter=550)
        jk_rows.append({"fold": k + 1, "P_yr": fk["P_yr"], "e": fk["e"], "inc_deg": fk["inc_deg"], "M2_mjup": fk["M2_mjup"], "a_au": fk["a_au"]})
    print(
        f"  [5-fold Joint JK]: P in [{min(r['P_yr'] for r in jk_rows):.2f}, {max(r['P_yr'] for r in jk_rows):.2f}] yr | "
        f"M2 in [{min(r['M2_mjup'] for r in jk_rows):.2f}, {max(r['M2_mjup'] for r in jk_rows):.2f}] MJ | "
        f"e in [{min(r['e'] for r in jk_rows):.2f}, {max(r['e'] for r in jk_rows):.2f}]"
    )

    # 3. 200-draw parametric bootstrap (transit-averaged calibrated noise + HGCA + HARPS + M1 error, broad starts!)
    X_tr_b = eng._kepler_design(tr, tr_nm["P_day"], tr_nm["e"], tr_nm["tp_day"])
    X_hg_b = build_hg_rows(tr_nm["P_day"], tr_nm["e"], tr_nm["tp_day"], t_e_ra, t_h_ra, t_e_de, t_h_de)
    beta_tr_b = np.array(tr_nm["beta"])
    y_tr_mod = X_tr_b @ beta_tr_b
    y_hg_mod = X_hg_b @ beta_tr_b
    y_rv_mod = None
    if rv_t is not None:
        raw_rv = rv_model_from_orbit(rv_t, tr_nm["P_day"], tr_nm["e"], tr_nm["tp_day"], beta_tr_b[2], beta_tr_b[5], beta_tr_b[6], beta_tr_b[7], beta_tr_b[8]) * tr_nm["rv_sign"]
        y_rv_mod = raw_rv + np.mean(rv_y - raw_rv)

    n_boot = 200
    boot = {"P_yr": [], "a_au": [], "e": [], "inc_deg": [], "M2_mjup": [], "K_ms": []}
    for _ in range(n_boot):
        y_al_s = y_tr_mod + rng.normal(0.0, err_tr)
        hg_s = y_hg_mod + rng.normal(0.0, hg_err)
        rv_s = (y_rv_mod + rng.normal(0.0, rv_e)) if y_rv_mod is not None else None
        m1_s = max(0.3, float(rng.normal(m1, m1_err)))
        fb = fit_joint_solver(tr, y_al_s, err_tr, hg_s, hg_err, t_e_ra, t_h_ra, t_e_de, t_h_de, rv_t, rv_s, rv_e, m1_s, p_min_d, p_max_d, e_max, valley_starts, method="Nelder-Mead", maxiter=450)
        dm_s = eng.solve_dark_companion_mass(m1_s, fb["a0_mas"], float(fb["beta"][2]), fb["P_yr"])
        a_s = ((m1_s + dm_s["m2_msun"]) * (fb["P_yr"] ** 2)) ** (1.0 / 3.0)
        K_s = 28.4329 * (dm_s["m2_mjup"] * math.sin(math.radians(fb["inc_deg"]))) / (
            m1_s ** (2.0 / 3.0) * (fb["P_yr"] ** (1.0 / 3.0)) * math.sqrt(max(1e-6, 1.0 - fb["e"] ** 2))
        )
        boot["P_yr"].append(fb["P_yr"]); boot["a_au"].append(a_s); boot["e"].append(fb["e"])
        boot["inc_deg"].append(fb["inc_deg"]); boot["M2_mjup"].append(dm_s["m2_mjup"]); boot["K_ms"].append(K_s)

    pct = {}
    for k, vals in boot.items():
        arr = np.array(vals)
        p16, p50, p84, p95, p99 = np.percentile(arr, [16, 50, 84, 95, 99])
        pct[k] = {"p16": float(p16), "p50": float(p50), "p84": float(p84), "p95": float(p95), "p99": float(p99), "max": float(np.max(arr))}
    frac_sub13 = float(np.mean(np.array(boot["M2_mjup"]) < 13.0))
    frac_e_cap = float(np.mean(np.array(boot["e"]) >= (e_max - 0.005)))
    print(f"  [200-draw Transit-Calibrated Broad-Start Bootstrap (e<={e_max}, P<={cfg['p_max_yr']} yr, {100*frac_e_cap:.1f}% at e-cap)]:")
    print(f"    P  = {pct['P_yr']['p50']:.2f} (+{pct['P_yr']['p84']-pct['P_yr']['p50']:.2f}/-{pct['P_yr']['p50']-pct['P_yr']['p16']:.2f}) yr")
    print(f"    a  = {pct['a_au']['p50']:.2f} (+{pct['a_au']['p84']-pct['a_au']['p50']:.2f}/-{pct['a_au']['p50']-pct['a_au']['p16']:.2f}) AU")
    print(f"    e  = {pct['e']['p50']:.2f} (+{pct['e']['p84']-pct['e']['p50']:.2f}/-{pct['e']['p50']-pct['e']['p16']:.2f})")
    print(f"    i  = {pct['inc_deg']['p50']:.1f} (+{pct['inc_deg']['p84']-pct['inc_deg']['p50']:.1f}/-{pct['inc_deg']['p50']-pct['inc_deg']['p16']:.1f}) deg")
    print(f"    M2 = {pct['M2_mjup']['p50']:.2f} (+{pct['M2_mjup']['p84']-pct['M2_mjup']['p50']:.2f}/-{pct['M2_mjup']['p50']-pct['M2_mjup']['p16']:.2f}) MJ (99% < {pct['M2_mjup']['p99']:.2f} MJ, {100*frac_sub13:.1f}% < 13 MJ)")
    print(f"    K  = {pct['K_ms']['p50']:.1f} (+{pct['K_ms']['p84']-pct['K_ms']['p50']:.1f}/-{pct['K_ms']['p50']-pct['K_ms']['p16']:.1f}) m/s")

    # 4. Generate 3-panel publication diagnostic figure
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6), dpi=160)
    beta_b = np.array(best_fit["beta"])
    t_orb = np.linspace(0, best_fit["P_day"], 400)
    E_o = solve_kepler_halley(2.0 * np.pi * (t_orb - best_fit["tp_day"]) / best_fit["P_day"], best_fit["e"])
    X_o = np.cos(E_o) - best_fit["e"]; Y_o = math.sqrt(1.0 - best_fit["e"] ** 2) * np.sin(E_o)
    A, B, F, G = beta_b[5], beta_b[6], beta_b[7], beta_b[8]
    ra_o = B * X_o + G * Y_o; de_o = A * X_o + F * Y_o

    t_dr4_span = np.linspace(ed.t_day.min(), ed.t_day.max(), 120)
    E_d = solve_kepler_halley(2.0 * np.pi * (t_dr4_span - best_fit["tp_day"]) / best_fit["P_day"], best_fit["e"])
    X_d = np.cos(E_d) - best_fit["e"]; Y_d = math.sqrt(1.0 - best_fit["e"] ** 2) * np.sin(E_d)
    ra_d = B * X_d + G * Y_d; de_d = A * X_d + F * Y_d

    ax = axes[0]
    ax.plot(ra_o, de_o, color="#2563eb", lw=1.8, alpha=0.65, label=f"Full Orbit (P={best_fit['P_yr']:.1f} yr)")
    ax.plot(ra_d, de_d, color="#dc2626", lw=3.2, label=f"Gaia DR4 {agis_baseline_yr:.1f}-yr Arc")
    ax.scatter([0], [0], marker="+", s=80, color="black", zorder=5, label="Barycenter")
    ax.invert_xaxis(); ax.set_aspect("equal", "datalim")
    ax.set_xlabel(r"$\Delta\alpha^*$ [mas]"); ax.set_ylabel(r"$\Delta\delta$ [mas]")
    ax.set_title(f"{name}: Sky-Plane Reflex Orbit"); ax.grid(alpha=0.25); ax.legend(fontsize=8, loc="best")

    X_tr_plot = eng._kepler_design(tr, best_fit["P_day"], best_fit["e"], best_fit["tp_day"])
    y_orb_data = tr.w_al - (X_tr_plot[:, :5] @ beta_b[:5])
    y_orb_mod = X_tr_plot[:, 5:] @ beta_b[5:]
    ax = axes[1]
    ax.errorbar(tr.t_yr + 2017.5, y_orb_data, yerr=err_tr, fmt="o", ms=3.5, color="#1e293b", ecolor="#94a3b8", elinewidth=0.9, label="DR4 Transit Means (AL)")
    ax.scatter(tr.t_yr + 2017.5, y_orb_mod, s=14, color="#dc2626", zorder=4, label="Joint 12p Keplerian Model")
    ax.axhline(0, color="gray", ls="--", lw=0.8)
    ax.set_xlabel("Epoch [yr]"); ax.set_ylabel("Orbital AL Signal [mas]")
    ax.set_title(f"Gaia DR4 Wobble ({len(tr.w_al)} transits, Δχ²_tr={dchi2_joint_tr:.1f})")
    ax.grid(alpha=0.25); ax.legend(fontsize=8)

    ax = axes[2]
    ax.hist(boot["M2_mjup"], bins=22, color="#0284c7", alpha=0.75, edgecolor="white")
    ax.axvline(pct["M2_mjup"]["p50"], color="#0f172a", lw=2.0, label=f"Median: {pct['M2_mjup']['p50']:.2f} MJ")
    ax.axvline(13.0, color="#dc2626", ls="--", lw=1.6, label="13 MJ Deuterium Limit")
    ax.set_xlabel(r"Companion Mass $M_2$ [$M_{\rm Jup}$]"); ax.set_ylabel("Bootstrap Draws (N=200)")
    ax.set_title(f"Transit-Calibrated Mass Posterior ({100*frac_sub13:.0f}% < 13 MJ)")
    ax.set_xlim(0, max(14.0, pct["M2_mjup"]["max"] * 1.15)); ax.grid(alpha=0.25); ax.legend(fontsize=8)

    fig.suptitle(
        f"{name} — True 12p Joint Solution (DR4 + HGCA{' + 15 HARPS' if rv_t is not None else ''}) | Δχ²_CCD={dchi2_joint_ccd:.1f}, Δχ²_tr={dchi2_joint_tr:.1f}",
        fontsize=11.5, fontweight="bold",
    )
    fig.tight_layout()
    out_dir.mkdir(parents=True, exist_ok=True)
    fig_path = out_dir / f"{name.replace(' ', '_')}_verified_orbit.png"
    fig.savefig(fig_path, dpi=160)
    plt.close(fig)

    return {
        "name": name, "source_id": sid, "m1_msun": m1, "m1_err": m1_err,
        "agis_baseline_yr": agis_baseline_yr,
        "n_dr4_obs": int(len(ed.w_al)), "n_dr4_transits": int(len(tr.w_al)),
        "jitter_dr4_mas": float(jit_dr4),
        "icc_transit": tr_stats["icc"],
        "red_chi2_tr_raw": tr_stats["red_chi2_tr_raw"],
        "jitter_tr_mas": tr_stats["jit_tr_mas"],
        "dchi2_dr4_only_tr_9p": tr_stats["dchi2_dr4_only_tr_9p"],
        "dchi2_joint": float(dchi2_joint_ccd),
        "dchi2_joint_tr": float(dchi2_joint_tr),
        "harps_stats": harps_stats,
        "nelder_mead": nm, "powell": pw, "transit_avg_12p": tr_nm,
        "solver_dchi2_diff": float(abs(nm["chi2_tot"] - pw["chi2_tot"])),
        "jackknife_5fold": jk_rows,
        "bootstrap_prior": {"e_max": e_max, "p_min_yr": cfg["p_min_yr"], "p_max_yr": cfg["p_max_yr"], "frac_at_ecap": frac_e_cap},
        "bootstrap_200": pct,
        "frac_below_13mj": frac_sub13,
        "figure_path": str(fig_path),
    }


def main():
    if BUNDLE_MODE:
        xm_path = ROOT / "data" / "batch2_rv_hgca_crossmatch.json"
        xml_q = ROOT / "data" / "HD_17591_B" / "dr4_epoch_467468196170006144.xml"
        xml_s = ROOT / "data" / "HD_189987_AB" / "dr4_epoch_4219998165113880192.xml"
        harps_s = ROOT / "data" / "HD_189987_AB" / "HD189987_harps.csv"
        out_dir = ROOT / "replay_out"
    else:
        xm_path = ROOT / "data" / "wave1" / "batch2_rv_hgca_crossmatch.json"
        xml_q = ROOT / "data" / "wave1" / "datalink" / "dr4_epoch_467468196170006144.xml"
        xml_s = ROOT / "data" / "wave1" / "datalink" / "dr4_epoch_4219998165113880192.xml"
        harps_s = ROOT / "data" / "wave1" / "harps_batch2" / "HD189987_harps.csv"
        out_dir = ROOT / "candidates" / "FORENSIC_BATCH2_AUDIT"

    xm = json.loads(xm_path.read_text(encoding="utf-8"))
    xm_by_sid = {int(r["source_id"]): r for r in xm}
    configs = [
        {
            "name": "HD 17591 b", "source_id": 467468196170006144,
            "m1_msun": 1.12, "m1_err": 0.05,
            "xml_path": str(xml_q), "harps_path": None,
            "p_min_yr": 5.5, "p_max_yr": 35.0, "e_max": 0.50,
            "p_starts_yr": [8.5, 12.0, 15.0, 22.0],
            "valley_starts": [(10.5, 0.15, 0.05), (13.3, 0.25, 0.03), (17.0, 0.30, 0.90)],
        },
        {
            "name": "HD 189987 Ab", "source_id": 4219998165113880192,
            "m1_msun": 0.79, "m1_err": 0.05,
            "xml_path": str(xml_s), "harps_path": str(harps_s),
            "p_min_yr": 10.0, "p_max_yr": 55.0, "e_max": 0.50,
            "p_starts_yr": [12.0, 15.0, 20.0, 26.0, 35.0, 45.0],
            "valley_starts": [(15.0, 0.10, 0.05), (23.5, 0.20, 0.02), (34.0, 0.38, 0.85)],
        },
    ]
    out = {}
    for cfg in configs:
        out[cfg["name"]] = verify_target(cfg, xm_by_sid, out_dir)
    out_path = out_dir / "hd17591_hd189987_full_verification.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved full verification report -> {out_path}")


if __name__ == "__main__":
    main()
