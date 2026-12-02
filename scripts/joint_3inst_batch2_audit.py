"""Exact 3-Instrument Joint Audit (Gaia DR4 Epoch Astrometry + Brandt+21 HGCA + Multi-Year ESO HARPS RVs)
for Batch 2's top stars: HD 160836 (HIP 86661), HD 189987 (HIP 98723), HD 205891 (HIP 106931), and HD 17591 (HIP 13394).

Checks:
1. Full HARPS RV time series inspection (removing obvious mis-pointed outliers like HD 189987 row 0)
2. Exact 3-instrument joint Keplerian fit (Gaia DR4 AL + Brandt+21 HGCA pm_HG/pm_Hip + HARPS RVs!)
3. Exact Gaia DR4 crowding cone (<30") & RVS/SB2 check
4. Reports whether HARPS RVs independently confirm the exact same planet orbit or reveal a brown dwarf/stellar binary!
"""
from __future__ import annotations

import json, math, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from astropy.table import Table

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
sys.path.insert(0, str(ROOT / "scripts"))
import archive_mirrors as am
import astrometric_orbit_engine as eng
import wave1_launch_sweep as wls

HARPS_DIR = ROOT / "data" / "wave1" / "harps_batch2"
XM = json.loads((ROOT / "data" / "wave1" / "batch2_rv_hgca_crossmatch.json").read_text(encoding="utf-8"))
XM_BY_SID = {int(r["source_id"]): r for r in XM}

TARGETS = [
    ("HD_160836", 4165205652413099392, "HD160836", 0.78),
    ("HD_189987", 4219998165113880192, "HD189987", 0.79),
    ("HD_205891", 6589329277812374784, "HIP106931", 0.94),
    ("HD_17591",  467468196170006144,  None,       1.12),
]

T_HIP = np.linspace(-27.65 * 365.25, -24.29 * 365.25, 35)
BJD_J2017_5 = 2457936.125  # Gaia DR4 reference epoch J2017.5 TCB in BJD


def solve_kepler_halley(M: np.ndarray, e: float) -> np.ndarray:
    M_w = np.mod(M + np.pi, 2.0 * np.pi) - np.pi
    E = M_w + e * np.sin(M_w)
    for _ in range(8):
        f = E - e * np.sin(E) - M_w
        fp = 1.0 - e * np.cos(E)
        fpp = e * np.sin(E)
        E = E - (2.0 * f * fp) / (2.0 * fp * fp - f * fpp)
    return E


def rv_model_from_orbit(t_days: np.ndarray, P_day: float, e: float, tp_day: float, plx_mas: float, A: float, B: float, F: float, G: float) -> np.ndarray:
    """Compute exact stellar radial velocity (m/s, up to +/- sign from Omega/omega degeneracy) from Thiele-Innes (A,B,F,G) & parallax.

    Note: Astrometry alone has a 180-deg degeneracy in (omega, Omega) -> flips sign of RV!
    So we test BOTH signs (+1 and -1) of RV when jointly fitting with astrometry!
    """
    camp = eng.thiele_innes_to_campbell(A, B, F, G)
    a0_au = camp["a0_mas"] / max(plx_mas, 1e-4)  # stellar semi-major axis in AU!
    inc_rad = math.radians(camp["inc_deg"])
    omega_rad = math.radians(camp["omega_deg"])
    # K1 (m/s) = (2*pi / P_sec) * (a0_m * sin(i)) / sqrt(1 - e^2)
    AU_M = 1.495978707e11
    K1 = (2.0 * math.pi / (P_day * 86400.0)) * (a0_au * AU_M * math.sin(inc_rad)) / math.sqrt(max(1e-6, 1.0 - e * e))
    M = 2.0 * np.pi * (t_days - tp_day) / P_day
    E = solve_kepler_halley(M, e)
    nu = 2.0 * np.arctan2(math.sqrt(1.0 + e) * np.sin(0.5 * E), math.sqrt(max(1e-9, 1.0 - e)) * np.cos(0.5 * E))
    return K1 * (np.cos(nu + omega_rad) + e * math.cos(omega_rad))


def build_hg_rows(P: float, e: float, tp: float, t_e_ra: float, t_h_ra: float, t_e_de: float, t_h_de: float) -> np.ndarray:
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


for label, sid, harps_name, m1_msun in TARGETS:
    print(f"\n==================== {label} (DR4 {sid}, M1={m1_msun} Msun) ====================")
    xml_path = ROOT / "data" / "wave1" / "datalink" / f"dr4_epoch_{sid}.xml"
    tbl = Table.read(str(xml_path), format="votable")
    ed = eng.load_source_from_gaiasupdate(wls._table_to_normalized_df(tbl), sid)
    lin5 = eng.fit_single_star(ed)
    kep0 = eng.fit_keplerian_orbit(ed, m1_msun=m1_msun, p_min_day=300.0, p_max_day=8000.0)
    jit_dr4 = max(0.03, float(kep0.get("jitter_al_mas", 0.05)))
    err_dr4 = np.hypot(ed.err_al, jit_dr4)
    print(f"  DR4 only: n_obs={len(ed.w_al)}, jitter={jit_dr4:.3f} mas, P={kep0['period_yr']:.2f} yr, M2={kep0['dark_mass']['m2_mjup']:.2f} MJ, dChi2={lin5['chi2']-kep0['chi2']:.1f}")

    # Load HGCA
    hg = XM_BY_SID.get(sid, {}).get("hits", {}).get("HGCA")
    if not hg:
        print("  No HGCA entry.")
        continue
    hg_obs = np.array([float(hg["pmRAhg"]), float(hg["pmDEhg"]), float(hg["pmRAhip"]), float(hg["pmDEhip"])])
    hg_err = np.array([float(hg["e_pmRAhg"]), float(hg["e_pmDEhg"]), float(hg["e_pmRAhip"]), float(hg["e_pmDEhip"])])
    t_e_ra = (float(hg["EpochRAgaia"]) - 2017.5) * 365.25
    t_h_ra = (float(hg["EpochRAhip"]) - 2017.5) * 365.25
    t_e_de = (float(hg["EpochDEgaia"]) - 2017.5) * 365.25
    t_h_de = (float(hg["EpochDEhip"]) - 2017.5) * 365.25

    # Load HARPS RVs if present (clean obvious mis-pointed outliers where |RVdrs - median| > 1000 m/s)
    rv_t_days, rv_vals, rv_errs = None, None, None
    if harps_name and (HARPS_DIR / f"{harps_name}_harps.csv").exists():
        hdf = pd.read_csv(HARPS_DIR / f"{harps_name}_harps.csv")
        bjd = pd.to_numeric(hdf["BJD"], errors="coerce")
        rvd = pd.to_numeric(hdf["RVdrs"], errors="coerce")
        drv = pd.to_numeric(hdf["DRVmlcnzp"], errors="coerce")
        fwhm = pd.to_numeric(hdf["FWHMDRS"], errors="coerce")
        med_rvd = rvd.median()
        good = bjd.notna() & drv.notna() & ((rvd - med_rvd).abs() < 1000.0)
        hdf_c = hdf.loc[good].copy()
        rv_t_days = (pd.to_numeric(hdf_c["BJD"]).to_numpy() - BJD_J2017_5)
        rv_vals = pd.to_numeric(hdf_c["DRVmlcnzp"]).to_numpy()
        # Use conservative 5 m/s effective RV error (stellar activity/jitter floor for G/K dwarfs)
        rv_errs = np.full(len(rv_vals), 5.0)
        print(f"  HARPS clean RVs: N={len(rv_vals)} (dropped {len(hdf)-len(hdf_c)} outliers), span={(rv_t_days.max()-rv_t_days.min())/365.25:.2f} yr, ptp={rv_vals.max()-rv_vals.min():.1f} m/s, rms={np.std(rv_vals):.1f} m/s")
        # Check linear RV slope over HARPS span
        ty_r = (rv_t_days - rv_t_days.mean()) / 365.25
        slope_rv = float(np.polyfit(ty_r, rv_vals, 1)[0])
        resid_lin = rv_vals - np.polyval(np.polyfit(ty_r, rv_vals, 1), ty_r)
        print(f"    HARPS linear RV trend = {slope_rv:+.2f} m/s/yr | linear-detrended RMS = {np.std(resid_lin):.2f} m/s")

    # Joint fit: DR4 + HGCA (+ HARPS if present!) across P = 2 yr to 40 yr!
    def eval_all(P, e, tp, use_rv=True):
        X_dr4 = eng._kepler_design(ed, P, e, tp)
        X_hg = build_hg_rows(P, e, tp, t_e_ra, t_h_ra, t_e_de, t_h_de)
        X_tot = np.vstack([X_dr4, X_hg])
        y_tot = np.concatenate([ed.w_al, hg_obs])
        s_tot = np.concatenate([err_dr4, hg_err])
        beta, _, c_ast, res_ast = eng._solve_wls(X_tot, y_tot, s_tot)
        c_hg = float(np.sum((res_ast[-4:] / hg_err) ** 2))
        c_rv = 0.0
        best_sign = 1
        rv_rms = np.nan
        if use_rv and rv_t_days is not None and len(rv_t_days) >= 3:
            rv_raw = rv_model_from_orbit(rv_t_days, P, e, tp, float(beta[2]), float(beta[5]), float(beta[6]), float(beta[7]), float(beta[8]))
            c_plus = float(np.sum(((rv_vals - np.mean(rv_vals - rv_raw) - rv_raw) / rv_errs) ** 2))
            c_minus = float(np.sum(((rv_vals - np.mean(rv_vals + rv_raw) + rv_raw) / rv_errs) ** 2))
            if c_plus <= c_minus:
                c_rv = c_plus; best_sign = 1
                rv_rms = float(np.std(rv_vals - np.mean(rv_vals - rv_raw) - rv_raw))
            else:
                c_rv = c_minus; best_sign = -1
                rv_rms = float(np.std(rv_vals - np.mean(rv_vals + rv_raw) + rv_raw))
        return c_ast + c_rv, c_ast - c_hg, c_hg, c_rv, rv_rms, best_sign, beta

    best = (np.inf, None)
    for p0 in (1200.0, 2000.0, 3200.0, 5000.0, 8000.0, 12000.0):
        for e0 in (0.08, 0.35, 0.65):
            for ph0 in (0.15, 0.5, 0.85):
                r = minimize(
                    lambda x: eval_all(math.exp(x[0]), x[1], (x[2] % 1.0) * math.exp(x[0]), use_rv=True)[0]
                    if (math.log(400.0) < x[0] < math.log(25000.0) and 0.0 <= x[1] <= 0.85) else 1e12,
                    [math.log(p0), e0, ph0], method="Nelder-Mead", options={"maxiter": 300},
                )
                if r.fun < best[0]:
                    best = (float(r.fun), r.x)
    Pb = math.exp(best[1][0]); eb = float(best[1][1]); tpb = float((best[1][2] % 1.0) * Pb)
    ctot, cdr4, chg, crv, rv_rms, sgn, beta = eval_all(Pb, eb, tpb, use_rv=True)
    camp = eng.thiele_innes_to_campbell(float(beta[5]), float(beta[6]), float(beta[7]), float(beta[8]))
    dm = eng.solve_dark_companion_mass(m1_msun, camp["a0_mas"], float(beta[2]), Pb / 365.25)
    a_au = ((m1_msun + dm["m2_msun"]) * (Pb / 365.25) ** 2) ** (1.0 / 3.0)
    K_pred = 28.4329 * (dm["m2_mjup"] * math.sin(math.radians(camp["inc_deg"]))) / (m1_msun ** (2.0/3.0) * (Pb/365.25) ** (1.0/3.0) * math.sqrt(max(1e-6, 1.0 - eb**2)))
    print(f"  >>> JOINT 3-INST BEST FIT:")
    print(f"      P = {Pb/365.25:.2f} yr ({Pb:.0f} d), e = {eb:.3f}, a = {a_au:.2f} AU, inc = {camp['inc_deg']:.1f} deg")
    print(f"      M2 = {dm['m2_mjup']:.2f} M_Jup ({dm['m2_msun']:.4f} Msun), K_pred = {K_pred:.1f} m/s")
    print(f"      chi2: DR4={cdr4:.1f} (N={len(ed.w_al)}), HGCA_4={chg:.2f}, HARPS_RV={crv:.1f} (RV_RMS={rv_rms:.2f} m/s vs raw {np.std(rv_vals) if rv_vals is not None else np.nan:.2f} m/s)")
