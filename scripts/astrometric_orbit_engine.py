"""Core Gaia DR4 epoch-astrometry orbit fitter & skeptic jackknife engine (Wave 1)."""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd
from scipy.optimize import brentq, differential_evolution, minimize

MSUN_TO_MJUP = 1047.5655


def solve_kepler(mean_anomaly: np.ndarray, ecc: float, tol: float = 1e-11, max_iter: int = 30) -> np.ndarray:
    """Vectorized Newton-Raphson solver for Kepler's equation E - e sin(E) = M."""
    M = np.mod(mean_anomaly, 2.0 * np.pi)
    E = M + ecc * np.sin(M) + 0.5 * (ecc**2) * np.sin(2.0 * M)
    for _ in range(max_iter):
        f = E - ecc * np.sin(E) - M
        fp = 1.0 - ecc * np.cos(E)
        dE = -f / fp
        E = E + dE
        if np.max(np.abs(dE)) < tol:
            break
    return E


def thiele_innes_to_campbell(A: float, B: float, F: float, G: float) -> dict[str, float]:
    """Convert Thiele-Innes constants (mas) to Campbell orbital elements."""
    u = 0.5 * (A * A + B * B + F * F + G * G)
    v = A * G - B * F
    disc = max(0.0, u * u - v * v)
    a0_mas = math.sqrt(max(0.0, u + math.sqrt(disc)))
    # cos(i) = v / a0^2 (up to standard quadrant convention)
    cos_i = np.clip(v / (a0_mas * a0_mas), -1.0, 1.0) if a0_mas > 0 else 0.0
    inc_deg = math.degrees(math.acos(cos_i))
    w_plus_O = math.atan2(B - F, A + G)
    w_minus_O = math.atan2(-(B + F), A - G)
    omega_deg = math.degrees(0.5 * (w_plus_O + w_minus_O)) % 360.0
    Omega_deg = math.degrees(0.5 * (w_plus_O - w_minus_O)) % 360.0
    return {
        "a0_mas": float(a0_mas),
        "inc_deg": float(inc_deg),
        "omega_deg": float(omega_deg),
        "Omega_deg": float(Omega_deg),
    }


def solve_dark_companion_mass(m1_msun: float, a0_mas: float, plx_mas: float, period_yr: float) -> dict[str, float]:
    """Solve M2^3 / (M1 + M2)^2 = a_AU^3 / P_yr^2 assuming a dark companion (L2=0)."""
    if plx_mas <= 0 or period_yr <= 0 or a0_mas <= 0:
        return {"a_au": float("nan"), "mass_function_msun": float("nan"), "m2_msun": float("nan"), "m2_mjup": float("nan")}
    a_au = a0_mas / plx_mas
    f_m = (a_au**3) / (period_yr**2)

    def func(m2: float) -> float:
        return (m2**3) - f_m * ((m1_msun + m2) ** 2)

    hi = max(1.0, f_m * 4.0 + 10.0)
    while func(hi) < 0:
        hi *= 2.0
    m2 = float(brentq(func, 1e-9, hi))
    return {
        "a_au": float(a_au),
        "mass_function_msun": float(f_m),
        "m2_msun": m2,
        "m2_mjup": m2 * MSUN_TO_MJUP,
    }


@dataclass
class EpochData:
    source_id: int
    t_yr: np.ndarray
    t_day: np.ndarray
    w_al: np.ndarray
    err_al: np.ndarray
    sin_psi: np.ndarray
    cos_psi: np.ndarray
    f_plx: np.ndarray
    transit_id: np.ndarray


def load_source_from_gaiasupdate(df_raw: pd.DataFrame, source_id: int) -> EpochData:
    """Use ESA's gaiasupdate to filter AGIS-used AL transits and compute scan-angle terms."""
    from gaiasupdate.epoch_astrometry import GaiaEpochAstrometryArchive
    import gaia_id_utils as gid

    df_norm = df_raw.copy()
    df_norm.columns = [str(c).lower() for c in df_norm.columns]
    if "source_id" not in df_norm.columns:
        raise ValueError("Epoch astrometry dataframe missing 'source_id' column")
    sid_int = int(source_id)
    sid_series = gid.extract_gaia_id_series(df_norm["source_id"])
    mask_sid = (sid_series == sid_int).fillna(False)
    sub = df_norm.loc[mask_sid].copy()
    if len(sub) == 0:
        raise ValueError(f"source_id {sid_int} not found in dataframe")
    sub["source_id"] = np.int64(sid_int)
    ea = GaiaEpochAstrometryArchive.from_dataframe(sub)
    ea.epoch_data = ea.epoch_data.epochastrometryarchive.filter_on_used_by_agis()
    if len(ea.epoch_data) == 0:
        raise ValueError(f"source_id {sid_int} has 0 AGIS-used epoch observations")
    if "obs_time_tcb" not in ea.epoch_data.columns:
        raise ValueError(f"source_id {sid_int} epoch table missing 'obs_time_tcb'")
    ea.epoch_data.epochastrometryarchive.sort_by_column("obs_time_tcb")
    ea.epoch_data.epochastrometryarchive.set_relative_time()
    ea.epoch_data = ea.epoch_data.epochastrometryarchive.set_scan_angle_derived_columns()
    d = ea.epoch_data
    t_yr = d["relative_time_year"].to_numpy(dtype=float)
    t_day = d["relative_time_day"].to_numpy(dtype=float)
    w_al = d["centroid_pos_al"].to_numpy(dtype=float)
    err_al = d["centroid_pos_error_al"].to_numpy(dtype=float)
    sin_psi = d["sin_theta"].to_numpy(dtype=float)
    cos_psi = d["cos_theta"].to_numpy(dtype=float)
    f_plx = d["parallax_factor_al"].to_numpy(dtype=float)
    transit_id = d["transit_id"].to_numpy(dtype=np.int64)
    good = (
        np.isfinite(t_yr)
        & np.isfinite(t_day)
        & np.isfinite(w_al)
        & np.isfinite(err_al)
        & (err_al > 0.0)
        & np.isfinite(sin_psi)
        & np.isfinite(cos_psi)
        & np.isfinite(f_plx)
    )
    if not np.any(good):
        raise ValueError(f"source_id {sid_int} has 0 finite AGIS-used epoch measurements with positive errors")
    return EpochData(
        source_id=sid_int,
        t_yr=t_yr[good],
        t_day=t_day[good],
        w_al=w_al[good],
        err_al=err_al[good],
        sin_psi=sin_psi[good],
        cos_psi=cos_psi[good],
        f_plx=f_plx[good],
        transit_id=transit_id[good],
    )


def _solve_wls_chi2(design: np.ndarray, y: np.ndarray, sigma: np.ndarray) -> float:
    """Fast chi2-only weighted linear least squares (avoids unused pinv inside optimization loops)."""
    inv_s = 1.0 / sigma
    Aw = design * inv_s[:, None]
    yw = y * inv_s
    params, _, _, _ = np.linalg.lstsq(Aw, yw, rcond=None)
    resid = y - design @ params
    return float(np.sum((resid * inv_s) ** 2))


def _solve_wls(design: np.ndarray, y: np.ndarray, sigma: np.ndarray) -> tuple[np.ndarray, np.ndarray, float, np.ndarray]:
    inv_s = 1.0 / sigma
    Aw = design * inv_s[:, None]
    yw = y * inv_s
    params, _, _, _ = np.linalg.lstsq(Aw, yw, rcond=None)
    resid = y - design @ params
    chi2 = float(np.sum((resid * inv_s) ** 2))
    cov = np.linalg.pinv(Aw.T @ Aw)
    return params, cov, chi2, resid


def fit_single_star(ed: EpochData) -> dict[str, Any]:
    """Fit 5-parameter single-star astrometric model."""
    X = np.column_stack(
        [
            ed.sin_psi,
            ed.cos_psi,
            ed.f_plx,
            ed.t_yr * ed.sin_psi,
            ed.t_yr * ed.cos_psi,
        ]
    )
    params, cov, chi2, resid = _solve_wls(X, ed.w_al, ed.err_al)
    dof = len(ed.w_al) - 5
    err = np.sqrt(np.maximum(0.0, np.diag(cov)))
    return {
        "n_obs": int(len(ed.w_al)),
        "n_transits": int(len(np.unique(ed.transit_id))),
        "dof": int(dof),
        "chi2": chi2,
        "red_chi2": chi2 / max(1, dof),
        "rms_mas": float(np.sqrt(np.mean(resid**2))),
        "params": {
            "d_ra_mas": float(params[0]),
            "d_dec_mas": float(params[1]),
            "plx_mas": float(params[2]),
            "pmra_mas_yr": float(params[3]),
            "pmdec_mas_yr": float(params[4]),
        },
        "errors": {
            "d_ra_mas": float(err[0]),
            "d_dec_mas": float(err[1]),
            "plx_mas": float(err[2]),
            "pmra_mas_yr": float(err[3]),
            "pmdec_mas_yr": float(err[4]),
        },
        "resid_mas": resid,
    }


def fit_acceleration(ed: EpochData) -> dict[str, Any]:
    """Fit 7-parameter acceleration model (5-param + quadratic acc in RA, Dec)."""
    half_t2 = 0.5 * (ed.t_yr**2)
    X = np.column_stack(
        [
            ed.sin_psi,
            ed.cos_psi,
            ed.f_plx,
            ed.t_yr * ed.sin_psi,
            ed.t_yr * ed.cos_psi,
            half_t2 * ed.sin_psi,
            half_t2 * ed.cos_psi,
        ]
    )
    params, cov, chi2, resid = _solve_wls(X, ed.w_al, ed.err_al)
    dof = len(ed.w_al) - 7
    return {
        "dof": int(dof),
        "chi2": chi2,
        "red_chi2": chi2 / max(1, dof),
        "rms_mas": float(np.sqrt(np.mean(resid**2))),
        "acc_ra_mas_yr2": float(params[5]),
        "acc_dec_mas_yr2": float(params[6]),
    }


def _kepler_design(ed: EpochData, period_day: float, ecc: float, tp_day: float) -> np.ndarray:
    M = 2.0 * np.pi * (ed.t_day - tp_day) / period_day
    E = solve_kepler(M, ecc)
    X_orb = np.cos(E) - ecc
    Y_orb = math.sqrt(max(1e-12, 1.0 - ecc * ecc)) * np.sin(E)
    # delta_x (East/sin_psi) = B*X + G*Y ; delta_y (North/cos_psi) = A*X + F*Y
    return np.column_stack(
        [
            ed.sin_psi,
            ed.cos_psi,
            ed.f_plx,
            ed.t_yr * ed.sin_psi,
            ed.t_yr * ed.cos_psi,
            X_orb * ed.cos_psi,  # A
            X_orb * ed.sin_psi,  # B
            Y_orb * ed.cos_psi,  # F
            Y_orb * ed.sin_psi,  # G
        ]
    )


def _estimate_astrometric_jitter_mas(resid: np.ndarray, err_al: np.ndarray, dof: int) -> float:
    """Solve for additive along-scan noise floor (mas) that brings reduced chi2 to 1.0."""
    dof_eff = max(1, int(dof))
    raw_rchi2 = float(np.sum((resid / err_al) ** 2)) / dof_eff
    if raw_rchi2 <= 1.0:
        return 0.0

    def f(jit: float) -> float:
        return float(np.sum((resid**2) / (err_al**2 + jit * jit))) / dof_eff - 1.0

    hi = max(0.1, float(np.sqrt(np.mean(resid**2))) * 2.0)
    while f(hi) > 0 and hi < 100.0:
        hi *= 2.0
    if f(hi) > 0:
        return hi
    return float(brentq(f, 0.0, hi, xtol=1e-5))


def _compute_keplerian_uncertainties(
    ed: EpochData,
    params9: np.ndarray,
    p_day: float,
    ecc: float,
    tp_day: float,
    sigma_eff: np.ndarray,
    m1_msun: float,
    m1_err_msun: float,
    n_mc: int = 1500,
    seed: int = 123,
) -> dict[str, Any]:
    """Compute 12-param Gauss-Newton covariance + Monte Carlo propagated Campbell & M2 intervals."""
    log_p = math.log10(p_day)

    def model_al(th12: np.ndarray) -> np.ndarray:
        p9 = th12[:9]
        pd_ = 10.0 ** float(th12[9])
        ec_ = float(np.clip(th12[10], 0.0, 0.95))
        tp_ = float(th12[11])
        D_ = _kepler_design(ed, pd_, ec_, tp_)
        return D_ @ p9

    th0 = np.concatenate([params9, np.array([log_p, ecc, tp_day], dtype=float)])
    y0 = model_al(th0)
    n_obs = len(y0)
    J = np.zeros((n_obs, 12), dtype=float)
    D0 = _kepler_design(ed, p_day, ecc, tp_day)
    # Exact analytical derivatives for the 9 linear parameters
    J[:, :9] = D0
    # Central/one-sided finite differences for nonlinear (log10 P, e, tp_day)
    steps = [
        (9, 1e-5),
        (10, 1e-4 if ecc < 0.90 else -1e-4),
        (11, max(1e-3, 1e-4 * p_day)),
    ]
    for col_idx, h in steps:
        th_p = th0.copy()
        th_m = th0.copy()
        if col_idx == 10 and ecc < 2e-4:
            th_p[col_idx] = ecc + abs(h)
            J[:, col_idx] = (model_al(th_p) - y0) / abs(h)
        elif col_idx == 10 and ecc > 0.94:
            th_m[col_idx] = ecc - abs(h)
            J[:, col_idx] = (y0 - model_al(th_m)) / abs(h)
        else:
            th_p[col_idx] += h
            th_m[col_idx] -= h
            J[:, col_idx] = (model_al(th_p) - model_al(th_m)) / (2.0 * h)

    inv_s = 1.0 / sigma_eff
    Jw = J * inv_s[:, None]
    cov12 = np.linalg.pinv(Jw.T @ Jw, rcond=1e-10)
    # Symmetrize & project tiny negative eigenvalues to zero for stable MC sampling
    cov12 = 0.5 * (cov12 + cov12.T)
    eigvals, eigvecs = np.linalg.eigh(cov12)
    cov12_psd = (eigvecs * np.maximum(eigvals, 0.0)) @ eigvecs.T

    rng = np.random.default_rng(seed)
    draws = rng.multivariate_normal(th0, cov12_psd, size=n_mc)
    m1_draws = np.maximum(0.08, rng.normal(m1_msun, max(1e-4, m1_err_msun), size=n_mc))

    p_draws = 10.0 ** np.clip(draws[:, 9], 0.5, 4.5)
    e_draws = np.clip(draws[:, 10], 0.0, 0.95)
    plx_draws = draws[:, 2]
    a0_draws = np.empty(n_mc, dtype=float)
    inc_draws = np.empty(n_mc, dtype=float)
    m2_mj_draws = np.empty(n_mc, dtype=float)

    for k in range(n_mc):
        c = thiele_innes_to_campbell(float(draws[k, 5]), float(draws[k, 6]), float(draws[k, 7]), float(draws[k, 8]))
        a0_draws[k] = c["a0_mas"]
        inc_draws[k] = c["inc_deg"]
        if plx_draws[k] > 0.05 and a0_draws[k] > 0:
            dm = solve_dark_companion_mass(float(m1_draws[k]), c["a0_mas"], float(plx_draws[k]), float(p_draws[k]) / 365.25)
            m2_mj_draws[k] = dm["m2_mjup"]
        else:
            m2_mj_draws[k] = np.nan

    def _stats(arr: np.ndarray) -> dict[str, float]:
        fin = arr[np.isfinite(arr)]
        if len(fin) < 10:
            return {"p16": float("nan"), "p50": float("nan"), "p84": float("nan"), "sigma": float("nan")}
        p16, p50, p84 = np.percentile(fin, [16.0, 50.0, 84.0])
        return {"p16": float(p16), "p50": float(p50), "p84": float(p84), "sigma": float(0.5 * (p84 - p16))}

    m2_st = _stats(m2_mj_draws)
    p_st = _stats(p_draws)
    e_st = _stats(e_draws)
    a0_st = _stats(a0_draws)
    inc_st = _stats(inc_draws)
    plx_st = _stats(plx_draws)

    return {
        "m1_assumed_err_msun": float(m1_err_msun),
        "period_day_err": round(p_st["sigma"], 3),
        "ecc_err": round(e_st["sigma"], 4),
        "plx_mas_err": round(plx_st["sigma"], 4),
        "a0_mas_err": round(a0_st["sigma"], 4),
        "inc_deg_err": round(inc_st["sigma"], 2),
        "m2_mjup_p16": round(m2_st["p16"], 3),
        "m2_mjup_p50": round(m2_st["p50"], 3),
        "m2_mjup_p84": round(m2_st["p84"], 3),
        "m2_mjup_err": round(m2_st["sigma"], 3),
        "m2_msun_err": round(m2_st["sigma"] / MSUN_TO_MJUP, 5),
    }


def fit_keplerian_orbit(
    ed: EpochData,
    m1_msun: float = 1.0,
    m1_err_msun: float | None = None,
    p_min_day: float = 40.0,
    p_max_day: float = 6000.0,
    ecc_max: float = 0.88,
    seed: int = 42,
) -> dict[str, Any]:
    """Global variable-projection Keplerian fit (linear WLS inside nonlinear (logP, e, phase)).

    Also estimates an empirical along-scan noise floor (`jitter_al_mas`) and propagates
    full 12-parameter covariance + host-mass uncertainty into Campbell and companion-mass intervals.
    """
    log_p_lo, log_p_hi = math.log10(p_min_day), math.log10(p_max_day)

    def objective(theta: np.ndarray) -> float:
        log_p, ecc, phase = float(theta[0]), float(theta[1]), float(theta[2])
        if not (log_p_lo <= log_p <= log_p_hi and 0.0 <= ecc <= ecc_max):
            return 1e30
        p_day = 10.0**log_p
        tp_day = phase * p_day
        D = _kepler_design(ed, p_day, ecc, tp_day)
        return _solve_wls_chi2(D, ed.w_al, ed.err_al)

    de = differential_evolution(
        objective,
        bounds=[(log_p_lo, log_p_hi), (0.0, ecc_max), (0.0, 1.0)],
        seed=seed,
        maxiter=180,
        popsize=18,
        tol=1e-4,
        polish=False,
    )
    res = minimize(
        objective,
        de.x,
        method="Nelder-Mead",
        options={"maxiter": 2000, "xatol": 1e-6, "fatol": 1e-6},
    )
    best_x = res.x if res.fun <= de.fun else de.x
    p_day = float(10.0 ** best_x[0])
    ecc = float(np.clip(best_x[1], 0.0, ecc_max))
    phase = float(best_x[2] % 1.0)
    tp_day = phase * p_day

    D = _kepler_design(ed, p_day, ecc, tp_day)
    params, cov, chi2, resid = _solve_wls(D, ed.w_al, ed.err_al)
    dof = len(ed.w_al) - 12
    A, B, F, G = float(params[5]), float(params[6]), float(params[7]), float(params[8])
    camp = thiele_innes_to_campbell(A, B, F, G)
    mass = solve_dark_companion_mass(m1_msun, camp["a0_mas"], float(params[2]), p_day / 365.25)

    # Calibrated noise floor + uncertainty intervals
    jitter_al_mas = _estimate_astrometric_jitter_mas(resid, ed.err_al, dof)
    sigma_eff = np.sqrt(ed.err_al**2 + jitter_al_mas**2)
    m1_err = float(m1_err_msun) if m1_err_msun is not None else max(0.03, 0.08 * m1_msun)
    unc = _compute_keplerian_uncertainties(ed, params, p_day, ecc, tp_day, sigma_eff, m1_msun, m1_err, seed=seed + 7)

    # Compute orbital-only sky signal for plotting
    orb_al = D[:, 5:] @ params[5:]

    return {
        "dof": int(dof),
        "chi2": chi2,
        "red_chi2": chi2 / max(1, dof),
        "jitter_al_mas": round(jitter_al_mas, 4),
        "rms_mas": float(np.sqrt(np.mean(resid**2))),
        "period_day": p_day,
        "period_yr": p_day / 365.25,
        "ecc": ecc,
        "tp_day": tp_day,
        "astrometry": {
            "d_ra_mas": float(params[0]),
            "d_dec_mas": float(params[1]),
            "plx_mas": float(params[2]),
            "pmra_mas_yr": float(params[3]),
            "pmdec_mas_yr": float(params[4]),
        },
        "thiele_innes": {"A": A, "B": B, "F": F, "G": G},
        "campbell": camp,
        "dark_mass": mass,
        "uncertainties": unc,
        "resid_mas": resid,
        "orb_al_mas": orb_al,
    }


def transit_jackknife_check(ed: EpochData, best_fit: dict[str, Any], m1_msun: float) -> dict[str, Any]:
    """Skeptic check: drop each unique transit group (5-fold chunked) & refit locally to check stability."""
    uniq_t = np.unique(ed.transit_id)
    chunks = np.array_split(uniq_t, min(5, len(uniq_t)))
    m2_vals = []
    p_vals = []
    a0_vals = []
    for ch in chunks:
        mask = ~np.isin(ed.transit_id, ch)
        sub_ed = EpochData(
            source_id=ed.source_id,
            t_yr=ed.t_yr[mask],
            t_day=ed.t_day[mask],
            w_al=ed.w_al[mask],
            err_al=ed.err_al[mask],
            sin_psi=ed.sin_psi[mask],
            cos_psi=ed.cos_psi[mask],
            f_plx=ed.f_plx[mask],
            transit_id=ed.transit_id[mask],
        )

        def obj(theta: np.ndarray) -> float:
            lp, ec, ph = float(theta[0]), float(theta[1]), float(theta[2])
            if not (1.3 <= lp <= 3.9 and 0.0 <= ec <= 0.92):
                return 1e30
            p_d = 10.0**lp
            D = _kepler_design(sub_ed, p_d, ec, (ph % 1.0) * p_d)
            return _solve_wls_chi2(D, sub_ed.w_al, sub_ed.err_al)

        x0 = np.array([math.log10(best_fit["period_day"]), best_fit["ecc"], (best_fit["tp_day"] / best_fit["period_day"]) % 1.0])
        res = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 600})
        p_d = float(10.0 ** res.x[0])
        ec = float(np.clip(res.x[1], 0.0, 0.92))
        D = _kepler_design(sub_ed, p_d, ec, (res.x[2] % 1.0) * p_d)
        pr, _, _, _ = _solve_wls(D, sub_ed.w_al, sub_ed.err_al)
        c = thiele_innes_to_campbell(float(pr[5]), float(pr[6]), float(pr[7]), float(pr[8]))
        m = solve_dark_companion_mass(m1_msun, c["a0_mas"], float(pr[2]), p_d / 365.25)
        m2_vals.append(m["m2_msun"])
        p_vals.append(p_d)
        a0_vals.append(c["a0_mas"])

    return {
        "n_folds": len(chunks),
        "m2_msun_min": float(np.nanmin(m2_vals)),
        "m2_msun_max": float(np.nanmax(m2_vals)),
        "period_day_min": float(np.nanmin(p_vals)),
        "period_day_max": float(np.nanmax(p_vals)),
        "a0_mas_min": float(np.nanmin(a0_vals)),
        "a0_mas_max": float(np.nanmax(a0_vals)),
    }
