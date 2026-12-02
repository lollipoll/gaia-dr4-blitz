"""Joint Gaia DR4 Epoch Astrometry + Multi-Instrument Radial Velocity Keplerian Orbit Fitter (Wave 1).

Simultaneously fits 1D along-scan Gaia epoch astrometry (mas) and multi-instrument spectroscopic
radial velocities (km/s), supporting:
  - Per-instrument velocity zero-point offsets (gamma_k, solved analytically via WLS)
  - Per-instrument RV jitter (sigma_jit_k) & astrometric noise floor (sigma_jit_al) via Gaussian NLL
  - Optional linear RV trend (dv/dt) model comparison (Delta-BIC)
  - Explicit testing of both astrometric node ambiguities (omega, Omega) vs (omega+pi, Omega+pi)
  - Gauss-Newton + Monte Carlo uncertainty propagation into M2 (M_Jup / M_sun), P, e, inc, a0
  - Independent astrometry-only vs RV-only vs joint consistency summary
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.optimize import differential_evolution, minimize

import astrometric_orbit_engine as eng

AU_PER_YR_TO_KMS = 4.7404704635
GAIA_DR4_REF_JD_TCB = 2457936.875  # J2017.5 TCB


@dataclass
class RVData:
    t_day: np.ndarray  # days relative to J2017.5 TCB (same origin as EpochData.t_day)
    rv_kms: np.ndarray
    err_kms: np.ndarray
    instrument: np.ndarray | None = None

    def __post_init__(self) -> None:
        self.t_day = np.asarray(self.t_day, dtype=float)
        self.rv_kms = np.asarray(self.rv_kms, dtype=float)
        self.err_kms = np.asarray(self.err_kms, dtype=float)
        if self.instrument is None:
            self.instrument = np.array(["default"] * len(self.t_day), dtype=object)
        else:
            self.instrument = np.asarray(self.instrument, dtype=object)

    @classmethod
    def from_bjd_csv(
        cls,
        csv_path: Path | str,
        time_col: str = "bjd",
        rv_col: str = "rv",
        err_col: str = "e_rv",
        inst_col: str | None = "inst",
        unit: str = "m/s",
        ref_jd: float = GAIA_DR4_REF_JD_TCB,
    ) -> "RVData":
        """Load multi-instrument RV time series from CSV (strictly validating units and positive finite errors)."""
        df = pd.read_csv(csv_path)
        u_norm = unit.strip().lower()
        if u_norm in ("m/s", "ms", "mps"):
            scale = 1e-3
        elif u_norm in ("km/s", "kms"):
            scale = 1.0
        else:
            raise ValueError(f"Unsupported RV unit {unit!r}; expected 'm/s' or 'km/s'")
        t_day = df[time_col].to_numpy(dtype=float) - float(ref_jd)
        rv_kms = df[rv_col].to_numpy(dtype=float) * scale
        err_kms = df[err_col].to_numpy(dtype=float) * scale
        if not (np.all(np.isfinite(t_day)) and np.all(np.isfinite(rv_kms)) and np.all(np.isfinite(err_kms)) and np.all(err_kms > 0.0)):
            raise ValueError(f"RV CSV {csv_path} contains non-finite timestamps/RVs or non-positive uncertainties")
        inst = df[inst_col].astype(str).to_numpy(dtype=object) if (inst_col and inst_col in df.columns) else None
        return cls(t_day=t_day, rv_kms=rv_kms, err_kms=err_kms, instrument=inst)


def campbell_to_thiele_innes(a0_mas: float, inc_rad: float, omega_rad: float, Omega_rad: float) -> tuple[float, float, float, float]:
    """Convert Campbell elements (a0, i, omega, Omega) to Thiele-Innes (A, B, F, G) in mas."""
    cw, sw = math.cos(omega_rad), math.sin(omega_rad)
    cO, sO = math.cos(Omega_rad), math.sin(Omega_rad)
    ci = math.cos(inc_rad)
    A = a0_mas * (cw * cO - sw * sO * ci)
    B = a0_mas * (cw * sO + sw * cO * ci)
    F = a0_mas * (-sw * cO - cw * sO * ci)
    G = a0_mas * (-sw * sO + cw * cO * ci)
    return A, B, F, G


def predict_rv_kms(
    t_day: np.ndarray,
    period_day: float,
    ecc: float,
    tp_day: float,
    a0_mas: float,
    plx_mas: float,
    inc_rad: float,
    omega_rad: float,
    gamma_kms: float | np.ndarray = 0.0,
) -> np.ndarray:
    """Predict primary-star radial velocity (km/s) from astrometric orbit elements."""
    period_yr = period_day / 365.25
    a1_au = a0_mas / max(plx_mas, 1e-6)
    K1 = (2.0 * math.pi * a1_au * math.sin(inc_rad) * AU_PER_YR_TO_KMS) / (
        period_yr * math.sqrt(max(1e-12, 1.0 - ecc * ecc))
    )
    M = 2.0 * np.pi * (t_day - tp_day) / period_day
    E = eng.solve_kepler(M, ecc)
    true_anom = 2.0 * np.arctan2(
        math.sqrt(1.0 + ecc) * np.sin(0.5 * E),
        math.sqrt(max(1e-12, 1.0 - ecc)) * np.cos(0.5 * E),
    )
    # Gaia / Campbell primary star RV convention: v_r = gamma + K1 * (cos(nu + omega) + e*cos(omega))
    return gamma_kms + K1 * (np.cos(true_anom + omega_rad) + ecc * math.cos(omega_rad))


def _solve_rv_linear_offsets(
    rv: RVData,
    vr_orb: np.ndarray,
    rv_sig: np.ndarray,
    inst_names: list[str],
    inst_idx: np.ndarray,
    include_trend: bool = False,
) -> tuple[np.ndarray, float, np.ndarray]:
    """Analytically solve per-instrument RV offsets gamma_k (+ optional linear trend dv/dt)."""
    n_rv = len(rv.t_day)
    n_inst = len(inst_names)
    n_cols = n_inst + (1 if include_trend else 0)
    X = np.zeros((n_rv, n_cols), dtype=float)
    for k in range(n_inst):
        X[inst_idx == k, k] = 1.0
    t_mid_yr = (rv.t_day - float(np.mean(rv.t_day))) / 365.25
    if include_trend:
        X[:, n_inst] = t_mid_yr
    y = rv.rv_kms - vr_orb
    inv_s = 1.0 / rv_sig
    params, _, _, _ = np.linalg.lstsq(X * inv_s[:, None], y * inv_s, rcond=None)
    gammas = params[:n_inst]
    dv_dt = float(params[n_inst]) if include_trend else 0.0
    resid = y - X @ params
    return gammas, dv_dt, resid


def fit_rv_only(
    rv: RVData,
    p_min_day: float = 30.0,
    p_max_day: float = 8000.0,
    ecc_max: float = 0.88,
    seed: int = 42,
) -> dict[str, Any]:
    """Independent multi-instrument RV-only Keplerian fit (for astro-vs-RV consistency checks)."""
    inst_names = sorted(set(str(x) for x in rv.instrument))
    inst_map = {n: i for i, n in enumerate(inst_names)}
    inst_idx = np.array([inst_map[str(x)] for x in rv.instrument], dtype=int)
    n_inst = len(inst_names)
    log_p_lo, log_p_hi = math.log10(p_min_day), math.log10(p_max_day)

    def _rv_design(p_day: float, ecc: float, tp_day: float) -> np.ndarray:
        M = 2.0 * np.pi * (rv.t_day - tp_day) / p_day
        E = eng.solve_kepler(M, ecc)
        nu = 2.0 * np.arctan2(
            math.sqrt(1.0 + ecc) * np.sin(0.5 * E),
            math.sqrt(max(1e-12, 1.0 - ecc)) * np.cos(0.5 * E),
        )
        # Linearized RV: K*cos(w)*(cos(nu)+e) - K*sin(w)*sin(nu) + gamma_k
        X = np.zeros((len(rv.t_day), 2 + n_inst), dtype=float)
        X[:, 0] = np.cos(nu) + ecc
        X[:, 1] = -np.sin(nu)
        for k in range(n_inst):
            X[inst_idx == k, 2 + k] = 1.0
        return X

    inv_s = 1.0 / np.maximum(rv.err_kms, 1e-4)

    def obj(th: np.ndarray) -> float:
        lp, ec, ph = float(th[0]), float(th[1]), float(th[2])
        if not (log_p_lo <= lp <= log_p_hi and 0.0 <= ec <= ecc_max):
            return 1e30
        p_d = 10.0**lp
        X = _rv_design(p_d, ec, (ph % 1.0) * p_d)
        p, _, _, _ = np.linalg.lstsq(X * inv_s[:, None], rv.rv_kms * inv_s, rcond=None)
        res = rv.rv_kms - X @ p
        return float(np.sum((res * inv_s) ** 2))

    de = differential_evolution(obj, bounds=[(log_p_lo, log_p_hi), (0.0, ecc_max), (0.0, 1.0)], seed=seed, maxiter=120, popsize=14, polish=False)
    nm = minimize(obj, de.x, method="Nelder-Mead", options={"maxiter": 1500})
    bx = nm.x if nm.fun <= de.fun else de.x
    p_d = float(10.0 ** bx[0])
    ec = float(np.clip(bx[1], 0.0, ecc_max))
    tp_d = float((bx[2] % 1.0) * p_d)
    X = _rv_design(p_d, ec, tp_d)
    p, _, _, _ = np.linalg.lstsq(X * inv_s[:, None], rv.rv_kms * inv_s, rcond=None)
    resid = rv.rv_kms - X @ p
    k1 = float(math.hypot(p[0], p[1]))
    omega_deg = math.degrees(math.atan2(p[1], p[0])) % 360.0
    return {
        "period_day": p_d,
        "ecc": ec,
        "tp_day": tp_d,
        "K1_kms": k1,
        "K1_ms": k1 * 1000.0,
        "omega_deg": omega_deg,
        "rms_rv_ms": float(np.sqrt(np.mean(resid**2)) * 1000.0),
        "chi2_rv": float(np.sum((resid * inv_s) ** 2)),
        "instruments": inst_names,
    }


def fit_joint_astrometry_rv(
    ed: eng.EpochData,
    rv: RVData,
    m1_msun: float = 1.0,
    m1_err_msun: float | None = None,
    p_min_day: float = 30.0,
    p_max_day: float = 8000.0,
    ecc_max: float = 0.88,
    rv_jitter_kms: float | None = None,
    fit_jitter: bool = True,
    include_trend: bool = False,
    seed: int = 42,
) -> dict[str, Any]:
    """Jointly fit Gaia DR4 epoch astrometry + multi-instrument radial velocities.

    - Solves 5 astrometric parameters analytically via WLS.
    - Solves per-instrument RV zero-point offsets gamma_k (+ optional linear trend) analytically via WLS.
    - Optimizes per-instrument RV jitter (when `fit_jitter=True` and `rv_jitter_kms is None`) and
      astrometric noise floor via exact Gaussian negative log-likelihood.
    - Explicitly tests both astrometric node choices (omega, Omega) and (omega+pi, Omega+pi).
    - Computes Gauss-Newton + Monte Carlo uncertainty intervals on M2, P, e, inc, a0.
    """
    inst_names = sorted(set(str(x) for x in rv.instrument))
    inst_map = {n: i for i, n in enumerate(inst_names)}
    inst_idx = np.array([inst_map[str(x)] for x in rv.instrument], dtype=int)
    n_inst = len(inst_names)

    log_p_lo, log_p_hi = math.log10(p_min_day), math.log10(p_max_day)
    X5 = np.column_stack(
        [ed.sin_psi, ed.cos_psi, ed.f_plx, ed.t_yr * ed.sin_psi, ed.t_yr * ed.cos_psi]
    )

    # 1. Astrometry-only warm start (gives calibrated astrometric jitter + both node candidates!)
    astro_only = eng.fit_keplerian_orbit(
        ed, m1_msun=m1_msun, m1_err_msun=m1_err_msun, p_min_day=p_min_day, p_max_day=p_max_day, ecc_max=ecc_max, seed=seed
    )
    jit_al_init = max(0.0, float(astro_only.get("jitter_al_mas", 0.0)))
    a0_guess = max(0.03, astro_only["campbell"]["a0_mas"])
    log_a0_lo = math.log10(max(0.005, a0_guess * 0.05))
    log_a0_hi = math.log10(max(50.0, a0_guess * 15.0))

    # Determine whether to optimize jitter parameters (if rv_jitter_kms is explicitly passed as float > 0 or fit_jitter=False, fix them)
    opt_jitter = bool(fit_jitter and rv_jitter_kms is None)
    fixed_rv_jit = float(rv_jitter_kms) if rv_jitter_kms is not None else 0.0

    def _unpack_and_eval(theta: np.ndarray, return_details: bool = False) -> tuple[float, dict[str, Any] | None]:
        log_p, ecc, phase, log_a0, cos_i, omega, Omega = [float(x) for x in theta[:7]]
        if not (log_p_lo <= log_p <= log_p_hi and 0.0 <= ecc <= ecc_max and -1.0 <= cos_i <= 1.0):
            return 1e30, None
        if not (log_a0_lo <= log_a0 <= log_a0_hi):
            return 1e30, None

        if opt_jitter:
            jit_al = float(theta[7])
            jit_rv_per_inst = np.asarray(theta[8 : 8 + n_inst], dtype=float)
            if jit_al < 0.0 or jit_al > 5.0 or np.any(jit_rv_per_inst < 0.0) or np.any(jit_rv_per_inst > 2.0):
                return 1e30, None
        else:
            jit_al = jit_al_init
            jit_rv_per_inst = np.full(n_inst, fixed_rv_jit, dtype=float)

        p_day = 10.0**log_p
        a0_mas = 10.0**log_a0
        tp_day = (phase % 1.0) * p_day
        inc_rad = math.acos(max(-1.0, min(1.0, cos_i)))
        A, B, F, G = campbell_to_thiele_innes(a0_mas, inc_rad, omega, Omega)

        M_al = 2.0 * np.pi * (ed.t_day - tp_day) / p_day
        E_al = eng.solve_kepler(M_al, ecc)
        X_orb = np.cos(E_al) - ecc
        Y_orb = math.sqrt(max(1e-12, 1.0 - ecc * ecc)) * np.sin(E_al)
        dx_al = B * X_orb + G * Y_orb
        dy_al = A * X_orb + F * Y_orb
        orb_al = dx_al * ed.sin_psi + dy_al * ed.cos_psi

        sig_al = np.sqrt(ed.err_al**2 + jit_al**2)
        inv_s_al = 1.0 / sig_al
        y_lin = ed.w_al - orb_al
        p5, _, _, _ = np.linalg.lstsq(X5 * inv_s_al[:, None], y_lin * inv_s_al, rcond=None)
        plx_mas = float(p5[2])
        if plx_mas <= 0.01:
            return 1e29, None
        resid_al = y_lin - X5 @ p5
        chi2_al = float(np.sum((resid_al * inv_s_al) ** 2))
        nll_al = chi2_al + float(np.sum(2.0 * np.log(sig_al)))

        vr_orb = predict_rv_kms(rv.t_day, p_day, ecc, tp_day, a0_mas, plx_mas, inc_rad, omega, 0.0)
        rv_sig = np.sqrt(rv.err_kms**2 + jit_rv_per_inst[inst_idx] ** 2)
        gammas, dv_dt, resid_rv = _solve_rv_linear_offsets(
            rv, vr_orb, rv_sig, inst_names, inst_idx, include_trend=include_trend
        )
        chi2_rv = float(np.sum((resid_rv / rv_sig) ** 2))
        nll_rv = chi2_rv + float(np.sum(2.0 * np.log(rv_sig)))
        nll_total = nll_al + nll_rv

        if not return_details:
            return nll_total, None

        k1_kms = (
            2.0 * math.pi * (a0_mas / plx_mas) * math.sin(inc_rad) * AU_PER_YR_TO_KMS
        ) / ((p_day / 365.25) * math.sqrt(max(1e-12, 1.0 - ecc * ecc)))
        return nll_total, {
            "nll_total": nll_total,
            "chi2_total": chi2_al + chi2_rv,
            "chi2_al": chi2_al,
            "chi2_rv": chi2_rv,
            "period_day": p_day,
            "period_yr": p_day / 365.25,
            "ecc": ecc,
            "tp_day": tp_day,
            "a0_mas": a0_mas,
            "inc_deg": math.degrees(inc_rad),
            "omega_deg": math.degrees(omega) % 360.0,
            "Omega_deg": math.degrees(Omega) % 360.0,
            "K1_kms": k1_kms,
            "K1_ms": k1_kms * 1000.0,
            "gamma_kms": float(gammas[0]),
            "instrument_gammas_kms": {inst_names[k]: round(float(gammas[k]), 5) for k in range(n_inst)},
            "instrument_jitter_ms": {inst_names[k]: round(float(jit_rv_per_inst[k]) * 1000.0, 2) for k in range(n_inst)},
            "jitter_al_mas": round(jit_al, 4),
            "dv_dt_kms_yr": round(dv_dt, 6) if include_trend else 0.0,
            "plx_mas": plx_mas,
            "pmra_mas_yr": float(p5[3]),
            "pmdec_mas_yr": float(p5[4]),
            "rms_al_mas": float(np.sqrt(np.mean(resid_al**2))),
            "rms_rv_kms": float(np.sqrt(np.mean(resid_rv**2))),
            "rms_rv_ms": float(np.sqrt(np.mean(resid_rv**2)) * 1000.0),
            "dark_mass": eng.solve_dark_companion_mass(m1_msun, a0_mas, plx_mas, p_day / 365.25),
            "_p5": p5,
            "_gammas": gammas,
            "_sig_al": sig_al,
            "_rv_sig": rv_sig,
        }

    # 2. Global search over the 7 orbital parameters (with initial jitter), then test BOTH node warm starts!
    def obj_orb_only(th7: np.ndarray) -> float:
        if opt_jitter:
            full = np.concatenate([th7, np.array([jit_al_init] + [0.005] * n_inst)])
        else:
            full = th7
        return _unpack_and_eval(full)[0]

    bounds7 = [
        (log_p_lo, log_p_hi),
        (0.0, ecc_max),
        (0.0, 1.0),
        (log_a0_lo, log_a0_hi),
        (-1.0, 1.0),
        (0.0, 2.0 * math.pi),
        (0.0, 2.0 * math.pi),
    ]
    de = differential_evolution(obj_orb_only, bounds=bounds7, seed=seed, maxiter=140, popsize=14, tol=1e-4, polish=False)

    # Build candidate starting points: DE best + BOTH astrometric node choices from astro_only!
    ac = astro_only["campbell"]
    lp0 = math.log10(np.clip(astro_only["period_day"], p_min_day, p_max_day))
    ec0 = float(np.clip(astro_only["ecc"], 0.0, ecc_max))
    ph0 = float((astro_only["tp_day"] / astro_only["period_day"]) % 1.0)
    la0 = math.log10(np.clip(ac["a0_mas"], 10**log_a0_lo, 10**log_a0_hi))
    ci0 = float(np.clip(math.cos(math.radians(ac["inc_deg"])), -0.999, 0.999))
    w0 = math.radians(ac["omega_deg"])
    O0 = math.radians(ac["Omega_deg"])

    starts7 = [
        de.x,
        np.array([lp0, ec0, ph0, la0, ci0, w0 % (2 * math.pi), O0 % (2 * math.pi)]),
        np.array([lp0, ec0, ph0, la0, ci0, (w0 + math.pi) % (2 * math.pi), (O0 + math.pi) % (2 * math.pi)]),
    ]
    best_x = None
    best_val = 1e31
    for s7 in starts7:
        x0 = np.concatenate([s7, np.array([jit_al_init] + [0.005] * n_inst)]) if opt_jitter else s7
        res = minimize(
            lambda th: _unpack_and_eval(th)[0],
            x0,
            method="Nelder-Mead",
            options={"maxiter": 4000, "xatol": 1e-6, "fatol": 1e-5},
        )
        # Powell polish for clean convergence across jitter + orbital parameters
        res2 = minimize(
            lambda th: _unpack_and_eval(th)[0],
            res.x,
            method="Nelder-Mead",
            options={"maxiter": 3000, "xatol": 1e-7, "fatol": 1e-6},
        )
        cand_x = res2.x if res2.fun <= res.fun else res.x
        cand_v = min(res.fun, res2.fun)
        if cand_v < best_val:
            best_val = cand_v
            best_x = cand_x

    assert best_x is not None
    _, details = _unpack_and_eval(best_x, return_details=True)
    assert details is not None

    # 3. Gauss-Newton covariance on joint residuals (using optimized sigmas) -> MC error bars!
    p5_best = details.pop("_p5")
    gam_best = details.pop("_gammas")
    sig_al = details.pop("_sig_al")
    rv_sig = details.pop("_rv_sig")
    dv_dt_best = float(details["dv_dt_kms_yr"])

    # Parameter vector for Jacobian: [log_p, ecc, phase, log_a0, cos_i, omega, Omega, p5(5), gammas(n_inst), (dv_dt)]
    orb7 = best_x[:7].copy()
    th_jac0 = np.concatenate([orb7, p5_best, gam_best] + ([np.array([dv_dt_best])] if include_trend else []))
    n_p = len(th_jac0)
    t_mid_yr = (rv.t_day - float(np.mean(rv.t_day))) / 365.25

    def _joint_model(th: np.ndarray) -> np.ndarray:
        lp_, ec_, ph_, la0_, ci_, w_, O_ = [float(v) for v in th[:7]]
        p5_ = th[7:12]
        gam_ = th[12 : 12 + n_inst]
        slp_ = float(th[12 + n_inst]) if include_trend else 0.0
        pd_ = 10.0**lp_
        a0_ = 10.0**la0_
        tp_ = ph_ * pd_
        inc_ = math.acos(max(-1.0, min(1.0, ci_)))
        A_, B_, F_, G_ = campbell_to_thiele_innes(a0_, inc_, w_, O_)
        M_ = 2.0 * np.pi * (ed.t_day - tp_) / pd_
        E_ = eng.solve_kepler(M_, ec_)
        Xo = np.cos(E_) - ec_
        Yo = math.sqrt(max(1e-12, 1.0 - ec_ * ec_)) * np.sin(E_)
        mod_al = X5 @ p5_ + (B_ * Xo + G_ * Yo) * ed.sin_psi + (A_ * Xo + F_ * Yo) * ed.cos_psi
        mod_rv = predict_rv_kms(rv.t_day, pd_, ec_, tp_, a0_, float(p5_[2]), inc_, w_, gam_[inst_idx]) + slp_ * t_mid_yr
        return np.concatenate([mod_al / sig_al, mod_rv / rv_sig])

    y0 = _joint_model(th_jac0)
    J = np.zeros((len(y0), n_p), dtype=float)
    step_sizes = [1e-5, 1e-4, 1e-4, 1e-4, 1e-4, 1e-4, 1e-4] + [1e-4] * (n_p - 7)
    for j in range(n_p):
        h = step_sizes[j]
        tp = th_jac0.copy()
        tm = th_jac0.copy()
        tp[j] += h
        tm[j] -= h
        if j == 1:
            tp[j] = min(0.95, tp[j])
            tm[j] = max(0.0, tm[j])
        if j == 4:
            tp[j] = min(0.9999, tp[j])
            tm[j] = max(-0.9999, tm[j])
        J[:, j] = (_joint_model(tp) - _joint_model(tm)) / max(1e-12, tp[j] - tm[j])

    cov = np.linalg.pinv(J.T @ J, rcond=1e-10)
    cov = 0.5 * (cov + cov.T)
    ev, evec = np.linalg.eigh(cov)
    cov_psd = (evec * np.maximum(ev, 0.0)) @ evec.T

    n_mc = 2000
    rng = np.random.default_rng(seed + 19)
    draws = rng.multivariate_normal(th_jac0, cov_psd, size=n_mc)
    m1_err = float(m1_err_msun) if m1_err_msun is not None else max(0.03, 0.08 * m1_msun)
    m1_draws = np.maximum(0.08, rng.normal(m1_msun, max(1e-4, m1_err), size=n_mc))

    p_draws = 10.0 ** np.clip(draws[:, 0], 0.5, 4.5)
    e_draws = np.clip(draws[:, 1], 0.0, 0.95)
    a0_draws = 10.0 ** np.clip(draws[:, 3], -4.0, 3.0)
    inc_draws = np.degrees(np.arccos(np.clip(draws[:, 4], -1.0, 1.0)))
    plx_draws = draws[:, 9]
    m2_mj_draws = np.array(
        [
            eng.solve_dark_companion_mass(float(m1_draws[k]), float(a0_draws[k]), float(plx_draws[k]), float(p_draws[k]) / 365.25)["m2_mjup"]
            if plx_draws[k] > 0.05
            else np.nan
            for k in range(n_mc)
        ]
    )

    def _sig(arr: np.ndarray) -> tuple[float, float, float, float]:
        fin = arr[np.isfinite(arr)]
        p16, p50, p84 = np.percentile(fin, [16.0, 50.0, 84.0])
        return float(p16), float(p50), float(p84), float(0.5 * (p84 - p16))

    m2_16, m2_50, m2_84, m2_sig = _sig(m2_mj_draws)
    _, _, _, p_sig = _sig(p_draws)
    _, _, _, e_sig = _sig(e_draws)
    _, _, _, a0_sig = _sig(a0_draws)
    _, _, _, inc_sig = _sig(inc_draws)

    n_free = n_p + (1 + n_inst if opt_jitter else 0)
    n_tot = len(ed.w_al) + len(rv.rv_kms)
    details["dof_total"] = int(n_tot - n_free)
    details["red_chi2_total"] = details["chi2_total"] / max(1, details["dof_total"])
    details["bic_total"] = float(details["nll_total"] + n_free * math.log(max(1, n_tot)))
    details["uncertainties"] = {
        "m1_assumed_err_msun": m1_err,
        "period_day_err": round(p_sig, 3),
        "ecc_err": round(e_sig, 4),
        "a0_mas_err": round(a0_sig, 4),
        "inc_deg_err": round(inc_sig, 2),
        "m2_mjup_p16": round(m2_16, 3),
        "m2_mjup_p50": round(m2_50, 3),
        "m2_mjup_p84": round(m2_84, 3),
        "m2_mjup_err": round(m2_sig, 3),
        "m2_msun_err": round(m2_sig / eng.MSUN_TO_MJUP, 5),
    }
    details["astro_only_comparison"] = {
        "period_day": round(astro_only["period_day"], 2),
        "ecc": round(astro_only["ecc"], 3),
        "m2_mjup": round(astro_only["dark_mass"]["m2_mjup"], 2),
        "m2_mjup_err": astro_only["uncertainties"]["m2_mjup_err"],
    }
    if len(rv.t_day) >= 8:
        try:
            rv_only = fit_rv_only(rv, p_min_day=p_min_day, p_max_day=p_max_day, ecc_max=ecc_max, seed=seed)
            details["rv_only_comparison"] = {
                "period_day": round(rv_only["period_day"], 2),
                "ecc": round(rv_only["ecc"], 3),
                "K1_ms": round(rv_only["K1_ms"], 1),
                "rms_rv_ms": round(rv_only["rms_rv_ms"], 1),
            }
        except Exception:
            pass
    return details
