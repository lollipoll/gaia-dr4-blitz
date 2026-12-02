"""Wave 4 Physics Core: Astrometric + Photometric Microlensing Engine (Rogue Black Holes & Dark Lenses).

Models simultaneous 5-parameter Gaia DR4 astrometry + gravitational microlensing centroid
deflection (Hog, Novikov & Polnarev 1995; Miyamoto & Yoshii 1995; Walker 1995):

    delta_theta_vec(t) = [u_vec(t) / (u(t)^2 + 2)] * theta_E

where u_vec(t) = tau(t) * hat(mu_rel) + u0 * hat(perp), tau(t) = (t - t0) / t_E.

Notice that for fixed photometric parameters (t0, t_E, u0), the 2D astrometric deflection
projected onto Gaia's 1D along-scan angle psi is LINEAR in the two vector components
(theta_E * cos(phi_rel), theta_E * sin(phi_rel)) — allowing exact variable-projection WLS!
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
from scipy.optimize import minimize

import astrometric_orbit_engine as eng

# Microlensing constant: kappa = 4 G / (c^2 AU) = 8.144 mas / M_sun
KAPPA_MAS_PER_MSUN = 8.144


def paczynski_magnification(u: np.ndarray) -> np.ndarray:
    """Standard point-source point-lens (PSPL) magnification A(u)."""
    u2 = u * u
    return (u2 + 2.0) / (u * np.sqrt(u2 + 4.0))


def microlensing_centroid_shift_2d(
    t_day: np.ndarray,
    t0_day: float,
    t_e_day: float,
    u0: float,
    theta_e_mas: float,
    phi_rel_rad: float,
    u0_sign: float = 1.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute exact 2D microlensing centroid deflection (d_east_mas, d_north_mas).

    phi_rel_rad is the position angle of lens-source relative proper motion (East of North):
      hat(mu_rel) = (sin(phi), cos(phi)) in (East, North)
      hat(perp)   = (cos(phi), -sin(phi)) * u0_sign
    """
    tau = (t_day - t0_day) / max(t_e_day, 1e-6)
    u_par = tau
    u_perp = u0_sign * u0
    denom = u_par * u_par + u_perp * u_perp + 2.0

    # Components along (par, perp) in units of theta_E
    d_par = (u_par / denom) * theta_e_mas
    d_perp = (u_perp / denom) * theta_e_mas

    sp, cp = math.sin(phi_rel_rad), math.cos(phi_rel_rad)
    d_east = d_par * sp + d_perp * cp
    d_north = d_par * cp - d_perp * sp
    return d_east, d_north


def fit_astrometric_microlensing(
    ed: eng.EpochData,
    t0_day: float,
    t_e_day: float,
    u0: float,
    refine_phot_params: bool = False,
) -> dict[str, Any]:
    """Fit 5-param single star + PSPL astrometric microlensing deflection to Gaia DR4 epoch astrometry.

    Tests both u0 signs (+u0, -u0) because 1D photometry is symmetric under u0 -> -u0 while
    2D astrometric deflection chirality distinguishes +u0 from -u0!
    """
    ss = eng.fit_single_star(ed)

    def solve_for_fixed(t0_d: float, te_d: float, u0_v: float, u0_sign: float) -> tuple[float, dict[str, Any]]:
        tau = (ed.t_day - t0_d) / max(te_d, 1e-4)
        u_perp = u0_sign * abs(u0_v)
        denom = tau * tau + u_perp * u_perp + 2.0
        f_par = tau / denom
        f_perp = u_perp / denom

        # Linear decomposition:
        # d_east  = theta_E * (f_par * sin(phi) + f_perp * cos(phi)) = c_s * f_par + c_c * f_perp
        # d_north = theta_E * (f_par * cos(phi) - f_perp * sin(phi)) = c_c * f_par - c_s * f_perp
        # Project onto AL = d_east * sin(psi) + d_north * cos(psi):
        #   coeff of c_s (theta_E * sin(phi)): f_par * sin_psi - f_perp * cos_psi
        #   coeff of c_c (theta_E * cos(phi)): f_perp * sin_psi + f_par * cos_psi
        col_cs = f_par * ed.sin_psi - f_perp * ed.cos_psi
        col_cc = f_perp * ed.sin_psi + f_par * ed.cos_psi

        X = np.column_stack(
            [
                ed.sin_psi,
                ed.cos_psi,
                ed.f_plx,
                ed.t_yr * ed.sin_psi,
                ed.t_yr * ed.cos_psi,
                col_cs,
                col_cc,
            ]
        )
        params, cov, chi2, resid = eng._solve_wls(X, ed.w_al, ed.err_al)
        cs, cc = float(params[5]), float(params[6])
        theta_e = math.hypot(cs, cc)
        phi_rad = math.atan2(cs, cc) % (2.0 * math.pi)

        # Formal propagated uncertainty on theta_E from 2x2 covariance block of (cs, cc)
        if theta_e > 1e-6:
            grad = np.array([cs / theta_e, cc / theta_e])
            var_te = float(grad @ cov[5:7, 5:7] @ grad)
            err_te = math.sqrt(max(0.0, var_te))
        else:
            err_te = math.sqrt(max(0.0, float(0.5 * (cov[5, 5] + cov[6, 6]))))

        dof = len(ed.w_al) - 7
        return chi2, {
            "u0_sign": float(u0_sign),
            "t0_day": float(t0_d),
            "t_e_day": float(te_d),
            "u0": float(abs(u0_v)),
            "theta_e_mas": round(theta_e, 4),
            "theta_e_err_mas": round(err_te, 4),
            "theta_e_snr": round(theta_e / max(err_te, 1e-6), 2),
            "phi_rel_deg": round(math.degrees(phi_rad), 2),
            "chi2": round(chi2, 2),
            "dof": int(dof),
            "red_chi2": round(chi2 / max(1, dof), 3),
            "rms_mas": round(float(np.sqrt(np.mean(resid**2))), 4),
            "delta_chi2_vs_single": round(float(ss["chi2"] - chi2), 2),
            "plx_mas": round(float(params[2]), 4),
            "resid_mas": resid,
            "lens_al_mas": X[:, 5:] @ params[5:],
        }

    best_chi2 = 1e30
    best_res: dict[str, Any] = {}
    for sgn in (1.0, -1.0):
        if refine_phot_params:
            def obj(x: np.ndarray) -> float:
                t0_try, te_try, u0_try = float(x[0]), float(x[1]), float(x[2])
                if not (t0_day - 30 <= t0_try <= t0_day + 30 and max(2.0, t_e_day * 0.5) <= te_try <= t_e_day * 2.0 and 0.01 <= u0_try <= 2.5):
                    return 1e30
                c2, _ = solve_for_fixed(t0_try, te_try, u0_try, sgn)
                return c2

            opt = minimize(obj, np.array([t0_day, t_e_day, abs(u0)]), method="Nelder-Mead", options={"maxiter": 400})
            c2, res = solve_for_fixed(float(opt.x[0]), float(opt.x[1]), float(opt.x[2]), sgn)
        else:
            c2, res = solve_for_fixed(t0_day, t_e_day, u0, sgn)
        if c2 < best_chi2:
            best_chi2, best_res = c2, res

    best_res["single_star_chi2"] = round(float(ss["chi2"]), 2)
    best_res["single_star_rms_mas"] = round(float(ss["rms_mas"]), 4)
    return best_res


def estimate_lens_mass_msun(
    theta_e_mas: float,
    pi_e: float | None = None,
    d_l_kpc: float = 2.0,
    d_s_kpc: float = 8.0,
) -> dict[str, float]:
    """Estimate isolated lens mass M_L (M_sun) from measured Einstein radius theta_E.

    If microlensing parallax pi_E is known: exact M_L = theta_E / (kappa * pi_E).
    Otherwise computes benchmark mass for fiducial (D_L, D_S):
        pi_rel = (1/D_L - 1/D_S) [mas], M_L = theta_E^2 / (kappa * pi_rel).
    """
    out: dict[str, float] = {"theta_e_mas": round(theta_e_mas, 4)}
    if pi_e is not None and pi_e > 0:
        m_exact = theta_e_mas / (KAPPA_MAS_PER_MSUN * pi_e)
        out["mass_from_pi_e_msun"] = round(m_exact, 3)
    pi_rel = max(1e-4, (1.0 / d_l_kpc) - (1.0 / d_s_kpc))
    m_fid = (theta_e_mas**2) / (KAPPA_MAS_PER_MSUN * pi_rel)
    out["fiducial_dl_kpc"] = d_l_kpc
    out["fiducial_ds_kpc"] = d_s_kpc
    out["mass_fiducial_msun"] = round(m_fid, 3)
    return out
