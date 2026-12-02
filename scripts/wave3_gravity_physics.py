"""Wave 3 Physics Core: Wide-Binary Gravity Test (Newton/GR vs. MOND + Triple Modeling).

Implements:
  - Main-sequence mass-luminosity relation M(M_G) and CMD photometric-binary ridge filter.
  - Exact sky-plane relative velocity v_p, Newtonian circular velocity v_c(s), and
    dimensionless normalized velocity v_tilde = v_p / v_c(s).
  - Vectorized 3D Keplerian Monte Carlo forward simulator for p(v_tilde) under:
      * Pure Newton/GR (gravity boost gamma_g = 1.0)
      * MOND with Milky Way External Field Effect (AQUAL/QUMOND gamma_g(a_N))
      * Unresolved hierarchical inner-binary (triple) contamination injection.
  - Profile-likelihood estimator for the effective gravity boost gamma_g = sqrt(G_eff / G_N).
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np

# Physical constants
G_AU_MSUN_KMS2 = 887.128  # G * M_sun / (1 AU) in (km/s)^2
AU_PER_YR_TO_KMS = 4.7404704635
A0_MOND_MS2 = 1.2e-10
G_SI = 6.67430e-11
MSUN_KG = 1.98847e30
AU_M = 1.495978707e11


def ms_mass_from_abs_g(abs_g: np.ndarray) -> np.ndarray:
    """Empirical main-sequence mass M(M_G) in M_sun (Pecaut & Mamajek Gaia-DR3 M_G table)."""
    grid_mg = np.array([1.15, 2.00, 2.55, 3.70, 4.67, 5.65, 6.85, 7.80, 8.75, 9.70, 10.65, 11.75, 13.30, 14.80])
    grid_m = np.array([2.00, 1.65, 1.50, 1.20, 1.00, 0.85, 0.70, 0.60, 0.50, 0.40, 0.30, 0.20, 0.12, 0.085])
    return np.interp(np.clip(abs_g, grid_mg[0], grid_mg[-1]), grid_mg, grid_m)


def fit_empirical_ms_ridge(bp_rp: np.ndarray, abs_g: np.ndarray, ruwe: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Compute non-parametric single-star MS ridge M_G(BP-RP) from clean (RUWE<1.15) field stars."""
    clean = np.isfinite(bp_rp) & np.isfinite(abs_g) & (ruwe < 1.15) & (bp_rp >= 0.45) & (bp_rp <= 3.30)
    edges = np.arange(0.45, 3.35, 0.12)
    centers, meds = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = clean & (bp_rp >= lo) & (bp_rp < hi) & (abs_g > 1.5) & (abs_g < 14.5)
        if np.sum(m) >= 25:
            centers.append(0.5 * (lo + hi))
            meds.append(float(np.median(abs_g[m])))
    return np.array(centers), np.array(meds)


def ms_ridge_abs_g_from_bprp(bp_rp: np.ndarray, ridge_xy: tuple[np.ndarray, np.ndarray] | None = None) -> np.ndarray:
    """Evaluate single-star main-sequence ridge M_G(BP-RP) (empirical if provided, else fallback)."""
    if ridge_xy is not None and len(ridge_xy[0]) >= 5:
        grid_c, grid_mg = ridge_xy
    else:
        grid_c = np.array([0.45, 0.70, 1.00, 1.50, 2.00, 2.50, 3.00, 3.25])
        grid_mg = np.array([2.90, 4.00, 5.60, 7.12, 8.55, 10.23, 11.68, 12.40])
    return np.interp(np.clip(bp_rp, grid_c[0], grid_c[-1]), grid_c, grid_mg)


def newtonian_accel_ms2(m_tot_msun: np.ndarray, sep_au: np.ndarray) -> np.ndarray:
    """Internal Newtonian acceleration a_N = G*(M1+M2)/s^2 in m/s^2."""
    return (G_SI * m_tot_msun * MSUN_KG) / ((sep_au * AU_M) ** 2)


def mond_efe_boost_factor(a_n_ms2: np.ndarray, g_ext_over_a0: float = 1.8) -> np.ndarray:
    """Approximate AQUAL/QUMOND velocity boost gamma_g = sqrt(G_eff/G_N) with MW External Field Effect.

    Uses the standard simple interpolating function nu(y) = 0.5 + sqrt(0.25 + 1/y) with
    y_eff = sqrt(a_N^2 + g_ext^2) / a0 (gives ~1.00 at high a_N and ~1.19 at ultra-low a_N
    for g_ext ~ 1.8 a0, consistent with Banik+2024 / Chae 2024 AQUAL benchmarks).
    """
    y_eff = np.sqrt((a_n_ms2 / A0_MOND_MS2) ** 2 + (g_ext_over_a0**2))
    # Subtract the external field baseline at infinity? In EFE, G_eff/G_N ~ nu(y_eff) * (1 + dln_nu/dln_y / 3)
    # Specifically, QUMOND spherical-angle-averaged boost:
    nu = 0.5 + np.sqrt(0.25 + 1.0 / np.maximum(y_eff, 1e-6))
    # Transition smoothly from 1.0 at a_N >> a0 (high-acc Newton) to ~1.19 at a_N << a0 (EFE limit)
    # High-acc limit of nu(y) -> 1; low-acc limit at y_eff = 1.8 gives nu = 1.399 -> sqrt(nu) = 1.183!
    # Apply mild angular-average factor (~0.97) matching 3D AQUAL (~1.16-1.19 in deep EFE)
    g_ratio = 1.0 + (nu - 1.0) * (1.0 / (1.0 + (a_n_ms2 / (3.0 * A0_MOND_MS2)) ** 1.5))
    return np.sqrt(np.maximum(1.0, g_ratio))


def simulate_vtilde_distribution(
    n_mc: int = 120_000,
    ecc_alpha: float = 1.0,
    gamma_g: float = 1.0,
    rel_vel_err_frac: float = 0.03,
    f_triple: float = 0.0,
    triple_kick_vtilde: float = 0.65,
    seed: int = 42,
) -> np.ndarray:
    """Vectorized 3D Monte Carlo forward model of projected v_tilde = v_p / sqrt(G M / s_proj).

    Draws isotropic 3D orbits with p(e) ~ e^ecc_alpha (thermal = 1.0), exact Kepler
    time-weighting along the orbit, optional gravity boost gamma_g, observational 2D velocity
    noise, and optional hidden inner-binary (triple) velocity kicks.
    """
    rng = np.random.default_rng(seed)

    # Eccentricity p(e) = (alpha + 1) * e^alpha on [0, 0.99]
    u_e = rng.random(n_mc)
    e = np.clip(u_e ** (1.0 / (ecc_alpha + 1.0)), 0.0, 0.99)

    # Mean anomaly uniform in [0, 2pi) -> solve Kepler's equation (8 vectorized Newton steps)
    M = rng.uniform(0.0, 2.0 * np.pi, n_mc)
    E = M + e * np.sin(M) + 0.5 * (e**2) * np.sin(2.0 * M)
    for _ in range(10):
        f = E - e * np.sin(E) - M
        fp = 1.0 - e * np.cos(E)
        E = E - f / fp

    # Orbital-plane position (units of semi-major axis a) and velocity (units of sqrt(GM/a))
    one_minus_e_cosE = 1.0 - e * np.cos(E)
    sqrt_1me2 = np.sqrt(np.maximum(1e-12, 1.0 - e * e))
    x_orb = np.cos(E) - e
    y_orb = sqrt_1me2 * np.sin(E)
    vx_orb = -np.sin(E) / one_minus_e_cosE
    vy_orb = (sqrt_1me2 * np.cos(E)) / one_minus_e_cosE

    # Isotropic 3D Euler orientation (inclination i, argument of periapsis omega; Omega is rotationally invariant)
    cos_i = rng.uniform(-1.0, 1.0, n_mc)
    omega = rng.uniform(0.0, 2.0 * np.pi, n_mc)
    cw, sw = np.cos(omega), np.sin(omega)

    # Projected sky-plane coordinates (X, Y) and velocities (VX, VY)
    X_sky = x_orb * cw - y_orb * sw
    Y_sky = (x_orb * sw + y_orb * cw) * cos_i
    VX_sky = vx_orb * cw - vy_orb * sw
    VY_sky = (vx_orb * sw + vy_orb * cw) * cos_i

    s_proj = np.hypot(X_sky, Y_sky)  # projected separation in units of a
    v_proj = np.hypot(VX_sky, VY_sky)  # projected velocity in units of sqrt(GM/a)

    # Dimensionless v_tilde = v_p / sqrt(GM / s_proj) = v_proj * sqrt(s_proj)
    # With gravity boost gamma_g, orbital speeds scale by gamma_g
    vt_x = VX_sky * np.sqrt(np.maximum(s_proj, 1e-12)) * gamma_g
    vt_y = VY_sky * np.sqrt(np.maximum(s_proj, 1e-12)) * gamma_g

    # Add 2D observational velocity noise (fractional in units of v_c)
    if rel_vel_err_frac > 0:
        vt_x = vt_x + rng.normal(0.0, rel_vel_err_frac, n_mc)
        vt_y = vt_y + rng.normal(0.0, rel_vel_err_frac, n_mc)

    # Optional hidden inner-binary (triple) photocenter velocity kick
    if f_triple > 0:
        is_trip = rng.random(n_mc) < f_triple
        n_t = int(np.sum(is_trip))
        if n_t > 0:
            # Random direction & log-normal inner orbital kick magnitude
            ang = rng.uniform(0.0, 2.0 * np.pi, n_t)
            kick = rng.lognormal(mean=math.log(triple_kick_vtilde), sigma=0.7, size=n_t)
            vt_x[is_trip] += kick * np.cos(ang)
            vt_y[is_trip] += kick * np.sin(ang)

    return np.hypot(vt_x, vt_y)


def fit_gamma_g_from_vtilde(
    vtilde_obs: np.ndarray,
    rel_vel_err_frac: float = 0.03,
    ecc_alpha: float = 1.0,
    vt_max: float = 1.6,
) -> dict[str, Any]:
    """Estimate effective gravity boost gamma_g = sqrt(G_eff/G_N) via binned log-likelihood + median ratio.

    Restricts to bound core 0.05 < v_tilde < vt_max (suppresses unbound flybys/triples at v_tilde > 1.6).
    """
    obs = vtilde_obs[(vtilde_obs > 0.05) & (vtilde_obs < vt_max)]
    if len(obs) < 20:
        return {"n_core": int(len(obs)), "gamma_g_mle": float("nan"), "gamma_g_err": float("nan")}

    # Pre-generate base Newtonian MC template
    base_vt = simulate_vtilde_distribution(n_mc=150_000, ecc_alpha=ecc_alpha, gamma_g=1.0, rel_vel_err_frac=0.0, seed=123)
    rng = np.random.default_rng(456)
    noise_x = rng.normal(0.0, rel_vel_err_frac, len(base_vt))
    noise_y = rng.normal(0.0, rel_vel_err_frac, len(base_vt))

    bins = np.linspace(0.05, vt_max, 26)
    obs_hist, _ = np.histogram(obs, bins=bins)

    grid_g = np.linspace(0.80, 1.35, 111)
    log_likes = np.empty_like(grid_g)
    for i, g in enumerate(grid_g):
        sim = np.hypot(base_vt * g + noise_x, noise_y)
        sim = sim[(sim > 0.05) & (sim < vt_max)]
        sim_hist, _ = np.histogram(sim, bins=bins)
        probs = (sim_hist + 0.5) / np.sum(sim_hist + 0.5)
        log_likes[i] = float(np.sum(obs_hist * np.log(probs)))

    best_idx = int(np.argmax(log_likes))
    g_best = float(grid_g[best_idx])
    # 1-sigma interval from Delta log L = -0.5, with parabolic fallback for narrow peaks
    in_1sig = grid_g[log_likes >= log_likes[best_idx] - 0.5]
    if len(in_1sig) >= 2:
        g_err = float(0.5 * (in_1sig[-1] - in_1sig[0]))
    elif 0 < best_idx < len(grid_g) - 1:
        dg = float(grid_g[1] - grid_g[0])
        d2 = (log_likes[best_idx + 1] - 2.0 * log_likes[best_idx] + log_likes[best_idx - 1]) / (dg * dg)
        g_err = float(1.0 / math.sqrt(max(1e-6, -d2))) if d2 < 0 else dg
    else:
        g_err = float(grid_g[1] - grid_g[0])

    med_obs = float(np.median(obs))
    sim_n = np.hypot(base_vt + noise_x, noise_y)
    med_newt = float(np.median(sim_n[(sim_n > 0.05) & (sim_n < vt_max)]))

    return {
        "n_core": int(len(obs)),
        "median_vtilde_obs": round(med_obs, 4),
        "median_vtilde_newton": round(med_newt, 4),
        "median_ratio": round(med_obs / med_newt, 4),
        "gamma_g_mle": round(g_best, 4),
        "gamma_g_1sigma": round(max(g_err, 0.005), 4),
        "frac_high_tail_gt1p4": round(float(np.mean(vtilde_obs > 1.4)), 4),
    }


def hwang2022_ecc_alpha(sep_au: float) -> float:
    """Empirical eccentricity power-law slope alpha(s) from Hwang et al. (2022, MNRAS 512, 3383).

    Wide binaries transition from sub-thermal (alpha~0.75 at ~200 AU) to thermal (alpha~1.0
    at ~1,000 AU) to super-thermal (alpha~1.25 at >5,000 AU).
    """
    log_s = math.log10(max(50.0, sep_au))
    return float(np.interp(log_s, [2.0, 2.5, 3.0, 3.5, 4.0, 4.5], [0.65, 0.85, 1.02, 1.18, 1.28, 1.32]))


def fit_joint_gamma_and_alpha(
    vtilde_obs: np.ndarray,
    rel_vel_err_frac: float = 0.03,
    vt_max: float = 1.6,
) -> dict[str, Any]:
    """2D profile likelihood over (gamma_g, ecc_alpha) to decouple eccentricity slope from gravity boost."""
    obs = vtilde_obs[(vtilde_obs > 0.05) & (vtilde_obs < vt_max)]
    if len(obs) < 30:
        return {"n_core": int(len(obs)), "gamma_g_best": float("nan"), "ecc_alpha_best": float("nan")}
    bins = np.linspace(0.05, vt_max, 26)
    obs_hist, _ = np.histogram(obs, bins=bins)
    rng = np.random.default_rng(789)
    alpha_grid = [0.6, 0.8, 1.0, 1.15, 1.3]
    gamma_grid = np.linspace(0.85, 1.30, 46)

    best_ll, best_g, best_a = -1e30, 1.0, 1.0
    for a in alpha_grid:
        base_vt = simulate_vtilde_distribution(n_mc=80_000, ecc_alpha=a, gamma_g=1.0, rel_vel_err_frac=0.0, seed=101)
        nx = rng.normal(0.0, rel_vel_err_frac, len(base_vt))
        ny = rng.normal(0.0, rel_vel_err_frac, len(base_vt))
        for g in gamma_grid:
            sim = np.hypot(base_vt * g + nx, ny)
            sim = sim[(sim > 0.05) & (sim < vt_max)]
            sh, _ = np.histogram(sim, bins=bins)
            probs = (sh + 0.5) / np.sum(sh + 0.5)
            ll = float(np.sum(obs_hist * np.log(probs)))
            if ll > best_ll:
                best_ll, best_g, best_a = ll, float(g), float(a)
    return {"n_core": int(len(obs)), "gamma_g_best": round(best_g, 4), "ecc_alpha_best": round(best_a, 2)}
