"""Self-contained, offline Wave 1B candidate-analysis engine.

Reads cached Gaia DR4 DataLink VOTables directly (no astroquery/network import),
reproduces transit-binned WLS Keplerian orbits, scan-angle 3rd/5th harmonic tests,
fixed-mass Delta-chi2 profiles (with primary-mass prior), parallax profiles,
LOTO sweeps, 300-draw bootstraps, joint orbit+Montréal DA SED modeling for
SDSS J103912.92+173913.4, transit-binned MS+MS luminosity ratios, exact parent
selection/refutation counts, and HEASARC/SDSS/Gaia archival receipts.

All paths are resolved relative to `--data-dir` (defaulting to `<repo>/data/wave1b`)
so the exact same script runs identically inside the extracted reproducibility ZIP.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from astropy import constants as const
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import brentq, least_squares, minimize, minimize_scalar
from scipy.signal import find_peaks

# Targets: (source_id, short_name, role, m1_msun, m1_err, sp_type, pm_mas_yr, g_mag, ag_mag)
TARGETS: list[dict[str, Any]] = [
    {
        "source_id": 3985781052856829440,
        "name": "SDSS J103912.92+173913.4",
        "short_name": "SDSS J103912+173913",
        "role": "headline_candidate_1",
        "primary_type": "DA WD",
        "m1_msun": 0.420,
        "m1_err": 0.040,
        "m1_note": "Photometric radius-based (CO-core grid); archival DA fits span 0.20-0.83 Msun",
        "pm_mas_yr": 66.72,
        "g_mag": 19.119,
        "ag_mag": 0.0,
        "ag_note": "Zero extinction consistent with joint WD SED fit (Crumpler+25 gives 0.041 mag; deprecated GSP-Phot logg=1.11 value was 0.458 mag)",
    },
    {
        "source_id": 3529448096281322368,
        "name": "Gaia DR4 3529448096281322368",
        "short_name": "DR4 3529448096281322368",
        "role": "headline_candidate_2",
        "primary_type": "M0.5V",
        "m1_msun": 0.462,
        "m1_err": 0.045,
        "m1_note": "Gaia DR4 nss_masses primary mass",
        "pm_mas_yr": 26.40,
        "g_mag": 18.114,
        "ag_mag": 0.217,
    },
    {
        "source_id": 1339962382546739072,
        "name": "Gaia DR4 1339962382546739072",
        "short_name": "DR4 1339962382546739072",
        "role": "headline_candidate_3",
        "primary_type": "K4V",
        "m1_msun": 0.740,
        "m1_err": 0.060,
        "m1_note": "Gaia DR4 nss_masses primary mass",
        "pm_mas_yr": 4.56,
        "g_mag": 17.261,
        "ag_mag": 0.198,
    },
    {
        "source_id": 3431656505612377856,
        "name": "Gaia DR4 3431656505612377856",
        "short_name": "DR4 3431656505612377856",
        "role": "runner_up_1",
        "primary_type": "Cool-WD cand.",
        "m1_msun": 0.550,
        "m1_err": 0.080,
        "m1_note": "Assumed canonical WD mass (no spectrum)",
        "pm_mas_yr": 0.0,
        "g_mag": 20.170,
        "ag_mag": 0.0,
    },
    {
        "source_id": 2820326936759269760,
        "name": "Gaia DR4 2820326936759269760",
        "short_name": "DR4 2820326936759269760",
        "role": "runner_up_2",
        "primary_type": "M3V",
        "m1_msun": 0.288,
        "m1_err": 0.035,
        "m1_note": "Gaia DR4 nss_masses primary mass",
        "pm_mas_yr": 0.0,
        "g_mag": 18.763,
        "ag_mag": 0.0,
    },
    {
        "source_id": 2909342818326298112,
        "name": "WDJ060042.75-293041.36",
        "short_name": "WDJ060042-293041 (ctrl)",
        "role": "literature_control",
        "primary_type": "WD (ctrl)",
        "m1_msun": 0.600,
        "m1_err": 0.060,
        "m1_note": "Literature orbital control (arXiv:2611.36976v1)",
        "pm_mas_yr": 0.0,
        "g_mag": 18.382,
        "ag_mag": 0.0,
    },
]

# SDSS u,g,r,i,z (AB) + Pan-STARRS g,r,i,z,y (AB) + CatWISE W1 (Vega; AB = Vega + 2.699)
WD_MAG = np.array([20.195, 19.440, 19.098, 19.004, 18.948, 19.404, 19.088, 18.979, 19.001, 19.043, 17.908])
WD_ERR = np.array([0.044, 0.012, 0.012, 0.013, 0.035, 0.007, 0.009, 0.012, 0.006, 0.025, 0.112])
WD_BAND_COLS = [*range(25, 35), 17]
WD_BAND_NAMES = ["SDSS u", "SDSS g", "SDSS r", "SDSS i", "SDSS z", "PS1 g", "PS1 r", "PS1 i", "PS1 z", "PS1 y", "CatWISE W1"]
WD_WAVELENGTH_UM = np.array([0.3551, 0.4686, 0.6165, 0.7481, 0.8931, 0.4810, 0.6170, 0.7520, 0.8660, 0.9620, 3.3500])


def load_mamajek_sequence(ext_dir: Path) -> tuple[np.ndarray, np.ndarray]:
    """Load exact empirical dwarf M_G(Msun) from Pecaut & Mamajek (2022-04-16, mamajek.txt)."""
    lines = (ext_dir / "mamajek.txt").read_text(encoding="utf-8").splitlines()
    header = next(s.split() for s in lines if s.startswith("#SpT"))
    idx_m = header.index("Msun")
    idx_mg = header.index("M_G")
    rows: list[tuple[float, float]] = []
    for line in lines:
        cols = line.split()
        if len(cols) != len(header) or not re.fullmatch(r"[OBAFGKM][0-9](?:\.[0-9])?V", cols[0]):
            continue
        try:
            m_val = float(cols[idx_m])
            mg_val = float(cols[idx_mg])
        except ValueError:
            continue
        if np.isfinite(m_val) and np.isfinite(mg_val):
            rows.append((m_val, mg_val))
    arr = np.asarray(sorted(rows), dtype=float)
    return arr[:, 0], arr[:, 1]


def ms_abs_g(mass_msun: float, mamajek_xy: tuple[np.ndarray, np.ndarray]) -> float:
    """Interpolated main-sequence absolute Gaia G magnitude M_G(M) from Mamajek (2022-04-16)."""
    m_grid, mg_grid = mamajek_xy
    return float(np.interp(mass_msun, m_grid, mg_grid))


def solve_dark_mass(m1: float, fm: float) -> float:
    if not (np.isfinite(fm) and fm > 0):
        return float("nan")
    hi = max(10.0, fm * 4.0 + 10.0)
    while (hi**3) / ((m1 + hi) ** 2) - fm < 0:
        hi *= 2.0
    return float(brentq(lambda m: (m**3) / ((m1 + m) ** 2) - fm, 1e-9, hi))


def solve_m2_with_flux(m1: float, fm: float, f_ratio: float) -> float:
    def eq(m2: float) -> float:
        eta = m2 / (m1 + m2) - f_ratio / (1.0 + f_ratio)
        return -fm if eta <= 0 else (m1 + m2) * (eta**3) - fm

    hi = 50.0
    while eq(hi) < 0 and hi < 1e4:
        hi *= 2.0
    return float(brentq(eq, m1 * f_ratio + 1e-4, hi))


def solve_kepler(mean_anomaly: np.ndarray, ecc: float) -> np.ndarray:
    M = np.mod(mean_anomaly, 2.0 * np.pi)
    E = M + ecc * np.sin(M) + 0.5 * (ecc**2) * np.sin(2.0 * M)
    for _ in range(25):
        step = (E - ecc * np.sin(E) - M) / (1.0 - ecc * np.cos(E))
        E -= step
        if np.max(np.abs(step)) < 1e-11:
            break
    return E


def thiele_innes_to_campbell(A: float, B: float, F: float, G: float) -> dict[str, float]:
    u = 0.5 * (A * A + B * B + F * F + G * G)
    v = A * G - B * F
    disc = max(0.0, u * u - v * v)
    a0_mas = math.sqrt(max(0.0, u + math.sqrt(disc)))
    cos_i = float(np.clip(v / (a0_mas * a0_mas), -1.0, 1.0)) if a0_mas > 0 else 0.0
    inc_deg = math.degrees(math.acos(cos_i))
    w_plus_O = math.atan2(B - F, A + G)
    w_minus_O = math.atan2(-(B + F), A - G)
    return {
        "a0_mas": float(a0_mas),
        "inc_deg": float(inc_deg),
        "omega_deg": float(math.degrees(0.5 * (w_plus_O + w_minus_O)) % 360.0),
        "Omega_deg": float(math.degrees(0.5 * (w_plus_O - w_minus_O)) % 360.0),
    }


def load_transits_direct(xml_path: Path, sid: int) -> dict[str, Any]:
    """Read raw Gaia DR4 DataLink VOTable directly and compute transit-binned epochs."""
    table = Table.read(str(xml_path), format="votable")
    meta_path = xml_path.with_suffix(".xml.meta.json")
    if meta_path.exists():
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        actual_sha = hashlib.sha256(xml_path.read_bytes()).hexdigest()
        if actual_sha != meta["sha256"]:
            raise ValueError(f"SHA256 mismatch for {xml_path}")
    sids = {int(x) for x in table["source_id"]}
    if sids != {int(sid)}:
        raise ValueError(f"Expected source_id {sid}, found {sids}")
    if len(set(table["transit_id"])) != len(table):
        raise ValueError(f"Duplicate transit_id in {xml_path}")

    # J2017.5 TCB in Gaia ns-since-J2010.0 reference = 7.5 * 365.25 days = 2739.375 d
    rows = []
    n_used = 0
    for tr in table:
        keep = tr["used_by_agis_al"].filled(False).astype(bool)
        y = tr["centroid_pos_al"].astype(float).filled(np.nan)[keep]
        err = tr["centroid_pos_error_al"].astype(float).filled(np.nan)[keep]
        angle = np.deg2rad(tr["scan_pos_angle"][keep])
        if len(y) == 0:
            continue
        if not (np.all(np.isfinite(y)) and np.all(np.isfinite(err) & (err > 0))):
            raise ValueError(f"Non-finite AL centroid/error in {xml_path}")
        n_used += len(y)
        w = err**-2
        angle_mean = float(np.angle(np.average(np.exp(1j * angle), weights=w)))
        t_day = float((np.average(tr["obs_time_tcb"][keep].astype(float), weights=w) + float(tr["obs_time_bary_corr"])) / 8.64e13)
        s = 1.0 / math.sqrt(float(w.sum()))
        if len(y) >= 3:
            s = max(s, float(np.std(y, ddof=1)) / math.sqrt(len(y)))
        rows.append((t_day, angle_mean, float(tr["parallax_factor_al"]), float(np.average(y, weights=w)), s, int(tr["transit_id"])))

    arr = np.array(rows, dtype=float)
    order = np.argsort(arr[:, 0])
    arr = arr[order]
    t_day_abs = arr[:, 0]
    # Relative to J2017.5 TCB (same convention as gaiasupdate set_relative_time: J2017.5 = 2739.375 d after J2010.0)
    t_day_rel = t_day_abs - 2739.375
    return {
        "source_id": int(sid),
        "n_raw_obs": int(n_used),
        "n_transits": int(len(arr)),
        "t_day": t_day_rel,
        "t_yr": t_day_rel / 365.25,
        "angle": arr[:, 1],
        "sin_psi": np.sin(arr[:, 1]),
        "cos_psi": np.cos(arr[:, 1]),
        "f_plx": arr[:, 2],
        "w_al": arr[:, 3],
        "err_al": arr[:, 4],
        "transit_id": arr[:, 5].astype(np.int64),
    }


def _kepler_design_full(tr: dict[str, Any], period_day: float, ecc: float, tp_day: float) -> np.ndarray:
    M = 2.0 * np.pi * (tr["t_day"] - tp_day) / period_day
    E = solve_kepler(M, ecc)
    X = np.cos(E) - ecc
    Y = math.sqrt(max(1e-12, 1.0 - ecc * ecc)) * np.sin(E)
    s, c, ty = tr["sin_psi"], tr["cos_psi"], tr["t_yr"]
    return np.column_stack([s, c, tr["f_plx"], ty * s, ty * c, c * X, s * X, c * Y, s * Y])


def _solve_wls(X: np.ndarray, y: np.ndarray, err: np.ndarray) -> tuple[np.ndarray, float, np.ndarray]:
    inv = 1.0 / err
    Xw = X * inv[:, None]
    yw = y * inv
    beta, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
    resid = y - X @ beta
    chi2 = float(np.sum((resid * inv) ** 2))
    return beta, chi2, resid


def _hydrogen_grid(ext_dir: Path) -> RegularGridInterpolator:
    grid = np.loadtxt(ext_dir / "Table_DA", skiprows=2).reshape(5, 59, 50)
    return RegularGridInterpolator((grid[:, 0, 1], grid[0, :, 0]), grid)


def _read_vizier_tsv_row(path: Path, table_name: str) -> dict[str, str]:
    section = path.read_text(encoding="utf-8").split(f"#Name: {table_name}\n", 1)[1].split("#Table", 1)[0]
    lines = section[section.index("_r\trecno") :].splitlines()
    return dict(zip(lines[0].split("\t"), (v.strip() for v in lines[3].split("\t")), strict=True))


def _load_unrounded_wd_photometry(ext_dir: Path) -> tuple[np.ndarray, np.ndarray]:
    sdss = pd.read_csv(ext_dir / "sdss_dr17_photo.csv", comment="#").iloc[0]
    ps = pd.read_csv(ext_dir / "ps1_dr2_flagship.csv").set_index("objID").loc[129181598039314990]
    wise = pd.read_csv(ext_dir / "catwise2020.csv").iloc[0]
    mag = np.array([sdss[b] for b in "ugriz"] + [ps[f"{b}MeanPSFMag"] for b in "grizy"] + [wise["w1mpro"]], dtype=float)
    err = np.array([sdss[f"err_{b}"] for b in "ugriz"] + [ps[f"{b}MeanPSFMagErr"] for b in "grizy"] + [wise["w1sigmpro"]], dtype=float)
    return mag, err


def analyze_orbit(tr: dict[str, Any], cfg: dict[str, Any], ext_dir: Path, run_heavy: bool = True) -> dict[str, Any]:
    """Full transit-binned orbit, scan-angle, fixed-mass, parallax-profile, alias, LOTO, and bootstrap analysis."""
    t_raw = tr["t_day"]
    t0 = float(np.mean(t_raw))
    t = t_raw - t0
    angle = tr["angle"]
    sin_a, cos_a = np.sin(angle), np.cos(angle)
    pf = tr["f_plx"]
    obs = tr["w_al"]
    sig = tr["err_al"]
    n = len(t)
    primary = float(cfg["m1_msun"])
    primary_sigma = float(cfg["m1_err"])

    # Whitened QR projection of 4 linear astrometric parameters (ra, dec, pmra, pmdec)
    base = np.column_stack([cos_a, sin_a, (t / 365.25) * cos_a, (t / 365.25) * sin_a]) / sig[:, None]
    Q, _ = np.linalg.qr(base)

    def proj(v: np.ndarray) -> np.ndarray:
        return v - Q @ (Q.T @ v)

    data_w = proj(obs / sig)
    pvec_w = proj(pf / sig)
    harm_w = proj(np.column_stack([f(k * angle) for k in (3, 5) for f in (np.sin, np.cos)]) / sig[:, None])

    def orb_cols(params: np.ndarray) -> np.ndarray:
        lp, ecc, phase = float(params[0]), float(params[1]), float(params[2])
        anom = 2.0 * np.pi * (t / math.exp(lp) - phase)
        E = solve_kepler(anom, ecc)
        x = np.cos(E) - ecc
        y = np.sin(E) * math.sqrt(max(1e-12, 1.0 - ecc * ecc))
        return proj(np.column_stack([cos_a * x, sin_a * x, cos_a * y, sin_a * y]) / sig[:, None])

    def sol(params: np.ndarray, with_scan: bool = False) -> tuple[np.ndarray, np.ndarray]:
        cols = [pvec_w, orb_cols(params)]
        if with_scan:
            cols.append(harm_w)
        D = np.column_stack(cols)
        c = np.linalg.lstsq(D, data_w, rcond=None)[0]
        return c, data_w - D @ c

    bounds = ([math.log(40.0), 0.0, -np.inf], [math.log(4500.0), 0.94, np.inf])
    p_grid = np.geomspace(40.0, 4500.0, 640)
    cost_circ = np.array([float(np.sum(sol(np.array([math.log(p), 0.0, 0.0]))[1] ** 2)) for p in p_grid])
    minima_idx = find_peaks(-cost_circ)[0]
    starts = sorted(minima_idx, key=lambda i: cost_circ[i])[:4]
    best_res = min(
        (
            least_squares(
                lambda v: sol(v)[1],
                [math.log(p_grid[i]), 0.25, ph],
                bounds=bounds,
                max_nfev=400,
            )
            for i in starts
            for ph in (0.0, 0.33, 0.67)
        ),
        key=lambda r: r.cost,
    )
    theta = best_res.x
    chi2_kep = float(2.0 * best_res.cost)
    coeff, _ = sol(theta)
    plx = float(coeff[0])
    A, B, F, G = float(coeff[1]), float(coeff[2]), float(coeff[3]), float(coeff[4])
    camp = thiele_innes_to_campbell(A, B, F, G)
    period = float(math.exp(theta[0]))
    ecc = float(theta[1])
    phase = float(theta[2] % 1.0)
    tp_day = float(t0 + phase * period)
    fm = float((camp["a0_mas"] / plx) ** 3 / ((period / 365.25) ** 2))
    m2_dark = solve_dark_mass(primary, fm)
    dof_kep = n - 12
    rchi2_kep = chi2_kep / max(1, dof_kep)

    # Full 9-parameter linear refit at best (P, e, tp) to get residuals & covariance
    D_full = _kepler_design_full(tr, period, ecc, tp_day)
    beta_full, chi2_full_check, resid_full = _solve_wls(D_full, obs, sig)
    orb_al_mas = D_full[:, 5:9] @ beta_full[5:9]

    # Model ladder: 5p single star, 7p accel, 9p jerk, 5p+scan(3,5), 12p+scan(3,5)
    ty = tr["t_yr"]
    s_a, c_a = tr["sin_psi"], tr["cos_psi"]
    X5 = np.column_stack([s_a, c_a, pf, ty * s_a, ty * c_a])
    X7 = np.column_stack([X5, 0.5 * ty**2 * s_a, 0.5 * ty**2 * c_a])
    X9 = np.column_stack([X7, (ty**3 / 6.0) * s_a, (ty**3 / 6.0) * c_a])
    beta5, chi2_5p, _ = _solve_wls(X5, obs, sig)
    _, chi2_7p, _ = _solve_wls(X7, obs, sig)
    _, chi2_9p, _ = _solve_wls(X9, obs, sig)

    chi2_scan_only = float(np.linalg.lstsq(np.column_stack([pvec_w, harm_w]), data_w, rcond=None)[1].item())
    fit_scan = least_squares(lambda v: sol(v, True)[1], theta, bounds=bounds, max_nfev=400)
    coeff_scan, _ = sol(fit_scan.x, True)
    a_scan = float(np.linalg.norm(coeff_scan[1:5].reshape(2, 2), ord=2))
    p_scan = float(math.exp(fit_scan.x[0]))
    fm_scan = float((a_scan / float(coeff_scan[0])) ** 3 / ((p_scan / 365.25) ** 2))
    m2_scan = solve_dark_mass(primary, fm_scan)
    chi2_orb_scan = float(2.0 * fit_scan.cost)

    bic_5 = chi2_5p + 5 * math.log(n)
    bic_9 = chi2_9p + 9 * math.log(n)
    bic_scan_only = chi2_scan_only + 9 * math.log(n)
    bic_kep = chi2_kep + 12 * math.log(n)
    bic_orb_scan = chi2_orb_scan + 16 * math.log(n)

    # Fixed-mass Delta-chi2 profile (re-optimizing parallax, orbit, and M1 with Gaussian M1 prior)
    def fixed_mass_dchi2(m_fix: float) -> float:
        def resid_m(v: np.ndarray) -> np.ndarray:
            lp_v = float(v[0])
            abfg_v = v[3:7]
            m1_v = float(v[7])
            a_v = float(np.linalg.norm(abfg_v.reshape(2, 2), ord=2))
            plx_v = a_v * ((m1_v + m_fix) ** (2.0 / 3.0)) / (m_fix * ((math.exp(lp_v) / 365.25) ** (2.0 / 3.0)))
            return np.r_[data_w - orb_cols(v[:3]) @ abfg_v - pvec_w * plx_v, (m1_v - primary) / primary_sigma]

        lo = [*bounds[0], -np.inf, -np.inf, -np.inf, -np.inf, 0.05]
        hi = [*bounds[1], np.inf, np.inf, np.inf, np.inf, 2.0]
        r = least_squares(resid_m, [*theta, A, B, F, G, primary], bounds=(lo, hi), x_scale="jac", ftol=1e-11, max_nfev=800)
        return float(2.0 * r.cost - chi2_kep)

    fixed_masses = [1.30, 1.38, 2.00, 2.35, 2.76]
    dchi2_fixed_mass = {f"{m:.2f}": round(fixed_mass_dchi2(m), 6) for m in fixed_masses}

    # Dense fixed-mass curve for headline candidates (plotting)
    dense_mass_profile: list[dict[str, float]] = []
    if cfg["role"].startswith("headline"):
        m_grid = np.linspace(1.15, 3.20, 22)
        for mv in m_grid:
            dense_mass_profile.append({"m2_msun": round(float(mv), 3), "delta_chi2": round(fixed_mass_dchi2(float(mv)), 3)})

    # Alias tests at 6 top away circular minima + fixed scan-law/annual harmonics
    def fit_fixed_p(p_fix: float) -> dict[str, float]:
        best_r = min(
            (
                least_squares(
                    lambda v: sol(np.array([math.log(p_fix), v[0], v[1]]))[1],
                    [e0, ph0],
                    bounds=([0.0, -np.inf], [0.85, np.inf]),
                    max_nfev=300,
                )
                for e0 in (0.05, 0.35)
                for ph0 in (0.0, 0.33, 0.67)
            ),
            key=lambda r: r.cost,
        )
        return {"period_day": round(float(p_fix), 2), "chi2": round(float(2.0 * best_r.cost), 2), "ecc": round(float(best_r.x[0]), 4)}

    away = np.abs(p_grid - period) / period > 0.18
    away_mins = sorted([i for i in minima_idx if away[i]], key=lambda i: cost_circ[i])[:6]
    special_p = [365.25, 182.625, period / 2.0, period * 2.0, 63.0, 126.0]
    alias_fits = []
    for p_test in [float(p_grid[i]) for i in away_mins] + special_p:
        if 35.0 <= p_test <= 5000.0 and abs(p_test - period) / period > 0.15:
            alias_fits.append(fit_fixed_p(p_test))
    alias_fits.sort(key=lambda d: d["chi2"])
    best_alias = alias_fits[0]
    annual_fit = fit_fixed_p(365.25)

    # Parallax profile using least_squares (smooth & records ecc at each grid point)
    # Estimate parallax formal error from 9-param linear Fisher matrix at best nonlinear params
    Xw = D_full / sig[:, None]
    cov_lin = np.linalg.pinv(Xw.T @ Xw)
    plx_err_lin = float(math.sqrt(max(1e-12, cov_lin[2, 2])))
    plx_step_span = max(0.03 * abs(plx), plx_err_lin)
    plx_grid = np.linspace(max(0.15, plx - 3.0 * plx_step_span), plx + 3.0 * plx_step_span, 15)
    parallax_profile = []
    # Warm-start outward from best parallax in both directions
    mid_idx = int(np.argmin(np.abs(plx_grid - plx)))
    prof_map: dict[int, dict[str, Any]] = {}
    for direction in (range(mid_idx, len(plx_grid)), range(mid_idx - 1, -1, -1)):
        prev_th = theta.copy()
        for idx_p in direction:
            plx_fix = float(plx_grid[idx_p])
            y_adj_w = data_w - pvec_w * plx_fix

            def res_plx(v: np.ndarray) -> np.ndarray:
                C = orb_cols(v)
                ab = np.linalg.lstsq(C, y_adj_w, rcond=None)[0]
                return y_adj_w - C @ ab

            # Try both warm start and best theta start, keep lower cost
            cand_r = []
            for start_v in (prev_th, theta):
                r_p = least_squares(res_plx, start_v, bounds=([math.log(40.0), 0.0, -np.inf], [math.log(4500.0), 0.90, np.inf]), max_nfev=400)
                cand_r.append(r_p)
            r_best = min(cand_r, key=lambda r: r.cost)
            prev_th = r_best.x.copy()
            C_b = orb_cols(r_best.x)
            ab_b = np.linalg.lstsq(C_b, y_adj_w, rcond=None)[0]
            a_b = float(np.linalg.norm(ab_b.reshape(2, 2), ord=2))
            p_b = float(math.exp(r_best.x[0]))
            fm_b = float((a_b / plx_fix) ** 3 / ((p_b / 365.25) ** 2))
            m2_b = solve_dark_mass(primary, fm_b)
            prof_map[idx_p] = {
                "plx_mas": round(plx_fix, 3),
                "dist_pc": round(1000.0 / plx_fix, 1),
                "chi2": round(float(2.0 * r_best.cost), 2),
                "dchi2_from_best": round(float(2.0 * r_best.cost - chi2_kep), 2),
                "ecc": round(float(r_best.x[1]), 3),
                "a0_mas": round(a_b, 3),
                "m2_dark": round(m2_b, 3),
            }
    parallax_profile = [prof_map[i] for i in range(len(plx_grid))]

    # Exact Delta-chi2 = 4 crossings and interior mass extrema along the fixed-M1 parallax profile
    parallax_profile_exact: dict[str, Any] | None = None
    if cfg["role"].startswith("headline"):
        def _profile_eval(plx_fix: float) -> tuple[float, float]:
            y_adj = data_w - pvec_w * plx_fix

            def _res_p(v: np.ndarray) -> np.ndarray:
                C = orb_cols(v)
                ab = np.linalg.lstsq(C, y_adj, rcond=None)[0]
                return y_adj - C @ ab

            fit_p = least_squares(
                _res_p,
                theta,
                bounds=([math.log(40.0), 0.0, -np.inf], [math.log(4500.0), 0.90, np.inf]),
                x_scale="jac",
                ftol=1e-12,
                xtol=1e-12,
                gtol=1e-12,
                max_nfev=600,
            )
            C_p = orb_cols(fit_p.x)
            ab_p = np.linalg.lstsq(C_p, y_adj, rcond=None)[0]
            a_p = float(np.linalg.norm(ab_p.reshape(2, 2), ord=2))
            p_p = float(math.exp(fit_p.x[0]))
            fm_p = float((a_p / plx_fix) ** 3 / ((p_p / 365.25) ** 2))
            return float(2.0 * fit_p.cost), solve_dark_mass(primary, fm_p)

        c0_exact = _profile_eval(plx)[0]
        p_left = float(brentq(lambda p: _profile_eval(p)[0] - c0_exact - 4.0, float(plx_grid[0]), plx))
        p_right = float(brentq(lambda p: _profile_eval(p)[0] - c0_exact - 4.0, plx, float(plx_grid[-1])))
        m_vals = [_profile_eval(p_left)[1], _profile_eval(p_right)[1]]
        for sign in (1.0, -1.0):
            ext_res = minimize_scalar(
                lambda p, s=sign: s * _profile_eval(p)[1],
                bounds=(p_left, p_right),
                method="bounded",
                options={"xatol": 1e-7},
            )
            m_vals.append(_profile_eval(float(ext_res.x))[1])
        parallax_profile_exact = {
            "plx_crossings_mas": [round(p_left, 4), round(p_right, 4)],
            "mass_span_msun": [round(float(min(m_vals)), 3), round(float(max(m_vals)), 3)],
        }

    # Predicted RV semi-amplitude K1 (km/s) and tangential velocity at transit-binned distance
    d_pc = 1000.0 / plx
    a1_au = camp["a0_mas"] / plx
    k1_kms = (2.0 * math.pi * a1_au * math.sin(math.radians(camp["inc_deg"])) * 4.74047) / (
        (period / 365.25) * math.sqrt(max(1e-9, 1.0 - ecc * ecc))
    )
    v_tan_kms = 4.74047 * float(cfg["pm_mas_yr"]) * (d_pc / 1000.0) if cfg["pm_mas_yr"] > 0 else None

    # Transit-binned MS+MS luminosity exclusion ratios directly from Mamajek (2022-04-16) dwarf sequence
    mamajek_xy = load_mamajek_sequence(ext_dir)
    dist_mod = 5.0 * math.log10(d_pc / 10.0)
    mg1_tr = float(cfg["g_mag"]) - dist_mod - float(cfg["ag_mag"])
    mg_single_ms = ms_abs_g(m2_dark, mamajek_xy)
    mg_comp_ms = ms_abs_g(0.5 * m2_dark, mamajek_xy)
    mg_triple_ms = mg_comp_ms - 2.5 * math.log10(2.0)
    lum_single_ms = 10.0 ** (-0.4 * (mg_single_ms - mg1_tr))
    lum_triple_ms = 10.0 ** (-0.4 * (mg_triple_ms - mg1_tr))
    ms_pair_extra: dict[str, Any] = {}
    if int(cfg["source_id"]) == 3985781052856829440:
        with (ext_dir / "MWM_WD_eSDSS_DA_df.csv").open(encoding="utf-8") as fh:
            legacy_row = next(csv.DictReader(ln for ln in fh if not ln.startswith("#")))
        ag_crumpler = float(legacy_row["gaia_g_ext_med"])
        lum_triple_crumpler = 2.0 * 10.0 ** (0.4 * (float(cfg["g_mag"]) - dist_mod - ag_crumpler - mg_comp_ms))
        lum_triple_gspphot = 2.0 * 10.0 ** (0.4 * (float(cfg["g_mag"]) - dist_mod - 0.458 - mg_comp_ms))
        ms_pair_extra = {
            "flagship_ag_zero_ratio": round(float(lum_triple_ms), 1),
            "flagship_ag_crumpler_0p041_ratio": round(float(lum_triple_crumpler), 1),
            "flagship_ag_deprecated_gspphot_0p458_ratio": round(float(lum_triple_gspphot), 1),
        }

    # Optional heavy sweeps (LOTO + 300-draw transit-binned bootstrap)
    loto_res: dict[str, Any] | None = None
    boot_res: dict[str, Any] | None = None
    if run_heavy and (cfg["role"].startswith("headline") or cfg["role"] == "literature_control"):
        # LOTO
        loto_m2, loto_p = [], []
        for drop_i in range(n):
            keep = np.ones(n, dtype=bool)
            keep[drop_i] = False
            b_sub = base[keep]
            Qs, _ = np.linalg.qr(b_sub)

            def psub(v: np.ndarray) -> np.ndarray:
                return v - Qs @ (Qs.T @ v)

            dw_s = psub(obs[keep] / sig[keep])
            pw_s = psub(pf[keep] / sig[keep])
            t_s, ca_s, sa_s, sg_s = t[keep], cos_a[keep], sin_a[keep], sig[keep]

            def res_loto(v: np.ndarray) -> np.ndarray:
                anom = 2.0 * np.pi * (t_s / math.exp(v[0]) - v[2])
                E_s = solve_kepler(anom, v[1])
                x_s = np.cos(E_s) - v[1]
                y_s = np.sin(E_s) * math.sqrt(max(1e-12, 1.0 - v[1] ** 2))
                C_s = psub(np.column_stack([ca_s * x_s, sa_s * x_s, ca_s * y_s, sa_s * y_s]) / sg_s[:, None])
                D_s = np.column_stack([pw_s, C_s])
                c_s = np.linalg.lstsq(D_s, dw_s, rcond=None)[0]
                return dw_s - D_s @ c_s

            r_l = least_squares(res_loto, theta, bounds=bounds, max_nfev=250)
            anom = 2.0 * np.pi * (t_s / math.exp(r_l.x[0]) - r_l.x[2])
            E_s = solve_kepler(anom, r_l.x[1])
            x_s = np.cos(E_s) - r_l.x[1]
            y_s = np.sin(E_s) * math.sqrt(max(1e-12, 1.0 - r_l.x[1] ** 2))
            C_s = psub(np.column_stack([ca_s * x_s, sa_s * x_s, ca_s * y_s, sa_s * y_s]) / sg_s[:, None])
            c_s = np.linalg.lstsq(np.column_stack([pw_s, C_s]), dw_s, rcond=None)[0]
            a_s = float(np.linalg.norm(c_s[1:5].reshape(2, 2), ord=2))
            p_s = float(math.exp(r_l.x[0]))
            fm_s = float((a_s / float(c_s[0])) ** 3 / ((p_s / 365.25) ** 2))
            loto_m2.append(solve_dark_mass(primary, fm_s))
            loto_p.append(p_s)
        loto_res = {
            "n_transits": n,
            "m2_min": round(float(np.nanmin(loto_m2)), 3),
            "m2_max": round(float(np.nanmax(loto_m2)), 3),
            "p_min": round(float(np.nanmin(loto_p)), 2),
            "p_max": round(float(np.nanmax(loto_p)), 2),
        }

        # 300-draw transit-binned bootstrap propagating Gaussian M1 uncertainty
        rng = np.random.default_rng(777)
        b_m2, b_p, b_plx = [], [], []
        for _ in range(300):
            idx = rng.integers(0, n, size=n)
            m1_d = max(0.15, float(rng.normal(primary, primary_sigma)))
            t_b, ca_b, sa_b, sg_b, pf_b, ob_b = t[idx], cos_a[idx], sin_a[idx], sig[idx], pf[idx], obs[idx]
            b_sub = np.column_stack([ca_b, sa_b, (t_b / 365.25) * ca_b, (t_b / 365.25) * sa_b]) / sg_b[:, None]
            Qb, _ = np.linalg.qr(b_sub)

            def pb(v: np.ndarray) -> np.ndarray:
                return v - Qb @ (Qb.T @ v)

            dw_b = pb(ob_b / sg_b)
            pw_b = pb(pf_b / sg_b)

            def res_b(v: np.ndarray) -> np.ndarray:
                anom = 2.0 * np.pi * (t_b / math.exp(v[0]) - v[2])
                E_b = solve_kepler(anom, v[1])
                x_b = np.cos(E_b) - v[1]
                y_b = np.sin(E_b) * math.sqrt(max(1e-12, 1.0 - v[1] ** 2))
                C_b = pb(np.column_stack([ca_b * x_b, sa_b * x_b, ca_b * y_b, sa_b * y_b]) / sg_b[:, None])
                D_b = np.column_stack([pw_b, C_b])
                c_b = np.linalg.lstsq(D_b, dw_b, rcond=None)[0]
                return dw_b - D_b @ c_b

            r_b = least_squares(res_b, theta, bounds=([math.log(40.0), 0.0, -np.inf], [math.log(4500.0), 0.90, np.inf]), max_nfev=250)
            anom = 2.0 * np.pi * (t_b / math.exp(r_b.x[0]) - r_b.x[2])
            E_b = solve_kepler(anom, r_b.x[1])
            x_b = np.cos(E_b) - r_b.x[1]
            y_b = np.sin(E_b) * math.sqrt(max(1e-12, 1.0 - r_b.x[1] ** 2))
            C_b = pb(np.column_stack([ca_b * x_b, sa_b * x_b, ca_b * y_b, sa_b * y_b]) / sg_b[:, None])
            c_b = np.linalg.lstsq(np.column_stack([pw_b, C_b]), dw_b, rcond=None)[0]
            a_b = float(np.linalg.norm(c_b[1:5].reshape(2, 2), ord=2))
            p_b = float(math.exp(r_b.x[0]))
            plx_b = float(c_b[0])
            if plx_b > 0:
                fm_b = float((a_b / plx_b) ** 3 / ((p_b / 365.25) ** 2))
                b_m2.append(solve_dark_mass(m1_d, fm_b))
                b_p.append(p_b)
                b_plx.append(plx_b)

        fin = np.asarray([x for x in b_m2 if np.isfinite(x)], dtype=float)
        m2_p05 = float(np.percentile(fin, 5))
        mg_triple_p05 = ms_abs_g(0.5 * m2_p05, mamajek_xy) - 2.5 * math.log10(2.0)
        lum_triple_p05 = 10.0 ** (-0.4 * (mg_triple_p05 - mg1_tr))
        boot_res = {
            "n_boot": len(fin),
            "m2_p05": round(m2_p05, 3),
            "m2_p16": round(float(np.percentile(fin, 16)), 3),
            "m2_p50": round(float(np.percentile(fin, 50)), 3),
            "m2_p84": round(float(np.percentile(fin, 84)), 3),
            "m2_p95": round(float(np.percentile(fin, 95)), 3),
            "frac_resampled_ge_1p38": round(float(np.mean(fin >= 1.38)), 4),
            "frac_resampled_ge_2p00": round(float(np.mean(fin >= 2.00)), 4),
            "frac_resampled_ge_2p35": round(float(np.mean(fin >= 2.35)), 4),
            "p_p16": round(float(np.percentile(b_p, 16)), 2),
            "p_p84": round(float(np.percentile(b_p, 84)), 2),
            "plx_p16": round(float(np.percentile(b_plx, 16)), 3),
            "plx_p84": round(float(np.percentile(b_plx, 84)), 3),
            "lum_triple_at_p05": round(float(lum_triple_p05), 1),
        }

    # Joint orbit + 11-band Montréal DA atmosphere fit for SDSS J103912+173913
    joint_sed_test: dict[str, Any] | None = None
    if int(cfg["source_id"]) == 3985781052856829440:
        atm = _hydrogen_grid(ext_dir)
        massive_grid = np.loadtxt(ext_dir / "Table_Mass_1.30", skiprows=2, max_rows=59)
        sec_row = massive_grid[massive_grid[:, 0] == 4000][0]
        joint_sed_test = {}
        for luminous in (False, True):
            def joint_res(v: np.ndarray, details: bool = False) -> Any:
                row = atm([[v[7], v[8]]])[0]
                m1_j = float(row[2])
                if luminous:
                    m2_j = 1.30
                    fG = float(10.0 ** (-0.4 * (sec_row[37] - row[38])))
                    mags = -2.5 * np.log10(10.0 ** (-0.4 * row[WD_BAND_COLS]) + 10.0 ** (-0.4 * sec_row[np.array(WD_BAND_COLS) - 1]))
                else:
                    m2_j = float(v[9])
                    fG = 0.0
                    mags = row[WD_BAND_COLS]
                axis_au = ((m1_j + m2_j) * ((math.exp(v[0]) / 365.25) ** 2)) ** (1.0 / 3.0)
                axis_au *= abs(m2_j / (m1_j + m2_j) - fG / (1.0 + fG))
                plx_j = float(np.linalg.norm(v[3:7].reshape(2, 2), ord=2)) / axis_au
                model_app_mags = mags + 5.0 * np.log10(100.0 / plx_j)
                phot = (model_app_mags - WD_MAG) / WD_ERR
                astro = data_w - orb_cols(v[:3]) @ v[3:7] - pvec_w * plx_j
                if details:
                    # Convert W1 from Vega to AB (+2.699) for plotting alongside AB optical bands
                    ab_mags = model_app_mags.copy()
                    ab_mags[-1] += 2.699
                    return {
                        "m1_msun": round(m1_j, 4),
                        "m2_msun": round(m2_j, 4),
                        "teff1_k": round(float(v[8]), 1),
                        "logg1": round(float(v[7]), 3),
                        "G_flux_ratio": round(fG, 5),
                        "plx_mas": round(plx_j, 4),
                        "chi2_phot": round(float(phot @ phot), 3),
                        "chi2_orbit": round(float(astro @ astro), 3),
                        "chi2_total": round(float(phot @ phot + astro @ astro), 3),
                        "model_ab_mags": [round(float(x), 4) for x in ab_mags],
                        "phot_model_minus_obs_sigma": [round(float(x), 3) for x in phot],
                    }
                return np.r_[astro, phot]

            x_init = [*theta, A, B, F, G, 7.5, 6200.0]
            lo_j = [*bounds[0], -np.inf, -np.inf, -np.inf, -np.inf, 7.0, 4000.0]
            hi_j = [*bounds[1], np.inf, np.inf, np.inf, np.inf, 9.0, 15000.0]
            if not luminous:
                x_init.append(1.5)
                lo_j.append(0.4)
                hi_j.append(5.0)
            rj = least_squares(joint_res, x_init, bounds=(lo_j, hi_j), x_scale="jac", ftol=1e-11, max_nfev=1200)
            key = "1.30_Msun_4000K_DA" if luminous else "free_dark_secondary"
            joint_sed_test[key] = joint_res(rj.x, details=True)
        joint_sed_test["delta_chi2_luminous_minus_dark"] = round(
            joint_sed_test["1.30_Msun_4000K_DA"]["chi2_total"] - joint_sed_test["free_dark_secondary"]["chi2_total"], 3
        )

        # Sensitivity check with unrounded archive photometry + spectroscopic atmospheric priors
        if (ext_dir / "sdss_dr17_photo.csv").exists() and (ext_dir / "ps1_dr2_flagship.csv").exists() and (ext_dir / "catwise2020.csv").exists():
            mag_raw, err_raw = _load_unrounded_wd_photometry(ext_dir)
            k_tbl = Table.read(str(ext_dir / "heasarc" / "sdssdr7wd.xml"), format="votable")
            k_logg = float(k_tbl["autofit_log_g"][0])
            k_logg_err = float(k_tbl["autofit_log_g_error"][0])
            sw_row = json.loads((ext_dir / "sdssv_snowwhite.json").read_text(encoding="utf-8"))
            cv_row = json.loads((ext_dir / "sdssv_corv.json").read_text(encoding="utf-8"))
            prior_specs: list[tuple[str, tuple[float, float] | None, tuple[float, float] | None]] = [
                ("none", None, None),
                ("kleinman_catalogue_logg_only", (k_logg, k_logg_err), None),
                ("sdssv_snowwhite_logg_only", (float(sw_row["logg"]), float(sw_row["e_logg"])), None),
                ("sdssv_corv_logg_only", (float(cv_row["logg"]), float(cv_row["e_logg"])), None),
                ("sdssv_snowwhite_diagonal_teff_logg", (float(sw_row["logg"]), float(sw_row["e_logg"])), (float(sw_row["teff"]), float(sw_row["e_teff"]))),
                ("sdssv_corv_diagonal_teff_logg", (float(cv_row["logg"]), float(cv_row["e_logg"])), (float(cv_row["teff"]), float(cv_row["e_teff"]))),
            ]
            unrounded_res: dict[str, Any] = {
                "max_abs_mag_rounding_diff": round(float(np.max(np.abs(WD_MAG - mag_raw))), 6),
                "max_abs_err_rounding_diff": round(float(np.max(np.abs(WD_ERR - err_raw))), 6),
            }
            for prior_mode, logg_prior, teff_prior in prior_specs:
                scores: dict[str, Any] = {}
                for luminous in (False, True):
                    def joint_res_raw(v: np.ndarray) -> np.ndarray:
                        row = atm([[v[7], v[8]]])[0]
                        m1_j = float(row[2])
                        if luminous:
                            m2_j = 1.30
                            fG = float(10.0 ** (-0.4 * (sec_row[37] - row[38])))
                            mags = -2.5 * np.log10(
                                10.0 ** (-0.4 * row[WD_BAND_COLS]) + 10.0 ** (-0.4 * sec_row[np.array(WD_BAND_COLS) - 1])
                            )
                        else:
                            m2_j = float(v[9])
                            fG = 0.0
                            mags = row[WD_BAND_COLS]
                        axis_au = ((m1_j + m2_j) * ((math.exp(v[0]) / 365.25) ** 2)) ** (1.0 / 3.0)
                        axis_au *= abs(m2_j / (m1_j + m2_j) - fG / (1.0 + fG))
                        plx_j = float(np.linalg.norm(v[3:7].reshape(2, 2), ord=2)) / axis_au
                        phot = (mags + 5.0 * np.log10(100.0 / plx_j) - mag_raw) / err_raw
                        astro = data_w - orb_cols(v[:3]) @ v[3:7] - pvec_w * plx_j
                        extras: list[float] = []
                        if logg_prior is not None:
                            extras.append((float(v[7]) - logg_prior[0]) / logg_prior[1])
                        if teff_prior is not None:
                            extras.append((float(v[8]) - teff_prior[0]) / teff_prior[1])
                        return np.r_[astro, phot, extras]

                    x0_r = [*theta, A, B, F, G, 7.6, 6200.0]
                    lo_r = [*bounds[0], -np.inf, -np.inf, -np.inf, -np.inf, 7.0, 4000.0]
                    hi_r = [*bounds[1], np.inf, np.inf, np.inf, np.inf, 9.0, 15000.0]
                    if not luminous:
                        x0_r.append(1.5)
                        lo_r.append(0.4)
                        hi_r.append(5.0)
                    fit_r = least_squares(joint_res_raw, x0_r, bounds=(lo_r, hi_r), x_scale="jac", ftol=1e-12, max_nfev=1200)
                    scores["massive_DA" if luminous else "free_dark"] = {
                        "chi2_total": round(float(2.0 * fit_r.cost), 3),
                        "logg1": round(float(fit_r.x[7]), 3),
                        "teff1_k": round(float(fit_r.x[8]), 1),
                    }
                scores["delta_chi2_luminous_minus_dark"] = round(
                    scores["massive_DA"]["chi2_total"] - scores["free_dark"]["chi2_total"], 3
                )
                unrounded_res[prior_mode] = scores
            joint_sed_test["unrounded_archive_photometry_check"] = unrounded_res

    # Mass sensitivity for flagship across alternative M1 choices
    m1_sensitivity: dict[str, float] | None = None
    if int(cfg["source_id"]) == 3985781052856829440:
        kepler_row = _read_vizier_tsv_row(ext_dir / "kepler_cfa.tsv", "J/MNRAS/486/2169/table3")
        gf_row = _read_vizier_tsv_row(ext_dir / "gf_cfa.tsv", "J/MNRAS/508/3877/sdssspec")
        sw_j = json.loads((ext_dir / "sdssv_snowwhite.json").read_text(encoding="utf-8"))
        cv_j = json.loads((ext_dir / "sdssv_corv.json").read_text(encoding="utf-8"))
        sw_m1 = float(atm([[float(sw_j["logg"]), float(sw_j["teff"])]])[0, 2])
        cv_m1 = float(atm([[float(cv_j["logg"]), float(cv_j["teff"])]])[0, 2])
        k_m1, k_e = float(kepler_row["Mass3D"]), float(kepler_row["e_Mass3D"])
        gf_m1, gf_e = float(gf_row["MassH"]), float(gf_row["e_MassH"])
        m1_sensitivity = {
            "m1_0.201_gf21_edr3_central": round(solve_dark_mass(gf_m1, fm), 3),
            "m1_0.105_gf21_edr3_minus1sig": round(solve_dark_mass(gf_m1 - gf_e, fm), 3),
            "m1_0.298_gf21_edr3_plus1sig": round(solve_dark_mass(gf_m1 + gf_e, fm), 3),
            "m1_0.196_kepler19_3d_minus1sig": round(solve_dark_mass(k_m1 - k_e, fm), 3),
            "m1_0.257_kepler19_3d_central": round(solve_dark_mass(k_m1, fm), 3),
            "m1_0.317_kepler19_3d_plus1sig": round(solve_dark_mass(k_m1 + k_e, fm), 3),
            "m1_0.346_montreal_dark_fit": round(solve_dark_mass(0.346, fm), 3),
            "m1_0.420_photometric_radius": round(solve_dark_mass(0.420, fm), 3),
            "m1_0.447_sdssv_snowwhite": round(solve_dark_mass(sw_m1, fm), 3),
            "m1_0.600_canonical_CO_WD": round(solve_dark_mass(0.600, fm), 3),
            "m1_0.717_sdssv_corv": round(solve_dark_mass(cv_m1, fm), 3),
            "m1_0.660_kleinman_minus1sig": round(solve_dark_mass(0.660, fm), 3),
            "m1_0.830_kleinman_central": round(solve_dark_mass(0.830, fm), 3),
            "m1_1.000_kleinman_plus1sig": round(solve_dark_mass(1.000, fm), 3),
            "m1_1.278_twin_0.639_DA_pair": round(solve_dark_mass(1.278, fm), 3),
        }

    return {
        "source_id": int(cfg["source_id"]),
        "name": cfg["name"],
        "short_name": cfg["short_name"],
        "role": cfg["role"],
        "primary_type": cfg["primary_type"],
        "m1_msun": primary,
        "m1_err": primary_sigma,
        "m1_note": cfg["m1_note"],
        "n_raw_obs": tr["n_raw_obs"],
        "n_transits": n,
        "cycles": round(float(np.ptp(t) / period), 5),
        "orbit": {
            "period_day": round(period, 3),
            "ecc": round(ecc, 4),
            "tp_day_rel_j2017p5": round(tp_day, 3),
            "plx_mas": round(plx, 4),
            "plx_err_lin_mas": round(plx_err_lin, 4),
            "single_plx_mas": round(float(beta5[2]), 4),
            "dist_pc": round(d_pc, 1),
            "a0_mas": round(camp["a0_mas"], 4),
            "inc_deg": round(camp["inc_deg"], 2),
            "omega_deg": round(camp["omega_deg"], 2),
            "Omega_deg": round(camp["Omega_deg"], 2),
            "thiele_innes": {"A": round(A, 5), "B": round(B, 5), "F": round(F, 5), "G": round(G, 5)},
            "f_m_msun": round(fm, 4),
            "m2_dark_msun": round(m2_dark, 3),
            "k1_pred_kms": round(k1_kms, 1),
            "v_tan_kms": round(v_tan_kms, 1) if v_tan_kms is not None else None,
        },
        "models": {
            "chi2_5p": round(chi2_5p, 2),
            "chi2_7p": round(chi2_7p, 2),
            "chi2_9p": round(chi2_9p, 2),
            "chi2_scan_only": round(chi2_scan_only, 2),
            "chi2_kep_12p": round(chi2_kep, 2),
            "dof_kep_12p": dof_kep,
            "red_chi2_kep_12p": round(rchi2_kep, 3),
            "chi2_orb_plus_scan": round(chi2_orb_scan, 2),
            "delta_bic_5p_minus_orbit": round(bic_5 - bic_kep, 1),
            "delta_bic_9p_minus_orbit": round(bic_9 - bic_kep, 1),
            "delta_bic_scan_only_minus_orbit": round(bic_scan_only - bic_kep, 1),
            "delta_bic_orbit_minus_orb_plus_scan": round(bic_kep - bic_orb_scan, 2),
            "m2_orbit_plus_scan": round(m2_scan, 3),
            "period_orbit_plus_scan": round(p_scan, 2),
            "annual_365d_chi2": annual_fit["chi2"],
            "delta_chi2_vs_annual365": round(annual_fit["chi2"] - chi2_kep, 1),
            "best_tested_alias": best_alias,
            "delta_chi2_vs_best_tested_alias": round(best_alias["chi2"] - chi2_kep, 1),
        },
        "delta_chi2_fixed_mass": dchi2_fixed_mass,
        "dense_fixed_mass_profile": dense_mass_profile,
        "parallax_profile": parallax_profile,
        "parallax_profile_dchi2_le_4_exact": parallax_profile_exact,
        "loto": loto_res,
        "bootstrap_300": boot_res,
        "ms_pair_luminosity_exclusion": {
            "calibration": "Mamajek 2022-04-16 (mamajek.txt)",
            "ag_adopted_mag": float(cfg["ag_mag"]),
            "mg1_transit_binned": round(mg1_tr, 2),
            "component_ms_mass_msun": round(0.5 * m2_dark, 4),
            "component_abs_g_mamajek": round(mg_comp_ms, 3),
            "single_ms_flux_ratio": round(float(lum_single_ms), 1),
            "equal_ms_pair_flux_ratio": round(float(lum_triple_ms), 1),
            **ms_pair_extra,
        },
        "m1_sensitivity": m1_sensitivity,
        "joint_orbit_and_sed": joint_sed_test,
        # Save compact arrays for figure generation (for headline systems)
        "plot_data": {
            "t_yr": [round(float(x), 4) for x in tr["t_yr"]],
            "orb_obs_mas": [round(float(x), 4) for x in (orb_al_mas + resid_full)],
            "orb_model_mas": [round(float(x), 4) for x in orb_al_mas],
            "err_al_mas": [round(float(x), 4) for x in sig],
            "p_grid": [round(float(x), 3) for x in p_grid[::2]],
            "chi2_circ": [round(float(x), 2) for x in cost_circ[::2]],
        }
        if cfg["role"].startswith("headline")
        else None,
    }


def analyze_wd_photometry_and_evolution(
    wd_orbit: dict[str, Any], ext_dir: Path, data_dir: Path
) -> dict[str, Any]:
    """Verify blackbody RMS, Montréal single vs twin DA fits, Tauris-Savonije, 2-epoch SDSS spectra & catalogues."""
    plx = float(wd_orbit["plx_mas"])
    fm = float(wd_orbit["f_m_msun"])
    wave_m = 1e-6 * WD_WAVELENGTH_UM
    nu = const.c.value / wave_m
    fnu = (
        2.0 * np.pi * const.h.value * (nu**3) / (const.c.value**2)
        / np.expm1(const.h.value * nu / (const.k_B.value * 6442.0))
        * ((0.01583 * const.R_sun.value) / (148.46 * const.pc.value)) ** 2
    )
    res_bb = -2.5 * np.log10(fnu / 3.631e-23) - WD_MAG
    res_bb[-1] -= 2.699  # W1 is Vega in WD_MAG

    atm = _hydrogen_grid(ext_dir)
    atm_models = []
    for mult in (1, 2):
        def res_phot(v: np.ndarray) -> np.ndarray:
            row = atm([v])[0]
            return (row[WD_BAND_COLS] + 5.0 * np.log10(100.0 / plx) - 2.5 * np.log10(mult) - WD_MAG) / WD_ERR

        fit = least_squares(res_phot, [7.8, 6300.0], bounds=([7.0, 4000.0], [9.0, 15000.0]))
        m_each = float(atm([fit.x])[0, 2])
        atm_models.append({
            "identical_visible_DAs": mult,
            "logg": round(float(fit.x[0]), 3),
            "teff_k": round(float(fit.x[1]), 1),
            "mass_per_visible_DA_msun": round(m_each, 4),
            "total_visible_mass_msun": round(mult * m_each, 4),
            "chi2": round(float(2.0 * fit.cost), 3),
            "dof": 9,
            "m2_dark_msun": round(solve_dark_mass(mult * m_each, fm), 3),
        })

    # Tauris & Savonije (1999) equations 20-21 at P = 717.17 d
    # Pop I: (a=4.5, b=1.2e5, c=0.120); Pop I+II: (4.75, 1.1e5, 0.115); Pop II: (5.0, 1.0e5, 0.110)
    ts_masses = {
        "Pop_I": round(float((717.17 / 120000.0) ** (1.0 / 4.5) + 0.120), 4),
        "Pop_I_II_extrapolated": round(float((717.17 / 110000.0) ** (1.0 / 4.75) + 0.115), 4),
        "Pop_II_extrapolated": round(float((717.17 / 100000.0) ** (1.0 / 5.0) + 0.110), 4),
    }

    # SDSS DR17 FITS spectrum metadata (Night 1: 2007-03-16, coadd of 3 dual-channel exposures)
    with fits.open(data_dir / "sdss_spec_2593_54175_0120.fits") as hdul:
        row = hdul["SPECOBJ"].data[0]
        hdr17 = hdul[0].header
        t_ep1 = Time(float(hdr17["TAI"]) / 86400.0, format="mjd", scale="tai").tcb
        wave = 10.0 ** hdul[1].data["loglam"]
        spec_meta = {
            "plate": int(row["PLATE"]),
            "mjd": int(row["MJD"]),
            "fiber": int(row["FIBERID"]),
            "utc": t_ep1.utc.isot,
            "exptime_s": round(float(hdr17["EXPTIME"]), 1),
            "pipeline_class": str(row["CLASS"]).strip(),
            "pipeline_subclass": str(row["SUBCLASS"]).strip(),
            "sn_median_all": round(float(row["SN_MEDIAN_ALL"]), 2),
            "n_pix": int(len(wave)),
            "wave_min_A": round(float(wave.min()), 1),
            "wave_max_A": round(float(wave.max()), 1),
        }

    # SDSS-V DR20 BOSS spectrum metadata (Night 2: 2025-01-03, field 101455, MJD 60678)
    with fits.open(ext_dir / "sdssv_wd.fits") as hdul5:
        hdr20 = hdul5[0].header
        t_ep2 = Time(float(hdr20["TAI"]) / 86400.0, format="mjd", scale="tai").tcb
        wave20 = 10.0 ** hdul5[1].data["loglam"]
    pipe_j = json.loads((ext_dir / "sdssv_pipelines.json").read_text(encoding="utf-8"))
    boss_j = json.loads((ext_dir / "sdssv_boss.json").read_text(encoding="utf-8"))
    sw_j = json.loads((ext_dir / "sdssv_snowwhite.json").read_text(encoding="utf-8"))
    cv_j = json.loads((ext_dir / "sdssv_corv.json").read_text(encoding="utf-8"))
    sw_m1 = float(atm([[float(sw_j["logg"]), float(sw_j["teff"])]])[0, 2])
    cv_m1 = float(atm([[float(cv_j["logg"]), float(cv_j["teff"])]])[0, 2])
    sdssv_meta = {
        "sdss_id": int(pipe_j["astra"]["source"]["sdss_id"]),
        "gaia_dr3_source_id": int(pipe_j["astra"]["source"]["gaia_dr3_source_id"]),
        "n_boss_visits": int(pipe_j["astra"]["source"]["n_boss_visits"]),
        "field": int(boss_j["field"]),
        "mjd": int(boss_j["mjd"]),
        "utc": t_ep2.utc.isot,
        "nexp": int(boss_j["nexp"]),
        "exptime_s": round(float(hdr20["EXPTIME"]), 2),
        "sn_median_all": round(float(boss_j["sn_median_all"]), 2),
        "objclass": str(boss_j["objclass"]),
        "subclass": str(boss_j["subclass"]),
        "n_pix": int(len(wave20)),
        "wave_min_A": round(float(wave20.min()), 1),
        "wave_max_A": round(float(wave20.max()), 1),
        "snowwhite": {
            "classification": str(sw_j["classification"]),
            "p_da": round(float(sw_j["p_da"]), 4),
            "p_cv": round(float(sw_j["p_cv"]), 4),
            "teff_k": round(float(sw_j["teff"]), 1),
            "e_teff_k": round(float(sw_j["e_teff"]), 1),
            "logg": round(float(sw_j["logg"]), 3),
            "e_logg": round(float(sw_j["e_logg"]), 3),
            "montreal_m1_msun": round(sw_m1, 4),
            "conditional_m2_dark_msun": round(solve_dark_mass(sw_m1, fm), 3),
        },
        "corv": {
            "v_rad_kms": round(float(cv_j["v_rad"]), 2),
            "e_v_rad_kms": round(float(cv_j["e_v_rad"]), 2),
            "teff_k": round(float(cv_j["teff"]), 1),
            "e_teff_k": round(float(cv_j["e_teff"]), 1),
            "logg": round(float(cv_j["logg"]), 3),
            "e_logg": round(float(cv_j["e_logg"]), 3),
            "montreal_m1_msun": round(cv_m1, 4),
            "conditional_m2_dark_msun": round(solve_dark_mass(cv_m1, fm), 3),
        },
    }

    # Crumpler et al. (2025, SDSS DR19 VAC 10008) legacy-SDSS DA row with pre-DR4 RUWE binary flag
    with (ext_dir / "MWM_WD_eSDSS_DA_df.csv").open(encoding="utf-8") as fh:
        leg_row = next(csv.DictReader(ln for ln in fh if not ln.startswith("#")))
    crumpler2025 = {
        "gaia_dr3_source_id": int(leg_row["gaia_dr3_source_id"]),
        "plate": int(leg_row["plate"]),
        "mjd": int(leg_row["mjd"]),
        "fiber": int(leg_row["fiber"]),
        "binary_flag": int(float(leg_row["binary_flag"])),
        "ruwe": round(float(leg_row["ruwe"]), 6),
        "eta": round(float(leg_row["eta"]), 4),
        "gaia_g_ext_med_mag": round(float(leg_row["gaia_g_ext_med"]), 5),
        "rv_corv_coadd_kms": round(float(leg_row["rv_corv_coadd"]), 2),
        "e_rv_corv_coadd_full_kms": round(float(leg_row["e_rv_corv_coadd_full"]), 2),
    }

    # Kleinman et al. (2013) HEASARC sdssdr7wd row
    k_tbl = Table.read(str(ext_dir / "heasarc" / "sdssdr7wd.xml"), format="votable")
    kleinman = {
        "name": str(k_tbl["name"][0]).strip(),
        "plate": int(k_tbl["plate_number"][0]),
        "mjd": int(k_tbl["spectrum_date"][0]),
        "fiber": int(k_tbl["fiber_number"][0]),
        "human_spect_type": str(k_tbl["spect_type"][0]).strip(),
        "teff_k": int(k_tbl["autofit_eff_temp"][0]),
        "teff_err_k": int(k_tbl["autofit_eff_temp_error"][0]),
        "logg": round(float(k_tbl["autofit_log_g"][0]), 3),
        "logg_err": round(float(k_tbl["autofit_log_g_error"][0]), 3),
        "mass_msun": round(float(k_tbl["mass"][0]), 3),
        "mass_err_msun": round(float(k_tbl["mass_error"][0]), 3),
        "gmag_snr": round(float(k_tbl["gmag_snr"][0]), 2),
    }

    # Kepler et al. (2019) VizieR Table 3 row (same SDSS exposure: Plate 2593, MJD 54175, Fiber 120)
    kep_row = _read_vizier_tsv_row(ext_dir / "kepler_cfa.tsv", "J/MNRAS/486/2169/table3")
    k3d_m1 = float(kep_row["Mass3D"])
    k3d_err = float(kep_row["e_Mass3D"])
    kepler2019 = {
        "plate_mjd_fiber": kep_row["P-M-F"],
        "spect_type": kep_row["Type"],
        "teff_3d_k": int(kep_row["Teff3D"]),
        "teff_err_k": int(kep_row["e_Teff"]),
        "logg_3d": round(float(kep_row["logg3D"]), 3),
        "logg_err": round(float(kep_row["e_logg"]), 3),
        "mass_3d_msun": round(k3d_m1, 5),
        "mass_3d_err_msun": round(k3d_err, 5),
        "m2_dark_at_minus_central_plus": [
            round(solve_dark_mass(k3d_m1 - k3d_err, fm), 3),
            round(solve_dark_mass(k3d_m1, fm), 3),
            round(solve_dark_mass(k3d_m1 + k3d_err, fm), 3),
        ],
    }

    # Gentile Fusillo et al. (2021) VizieR maincat & sdssspec rows (EDR3 parallax 4.874 +/- 0.759 mas)
    gf_main = _read_vizier_tsv_row(ext_dir / "gf_cfa.tsv", "J/MNRAS/508/3877/maincat")
    gf_spec = _read_vizier_tsv_row(ext_dir / "gf_cfa.tsv", "J/MNRAS/508/3877/sdssspec")
    gf_m1 = float(gf_spec["MassH"])
    gf_err = float(gf_spec["e_MassH"])
    gentile_fusillo2021 = {
        "gaia_edr3_source_id": int(gf_spec["GaiaEDR3"]),
        "plate": int(gf_spec["Plate"]),
        "mjd": int(gf_spec["MJD"]),
        "fiber": int(gf_spec["FiberID"]),
        "spec_class": gf_spec["specClass"],
        "edr3_plx_mas": round(float(gf_spec["Plx"]), 4),
        "edr3_plx_err_mas": round(float(gf_spec["e_Plx"]), 4),
        "maincat_mass_h_blank": gf_main["MassH"] == "",
        "sdssspec_mass_h_msun": round(gf_m1, 6),
        "sdssspec_mass_h_err_msun": round(gf_err, 6),
        "m2_dark_in_dr4_fm_at_minus_central_plus": [
            round(solve_dark_mass(gf_m1 - gf_err, fm), 3),
            round(solve_dark_mass(gf_m1, fm), 3),
            round(solve_dark_mass(gf_m1 + gf_err, fm), 3),
        ],
    }

    # Two-epoch RV leverage check across Night 1 (2007-03-16) and Night 2 (2025-01-03)
    def _pred_rv_kms(t_tcb: Time) -> float:
        p_d = float(wd_orbit["period_day"])
        e_v = float(wd_orbit["ecc"])
        days_rel = (t_tcb - Time(2017.5, format="jyear", scale="tcb")).to_value("day") - float(wd_orbit["tp_day_rel_j2017p5"])
        m_anom = 2.0 * math.pi * ((days_rel / p_d) % 1.0)
        E_v = float(brentq(lambda x: x - e_v * math.sin(x) - m_anom, -1.0, 2.0 * math.pi + 1.0))
        nu_v = 2.0 * math.atan2(math.sqrt(1.0 + e_v) * math.sin(0.5 * E_v), math.sqrt(1.0 - e_v) * math.cos(0.5 * E_v))
        w_rad = math.radians(float(wd_orbit["omega_deg"]))
        return float(wd_orbit["k1_pred_kms"]) * (math.cos(nu_v + w_rad) + e_v * math.cos(w_rad))

    dt_days = float((t_ep2 - t_ep1).to_value("day"))
    kep_rv = float(kep_row["RV"])
    kep_erv = float(kep_row["e_RV"])
    two_epoch_rv = {
        "utc_night1_sdss_dr17": t_ep1.utc.isot,
        "utc_night2_sdssv_dr20": t_ep2.utc.isot,
        "baseline_days": round(dt_days, 4),
        "orbital_cycles_elapsed": round(dt_days / float(wd_orbit["period_day"]), 5),
        "predicted_abs_delta_rv_kms": round(abs(_pred_rv_kms(t_ep2) - _pred_rv_kms(t_ep1)), 4),
        "corv2025_minus_corv2007_kms": round(float(cv_j["v_rad"]) - float(leg_row["rv_corv_coadd"]), 4),
        "corv2025_minus_corv2007_err_kms": round(math.hypot(float(cv_j["e_v_rad"]), float(leg_row["e_rv_corv_coadd_full"])), 4),
        "corv2025_minus_kepler2007_kms": round(float(cv_j["v_rad"]) - kep_rv, 4),
        "corv2025_minus_kepler2007_err_kms": round(math.hypot(float(cv_j["e_v_rad"]), kep_erv), 4),
        "kepler2007_rv_kms": round(kep_rv, 1),
        "kepler2007_rv_err_kms": round(kep_erv, 1),
    }

    return {
        "blackbody_unweighted_rms_mag": round(float(np.sqrt(np.mean(res_bb**2))), 4),
        "blackbody_chi2": round(float(np.sum((res_bb / WD_ERR) ** 2)), 3),
        "blackbody_z_sdss_residual_mag": round(float(res_bb[4]), 4),
        "montreal_da_fixed_parallax": atm_models,
        "tauris_savonije_eq20_21_at_717p17d": ts_masses,
        "sdss_dr17_spectrum": spec_meta,
        "sdss_v_dr20_spectrum": sdssv_meta,
        "two_epoch_rv_check": two_epoch_rv,
        "crumpler2025_dr19_vac": crumpler2025,
        "kleinman2013_heasarc": kleinman,
        "kepler2019_vizier": kepler2019,
        "gentile_fusillo2021_vizier": gentile_fusillo2021,
    }


def analyze_selection_and_receipts(data_dir: Path, ext_dir: Path) -> dict[str, Any]:
    """Compute exact selection/control intersections and verify HEASARC + Gaia receipts."""
    def id_set(df: pd.DataFrame) -> set[int]:
        return set(df["source_id"].astype("int64").tolist())

    raw_dir = data_dir / "raw"
    harvest = pd.concat([pd.read_parquet(p) for p in sorted(raw_dir.glob("exp_masses_*.parquet"))], ignore_index=True)
    bh = pd.read_parquet(data_dir / "dr4_official_bh_two_body_orbit.parquet")
    rv = pd.read_parquet(data_dir / "dr4_pv_rv_combined_orbits.parquet")
    wide = pd.read_parquet(data_dir / "wave1b_expanded_novel_dark_remnants.parquet")
    wd = pd.read_parquet(data_dir / "wave1b_wd_dark_companions.parquet")
    earlier = pd.read_parquet(data_dir / "wave1b_merged_candidates.parquet")

    h_ids = id_set(harvest)
    bh_ids = id_set(bh)
    wide_ids = id_set(wide)
    wd_ids = id_set(wd)
    earlier_ids = id_set(earlier)
    if wide_ids != (h_ids - bh_ids):
        raise ValueError("Mismatch between expanded_novel_dark_remnants and harvest - BhTwoBodyOrbit")

    bh_by_conf = {int(lvl): len(id_set(grp) & h_ids) for lvl, grp in bh.groupby("confidence_level")}
    confirmed = bh[bh["confidence_level"] == 1]
    raw_union = h_ids | earlier_ids | wd_ids
    missing_expanded = sorted(confirmed.loc[~confirmed["source_id"].isin(h_ids), "gaia_black_hole_name"].tolist())
    missing_all = sorted(confirmed.loc[~confirmed["source_id"].isin(raw_union), "gaia_black_hole_name"].tolist())

    refuted = bh[bh["confidence_level"] == 3]
    refute_counts = {str(k): int(v) for k, v in refuted["refute_reason"].value_counts(dropna=False).items()}

    five_ids = {int(c["source_id"]) for c in TARGETS[:5]}

    # Verify HEASARC receipts
    heasarc_summary = json.loads((ext_dir / "heasarc" / "summary.json").read_text(encoding="utf-8"))
    heasarc_verified = {}
    for tbl_name, info in heasarc_summary.items():
        xml_p = ext_dir / "heasarc" / f"{tbl_name}.xml"
        t_h = Table.read(str(xml_p), format="votable")
        heasarc_verified[tbl_name] = int(len(t_h))

    # Verify Gaia 6-arcsec neighbour cone receipt
    gaia_nb = pd.read_csv(ext_dir / "gaia_neighbours.txt")

    # Verify cached Pan-STARRS DR2 6-arcsec field receipts for the three headline targets
    ps1_field_row_counts = {}
    for label, fn in (
        ("3985781052856829440", "ps1_dr2_flagship.csv"),
        ("3529448096281322368", "ps1_dr2_m_dwarf.csv"),
        ("1339962382546739072", "ps1_dr2_k_dwarf.csv"),
    ):
        p_csv = ext_dir / fn
        if p_csv.exists():
            df_ps = pd.read_csv(p_csv)
            ps1_field_row_counts[label] = {"total_rows": int(len(df_ps)), "extra_entries": int(max(0, len(df_ps) - 1))}

    # Verify archival spectroscopic search receipts for M/K dwarfs (SDSS-V valis & SPARCL) + ESA DR4 Parquet NSS rows
    archival_spec_checks: dict[str, Any] = {}
    if (ext_dir / "valis_m.json").exists() and (ext_dir / "valis_k.json").exists():
        archival_spec_checks["sdssv_valis_m_dwarf_hits"] = len(json.loads((ext_dir / "valis_m.json").read_text(encoding="utf-8")))
        archival_spec_checks["sdssv_valis_k_dwarf_hits"] = len(json.loads((ext_dir / "valis_k.json").read_text(encoding="utf-8")))
    if (ext_dir / "sparcl_api_wd.json").exists():
        def _sparcl_count(fn: str) -> int:
            raw = json.loads((ext_dir / fn).read_text(encoding="utf-8"))
            return len([x for x in raw if isinstance(x, dict) and "specid" in x]) if isinstance(raw, list) else 0
        archival_spec_checks["sparcl_flagship_records"] = _sparcl_count("sparcl_api_wd.json")
        archival_spec_checks["sparcl_m_dwarf_records"] = _sparcl_count("sparcl_api_m.json")
        archival_spec_checks["sparcl_k_dwarf_records"] = _sparcl_count("sparcl_api_k.json")
    if (ext_dir / "esa_nss_orbits.csv").exists():
        df_esa = pd.read_csv(ext_dir / "esa_nss_orbits.csv")
        archival_spec_checks["esa_nss_parquet_verified_rows"] = int(len(df_esa))

    return {
        "bh_table_total_rows": int(len(bh)),
        "bh_table_level1": int((bh["confidence_level"] == 1).sum()),
        "bh_table_level2": int((bh["confidence_level"] == 2).sum()),
        "bh_table_level3_refuted": int((bh["confidence_level"] == 3).sum()),
        "rv_pv_table_rows": int(len(rv)),
        "expanded_harvest_unique": int(len(h_ids)),
        "expanded_harvest_bh_overlap_total": int(len(h_ids & bh_ids)),
        "expanded_harvest_bh_overlap_by_level": bh_by_conf,
        "confirmed_bh_in_expanded": int(bh_by_conf.get(1, 0)),
        "confirmed_bh_in_all_lanes": int(len(confirmed) - len(missing_all)),
        "missing_confirmed_bh_in_expanded": missing_expanded,
        "missing_confirmed_bh_after_all_lanes": missing_all,
        "outside_bh_expanded": int(len(wide_ids)),
        "wd_lane_rows": int(len(wd_ids)),
        "wd_lane_overlap_with_outside_bh": int(len(wd_ids & wide_ids)),
        "unique_union_outside_bh_plus_wd": int(len(wd_ids | wide_ids)),
        "gaia_ns1_in_harvest": bool(6328149636482597888 in h_ids),
        "five_candidates_in_bh_table": int(len(five_ids & bh_ids)),
        "five_candidates_in_rv_pv_table": int(len(five_ids & id_set(rv))),
        "dpac_71_refutation_reasons": refute_counts,
        "heasarc_1arcmin_row_counts": heasarc_verified,
        "gaia_6arcsec_cone_returned_sources": [int(x) for x in gaia_nb["source_id"].tolist()],
        "ps1_6arcsec_field_receipts": ps1_field_row_counts,
        "archival_spectroscopy_and_esa_receipts": archival_spec_checks,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Run remediated Wave 1B candidate analysis offline.")
    default_root = Path(__file__).resolve().parents[1]
    parser.add_argument("--data-dir", type=Path, default=default_root / "data" / "wave1b")
    parser.add_argument("--ext-dir", type=Path, default=None)
    parser.add_argument("--out-json", type=Path, default=None)
    parser.add_argument("--fast", action="store_true", help="Skip 300-draw bootstraps & LOTO for quick check")
    args = parser.parse_args()

    data_dir = args.data_dir.resolve()
    ext_dir = (args.ext_dir or (data_dir / "external_checks")).resolve()
    dl_dir = data_dir / "datalink"
    out_json = (args.out_json or (data_dir / "wave1b_remediated_results.json")).resolve()

    results = []
    for cfg in TARGETS:
        sid = int(cfg["source_id"])
        xml_path = dl_dir / f"dr4_epoch_{sid}.xml"
        tr = load_transits_direct(xml_path, sid)
        res = analyze_orbit(tr, cfg, ext_dir, run_heavy=not args.fast)
        results.append(res)
        o = res["orbit"]
        m = res["models"]
        print(
            f"[OK] {cfg['short_name']} ({sid}): n_tr={res['n_transits']}, cycles={res['cycles']:.2f}, "
            f"P={o['period_day']:.2f} d, e={o['ecc']:.3f}, plx={o['plx_mas']:.3f}, "
            f"M2_dark={o['m2_dark_msun']:.3f}, rchi2={m['red_chi2_kep_12p']:.3f}, "
            f"dBIC_5p={m['delta_bic_5p_minus_orbit']:.1f}, dBIC_scan={m['delta_bic_scan_only_minus_orbit']:.1f}, "
            f"M2+scan={m['m2_orbit_plus_scan']:.3f}, dchi2_fixed={res['delta_chi2_fixed_mass']}",
            flush=True,
        )

    wd_res = results[0]
    wd_phot = analyze_wd_photometry_and_evolution(wd_res["orbit"], ext_dir, data_dir)
    selection = analyze_selection_and_receipts(data_dir, ext_dir)

    # Also record DR4 NSS catalogue provenance from wave1b_champions_skeptic_audit.json
    skeptic = json.loads((data_dir / "wave1b_champions_skeptic_audit.json").read_text(encoding="utf-8"))
    nss_prov = {}
    for item in skeptic["results"]:
        g = item["gaia"]
        ps1 = item["ps1"]
        nss_prov[str(item["source_id"])] = {
            "solution_type": g.get("solution_type"),
            "nss_period_day": round(float(g["period"]), 2) if g.get("period") is not None else None,
            "nss_period_err": round(float(g["period_error"]), 2) if g.get("period_error") is not None else None,
            "nss_m1": round(float(g["m1"]), 3) if g.get("m1") is not None else None,
            "nss_m2": round(float(g["m2"]), 3) if g.get("m2") is not None else None,
            "nss_m2_lower": round(float(g["m2_lower"]), 3) if g.get("m2_lower") is not None else None,
            "nss_m2_upper": round(float(g["m2_upper"]), 3) if g.get("m2_upper") is not None else None,
            "ps1_n_other_6as": ps1.get("n_other_6as"),
            "ps1_min_other_as": ps1.get("min_other_as"),
            "ps1_min_other_r": ps1.get("min_other_r"),
            "simbad_main_id": item.get("simbad", {}).get("main_id"),
            "simbad_nbref": item.get("simbad", {}).get("nbref"),
        }

    payload = {
        "utc": datetime.now(timezone.utc).isoformat(),
        "disposition": "SIDELINED_NEEDS_FOLLOWUP (catalogue-based candidate analysis)",
        "targets": results,
        "wd_flagship_photometry_and_spectrum": wd_phot,
        "selection_and_receipts": selection,
        "dr4_nss_provenance_and_ps1_neighbors": nss_prov,
    }
    out_json.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Wrote {out_json}", flush=True)


if __name__ == "__main__":
    main()
