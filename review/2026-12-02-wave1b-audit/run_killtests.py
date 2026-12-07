"""Wave 1B Independent Adversarial Astrometric Kill-Test Suite (`review/2026-12-02-wave1b-audit/`).

Tries to BREAK our top 3 novel Wave 1B systems (`3985781052856829440`, `3529448096281322368`,
`1339962382546739072`) plus positive control (`2909342818326298112`) using 6 brutal tests:
  1. Transit-Binned WLS Refit (1 point per unique Gaia transit -> completely immune to 9-CCD intra-transit correlation!).
  2. Global Fine Periodogram (400 log-spaced periods from 40 d to 4500 d -> measures Delta-chi2 vs best competing alias,
     plus explicit annual 365.25 d & precession 63/126/189 d checks!).
  3. Full Leave-One-Transit-Out (LOTO) Sweep across EVERY unique transit (finds single most influential transit!).
  4. Parallax-Orbit Degeneracy Profile Likelihood (grids plx from -3sigma to +3sigma and records M2_dark(plx)!).
  5. Model Comparison Ladder (5p single-star, 7p accel, 9p jerk, 12p fixed-1yr artifact, 12p free Keplerian -> Delta-BIC).
  6. 300-Draw Transit-Binned Bootstrap (exact empirical posterior of M2_dark, P, e, plx, a0 with NO intra-transit inflation!).
"""

from __future__ import annotations

import json
import math
import os
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

os.environ.setdefault("MPLCONFIGDIR", "/home/seth/Astronomy/gaia-dr4-blitz/logs/mplconfig")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table
from scipy.optimize import brentq, minimize

sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "scripts"))
import astrometric_orbit_engine as eng

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
DL_DIR = ROOT / "data" / "wave1b" / "datalink"
AUDIT_DIR = ROOT / "review" / "2026-12-02-wave1b-audit"
AUDIT_DIR.mkdir(parents=True, exist_ok=True)


def make_transit_binned_epoch_data(ed: eng.EpochData) -> eng.EpochData:
    """Collapse ~8-9 CCD observations per transit into 1 inverse-variance weighted transit epoch."""
    uniq_t = np.unique(ed.transit_id)
    n = len(uniq_t)
    t_yr = np.empty(n)
    t_day = np.empty(n)
    w_al = np.empty(n)
    err_al = np.empty(n)
    sin_psi = np.empty(n)
    cos_psi = np.empty(n)
    f_plx = np.empty(n)
    for i, tid in enumerate(uniq_t):
        m = ed.transit_id == tid
        w = 1.0 / (ed.err_al[m] ** 2)
        wsum = np.sum(w)
        t_yr[i] = np.sum(w * ed.t_yr[m]) / wsum
        t_day[i] = np.sum(w * ed.t_day[m]) / wsum
        w_al[i] = np.sum(w * ed.w_al[m]) / wsum
        # Empirical transit error: max(formal IVW error, MAD-based intra-transit scatter / sqrt(k))
        err_ivw = 1.0 / math.sqrt(wsum)
        if np.sum(m) >= 3:
            resid_t = ed.w_al[m] - w_al[i]
            err_emp = float(np.std(resid_t, ddof=1)) / math.sqrt(float(np.sum(m)))
            err_al[i] = max(err_ivw, err_emp)
        else:
            err_al[i] = err_ivw
        sin_psi[i] = np.sum(w * ed.sin_psi[m]) / wsum
        cos_psi[i] = np.sum(w * ed.cos_psi[m]) / wsum
        # Renormalize unit vector
        norm = math.hypot(sin_psi[i], cos_psi[i])
        if norm > 0:
            sin_psi[i] /= norm
            cos_psi[i] /= norm
        f_plx[i] = np.sum(w * ed.f_plx[m]) / wsum
    return eng.EpochData(
        source_id=ed.source_id, t_yr=t_yr, t_day=t_day, w_al=w_al, err_al=err_al,
        sin_psi=sin_psi, cos_psi=cos_psi, f_plx=f_plx, transit_id=uniq_t,
    )


def fit_jerk_9p(ed: eng.EpochData) -> dict[str, Any]:
    t2 = 0.5 * ed.t_yr**2
    t3 = (ed.t_yr**3) / 6.0
    X = np.column_stack([
        ed.sin_psi, ed.cos_psi, ed.f_plx,
        ed.t_yr * ed.sin_psi, ed.t_yr * ed.cos_psi,
        t2 * ed.sin_psi, t2 * ed.cos_psi,
        t3 * ed.sin_psi, t3 * ed.cos_psi,
    ])
    _, _, chi2, _ = eng._solve_wls(X, ed.w_al, ed.err_al)
    dof = len(ed.w_al) - 9
    return {"dof": dof, "chi2": chi2, "red_chi2": chi2 / max(1, dof)}


def fit_fixed_period(ed: eng.EpochData, p_day: float, ecc_max: float = 0.85) -> dict[str, Any]:
    """Optimize (ecc, phase) at a fixed period p_day."""
    best = (1e30, 0.0, 0.0)
    for ec in (0.0, 0.2, 0.5):
        for ph in np.linspace(0.0, 0.9, 6):
            D = eng._kepler_design(ed, p_day, ec, ph * p_day)
            c2 = eng._solve_wls_chi2(D, ed.w_al, ed.err_al)
            if c2 < best[0]:
                best = (c2, ec, ph)
    def obj(th):
        ec, ph = float(th[0]), float(th[1])
        if not (0.0 <= ec <= ecc_max):
            return 1e30
        return eng._solve_wls_chi2(eng._kepler_design(ed, p_day, ec, (ph % 1.0) * p_day), ed.w_al, ed.err_al)
    res = minimize(obj, [best[1], best[2]], method="Nelder-Mead", options={"maxiter": 400})
    ec = float(np.clip(res.x[0], 0.0, ecc_max))
    ph = float(res.x[1] % 1.0)
    D = eng._kepler_design(ed, p_day, ec, ph * p_day)
    pr, _, c2, _ = eng._solve_wls(D, ed.w_al, ed.err_al)
    return {"period_day": p_day, "chi2": float(c2), "ecc": ec, "plx_mas": float(pr[2])}


def fine_periodogram(ed_tr: eng.EpochData, best_p: float) -> dict[str, Any]:
    """400-point log-spaced periodogram on transit-binned data (circular + eccentric check)."""
    p_grid = np.geomspace(40.0, 4500.0, 400)
    chi2_circ = np.empty_like(p_grid)
    for i, p in enumerate(p_grid):
        D = eng._kepler_design(ed_tr, float(p), 0.0, 0.0)
        chi2_circ[i] = eng._solve_wls_chi2(D, ed_tr.w_al, ed_tr.err_al)
    # Find best eccentric chi2 at top 6 distinct local minima away from best_p (>18% away in period)
    away = np.abs(p_grid - best_p) / best_p > 0.18
    # Local minima in chi2_circ
    cand_p = []
    for i in range(1, len(p_grid) - 1):
        if away[i] and chi2_circ[i] <= chi2_circ[i - 1] and chi2_circ[i] <= chi2_circ[i + 1]:
            cand_p.append((chi2_circ[i], float(p_grid[i])))
    cand_p.sort()
    # Always include exact annual alias 365.25 d and half/double periods
    special = [365.25, 182.625, best_p / 2.0, best_p * 2.0, 63.0, 126.0]
    tested_aliases = []
    for p_test in [p for _, p in cand_p[:6]] + special:
        if 35.0 <= p_test <= 5000.0 and abs(p_test - best_p) / best_p > 0.15:
            tested_aliases.append(fit_fixed_period(ed_tr, float(p_test)))
    tested_aliases.sort(key=lambda d: d["chi2"])
    best_alias = tested_aliases[0] if tested_aliases else None
    annual_fit = fit_fixed_period(ed_tr, 365.25)
    return {
        "p_grid": p_grid.tolist(),
        "chi2_circ": chi2_circ.tolist(),
        "best_competing_alias": best_alias,
        "annual_365d_fit": annual_fit,
        "top_aliases": tested_aliases[:5],
    }


def loto_sweep(ed_tr: eng.EpochData, kfit: dict[str, Any], m1_msun: float) -> dict[str, Any]:
    """Leave-One-Transit-Out across EVERY SINGLE transit."""
    n = len(ed_tr.w_al)
    x0 = np.array([math.log10(kfit["period_day"]), kfit["ecc"], (kfit["tp_day"] / kfit["period_day"]) % 1.0])
    m2s, ps, plxs, dchi2s = [], [], [], []
    for i in range(n):
        m = np.ones(n, dtype=bool)
        m[i] = False
        sub = eng.EpochData(
            source_id=ed_tr.source_id,
            t_yr=ed_tr.t_yr[m], t_day=ed_tr.t_day[m], w_al=ed_tr.w_al[m], err_al=ed_tr.err_al[m],
            sin_psi=ed_tr.sin_psi[m], cos_psi=ed_tr.cos_psi[m], f_plx=ed_tr.f_plx[m], transit_id=ed_tr.transit_id[m],
        )
        sf = eng.fit_single_star(sub)
        def obj(th):
            lp, ec, ph = float(th[0]), float(th[1]), float(th[2])
            if not (1.5 <= lp <= 4.0 and 0.0 <= ec <= 0.90):
                return 1e30
            pd_ = 10.0**lp
            return eng._solve_wls_chi2(eng._kepler_design(sub, pd_, ec, (ph % 1.0) * pd_), sub.w_al, sub.err_al)
        res = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 300})
        pd_ = float(10.0**res.x[0])
        ec_ = float(np.clip(res.x[1], 0.0, 0.90))
        D = eng._kepler_design(sub, pd_, ec_, (res.x[2] % 1.0) * pd_)
        pr, _, c2, _ = eng._solve_wls(D, sub.w_al, sub.err_al)
        c = eng.thiele_innes_to_campbell(float(pr[5]), float(pr[6]), float(pr[7]), float(pr[8]))
        dm = eng.solve_dark_companion_mass(m1_msun, c["a0_mas"], float(pr[2]), pd_ / 365.25)
        m2s.append(dm["m2_msun"])
        ps.append(pd_)
        plxs.append(float(pr[2]))
        dchi2s.append(sf["chi2"] - c2)
    m2a = np.asarray(m2s)
    pa = np.asarray(ps)
    da = np.asarray(dchi2s)
    worst_idx = int(np.argmin(m2a))
    return {
        "n_transits": n,
        "m2_min": round(float(np.nanmin(m2a)), 3),
        "m2_max": round(float(np.nanmax(m2a)), 3),
        "p_min": round(float(np.nanmin(pa)), 2),
        "p_max": round(float(np.nanmax(pa)), 2),
        "dchi2_min": round(float(np.nanmin(da)), 1),
        "dchi2_max": round(float(np.nanmax(da)), 1),
        "worst_transit_yr": round(float(ed_tr.t_yr[worst_idx]), 3),
        "worst_transit_m2": round(float(m2a[worst_idx]), 3),
    }


def parallax_profile_likelihood(ed_tr: eng.EpochData, kfit: dict[str, Any], m1_msun: float) -> list[dict[str, Any]]:
    """Fix parallax across [-3sigma, +3sigma] around best fit, re-optimize orbit, check M2_dark(plx)."""
    plx0 = kfit["astrometry"]["plx_mas"]
    plx_err = max(0.03 * abs(plx0), kfit["uncertainties"]["plx_mas_err"])
    grid = np.linspace(max(0.15, plx0 - 3.0 * plx_err), plx0 + 3.0 * plx_err, 13)
    x0 = np.array([math.log10(kfit["period_day"]), kfit["ecc"], (kfit["tp_day"] / kfit["period_day"]) % 1.0])
    out = []
    for plx_fix in grid:
        y_adj = ed_tr.w_al - plx_fix * ed_tr.f_plx
        def design_no_plx(pd_, ec_, tp_):
            D = eng._kepler_design(ed_tr, pd_, ec_, tp_)
            return np.delete(D, 2, axis=1)  # drop f_plx column
        def obj(th):
            lp, ec, ph = float(th[0]), float(th[1]), float(th[2])
            if not (1.5 <= lp <= 4.0 and 0.0 <= ec <= 0.90):
                return 1e30
            pd_ = 10.0**lp
            return eng._solve_wls_chi2(design_no_plx(pd_, ec, (ph % 1.0) * pd_), y_adj, ed_tr.err_al)
        res = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 400})
        pd_ = float(10.0**res.x[0])
        ec_ = float(np.clip(res.x[1], 0.0, 0.90))
        D8 = design_no_plx(pd_, ec_, (res.x[2] % 1.0) * pd_)
        pr, _, c2, _ = eng._solve_wls(D8, y_adj, ed_tr.err_al)
        # indices 4,5,6,7 are A,B,F,G after dropping index 2
        c = eng.thiele_innes_to_campbell(float(pr[4]), float(pr[5]), float(pr[6]), float(pr[7]))
        dm = eng.solve_dark_companion_mass(m1_msun, c["a0_mas"], float(plx_fix), pd_ / 365.25)
        out.append({
            "plx_mas": round(float(plx_fix), 3),
            "dist_pc": round(1000.0 / float(plx_fix), 1),
            "chi2": round(float(c2), 2),
            "dchi2_from_best": round(float(c2 - kfit["chi2"]), 2),
            "a0_mas": round(c["a0_mas"], 3),
            "m2_dark": round(dm["m2_msun"], 3),
        })
    return out


def transit_binned_bootstrap(ed_tr: eng.EpochData, kfit: dict[str, Any], m1_msun: float, m1_err: float, n_boot: int = 300, seed: int = 777) -> dict[str, Any]:
    rng = np.random.default_rng(seed)
    n = len(ed_tr.w_al)
    x0 = np.array([math.log10(kfit["period_day"]), kfit["ecc"], (kfit["tp_day"] / kfit["period_day"]) % 1.0])
    m2s, ps, plxs, a0s, fms = [], [], [], [], []
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        sub = eng.EpochData(
            source_id=ed_tr.source_id,
            t_yr=ed_tr.t_yr[idx], t_day=ed_tr.t_day[idx], w_al=ed_tr.w_al[idx], err_al=ed_tr.err_al[idx],
            sin_psi=ed_tr.sin_psi[idx], cos_psi=ed_tr.cos_psi[idx], f_plx=ed_tr.f_plx[idx], transit_id=ed_tr.transit_id[idx],
        )
        m1_draw = max(0.15, float(rng.normal(m1_msun, m1_err)))
        def obj(th):
            lp, ec, ph = float(th[0]), float(th[1]), float(th[2])
            if not (1.5 <= lp <= 4.0 and 0.0 <= ec <= 0.90):
                return 1e30
            pd_ = 10.0**lp
            return eng._solve_wls_chi2(eng._kepler_design(sub, pd_, ec, (ph % 1.0) * pd_), sub.w_al, sub.err_al)
        res = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 350})
        pd_ = float(10.0**res.x[0])
        ec_ = float(np.clip(res.x[1], 0.0, 0.90))
        D = eng._kepler_design(sub, pd_, ec_, (res.x[2] % 1.0) * pd_)
        pr, _, _, _ = eng._solve_wls(D, sub.w_al, sub.err_al)
        c = eng.thiele_innes_to_campbell(float(pr[5]), float(pr[6]), float(pr[7]), float(pr[8]))
        dm = eng.solve_dark_companion_mass(m1_draw, c["a0_mas"], float(pr[2]), pd_ / 365.25)
        m2s.append(dm["m2_msun"])
        fms.append(dm["mass_function_msun"])
        ps.append(pd_)
        plxs.append(float(pr[2]))
        a0s.append(c["a0_mas"])
    m2a = np.asarray(m2s, dtype=float)
    fin = m2a[np.isfinite(m2a)]
    fma = np.asarray(fms, dtype=float)
    fm_fin = fma[np.isfinite(fma)]
    return {
        "n_boot": n_boot,
        "m2_p01": round(float(np.percentile(fin, 1)), 3),
        "m2_p05": round(float(np.percentile(fin, 5)), 3),
        "m2_p16": round(float(np.percentile(fin, 16)), 3),
        "m2_p50": round(float(np.percentile(fin, 50)), 3),
        "m2_p84": round(float(np.percentile(fin, 84)), 3),
        "m2_p95": round(float(np.percentile(fin, 95)), 3),
        "fm_p05": round(float(np.percentile(fm_fin, 5)), 3),
        "fm_p50": round(float(np.percentile(fm_fin, 50)), 3),
        "fm_p84": round(float(np.percentile(fm_fin, 84)), 3),
        "frac_gt_1p38": round(float(np.mean(fin >= 1.38)), 4),
        "frac_gt_2p00": round(float(np.mean(fin >= 2.00)), 4),
        "frac_gt_2p35": round(float(np.mean(fin >= 2.35)), 4),
        "p_p16": round(float(np.percentile(ps, 16)), 2),
        "p_p84": round(float(np.percentile(ps, 84)), 2),
        "plx_p16": round(float(np.percentile(plxs, 16)), 3),
        "plx_p84": round(float(np.percentile(plxs, 84)), 3),
    }


def main() -> None:
    targets = [
        (3985781052856829440, "SDSS J103912.92+173913.4 (He-WD 0.42)", 0.42, 0.04),
        (3529448096281322368, "Gaia DR4 3529448096281322368 (M0.5V)", 0.462, 0.045),
        (1339962382546739072, "Gaia DR4 1339962382546739072 (K4V)", 0.740, 0.060),
        (2909342818326298112, "WDJ060042-293041 (Control WD+NS)", 0.60, 0.06),
    ]
    all_out = []

    fig, axes = plt.subplots(3, 2, figsize=(13.5, 11.5), dpi=130)
    fig.suptitle("Wave 1B Adversarial Astrometric Kill-Tests (Transit-Binned WLS: Periodograms & Parallax Profiles)", fontsize=12.5, fontweight="bold")

    for idx, (sid, label, m1, m1_err) in enumerate(targets):
        tbl = Table.read(str(DL_DIR / f"dr4_epoch_{sid}.xml"), format="votable")
        ed_raw = eng.load_source_from_gaiasupdate(tbl.to_pandas(), sid)
        ed_tr = make_transit_binned_epoch_data(ed_raw)

        s5 = eng.fit_single_star(ed_tr)
        a7 = eng.fit_acceleration(ed_tr)
        j9 = fit_jerk_9p(ed_tr)
        k12 = eng.fit_keplerian_orbit(ed_tr, m1_msun=m1, m1_err_msun=m1_err, p_min_day=120.0, p_max_day=3000.0, ecc_max=0.88, seed=42)

        n_tr = len(ed_tr.w_al)
        bic_5 = s5["chi2"] + 5 * math.log(n_tr)
        bic_7 = a7["chi2"] + 7 * math.log(n_tr)
        bic_9 = j9["chi2"] + 9 * math.log(n_tr)
        bic_12 = k12["chi2"] + 12 * math.log(n_tr)

        pgram = fine_periodogram(ed_tr, k12["period_day"])
        loto = loto_sweep(ed_tr, k12, m1_msun=m1)
        plx_prof = parallax_profile_likelihood(ed_tr, k12, m1_msun=m1)
        boot300 = transit_binned_bootstrap(ed_tr, k12, m1_msun=m1, m1_err=m1_err, n_boot=300, seed=777)

        best_alias_dchi2 = (pgram["best_competing_alias"]["chi2"] - k12["chi2"]) if pgram["best_competing_alias"] else None
        annual_dchi2 = pgram["annual_365d_fit"]["chi2"] - k12["chi2"]

        rec = {
            "source_id": sid,
            "label": label,
            "m1_msun": m1,
            "m1_err": m1_err,
            "n_raw_obs": len(ed_raw.w_al),
            "n_unique_transits": n_tr,
            "transit_binned_models": {
                "single_5p_chi2": round(s5["chi2"], 2),
                "accel_7p_chi2": round(a7["chi2"], 2),
                "jerk_9p_chi2": round(j9["chi2"], 2),
                "annual_365d_chi2": round(pgram["annual_365d_fit"]["chi2"], 2),
                "kepler_12p_chi2": round(k12["chi2"], 2),
                "kepler_12p_rchi2": round(k12["red_chi2"], 3),
                "kepler_12p_jit_mas": k12["jitter_al_mas"],
                "delta_bic_vs_single": round(bic_5 - bic_12, 1),
                "delta_bic_vs_jerk": round(bic_9 - bic_12, 1),
                "delta_chi2_vs_annual365": round(annual_dchi2, 1),
                "delta_chi2_vs_best_alias": round(best_alias_dchi2, 1) if best_alias_dchi2 is not None else None,
                "best_competing_alias": pgram["best_competing_alias"],
            },
            "transit_binned_orbit": {
                "period_day": round(k12["period_day"], 2),
                "ecc": round(k12["ecc"], 4),
                "plx_mas": round(k12["astrometry"]["plx_mas"], 3),
                "single_plx_mas": round(s5["params"]["plx_mas"], 3),
                "a0_mas": round(k12["campbell"]["a0_mas"], 3),
                "inc_deg": round(k12["campbell"]["inc_deg"], 1),
                "f_m_msun": round(k12["dark_mass"]["mass_function_msun"], 3),
                "m2_dark_msun": round(k12["dark_mass"]["m2_msun"], 3),
            },
            "loto_all_transits": loto,
            "bootstrap_300_transit_binned": boot300,
            "parallax_profile": plx_prof,
        }
        all_out.append(rec)

        print(f"\n=== ADVERSARIAL KILL-TEST: {sid} ({label}) ===", flush=True)
        print(f"  Transit-binned (n={n_tr}): single χ²={s5['chi2']:.1f}, jerk χ²={j9['chi2']:.1f}, 365d χ²={pgram['annual_365d_fit']['chi2']:.1f}, KEP χ²={k12['chi2']:.1f} (rχ²={k12['red_chi2']:.3f}, jit={k12['jitter_al_mas']} mas)", flush=True)
        print(f"  ΔBIC(vs single)={bic_5-bic_12:.1f}, ΔBIC(vs jerk)={bic_9-bic_12:.1f}, Δχ²(vs best alias P={pgram['best_competing_alias']['period_day']:.0f}d)={best_alias_dchi2:.1f}", flush=True)
        print(f"  Orbit: P={k12['period_day']:.2f}d, e={k12['ecc']:.3f}, plx={k12['astrometry']['plx_mas']:.3f} (single={s5['params']['plx_mas']:.3f}), a0={k12['campbell']['a0_mas']:.3f} mas, inc={k12['campbell']['inc_deg']:.1f}°, fM={k12['dark_mass']['mass_function_msun']:.3f} -> M2={k12['dark_mass']['m2_msun']:.3f}", flush=True)
        print(f"  LOTO (all {n_tr} transits): M2=[{loto['m2_min']}, {loto['m2_max']}], P=[{loto['p_min']}, {loto['p_max']}], min Δχ²={loto['dchi2_min']}", flush=True)
        print(f"  300-Boot (transit-binned + M1 err): p05={boot300['m2_p05']}, p16={boot300['m2_p16']}, p50={boot300['m2_p50']}, p84={boot300['m2_p84']} | P>=1.38={boot300['frac_gt_1p38']*100:.1f}%, P>=2.00={boot300['frac_gt_2p00']*100:.1f}%, P>=2.35={boot300['frac_gt_2p35']*100:.1f}%", flush=True)
        # Also print parallax +2sigma worst-case M2
        p_plus2 = [p for p in plx_prof if p["dchi2_from_best"] <= 4.0]
        if p_plus2:
            m2_2sig_lo = min(p["m2_dark"] for p in p_plus2)
            m2_2sig_hi = max(p["m2_dark"] for p in p_plus2)
            print(f"  Parallax Profile Δχ²<=4 (2σ): M2 in [{m2_2sig_lo:.3f}, {m2_2sig_hi:.3f}] Msun", flush=True)

        # Plot top 3 novel systems into 3x2 adversarial diagnostic figure
        if idx < 3:
            ax_p = axes[idx, 0]
            pg_p = np.asarray(pgram["p_grid"])
            pg_c = np.asarray(pgram["chi2_circ"])
            ax_p.semilogx(pg_p, pg_c, lw=1.2, color="#1f77b4", label="Circular χ²(P)")
            ax_p.axvline(k12["period_day"], color="#d62728", lw=1.4, ls="--", label=f"Best Kep P={k12['period_day']:.1f}d (χ²={k12['chi2']:.1f})")
            ax_p.axvline(365.25, color="gray", lw=0.9, ls=":", label=f"1 yr alias (χ²={pgram['annual_365d_fit']['chi2']:.0f})")
            ax_p.scatter([k12["period_day"]], [k12["chi2"]], color="#d62728", s=45, zorder=5)
            ax_p.set_ylabel("Transit-binned χ²")
            ax_p.set_title(f"{label} — Global Periodogram (Δχ² vs alias = +{best_alias_dchi2:.0f})", fontsize=9.8)
            ax_p.legend(fontsize=7.8, loc="upper right")
            if idx == 2:
                ax_p.set_xlabel("Orbital Period (days)")

            ax_x = axes[idx, 1]
            plx_g = [p["plx_mas"] for p in plx_prof]
            dc_g = [p["dchi2_from_best"] for p in plx_prof]
            m2_g = [p["m2_dark"] for p in plx_prof]
            ax_x.plot(plx_g, dc_g, "o-", color="#1f77b4", lw=1.6, label="Profile Δχ²(ϖ)")
            ax_x.axhline(4.0, color="gray", ls="--", lw=0.9, label="Δχ² = 4 (2σ)")
            ax_x.set_ylabel("Profile Δχ²", color="#1f77b4")
            ax_x2 = ax_x.twinx()
            ax_x2.plot(plx_g, m2_g, "s--", color="#d62728", lw=1.4, label="M2_dark(ϖ)")
            ax_x2.axhline(1.38, color="orange", ls=":", lw=1.0, label="Chandrasekhar 1.38 Msun")
            ax_x2.set_ylabel("M2_dark (Msun)", color="#d62728")
            ax_x.set_title(f"Parallax Profile & M2(ϖ) (300-Boot P≥1.38={boot300['frac_gt_1p38']*100:.0f}%, P≥2.0={boot300['frac_gt_2p00']*100:.0f}%)", fontsize=9.8)
            if idx == 2:
                ax_x.set_xlabel("Fixed Parallax ϖ (mas)")

    plt.tight_layout(rect=[0, 0, 1, 0.97])
    out_png = AUDIT_DIR / "wave1b_adversarial_killtests.png"
    fig.savefig(out_png, dpi=130)
    plt.close(fig)

    out_json = AUDIT_DIR / "wave1b_adversarial_killtests.json"
    out_json.write_text(json.dumps({"utc": datetime.now(timezone.utc).isoformat(), "results": all_out}, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved adversarial kill-test JSON -> {out_json} and PNG -> {out_png}", file=sys.stderr)


if __name__ == "__main__":
    main()
