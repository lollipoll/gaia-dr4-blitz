#!/usr/bin/env python3
"""Deep physics, companion-vector, and true 12-parameter joint profile-likelihood
audit for HD 17591 b and HD 189987 Ab (standalone & offline-capable).

Runs:
1. Exact 9-parameter epoch acceleration & jerk vector check vs visual neighbors.
2. True 12-parameter joint profile-likelihood scans (P = 5..300 yr, e <= 0.50 & e <= 0.85)
   at BOTH CCD-level and transit-averaged (correlated-noise-calibrated) levels.
3. Extreme high-eccentricity tail check (P = 300..500 yr, e <= 0.95).
4. HARPS leave-2006-out (14-spectrum) sensitivity scan for HD 189987 Ab.
"""
from __future__ import annotations

import json
import math
import sys
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.table import Table
from scipy.optimize import minimize

SCRIPT_DIR = Path(__file__).resolve().parent
CANDIDATE_ROOT = SCRIPT_DIR.parent
if (CANDIDATE_ROOT / "data" / "wave1").exists():
    ROOT = CANDIDATE_ROOT
    BUNDLE_MODE = False
else:
    ROOT = CANDIDATE_ROOT
    BUNDLE_MODE = True

sys.path.insert(0, str(SCRIPT_DIR))
import astrometric_orbit_engine as eng
import verify_hd17591_hd189987_full as vf

ARI_SYNC = "https://gaia.ari.uni-heidelberg.de/tap/sync"
G_AU_YR_MSUN = 4.0 * math.pi ** 2
BJD_J2017_5 = 2457936.125


def query_ari_cone(ra: float, dec: float, rad_deg: float = 0.0022) -> pd.DataFrame | None:
    adql = f"""
        SELECT source_id, ra, dec, parallax, pmra, pmdec, phot_g_mean_mag, bp_rp,
               ruwe, astrometric_params_solved, astrometric_excess_noise,
               ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, duplicated_source,
               radial_velocity, radial_velocity_error, rv_nb_transits, rv_renormalised_gof
        FROM gaiadr4.gaia_source
        WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {rad_deg:.6f}))
    """
    try:
        r = requests.post(
            ARI_SYNC,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
            timeout=15,
        )
        if r.status_code == 200 and len(r.text.splitlines()) >= 2:
            return pd.read_csv(StringIO(r.text))
    except Exception:
        pass
    return None


def pa_deg(dra_cosdec: float, ddec: float) -> float:
    return float(np.degrees(np.arctan2(dra_cosdec, ddec)) % 360.0)


def angle_diff_deg(a: float, b: float) -> float:
    return float(abs((a - b + 180.0) % 360.0 - 180.0))


def run_profile_scan(
    ed_obj, s_al, hg_obs, hg_err, t_e_ra, t_h_ra, t_e_de, t_h_de,
    rv_t, rv_vals, rv_errs, m1_msun, P_grid, e_cap,
):
    rows = []
    has_rv = rv_t is not None and rv_vals is not None and len(rv_t) > 0
    precomp = vf._precompute_lin5(ed_obj, ed_obj.w_al, s_al, hg_obs, hg_err) if has_rv else None
    e_starts = [0.05, 0.25, min(0.65, e_cap - 0.04)]
    if e_cap >= 0.85:
        e_starts.append(min(0.82, e_cap - 0.03))
    for P_yr in P_grid:
        P_d = float(P_yr * 365.25)
        if not has_rv:
            best = (1e18, None)
            for e0 in e_starts:
                for ph0 in (0.10, 0.45, 0.80):
                    r = minimize(
                        lambda x: vf.eval_astrometry_wls_only(
                            ed_obj, ed_obj.w_al, s_al, hg_obs, hg_err,
                            t_e_ra, t_h_ra, t_e_de, t_h_de, P_d, x[0], (x[1] % 1.0) * P_d,
                        )[0] if (0.0 <= x[0] <= e_cap) else 1e12,
                        [e0, ph0], method="Nelder-Mead", options={"maxiter": 160},
                    )
                    if r.fun < best[0]:
                        best = (float(r.fun), r.x)
            eb = float(best[1][0]); tpb = float((best[1][1] % 1.0) * P_d)
            ctot, cdr4, chg, crv, _, beta, _ = vf.eval_astrometry_wls_only(
                ed_obj, ed_obj.w_al, s_al, hg_obs, hg_err, t_e_ra, t_h_ra, t_e_de, t_h_de, P_d, eb, tpb,
            )
        else:
            def obj6(z):
                if not (0.0 <= z[0] <= e_cap):
                    return 1e12
                return vf.eval_given_abfg(
                    ed_obj, precomp, hg_err, t_e_ra, t_h_ra, t_e_de, t_h_de,
                    rv_t, rv_vals, rv_errs, P_d, z[0], (z[1] % 1.0) * P_d, z[2:6],
                )[0]

            best = (1e18, None)
            for e0 in e_starts:
                for ph0 in (0.10, 0.45, 0.80):
                    _, _, _, _, _, b0, _ = vf.eval_astrometry_wls_only(
                        ed_obj, ed_obj.w_al, s_al, hg_obs, hg_err, t_e_ra, t_h_ra, t_e_de, t_h_de, P_d, e0, ph0 * P_d,
                    )
                    z0 = np.array([e0, ph0, b0[5], b0[6], b0[7], b0[8]], dtype=float)
                    r = minimize(obj6, z0, method="Powell", options={"maxiter": 350, "ftol": 1e-3})
                    if r.fun < best[0]:
                        best = (float(r.fun), r.x)
            # Polish winning basin with Nelder-Mead
            r_nm = minimize(obj6, best[1], method="Nelder-Mead", options={"maxiter": 400})
            if r_nm.fun < best[0]:
                best = (float(r_nm.fun), r_nm.x)
            zb = best[1]
            eb = float(zb[0]); tpb = float((zb[1] % 1.0) * P_d)
            ctot, cdr4, chg, crv, _, beta, _ = vf.eval_given_abfg(
                ed_obj, precomp, hg_err, t_e_ra, t_h_ra, t_e_de, t_h_de,
                rv_t, rv_vals, rv_errs, P_d, eb, tpb, zb[2:6],
            )
        camp = eng.thiele_innes_to_campbell(float(beta[5]), float(beta[6]), float(beta[7]), float(beta[8]))
        dm = eng.solve_dark_companion_mass(m1_msun, camp["a0_mas"], float(beta[2]), float(P_yr))
        a_au = ((m1_msun + dm["m2_msun"]) * (P_yr ** 2)) ** (1.0 / 3.0)
        rows.append({
            "P_yr": float(P_yr), "chi2": float(ctot), "chi2_dr4": float(cdr4),
            "chi2_hgca": float(chg), "chi2_rv": float(crv),
            "e": eb, "inc_deg": float(camp["inc_deg"]), "M2_mjup": float(dm["m2_mjup"]), "a_au": float(a_au),
        })
    return rows


def main():
    if BUNDLE_MODE:
        xm_path = ROOT / "data" / "batch2_rv_hgca_crossmatch.json"
        xml_map = {
            467468196170006144: ROOT / "data" / "HD_17591_B" / "dr4_epoch_467468196170006144.xml",
            4219998165113880192: ROOT / "data" / "HD_189987_AB" / "dr4_epoch_4219998165113880192.xml",
        }
        harps_s = ROOT / "data" / "HD_189987_AB" / "HD189987_harps.csv"
        out_path = ROOT / "replay_out" / "deep_physics_hd17591_hd189987.json"
        enr_map = {}
    else:
        xm_path = ROOT / "data" / "wave1" / "batch2_rv_hgca_crossmatch.json"
        xml_map = {
            467468196170006144: ROOT / "data" / "wave1" / "datalink" / "dr4_epoch_467468196170006144.xml",
            4219998165113880192: ROOT / "data" / "wave1" / "datalink" / "dr4_epoch_4219998165113880192.xml",
        }
        harps_s = ROOT / "data" / "wave1" / "harps_batch2" / "HD189987_harps.csv"
        out_path = ROOT / "candidates" / "FORENSIC_BATCH2_AUDIT" / "deep_physics_hd17591_hd189987.json"
        enr = pd.read_parquet(ROOT / "data/wave1/dr4_50pc_accel_enriched.parquet")
        enr_map = {int(r["source_id"]): r.to_dict() for _, r in enr.iterrows()}

    xm = json.loads(xm_path.read_text(encoding="utf-8"))
    xm_by_sid = {int(r["source_id"]): r for r in xm}

    pairs = [
        ("HD 17591", 467468196170006144, 467468196173675264, '1.985" DR4 artifact/neighbor', [0.12, 0.60], 1.12, None, 1.985, None),
        ("HD 189987 A", 4219998165113880192, 4219998096394402816, 'HD 189987 B (5.13" WDS SKF 443)', [0.15, 0.25], 0.79, harps_s, 5.134, 176.0),
    ]
    out_summary: dict = {}

    for name, primary_id, comp_id, comp_label, test_masses_msun, m1_msun, harps_path, def_sep_as, def_pa in pairs:
        print(f"\n==================== {name} (DR4 {primary_id}) ====================")
        xml_path = xml_map[primary_id]
        tbl = Table.read(str(xml_path), format="votable")
        ed = eng.load_source_from_gaiasupdate(vf.normalize_dr4_votable(tbl), primary_id)
        tr_stats = vf.compute_transit_noise_stats(ed)
        tr = tr_stats["tr"]
        err_tr = tr_stats["err_tr"]

        X9 = np.column_stack([
            ed.sin_psi, ed.cos_psi, ed.f_plx,
            ed.t_yr * ed.sin_psi, ed.t_yr * ed.cos_psi,
            0.5 * (ed.t_yr ** 2) * ed.sin_psi, 0.5 * (ed.t_yr ** 2) * ed.cos_psi,
            (1.0 / 6.0) * (ed.t_yr ** 3) * ed.sin_psi, (1.0 / 6.0) * (ed.t_yr ** 3) * ed.cos_psi,
        ])
        b9, _, c9, _ = eng._solve_wls(X9, ed.w_al, ed.err_al)
        plx = float(b9[2])
        d_pc = 1000.0 / plx
        acc_ra, acc_dec, j_ra, j_dec = float(b9[5]), float(b9[6]), float(b9[7]), float(b9[8])
        acc_mag_mas = math.hypot(acc_ra, acc_dec)
        j_mag_mas = math.hypot(j_ra, j_dec)
        pa_acc = pa_deg(acc_ra, acc_dec)
        tau_aj = acc_mag_mas / max(j_mag_mas, 1e-9)

        sep_as, pa_comp = def_sep_as, def_pa
        if primary_id in enr_map and not BUNDLE_MODE:
            row = enr_map[primary_id]
            cone = query_ari_cone(float(row["ra"]), float(row["dec"]), rad_deg=0.0022)
            if cone is not None:
                for _, cr in cone.iterrows():
                    if int(cr["source_id"]) == comp_id:
                        dra_as = (float(cr["ra"]) - float(row["ra"])) * math.cos(math.radians(float(row["dec"]))) * 3600.0
                        ddec_as = (float(cr["dec"]) - float(row["dec"])) * 3600.0
                        sep_as = math.hypot(dra_as, ddec_as)
                        pa_comp = pa_deg(dra_as, ddec_as)

        r_proj_au = sep_as * d_pc
        vec_checks = []
        for m_c in test_masses_msun:
            a_max_au = G_AU_YR_MSUN * m_c / (r_proj_au ** 2)
            a_max_mas = a_max_au * plx
            omega = math.sqrt(G_AU_YR_MSUN * (m1_msun + m_c) / (r_proj_au ** 3))
            j_max_mas = a_max_mas * omega
            vec_checks.append({
                "m_comp_msun": m_c,
                "r_proj_au": float(r_proj_au),
                "a_frac_pct": float(100.0 * a_max_mas / acc_mag_mas),
                "j_frac_pct": float(100.0 * j_max_mas / j_mag_mas),
            })
        out_summary[f"{name}_vector_physics"] = {
            "d_pc": float(d_pc), "plx_mas": plx,
            "acc_ra_mas_yr2": acc_ra, "acc_dec_mas_yr2": acc_dec,
            "acc_mag_mas_yr2": float(acc_mag_mas), "pa_acc_deg": float(pa_acc),
            "jerk_mag_mas_yr3": float(j_mag_mas), "tau_a_over_j_yr": float(tau_aj),
            "neighbor_sep_as": float(sep_as), "neighbor_pa_deg": float(pa_comp) if pa_comp is not None else None,
            "pa_diff_deg": float(angle_diff_deg(pa_comp, pa_acc)) if pa_comp is not None else None,
            "neighbor_upper_bounds": vec_checks,
        }
        print(f"  DR4 9p: |a|={acc_mag_mas:.4f} mas/yr^2 (PA={pa_acc:.1f} deg), |a|/|j|={tau_aj:.2f} yr, checks={vec_checks}")

        kep0 = eng.fit_keplerian_orbit(ed, m1_msun=m1_msun, p_min_day=300.0, p_max_day=8000.0)
        jit_dr4 = max(0.03, float(kep0.get("jitter_al_mas", 0.05)))
        err_dr4 = np.hypot(ed.err_al, jit_dr4)

        hg = xm_by_sid[primary_id]["hits"]["HGCA"]
        hg_obs = np.array([float(hg["pmRAhg"]), float(hg["pmDEhg"]), float(hg["pmRAhip"]), float(hg["pmDEhip"])])
        hg_err = np.array([float(hg["e_pmRAhg"]), float(hg["e_pmDEhg"]), float(hg["e_pmRAhip"]), float(hg["e_pmDEhip"])])
        t_e_ra = (float(hg["EpochRAgaia"]) - 2017.5) * 365.25
        t_h_ra = (float(hg["EpochRAhip"]) - 2017.5) * 365.25
        t_e_de = (float(hg["EpochDEgaia"]) - 2017.5) * 365.25
        t_h_de = (float(hg["EpochDEhip"]) - 2017.5) * 365.25

        rv_t, rv_vals, rv_errs = None, None, None
        if harps_path and Path(harps_path).exists():
            hdf = pd.read_csv(harps_path)
            bjd = pd.to_numeric(hdf["BJD"], errors="coerce")
            rvd = pd.to_numeric(hdf["RVdrs"], errors="coerce")
            drv = pd.to_numeric(hdf["DRVmlcnzp"], errors="coerce")
            good = bjd.notna() & drv.notna() & ((rvd - rvd.median()).abs() < 1000.0)
            hdf_c = hdf.loc[good].copy()
            rv_t = pd.to_numeric(hdf_c["BJD"]).to_numpy() - BJD_J2017_5
            rv_vals = pd.to_numeric(hdf_c["DRVmlcnzp"]).to_numpy()
            rv_errs = np.full(len(rv_vals), 5.0)
            ty = (rv_t - rv_t.mean()) / 365.25
            sl_u, cov_u = np.polyfit(ty, rv_vals, 1, w=1.0 / rv_errs, cov="unscaled")
            print(f"  HARPS RVs: N={len(rv_vals)}, span={(rv_t.max()-rv_t.min())/365.25:.2f} yr, unscaled slope={sl_u[0]:+.2f} +/- {math.sqrt(cov_u[0,0]):.2f} m/s/yr")

        P_grid = np.geomspace(5.0, 300.0, 24)
        for e_cap in (0.50, 0.85):
            # CCD-level true 12p scan
            rows_ccd = run_profile_scan(
                ed, err_dr4, hg_obs, hg_err, t_e_ra, t_h_ra, t_e_de, t_h_de,
                rv_t, rv_vals, rv_errs, m1_msun, P_grid, e_cap,
            )
            cmin_c = min(r["chi2"] for r in rows_ccd)
            ok3_c = [r for r in rows_ccd if (r["chi2"] - cmin_c) <= 9.0]
            print(f"  [CCD 12p e<={e_cap:.2f}]: min_chi2={cmin_c:.2f} | 3sig P=[{min(r['P_yr'] for r in ok3_c):.1f}, {max(r['P_yr'] for r in ok3_c):.1f}] yr, M2=[{min(r['M2_mjup'] for r in ok3_c):.2f}, {max(r['M2_mjup'] for r in ok3_c):.2f}] MJ")
            out_summary[f"{name}_ecap_{e_cap}"] = rows_ccd

            # Transit-averaged calibrated true 12p scan
            rows_tr = run_profile_scan(
                tr, err_tr, hg_obs, hg_err, t_e_ra, t_h_ra, t_e_de, t_h_de,
                rv_t, rv_vals, rv_errs, m1_msun, P_grid, e_cap,
            )
            cmin_t = min(r["chi2"] for r in rows_tr)
            ok3_t = [r for r in rows_tr if (r["chi2"] - cmin_t) <= 9.0]
            bd_t = [r for r in rows_tr if r["M2_mjup"] >= 13.0]
            bd_msg = f"min dChi2(M2>=13)={min(r['chi2']-cmin_t for r in bd_t):.1f} ({math.sqrt(max(0, min(r['chi2']-cmin_t for r in bd_t))):.1f}sig)" if bd_t else "no M2>=13 in scan"
            print(f"  [TR-AVG 12p e<={e_cap:.2f}]: min_chi2={cmin_t:.2f} | 3sig P=[{min(r['P_yr'] for r in ok3_t):.1f}, {max(r['P_yr'] for r in ok3_t):.1f}] yr, M2=[{min(r['M2_mjup'] for r in ok3_t):.2f}, {max(r['M2_mjup'] for r in ok3_t):.2f}] MJ | {bd_msg}")
            out_summary[f"{name}_tr_ecap_{e_cap}"] = rows_tr

        # High-e extreme tail test (P = 300, 500 yr; e <= 0.95) at transit-averaged level
        tail_rows = run_profile_scan(
            tr, err_tr, hg_obs, hg_err, t_e_ra, t_h_ra, t_e_de, t_h_de,
            rv_t, rv_vals, rv_errs, m1_msun, np.array([300.0, 500.0]), 0.95,
        )
        cmin_tr50 = min(r["chi2"] for r in out_summary[f"{name}_tr_ecap_0.5"])
        for trw in tail_rows:
            trw["dchi2_vs_tr50"] = float(trw["chi2"] - cmin_tr50)
        print(f"  [Extreme tail e<=0.95 TR-AVG]: " + ", ".join(f"P={r['P_yr']:.0f}yr (e={r['e']:.2f}, M2={r['M2_mjup']:.2f} MJ, dChi2={r['dchi2_vs_tr50']:.2f})" for r in tail_rows))
        out_summary[f"{name}_tr_tail_e95"] = tail_rows

        # HARPS leave-2006-out (14 pts) transit-averaged scan for HD 189987 A
        if rv_t is not None:
            rows_tr14 = run_profile_scan(
                tr, err_tr, hg_obs, hg_err, t_e_ra, t_h_ra, t_e_de, t_h_de,
                rv_t[1:], rv_vals[1:], rv_errs[1:], m1_msun, P_grid, 0.50,
            )
            cmin_t14 = min(r["chi2"] for r in rows_tr14)
            bd_t14 = [r for r in rows_tr14 if r["M2_mjup"] >= 13.0]
            min_dc14 = min(r["chi2"] - cmin_t14 for r in bd_t14) if bd_t14 else float("nan")
            print(f"  [TR-AVG 14 HARPS (no 2006 pt) e<=0.50]: min_chi2={cmin_t14:.2f} | min dChi2(M2>=13)={min_dc14:.2f} (~{math.sqrt(max(0, min_dc14)):.2f}sig)")
            out_summary[f"{name}_tr_no2006_ecap_0.5"] = rows_tr14

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out_summary, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
