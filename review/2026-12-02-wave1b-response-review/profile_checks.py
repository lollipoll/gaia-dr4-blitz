"""Recalculate the parallax-profile crossings and test the flagship SED inputs."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq, least_squares, minimize_scalar

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import wave1b_remediated_analysis as release

DATA = ROOT / "data/wave1b"
SHIPPED = json.loads((DATA / "wave1b_remediated_results.json").read_text())


def catalogue_row(path, table):
    section = path.read_text().split("#Name: " + table + "\n", 1)[1].split("#Table", 1)[0]
    data = section[section.index("_r\trecno"):].splitlines()
    return dict(zip(data[0].split("\t"), (v.strip() for v in data[3].split("\t")), strict=True))


def audit(target):
    sid = target["source_id"]
    transit = release.load_transits_direct(DATA / "datalink" / f"dr4_epoch_{sid}.xml", sid)
    t = transit["t_day"]
    c, s = transit["cos_psi"], transit["sin_psi"]
    sig = transit["err_al"]
    q, _ = np.linalg.qr(np.column_stack([c, s, c*t, s*t]) / sig[:, None])

    def whiten(v):
        v = v / sig if v.ndim == 1 else v / sig[:, None]
        return v - q @ (q.T @ v)

    obs, pf = whiten(transit["w_al"]), whiten(transit["f_plx"])
    o = target["orbit"]
    start = [o["period_day"], o["ecc"], o["tp_day_rel_j2017p5"]]
    bounds = ([40, 0, -np.inf], [4500, 0.90, np.inf])

    def design(theta):
        period, ecc, tp = theta
        ea = release.solve_kepler(2*np.pi*(t-tp)/period, ecc)
        x, y = np.cos(ea)-ecc, np.sin(ea)*np.sqrt(1-ecc**2)
        return whiten(np.column_stack([c*x, s*x, c*y, s*y]))

    def profile(plx):
        y = obs - plx*pf

        def residual(theta):
            cols = design(theta)
            return y - cols @ np.linalg.lstsq(cols, y, rcond=None)[0]

        fit = least_squares(residual, start, bounds=bounds, x_scale="jac",
                            ftol=1e-12, xtol=1e-12, gtol=1e-12)
        assert fit.success
        ti = np.linalg.lstsq(design(fit.x), y, rcond=None)[0]
        a = np.linalg.norm(ti.reshape(2, 2), ord=2)
        fm = (a / plx)**3 / (fit.x[0] / 365.25)**2
        return float(2*fit.cost), release.solve_dark_mass(target["m1_msun"], fm)

    plx0 = o["plx_mas"]
    c0 = profile(plx0)[0]
    grid = target["parallax_profile"]
    def crossing(plx):
        return profile(plx)[0] - c0 - 4

    left = brentq(crossing, grid[0]["plx_mas"], plx0)
    right = brentq(crossing, plx0, grid[-1]["plx_mas"])
    # Include interior extrema. The M dwarf turns over near the high-parallax end.
    def mass(plx):
        return profile(plx)[1]
    bounds_mass = [mass(left), mass(right)]
    for sign in [1, -1]:
        extremum = minimize_scalar(lambda p: sign * mass(p), bounds=(left, right),
                                   method="bounded", options={"xatol": 1e-7})
        bounds_mass.append(mass(extremum.x))
    result = {"parallax_crossings_mas": [left, right], "mass_span_on_profile_msun":
              [min(bounds_mass), max(bounds_mass)]}
    if sid != 3985781052856829440:
        return result

    kepler = catalogue_row(HERE / "kepler_cfa.tsv", "J/MNRAS/486/2169/table3")
    gentile = catalogue_row(HERE / "gf_cfa.tsv", "J/MNRAS/508/3877/sdssspec")
    assert kepler["P-M-F"] == "2593-54175-0120" and kepler["Type"] == "DA"
    assert int(gentile["GaiaEDR3"]) == sid and gentile["specClass"] == "DA"
    fm = (o["a0_mas"]/plx0)**3/(o["period_day"]/365.25)**2
    result["primary_mass_sensitivity_fixed_orbit"] = {}
    for label, m1, error in [("Kepler_3D",float(kepler["Mass3D"]),float(kepler["e_Mass3D"])),
                             ("Gentile_Fusillo_EDR3",float(gentile["MassH"]),float(gentile["e_MassH"]))]:
        result["primary_mass_sensitivity_fixed_orbit"][label] = {
            "m1": m1, "m1_err": error, "m2_at_m1_minus_central_plus":
            [release.solve_dark_mass(m, fm) for m in (m1-error, m1, m1+error)]}
    sdss = pd.read_csv(HERE / "sdss_dr17_photo.csv", comment="#").iloc[0]
    ps = pd.read_csv(HERE / "ps1_dr2_flagship.csv").set_index("objID").loc[129181598039314990]
    wise = pd.read_csv(HERE / "catwise2020.csv").iloc[0]
    mag = np.r_[[sdss[b] for b in "ugriz"], [ps[b+"MeanPSFMag"] for b in "grizy"], wise.w1mpro]
    err = np.r_[[sdss["err_"+b] for b in "ugriz"], [ps[b+"MeanPSFMagErr"] for b in "grizy"], wise.w1sigmpro]
    result["largest_absolute_rounding_mag"] = float(max(abs(release.WD_MAG - mag)))
    result["largest_absolute_rounding_uncertainty_mag"] = float(max(abs(release.WD_ERR - err)))
    grid_da = release._hydrogen_grid(DATA / "external_checks")
    highmass = np.loadtxt(DATA / "external_checks/Table_Mass_1.30", skiprows=2, max_rows=59)
    sec = highmass[highmass[:, 0] == 4000][0]
    bands = np.array(release.WD_BAND_COLS)
    ti0 = [o["thiele_innes"][k] for k in ("A", "B", "F", "G")]
    kleinman = SHIPPED["wd_flagship_photometry_and_spectrum"]["kleinman2013_heasarc"]
    joint = {}
    for prior in ["none", "catalogue_logg_only"]:
        scores = {}
        for luminous in [False, True]:
            def residual(par):
                period, ecc, tp, *ti = par[:7]
                logg, teff = par[7:9]
                primary = grid_da([[logg, teff]])[0]
                m1 = primary[2]
                m2 = 1.30 if luminous else par[9]
                flux = 10**(-0.4*(sec[37]-primary[38])) if luminous else 0
                mags = primary[bands]
                if luminous:
                    mags = -2.5*np.log10(10**(-0.4*mags) + 10**(-0.4*sec[bands-1]))
                a = ((m1+m2)*(period/365.25)**2)**(1/3) * abs(m2/(m1+m2)-flux/(1+flux))
                plx = np.linalg.norm(np.reshape(ti,(2,2)),ord=2)/a
                r = np.r_[obs-pf*plx-design([period,ecc,tp]) @ ti,
                          (mags+5*np.log10(100/plx)-mag)/err]
                if prior == "catalogue_logg_only":
                    r = np.r_[r, (logg-kleinman["logg"])/kleinman["logg_err"]]
                return r

            p0 = [*start, *ti0, 7.6, 6250.]
            lo = [*bounds[0], *[-np.inf]*4, 7, 4000]
            hi = [*bounds[1], *[np.inf]*4, 9, 15000]
            if not luminous:
                p0.append(1.5)
                lo.append(0.4)
                hi.append(5)
            fit = least_squares(residual, p0, bounds=(lo,hi), x_scale="jac", ftol=1e-12)
            assert fit.success
            scores["massive_DA" if luminous else "free_dark"] = {
                "chi2": 2*fit.cost, "logg": fit.x[7], "teff": fit.x[8]}
        scores["delta_chi2"] = scores["massive_DA"]["chi2"] - scores["free_dark"]["chi2"]
        joint[prior] = scores
    result["joint_fits_unrounded_archive_photometry"] = joint
    return result


if __name__ == "__main__":
    out = {t["source_id"]: audit(t) for t in SHIPPED["targets"][:3]}
    (HERE / "profile_checks.json").write_text(json.dumps(out, indent=2) + "\n")
