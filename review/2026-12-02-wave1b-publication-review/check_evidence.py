"""Offline, independent checks of the shipped Wave 1B interpretation.

Run with the project .venv. Uses the published CCD selection and transit weights,
but reads VOTables directly and shares no orbit-fitting code with the release.
"""
import hashlib
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
from astropy import constants as const
from astropy.io import fits
from astropy.table import Table
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import brentq, least_squares
from scipy.signal import find_peaks

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1] / "data" / "wave1b"
TARGETS = [
    ("3985781052856829440", 0.420, 0.040),
    ("3529448096281322368", 0.462, 0.045),
    ("1339962382546739072", 0.740, 0.060),
    ("3431656505612377856", 0.550, 0.080),
    ("2820326936759269760", 0.288, 0.035),
    ("2909342818326298112", 0.600, 0.060),
]
MAG = np.array([20.195,19.440,19.098,19.004,18.948,19.404,19.088,18.979,19.001,19.043,17.908])
ERR = np.array([.044,.012,.012,.013,.035,.007,.009,.012,.006,.025,.112])
BANDS = [*range(25,35),17]


def hydrogen_grid():
    grid = np.loadtxt(HERE / "Table_DA", skiprows=2).reshape(5,59,50)
    return RegularGridInterpolator((grid[:,0,1],grid[0,:,0]),grid)


def load_transits(sid):
    path = DATA / "datalink" / f"dr4_epoch_{sid}.xml"
    table = Table.read(path, format="votable")
    meta = json.loads(path.with_suffix(".xml.meta.json").read_text())
    assert hashlib.sha256(path.read_bytes()).hexdigest() == meta["sha256"]
    assert set(table["source_id"]) == {int(sid)}
    assert len(set(table["transit_id"])) == len(table)
    rows = []
    n_used = 0
    for tr in table:
        keep = tr["used_by_agis_al"].filled(False).astype(bool)
        y = tr["centroid_pos_al"].astype(float).filled(np.nan)[keep]
        err = tr["centroid_pos_error_al"].astype(float).filled(np.nan)[keep]
        angle = np.deg2rad(tr["scan_pos_angle"][keep])
        if not len(y):
            continue
        assert np.all(np.isfinite(y)) and np.all(np.isfinite(err) & (err > 0))
        n_used += len(y)
        weights = err**-2
        angle_mean = np.angle(np.average(np.exp(1j * angle), weights=weights))
        time = (np.average(tr["obs_time_tcb"][keep].astype(float), weights=weights)
                + float(tr["obs_time_bary_corr"])) / 8.64e13
        s = 1 / np.sqrt(weights.sum())
        if len(y) >= 3:
            s = max(s, np.std(y, ddof=1) / np.sqrt(len(y)))
        rows.append((time, angle_mean, tr["parallax_factor_al"], np.average(y, weights=weights), s))
    assert n_used == meta["n_obs"]
    return np.array(rows).T


def dark_mass(primary, fm):
    return brentq(lambda m: m**3 / (primary + m)**2 - fm, 0, 1000)


def orbit_check(sid, primary, primary_sigma):
    t, angle, pf, observed, sigma = load_transits(sid)
    t -= np.mean(t)
    sin, cos = np.sin(angle), np.cos(angle)
    # Work in whitened coordinates throughout. Project out position and motion.
    base = np.column_stack([cos, sin, t / 365.25 * cos, t / 365.25 * sin]) / sigma[:, None]
    Q, _ = np.linalg.qr(base)
    def project(v):
        return v - Q @ (Q.T @ v)
    data = project(observed / sigma)
    pvec = project(pf / sigma)
    harm = project(np.column_stack([f(n * angle) for n in [3, 5] for f in [np.sin, np.cos]]) / sigma[:, None])

    def orbit_columns(params):
        lp, ecc, phase = params
        anomaly = 2 * np.pi * (t / np.exp(lp) - phase)
        E = anomaly.copy()
        for _ in range(15):
            step = (E - ecc * np.sin(E) - anomaly) / (1 - ecc * np.cos(E))
            E -= step
            if np.max(abs(step)) < 1e-11:
                break
        x = np.cos(E) - ecc
        y = np.sin(E) * np.sqrt(1 - ecc**2)
        return project(np.column_stack([cos*x, sin*x, cos*y, sin*y]) / sigma[:, None])

    def solution(params, with_scan=False):
        cols = [pvec, orbit_columns(params)]
        if with_scan:
            cols.append(harm)
        design = np.column_stack(cols)
        coefficients = np.linalg.lstsq(design, data, rcond=None)[0]
        return coefficients, data - design @ coefficients

    bounds = ([np.log(40), 0, -np.inf], [np.log(4500), 0.94, np.inf])
    grid = np.geomspace(40, 4500, 640)
    cost = [np.linalg.norm(solution([np.log(p), 0, 0])[1])**2 for p in grid]
    mids = find_peaks(-np.array(cost))[0]
    starts = sorted(mids, key=lambda i: cost[i])[:4]
    res = min((least_squares(lambda v: solution(v)[1], [np.log(grid[i]), 0.25, phase],
                             bounds=bounds, max_nfev=400) for i in starts for phase in [0, 0.33, 0.67]),
              key=lambda r: r.cost)
    theta = res.x
    chi = 2 * res.cost
    coeff, _ = solution(theta)
    parallax, abfg = coeff[0], coeff[1:]
    semi = np.linalg.norm(abfg.reshape(2, 2), ord=2)
    period = np.exp(theta[0])
    fm = (semi / parallax)**3 / (period / 365.25)**2
    counterpart = dark_mass(primary, fm)
    ss = np.linalg.lstsq(pvec[:, None], data, rcond=None)[1].item()
    scan = np.column_stack([pvec, harm])
    chi_scan = np.linalg.lstsq(scan, data, rcond=None)[1].item()
    fit_scan = least_squares(lambda v: solution(v, True)[1], theta, bounds=bounds)
    fitted, _ = solution(fit_scan.x, True)
    a_scan = np.linalg.norm(fitted[1:5].reshape(2, 2), ord=2)
    fm_scan = (a_scan / fitted[0])**3 / (np.exp(fit_scan.x[0]) / 365.25)**2

    # At each exact M2, the orbit semimajor axis fixes the parallax by Kepler's
    # law. Refit all other orbital elements and penalize the primary as in the paper.
    def profile(mass):
        def residual(v):
            lp, _, _ = v[:3]
            coeff4, m1 = v[3:7], v[7]
            a = np.linalg.norm(coeff4.reshape(2, 2), ord=2)
            plx = a * (m1 + mass)**(2/3) / (mass * (np.exp(lp) / 365.25)**(2/3))
            return np.r_[data - orbit_columns(v[:3]) @ coeff4 - pvec * plx,
                         (m1 - primary) / primary_sigma]
        lo = [*bounds[0], *([-np.inf]*4), 0.05]
        hi = [*bounds[1], *([np.inf]*4), 2.0]
        r = least_squares(residual, [*theta, *abfg, primary], bounds=(lo, hi),
                          x_scale="jac", ftol=1e-11, max_nfev=800)
        assert r.success
        return float(2*r.cost - chi)
    n = len(t)
    result = dict(n_transits=n, cycles=np.ptp(t)/period, period=period, ecc=theta[1],
                parallax=parallax, a_mas=semi, primary=primary, f_m=fm, m2_dark=counterpart,
                chi2=chi, delta_bic_5p_minus_orbit=ss-chi-7*np.log(n),
                delta_bic_scan_only_minus_orbit=chi_scan-chi-3*np.log(n),
                m2_orbit_plus_scan=dark_mass(primary, fm_scan),
                period_orbit_plus_scan=np.exp(fit_scan.x[0]),
                delta_bic_orbit_minus_orbit_plus_scan=chi-2*fit_scan.cost-4*np.log(n),
                delta_chi2_fixed_mass={str(m):profile(m) for m in [1.30, 1.38, 2.0, 2.35, 2.76]})
    if sid == TARGETS[0][0]:
        # Compare with the same atmosphere grid and fit a common parallax for
        # the 75 transit centroids and 11 magnitudes. Gaia G3 approximates DR4 G.
        atm = hydrogen_grid()
        massive_grid = np.loadtxt(HERE / "Table_Mass_1.30", skiprows=2, max_rows=59)
        sec = massive_grid[massive_grid[:,0] == 4000][0]
        tests = {}
        for luminous in [False, True]:
            def joint(v, details=False):
                row = atm([[v[7],v[8]]])[0]
                m1 = row[2]
                if luminous:
                    m2 = 1.30
                    # The fixed-mass table omits the M/Msun column.
                    fG = 10**(-0.4*(sec[37]-row[38]))
                    mags = -2.5*np.log10(10**(-.4*row[BANDS])+10**(-.4*sec[np.array(BANDS)-1]))
                else:
                    m2 = v[9]
                    fG = 0
                    mags = row[BANDS]
                axis_au = ((m1+m2)*(np.exp(v[0])/365.25)**2)**(1/3)
                axis_au *= abs(m2/(m1+m2) - fG/(1+fG))
                plx = np.linalg.norm(v[3:7].reshape(2,2), ord=2)/axis_au
                phot = (mags+5*np.log10(100/plx)-MAG)/ERR
                astro = data-orbit_columns(v[:3])@v[3:7]-pvec*plx
                if details:
                    return dict(m1=m1,m2=m2,teff1=v[8],logg1=v[7],G_flux_ratio=fG,
                                plx=plx,chi2_phot=float(phot@phot),chi2_orbit=float(astro@astro),
                                chi2_total=float(phot@phot+astro@astro),
                                phot_model_minus_observed_sigma=phot.tolist())
                return np.r_[astro,phot]
            x = [*theta,*abfg,7.5,6200]
            lo = [*bounds[0],*([-np.inf]*4),7,4000]
            hi = [*bounds[1],*([np.inf]*4),9,15000]
            if not luminous:
                x.append(1.5)
                lo.append(.4)
                hi.append(5)
            r = least_squares(joint,x,bounds=(lo,hi),x_scale="jac",ftol=1e-11)
            assert r.success
            tests["1.30_Msun_4000K_DA" if luminous else "free_dark_secondary"] = joint(r.x,True)
        result["joint_orbit_and_SED"] = tests
    return result


def photometry_check(plx, fm):
    # Figure 2c inputs. Optical magnitudes are AB, and W1 is Vega in Table_DA.
    mag, err = MAG, ERR
    wave = 1e-6 * np.array([.3551,.4686,.6165,.7481,.8931,.481,.617,.752,.866,.962,3.35])
    nu = const.c.value / wave
    fnu = (2*np.pi*const.h.value*nu**3 / const.c.value**2
           / np.expm1(const.h.value*nu/(const.k_B.value*6442))
           * (.01583*const.R_sun.value/(148.46*const.pc.value))**2)
    res = -2.5*np.log10(fnu/3.631e-23) - mag
    res[-1] -= 2.699
    atm = hydrogen_grid()
    models = []
    for multiplicity in [1, 2]:
        def residual(v):
            row = atm([v])[0]
            bands = row[[*range(25,35),17]]
            return (bands + 5*np.log10(100/plx) - 2.5*np.log10(multiplicity) - mag)/err
        fit = least_squares(residual, [7.8,6300], bounds=([7,4000],[9,15000]))
        mass_each = atm([fit.x])[0,2]
        models.append(dict(identical_visible_DAs=multiplicity, logg=fit.x[0], teff=fit.x[1],
                           mass_per_visible_DA=mass_each, chi2=2*fit.cost, dof=9,
                           m2_dark=dark_mass(multiplicity*mass_each,fm)))
    return dict(blackbody_RMS_mags=np.sqrt(np.mean(res**2)), blackbody_chi2=np.sum((res/err)**2),
                blackbody_z_SDSS_residual=res[4], atmosphere_models_at_fixed_parallax=models,
                tauris_savonije_mass_at_717d=[(717.17/b)**(1/a)+c for a,b,c in
                                             [(4.5,120000,.120),(4.75,110000,.115),(5.,100000,.110)]])


def controls():
    def ids(df):
        return set(df.source_id.astype("int64"))
    harvest = pd.concat([pd.read_parquet(p) for p in (DATA/"raw").glob("exp_masses_*")])
    bh = pd.read_parquet(DATA/"dr4_official_bh_two_body_orbit.parquet")
    rv = pd.read_parquet(DATA/"dr4_pv_rv_combined_orbits.parquet")
    wide = pd.read_parquet(DATA/"wave1b_expanded_novel_dark_remnants.parquet")
    wd = pd.read_parquet(DATA/"wave1b_wd_dark_companions.parquet")
    earlier = pd.read_parquet(DATA/"wave1b_merged_candidates.parquet")
    confirmed = bh[bh.confidence_level == 1]
    raw_union = ids(harvest) | ids(earlier) | ids(wd)
    assert ids(wide) == ids(harvest) - ids(bh)
    grouped = {int(l): sorted(set(map(str, ids(group) & ids(harvest)))) for l, group in bh.groupby("confidence_level")}
    return dict(harvest_unique=len(ids(harvest)),bh_intersections_by_confidence=grouped,
                missing_level1_in_expanded=sorted(confirmed.loc[~confirmed.source_id.isin(ids(harvest)),
                                                                 "gaia_black_hole_name"]),
                missing_level1_after_earlier_lanes=sorted(confirmed.loc[~confirmed.source_id.isin(raw_union),
                                                                         "gaia_black_hole_name"]),
                outside_bh=len(ids(wide)),wd_rows=len(wd),wd_overlap=len(ids(wd)&ids(wide)),
                unique_union=len(ids(wd)|ids(wide)),gaia_ns1_in_harvest=6328149636482597888 in ids(harvest),
                five_targets_in_bh=sorted(map(str,ids(bh)&{int(s) for s,_,_ in TARGETS[:5]})),
                five_targets_in_rv_pv=sorted(map(str,ids(rv)&{int(s) for s,_,_ in TARGETS[:5]})))


def plot_comparison(orbits):
    os.environ.setdefault("MPLCONFIGDIR", str(HERE.parents[1]/"logs/mplconfig"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.25), layout="constrained")
    colors = ["#314e80", "#ab4b22", "#337b64"]
    labels = ["SDSS J103912+173913", "Gaia 3529448096281322368", "Gaia 1339962382546739072"]
    for (sid, _, _), name, color, marker in zip(TARGETS[:3], labels, colors, ["o","^","s"]):
        prof = orbits[sid]["delta_chi2_fixed_mass"]
        left.scatter([float(m) for m in prof], prof.values(), s=48, marker=marker,
                     color=color, edgecolors="white", linewidths=.5, label=name)
    left.axhline(4, ls=":", color=".4", lw=1)
    left.set(xlabel="Fixed dark companion mass (solar masses)", ylabel="Increase in χ² from best fit",
             title="Transit astrometry with primary-mass prior", ylim=(-.65,19))
    left.legend(fontsize=8,frameon=False)
    joint = orbits[TARGETS[0][0]]["joint_orbit_and_SED"]
    pos = np.arange(len(MAG))
    labels = ["Free dark companion", "1.30-solar-mass white dwarf at 4,000 K"]
    for (model, label, color, shift) in zip(joint.values(), labels, colors, [-.13,.13]):
        right.scatter(pos+shift,model["phot_model_minus_observed_sigma"],color=color,label=label)
    right.axhspan(-1,1,color=".94",zorder=0)
    right.axhline(0,lw=.8,color=".4")
    right.set_xticks(pos,["u","g","r","i","z","g","r","i","z","y","W1"])
    right.set(xlabel="SDSS (first 5) · Pan-STARRS (next 5) · CatWISE (W1)",
              ylabel="Model minus observed magnitude (σ)", title="Flagship photometry in joint orbit fits",
              ylim=(-3.5,3.6))
    right.legend(fontsize=8,frameon=False,loc="lower left")
    fig.savefig(HERE/"companion_tests.png",dpi=160)
    plt.close(fig)


def main():
    orbits = {sid:orbit_check(sid,m,s) for sid,m,s in TARGETS}
    wd = orbits[TARGETS[0][0]]
    phot = photometry_check(wd["parallax"],wd["f_m"])
    with fits.open(DATA/"sdss_spec_2593_54175_0120.fits") as f:
        row=f["SPECOBJ"].data[0]
        spectrum = dict(subclass=row["SUBCLASS"], sn_median=float(row["SN_MEDIAN_ALL"]),
                        plate=int(row["PLATE"]), mjd=int(row["MJD"]), fiber=int(row["FIBERID"]))
    output = dict(orbits=orbits,photometry=phot,spectrum=spectrum,selection=controls())
    (HERE/"results.json").write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")
    plot_comparison(orbits)


if __name__ == "__main__":
    main()
