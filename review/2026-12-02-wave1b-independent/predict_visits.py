"""Search periods on training data alone and predict excluded Gaia visit groups."""
import json
from pathlib import Path

from astropy.table import Table
import numpy as np
from scipy.optimize import least_squares, brentq
from scipy.signal import find_peaks


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def bin_transits(table):
    rows = []
    for tr in table:
        keep = np.asarray(tr["used_by_agis_al"].filled(False), bool)
        if not keep.any():
            continue
        def c(key):
            return np.asarray(tr[key][keep], float)
        weights = c("centroid_pos_error_al") ** -2
        y = c("centroid_pos_al")
        pa = np.radians(c("scan_pos_angle"))
        mean = lambda x: np.average(x, weights=weights)
        err = weights.sum() ** -0.5
        if len(y) >= 3:
            err = max(err, y.std(ddof=1)/np.sqrt(len(y)))
        rows.append([(mean(c("obs_time_tcb"))+tr["obs_time_bary_corr"])/8.64e13-2739.375,
                     np.arctan2(mean(np.sin(pa)), mean(np.cos(pa))),
                     tr["parallax_factor_al"], mean(y), err])
    return np.array(sorted(rows))


def design(data, elements=None):
    t, pa, par, _, _ = data.T
    sn, cs = np.sin(pa), np.cos(pa)
    cols = [sn, cs, sn*t/365.25, cs*t/365.25, par]
    if elements is not None:
        period, e, phase = elements
        mean = (2*np.pi*(t/period-phase) + np.pi) % (2*np.pi) - np.pi
        anomaly = mean + 0.85*e*np.sign(np.sin(mean))
        for _ in range(15):
            step = (anomaly-e*np.sin(anomaly)-mean)/(1-e*np.cos(anomaly))
            anomaly -= step
            if np.max(np.abs(step)) < 2e-13:
                break
        x, y = np.cos(anomaly)-e, np.sin(anomaly)*np.sqrt(1-e*e)
        cols.extend([cs*x, sn*x, cs*y, sn*y])
    return np.column_stack(cols)


def linear(data, theta=None):
    y, error = data[:,3], data[:,4]
    a = design(data, theta)/error[:,None]
    coeff = np.linalg.lstsq(a, y/error, rcond=None)[0]
    return coeff, y/error-a@coeff


def fit(data):
    # Include endpoints so long-period benchmarks and nulls do not lose a grid edge.
    periods = np.geomspace(40, 6000, 520)
    costs = [np.sum(linear(data, [p,0,0])[1]**2) for p in periods]
    peaks = np.r_[0,find_peaks(-np.array(costs))[0],len(costs)-1]
    starts = sorted(peaks, key=lambda i: costs[i])[:5]
    fits = [least_squares(lambda v: linear(data,v)[1], [periods[i],e,phase],
                          bounds=([40,0,-np.inf], [6000,0.97,np.inf]), x_scale="jac",
                          max_nfev=320)
            for i in starts for e,phase in [(0.2,0), (0.62,0.33),(0.72,0.68)]]
    best = min((f for f in fits if f.success), key=lambda f:f.cost)
    return best.x,linear(data,best.x)[0]


def score(train, test, mass):
    theta, coeff = fit(train)
    c5 = linear(train)[0]
    y,err = test[:,3],test[:,4]
    chi5 = np.sum(((y-design(test)@c5)/err)**2)
    chik = np.sum(((y-design(test,theta)@coeff)/err)**2)
    axis = np.linalg.norm(coeff[5:].reshape(2,2),ord=2)
    fm = (axis/coeff[4])**3 / (theta[0]/365.25)**2
    m2 = brentq(lambda m:m**3/(m+mass)**2-fm,0,max(10,10*fm+10)) if fm>0 else None
    return dict(n_train=len(train), n_test=len(test), period=theta[0], ecc=theta[1],
                plx=coeff[4], m2=m2, chi2_single=chi5, chi2_orbit=chik, gain=chi5-chik)


def audit(table, mass, crossval):
    data = bin_transits(table)
    groups = np.cumsum(np.r_[0,np.diff(data[:,0])>1.0])
    full = score(data,data,mass)
    out = dict(full=full, n_groups=int(groups.max()+1), delta_bic=full["gain"]-7*np.log(len(data)))
    if crossval:
        folds = [score(data[groups%5!=i],data[groups%5==i],mass) for i in range(5)]
        out.update(folds=folds, heldout_gain=sum(f["gain"] for f in folds))
    return out


if __name__ == "__main__":
    results = {}
    for sid,mass in [(3985781052856829440,0.42),(3529448096281322368,0.462),
                     (1339962382546739072,0.740),(2909342818326298112,0.6)]:
        xml = ROOT / f"data/wave1b/datalink/dr4_epoch_{sid}.xml"
        tab = Table.read(xml)
        assert set(tab["source_id"]) == {sid}
        results[str(sid)] = audit(tab,mass,True)
    prerelease = Table.read(next((ROOT/"data/prerelease").rglob("*RAW.xml")))
    for sid,mass in [(4318465066420528000,0.76),(4181040337841125632,1.0)]:
        results[str(sid)] = audit(prerelease[prerelease["source_id"]==sid],mass,False)
    (HERE/"visit_results.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
