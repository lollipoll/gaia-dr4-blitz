"""Leave out successive groups of transits separated internally by at most one day."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import least_squares
from scipy.signal import find_peaks

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import wave1b_remediated_analysis as release


def fits(target):
    sid = target["source_id"]
    epoch = release.load_transits_direct(ROOT / "data/wave1b/datalink" /
                                         f"dr4_epoch_{sid}.xml", sid)
    blocks = np.split(np.arange(len(epoch["t_day"])), np.flatnonzero(np.diff(epoch["t_day"]) > 1) + 1)
    output = []
    for removed in blocks:
        keep = np.ones(len(epoch["t_day"]), dtype=bool)
        keep[removed] = False
        t = epoch["t_day"][keep]
        t = t - np.mean(t)
        c, s, sig = (epoch[key][keep] for key in ("cos_psi", "sin_psi", "err_al"))
        base = np.column_stack([c, s, t*c, t*s]) / sig[:, None]
        q, _ = np.linalg.qr(base)
        def project(a):
            return a - q @ (q.T @ a)
        y = project(epoch["w_al"][keep]/sig)
        pf = project(epoch["f_plx"][keep]/sig)
        def solve(theta):
            p, e, phase = theta
            ea = release.solve_kepler(2*np.pi*(t/p-phase), e)
            x, v = np.cos(ea)-e, np.sin(ea)*np.sqrt(1-e*e)
            cols = project(np.column_stack([c*x, s*x, c*v, s*v])/sig[:,None])
            design = np.column_stack([pf, cols])
            coeff = np.linalg.lstsq(design, y, rcond=None)[0]
            return y-design @ coeff, coeff
        periods = np.geomspace(40, 4500, 640)
        scores = np.array([np.linalg.norm(solve([p,0,0])[0])**2 for p in periods])
        minima = find_peaks(-scores)[0]
        starts = sorted(minima, key=lambda i: scores[i])[:4]
        best = min((least_squares(lambda v: solve(v)[0], [periods[i],0.25,phase],
                                  bounds=([40,0,-np.inf],[4500,0.94,np.inf]),
                                  x_scale="jac", max_nfev=400)
                    for i in starts for phase in (0,0.33,0.67)), key=lambda v: v.cost)
        assert best.success
        _, coeff = solve(best.x)
        p, e, _ = best.x
        a = np.linalg.norm(coeff[1:].reshape(2,2), ord=2)
        fm = (a/coeff[0])**3/(p/365.25)**2
        chi_single = np.linalg.lstsq(pf[:,None],y,rcond=None)[1].item()
        output.append(dict(n_removed=len(removed), first_day=epoch["t_day"][removed[0]],
                           period=p, ecc=e, plx=coeff[0], m2=release.solve_dark_mass(target["m1_msun"],fm),
                           delta_bic=chi_single-2*best.cost-7*np.log(len(t))))
    return output


if __name__ == "__main__":
    out = {str(t["source_id"]):fits(t) for t in release.TARGETS[:3]}
    (HERE / "visit_groups.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
