"""Adversarial HD 189987 tests at successively less face-on geometries."""
import json
import numpy as np
from refit import HERE, get_hg, Fit, TARGETS, get_rvs
from hip_scans import ScanFit
from stress import model

def main():
    hd=189987
    original,data=model(hd,"archive")
    hip=np.loadtxt(HERE/"sources/H098723.d")
    hg=get_hg(hd)
    ref=json.loads((HERE/"hipscans_189987.json").read_text())["fits"][1]
    states=json.loads((HERE/"stress_189987.json").read_text())
    seeds=[r["z"][:6] for group in ["archive","release"] for r in states[group]["mass_tests"] if r["cap"]==.85]
    seeds.extend(r["z"][:6] for r in ref["fixed"]+[ref["free"]])
    rows={}
    for mode in ["all","without_2006"]:
        rv=get_rvs(hd,"archive")
        if mode=="without_2006":
            name,t,y,s=rv[0]
            use=t>2454000
            assert sum(~use)==1
            rv[0]=(name,t[use],y[use],s[use])
        fit=ScanFit(Fit(original.v,original.m1,original.plx,hg,rv,data["jitter_mas"],True),hip[hip[:,6]>0],hg)
        rows[mode]=[]
        for deg in [0,5,10,20]:
            series=[fit.solve(m,seeds,5,300,.85,inc_floor=np.radians(deg)) for m in [5.84,13,15,20]]
            best=fit.solve(None,[r["z"]+[np.log(r["mass"])] for r in series]+[ref["free"]["z"]],5,300,.85,inc_floor=np.radians(deg))
            rows[mode].append(dict(min_inclination_deg=deg,free=best,fixed=series))
    (HERE/"shadow_orientation.json").write_text(json.dumps(rows,indent=2)+"\n")
if __name__=="__main__":main()
