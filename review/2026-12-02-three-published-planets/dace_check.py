"""Replace overlapping HARPS reductions with DACE's standard CCF. Keep each epoch once."""
import json
import sys
import numpy as np
import pandas as pd
from hip_scans import ScanFit
from refit import HERE,get_hg,Fit,TARGETS
from stress import model

def run(hd):
    base,d=model(hd,"archive")
    raw=json.loads((HERE/f"sources/dace_{hd}_timeseries.json").read_text())
    cols={v["variableName"]:next((arr for k,arr in v.items() if k.endswith("Values")),[]) for v in raw["parameters"]}
    keys=["target_catname","instrument_name","rjd","rv","rv_err","drs_qc","source_product_file_ext"]
    frame=pd.DataFrame({k:cols[k] for k in keys})
    frame=frame[frame.source_product_file_ext.isin(["PUB","POSTDRS_A"])]
    assert frame.groupby(["rjd","instrument_name"]).size().max()==1
    keep=frame[frame.drs_qc]
    rv=[r for r in base.rvsets if r[0]=="Gaia RVS"]
    series=[]
    for name,group in keep.groupby("instrument_name"):
        t,y,err=group.rjd.to_numpy()+2400000,group.rv.to_numpy(),group.rv_err.to_numpy()
        floor=np.std(y,ddof=1) if np.ptp(t)<6 else 3 if name=="HARPS03" else 0
        rv.append((name,t,y,np.hypot(err,floor)))
        series.append(dict(instrument=name,n=len(y),min_bjd=min(t),max_bjd=max(t),jitter_ms=floor,median_err_ms=np.median(err)))
    hipid={45665:30729,17591:13394,189987:98723}[hd]
    hip=np.loadtxt(HERE/f"sources/H{hipid:06d}.d");hg=get_hg(hd)
    original=json.loads((HERE/f"hipscans_{hd}.json").read_text())
    fit=ScanFit(Fit(base.v,base.m1,base.plx,hg,rv,d["jitter_mas"],True),hip[hip[:,6]>0],hg)
    out=dict(dace=series,n_drs_flagged=int(sum(~frame.drs_qc)),fits=[])
    for group in original["fits"]:
        cap=group["e_cap"]
        prev=json.loads((HERE/f"stress_{hd}.json").read_text())
        seeds=[r["z"] for mode in ["release","archive"] for r in prev[mode]["mass_tests"] if r["cap"]==cap]
        seeds += [r["z"][:6] for r in group["fixed"]+[group["free"]]]
        lo=3 if hd==45665 else 5
        result=[fit.solve(r["mass"],seeds,lo,300,cap) for r in group["fixed"]]
        z=[r["z"]+[np.log(r["mass"])] for r in result]+[group["free"]["z"]]
        best=fit.solve(None,z,lo,300,cap)
        out["fits"].append(dict(e_cap=cap,free=best,fixed=result))
    (HERE/f"dace_check_{hd}.json").write_text(json.dumps(out,indent=2)+"\n")
if __name__=="__main__":run(int(sys.argv[1]))
