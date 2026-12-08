"""Test mass constraints, eccentricity bounds, actual controls, transit deletions and scan-angle harmonics."""
import sys
import json
import numpy as np
from scipy.optimize._numdiff import approx_derivative
from refit import Fit, ROOT, HERE, TARGETS, visits, poly, base_design, get_hg, get_rvs, starts

def model(hd,mode):
    sid,m1,plx,p,m=TARGETS[hd]
    v=visits(ROOT/f"data/wave1/datalink/dr4_epoch_{sid}.xml",sid)
    d=json.loads((HERE/f"HD{hd}_{mode}.json").read_text())
    return Fit(v,m1,plx,get_hg(hd),get_rvs(hd,mode),d["jitter_mas"],mode=="archive"),d

def curvature(v,sigma):
    # Cluster-wild null under straight proper motion + time-independent third scan harmonics.
    t,s,c=v[:3]; psi=np.arctan2(s,c)
    simple=np.column_stack((base_design(v),np.sin(3*psi),np.cos(3*psi)))
    curved=np.column_stack((simple,s*t*t,c*t*t,s*t**3,c*t**3))
    q0=np.linalg.qr(simple/sigma[:,None])[0];q1=np.linalg.qr(curved/sigma[:,None])[0]
    y=v[4]/sigma
    res=y-q0@(q0.T@y)
    groups,inds=np.unique(np.floor(t*365.25),return_inverse=True)
    rng=np.random.default_rng(20261202)
    observed=float(np.sum((q1.T@res)**2))
    simulated=res[:,None]*rng.choice([-1,1],(len(groups),3999))[inds]
    delta=np.sum((q1.T@simulated)**2,axis=0)-np.sum((q0.T@simulated)**2,axis=0)
    loo=[]
    for i in range(len(t)):
        good=np.arange(len(t))!=i
        sig=sigma[good]
        loo.append(sum(poly(v[:,good],1,sig)**2)-sum(poly(v[:,good],3,sig)**2))
    return dict(dchi2_add_curvature_after_scan3=observed,exceedances=int((delta>=observed).sum()),null_draws=len(delta),
        n_day_blocks=len(groups),dchi2_curvature_loo=[min(loo),max(loo)])

def constraints(hd):
    modes=["release","archive"]
    both={md:model(hd,md) for md in modes}
    sid,m1,plx,p,m=TARGETS[hd]
    pool=[z["z"][:6] for _,d in both.values() for z in [d["free"],*d["fixed"]]]
    rng=np.random.default_rng(hd+2)
    pool+= [s[:6] for s in starts(p,m,rng,12)]
    res={}
    for md,(fit,d) in both.items():
        z=np.array(d["free"]["z"])
        analytic=fit.evaluate(z,None)[:,1:]
        finite=approx_derivative(lambda x:fit.evaluate(x,None)[:,0],z)
        err=np.max(abs(analytic-finite)/(1+abs(analytic)))
        assert err<0.002,err
        res[md]={"derivative_error":err,"mass_tests":[]}
        for cap in [.50,.85,.95,.99]:
            following=[]
            for mass in ([3.85,4.5,5,13] if hd==45665 else [2.32,6,10,13,20] if hd==17591 else [5.84,10,13,15,20]):
                fixed=fit.solve(mass,pool+following[-2:],pmin=3 if hd==45665 else 5,pmax=300,ecap=cap,max_nfev=180)
                following.append(fixed["z"])
                res[md]["mass_tests"].append(dict(cap=cap,**fixed))
            pool+=following
        free_seeds=[d["free"]["z"]]+[r["z"]+[np.log(r["mass"])] for r in res[md]["mass_tests"]]
        res[md]["reference_by_cap"]={str(cap):fit.solve(None,free_seeds,pmin=3 if hd==45665 else 5,pmax=300,ecap=cap) for cap in [.50,.85,.95,.99]}
        (HERE/f"stress_{hd}.json").write_text(json.dumps(res,indent=2)+"\n")
    fit,d=both["archive"]
    res["curvature"]=curvature(fit.v,fit.sigma)
    (HERE/f"stress_{hd}.json").write_text(json.dumps(res,indent=2)+"\n")
    print(hd,res["curvature"],flush=True)
def controls():
    path=next((ROOT/"data/prerelease").glob("gaia-dr4-*/*.xml"))
    results={}
    for label,sid,m1,refp,refmass,lo,hi in [("Gaia-4 b",1457486023639239296,.644,571.3/365.25,11.8,.8,2.8),
            ("pre-release null",4181040337841125632,1.,2.5,6.,1,300)]:
        v=visits(path,sid)
        b=np.linalg.lstsq(base_design(v)/v[5,:,None],v[4]/v[5],rcond=None)[0]
        fit=Fit(v,m1,b[2],None,[],0)
        seeds=starts(refp,refmass,np.random.default_rng(24),32)
        seeds+= [[np.log(refp),.35,ph,1.4,no,om,np.log(refmass)] for ph,no,om in np.random.default_rng(25).uniform(-np.pi,np.pi,(18,3))]
        f=fit.solve(None,seeds,pmin=lo,pmax=hi,ecap=.90)
        results[label]=dict(id=str(sid),n=len(v[0]),parallax_mas=b[2],free=f,chi2_constant_pm=sum(poly(v,1,v[5])**2),curvature=curvature(v,v[5]))
    (HERE/"controls.json").write_text(json.dumps(results,indent=2)+"\n")
if __name__=="__main__":
    if sys.argv[1]=="controls": controls()
    else: constraints(int(sys.argv[1]))
