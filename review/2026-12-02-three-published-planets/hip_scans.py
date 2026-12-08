"""Check the effect of actual Hipparcos scans and finite Hipparcos/EDR3 observing windows."""
import json
import sys
import numpy as np
from refit import Fit, HERE, TARGETS, base_design
from stress import model
from refit import get_hg

class ScanFit(Fit):
    def __init__(self,original,hip,hg):
        self.__dict__.update(original.__dict__)
        v=self.v
        htime=hip[:,1]+1991.25-2017.5
        hv=np.array([htime,hip[:,3],hip[:,4],hip[:,2],hip[:,5],hip[:,6]])
        # Residuals are relative to a five-parameter catalog fit. Project those
        # five directions out again to retain only within-mission shape information.
        dh=base_design(hv)
        dh[:,3:5]=(htime+26.25)[:,None]*hv[1:3].T
        self.hw=1/hip[:,6]
        self.H=np.linalg.pinv(dh*self.hw[:,None])*self.hw
        self.hq=np.linalg.qr(dh*self.hw[:,None])[0]
        self.hip=hv
        self.gaia_early=v[0]+2017.5<2017.407
        gv=v[:,self.gaia_early]
        dg=base_design(gv)
        dg[:,3:5]=(gv[0]+1.5)[:,None]*gv[1:3].T
        gw=1/self.sigma[self.gaia_early]
        self.G=np.linalg.pinv(dg*gw[:,None])*gw
        self.ph=np.array([hg['EpochRAhip'],hg['EpochDEhip']])-1991.25
        self.pg=np.array([hg['EpochRAgaia'],hg['EpochDEgaia']])-2016.
        self.t=np.r_[v[0],htime,original.t[original.pos_end:]]
        self.pos_end=self.n+len(htime)
    def hg_rows(self,east,north):
        h=self.hip
        sl=slice(self.n,self.pos_end)
        wobble=h[1,:,None]*east[sl]+h[2,:,None]*north[sl]
        hp=self.H@wobble
        h_resid=wobble.copy()
        h_resid[:,0]-=h[4]
        h_resid*=self.hw[:,None]
        self.curve=h_resid-self.hq@(self.hq.T@h_resid)
        gp=self.G@((self.v[1,:,None]*east[:self.n]+self.v[2,:,None]*north[:self.n])[self.gaia_early])
        baseline=(gp[:2]+self.pg[:,None]*gp[3:5]-hp[:2]-self.ph[:,None]*hp[3:5])/self.base[:,None]
        return np.vstack((baseline,hp[3:5]))
    def evaluate(self,z,mass):
        base=super().evaluate(z,mass)
        return np.vstack([base,self.curve])

def run(hd):
    original,release=model(hd,"archive")
    hipid={45665:30729,17591:13394,189987:98723}[hd]
    raw=np.loadtxt(HERE/f"sources/H{hipid:06d}.d")
    hip=raw[raw[:,6]>0]
    fit=ScanFit(original,hip,get_hg(hd))
    low,high=(3,300) if hd==45665 else (5,300)
    prev=json.loads((HERE/f"stress_{hd}.json").read_text())
    masses=[3.85,4.5,5,13] if hd==45665 else [2.32,6,10,13,20] if hd==17591 else [5.84,10,13,15,20]
    out={"hip_id":hipid,"n_hip_total":len(raw),"n_hip_used":len(hip),"n_gaia_early_used":int(sum(fit.gaia_early)),"fits":[]}
    for cap in [.5,.85,.95]:
        saved=[r["z"] for md in ("release","archive") for r in prev[md]["mass_tests"] if r["cap"]==cap]
        rows=[]
        for mass in masses:
            row=fit.solve(mass,saved+[r["z"] for r in rows],low,high,cap,max_nfev=240)
            rows.append(row)
        seeds=[r["z"]+[np.log(r["mass"])] for r in rows]+[prev[md]["reference_by_cap"][str(cap)]["z"] for md in ("release","archive")]
        ref=fit.solve(None,seeds,low,high,cap)
        out["fits"].append(dict(e_cap=cap,free=ref,fixed=rows))
    (HERE/f"hipscans_{hd}.json").write_text(json.dumps(out,indent=2)+"\n")
    print(hd,[(s["e_cap"],round(s["free"]["mass"],2),[(r["mass"],round(r["chi2"]-s["free"]["chi2"],2)) for r in s["fixed"]]) for s in out["fits"]],flush=True)
if __name__=="__main__":run(int(sys.argv[1]))
