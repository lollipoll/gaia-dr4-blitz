"""Independent visit-level fits in physical elements, including fixed dark-companion masses.

Run with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1. The 'release' experiment uses
the published HGCA/RV approximations. 'archive' adds epoch RVs from the cached
catalogs and allows the two HGCA coordinates to covary. No discovery code imported.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.table import Table
from scipy.linalg import block_diag, solve_triangular
from scipy.optimize import brentq, least_squares

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
JD_REF=2451545.0 + 17.5*365.25
TWOPI=2*np.pi
MS_TO_AUYR=365.25*86400/149597870700
TARGETS={45665:(2892003932273326208,.96,22.601,5.5,3.8),
         17591:(467468196170006144,1.12,33.34,13.5,2.32),
         189987:(4219998165113880192,.79,25.675,20,5.85)}

def visits(path,sid):
    t=Table.read(path,format="votable")
    rows=[]
    for r in t[t["source_id"]==sid]:
        use=np.asarray(r["used_by_agis_al"].filled(False))
        if not use.any(): continue
        err=np.array(r["centroid_pos_error_al"][use],float)
        w=err**-2
        def avg(col): return np.average(col,weights=w)
        ang=np.deg2rad(r["scan_pos_angle"][use])
        yr=(2455197.5-JD_REF+(avg(r["obs_time_tcb"][use])+r["obs_time_bary_corr"])/(86400e9))/365.25
        rows.append([yr,avg(np.sin(ang)),avg(np.cos(ang)),r["parallax_factor_al"],avg(r["centroid_pos_al"][use]),1/np.sqrt(sum(w)),len(w),int(r["blended"]),int(r["multipeak"])])
    return np.array(sorted(rows)).T

def get_hg(hd):
    df=pd.read_csv(HERE/"sources/hgca.csv") if (HERE/"sources/hgca.csv").exists() else pd.DataFrame()
    hip={45665:30729,17591:13394,189987:98723}[hd]
    if "HIP" in df and (df["HIP"]==hip).any(): return df[df["HIP"]==hip].iloc[0]
    if hd==45665:
        return dict(pmRAhg=-14.165,pmDEhg=-67.943,pmRAhip=-14.512,pmDEhip=-69.309,e_pmRAhg=.020,e_pmDEhg=.023,e_pmRAhip=.611,e_pmDEhip=.753,EpochRAgaia=2016.1,EpochDEgaia=2016.3,EpochRAhip=1991.1,EpochDEhip=1991.4)
    rows=json.loads((ROOT/"data/wave1/batch2_rv_hgca_crossmatch.json").read_text())
    return next(r["hits"]["HGCA"] for r in rows if r["source_id"]==TARGETS[hd][0])

def get_rvs(hd,mode):
    rvsets=[]
    if hd==189987:
        df=pd.read_csv(ROOT/"data/wave1/harps_batch2/HD189987_harps.csv")
        good=abs(df.RVdrs-df.RVdrs.median())<1000
        rvsets.append(("HARPS",df.BJD[good].to_numpy(),df.DRVmlcnzp[good].to_numpy(),np.full(sum(good),5.)))
    if mode=="archive":
        path=HERE/"sources/harps_updated.csv"
        if path.exists():
            df=pd.read_csv(path)
            df=df[df.Target.str.strip()==f"HD{hd}"].copy()
            if len(df):
                df=df[abs(df.RVdrs-df.RVdrs.median())<1000].dropna(subset=["DRVmlcnzp","BJD","e_DRVmlcnzp"])
                if len(df):
                    rvsets=[]
                    for post,part in df.groupby(df.BJD>2457170):
                        # Frosty's 5-day series already scatters by 23 m/s. Calibrate
                        # its short-term floor from that series before the orbit fit.
                        floor=part.DRVmlcnzp.std() if hd==45665 else 3.
                        rvsets.append(("HARPS-post" if post else "HARPS-pre",part.BJD.to_numpy(),part.DRVmlcnzp.to_numpy(),np.hypot(part.e_DRVmlcnzp,floor)))
        path=HERE/"sources/rvs.csv"
        if path.exists():
            df=pd.read_csv(path)
            good=(df.source_id==TARGETS[hd][0]) & df.rv_validity_flag.astype(str).str.lower().isin(["true","1","t"]) & (df.outlier_status==0) & ~df.rv_assumed_sb2.astype(str).str.lower().isin(["true","1","t"]) & (df.radial_velocity_error>0)
            df=df[good].dropna(subset=["radial_velocity","obs_time_rv"])
            if len(df):
                rvsets.append(("Gaia RVS",2455197.5+df.obs_time_rv.to_numpy(),df.radial_velocity.to_numpy()*1000,df.radial_velocity_error.to_numpy()*1000))
    return rvsets

def base_design(v):
    t,s,c,pf=v[:4]
    return np.column_stack((s,c,pf,t*s,t*c))

def poly(v,degree,sigma,extra=()):
    D=base_design(v)
    for k in range(2,degree+1): D=np.column_stack((D,(v[0]**k)[:,None]*v[1:3].T))
    if len(extra): D=np.column_stack((D,*extra))
    b=np.linalg.lstsq(D/sigma[:,None],v[4]/sigma,rcond=None)[0]
    return (v[4]-D@b)/sigma

class Fit:
    def __init__(self,v,m1,plx,hg,rvsets,jitter,correlated=False):
        self.v,self.m1,self.plx=v,m1,plx
        self.sigma=np.hypot(v[5],jitter)
        D=base_design(v)
        n=self.n=len(v[0])
        self.rvsets=rvsets
        self.has_hg=hg is not None
        y=v[4].copy()
        t=list(v[0])
        covs=[]
        if hg is not None:
            keys=["pmRAhg","pmDEhg","pmRAhip","pmDEhip"]
            y=np.r_[y,[float(hg[k]) for k in keys]]
            errors=np.array([float(hg["e_"+k]) for k in keys])
            cov=np.diag(errors**2)
            if correlated:
                for j,k in [(0,"pmRApmDEhg"),(2,"pmRApmDEhip")]:
                    cov[j,j+1]=cov[j+1,j]=float(hg.get(k,0))*errors[j]*errors[j+1]
            covs.append(cov)
            eR,hR,eD,hD=[float(hg["Epoch"+k])-2017.5 for k in ["RAgaia","RAhip","DEgaia","DEhip"]]
            self.base=np.array([eR-hR,eD-hD])
            hip=np.linspace(-27.65,-24.29,40)
            self.hipw=(hip-hip.mean())/np.sum((hip-hip.mean())**2)
            t.extend([eR,hR,eD,hD,*hip])
            D=np.vstack([D,np.eye(5)[[3,4,3,4]]])
        self.pos_end=len(t)
        for label,jd,rv,err in rvsets:
            t.extend((jd-JD_REF)/365.25)
            covs.append(np.diag(err**2))
            D=np.pad(D,((0,len(rv)),(0,1)))
            D[-len(rv):,-1]=1
            y=np.r_[y,rv-np.average(rv,weights=err**-2)]
        self.t=np.array(t)
        self.w=1/self.sigma if not covs else None
        if covs:
            cov=block_diag(np.diag(self.sigma**2),*covs)
            self.whiten=np.linalg.inv(np.linalg.cholesky(cov))
        else:
            self.whiten=np.diag(self.w)
        self.y=self.whiten@y
        self.Q=np.linalg.qr(self.whiten@D)[0]

    def hg_rows(self,east,north):
        n=self.n
        sl=slice(n+4,self.pos_end)
        return np.vstack(((east[n]-east[n+1])/self.base[0],(north[n+2]-north[n+3])/self.base[1],self.hipw@east[sl],self.hipw@north[sl]))

    def evaluate(self,z,mass):
        # First column gives the model. Remaining columns give its analytic derivatives.
        lp,e,phase,inc,node,peri=z[:6]
        m=np.exp(z[6]) if mass is None else mass
        p=np.exp(lp)
        m2=m/1047.3486
        au=m2*(p/(self.m1+m2))**(2/3)
        nt=TWOPI*self.t/p
        M=(nt+phase+np.pi)%TWOPI-np.pi
        E=M+.85*e*np.sign(M)
        for _ in range(12):
            d=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
            E-=d
            if np.max(abs(d))<2e-13: break
        ce,se=np.cos(E),np.sin(E)
        h=np.sqrt(1-e*e)
        den=1-e*ce
        dE=np.column_stack((-nt,se,np.ones(len(E))))/den[:,None]
        X,Y=ce-e,h*se
        dX=-se[:,None]*dE
        dY=(h*ce)[:,None]*dE
        dX[:,1]-=1
        dY[:,1]-=e/h*se
        sn,cn,si,ci,sw,cw=np.sin(node),np.cos(node),np.sin(inc),np.cos(inc),np.sin(peri),np.cos(peri)
        U,V=cw*X-sw*Y,sw*X+cw*Y
        east,north=sn*U+cn*ci*V,cn*U-sn*ci*V
        du,dv=cw*dX-sw*dY,sw*dX+cw*dY
        def position(a,b,coord,other):
            mat=np.column_stack((coord,a*du+b*ci*dv,-b*si*V,other,-a*V+b*ci*U))
            mat[:,1]+=2/3*coord
            if mass is None: mat=np.column_stack((mat,coord*(1-2/3*m2/(self.m1+m2))))
            return au*self.plx*mat
        east=position(sn,cn,east,north)
        northmat=position(cn,-sn,north,-(sn*U+cn*ci*V))
        n=self.n
        pred=[self.v[1,:,None]*east[:n]+self.v[2,:,None]*northmat[:n]]
        if self.has_hg:
            pred.append(self.hg_rows(east,northmat))
        sl=slice(self.pos_end,None)
        if len(self.t[sl]):
            f=-sw*se+cw*h*ce
            fc=-sw*ce-cw*h*se
            fder=fc[:,None]*dE
            fder[:,1]-=cw*e/h*ce
            dd=(e*se)[:,None]*dE
            dd[:,1]-=ce
            vel=f/den
            velder=(fder-vel[:,None]*dd)/den[:,None]
            velder[:,0]-=vel/3
            mat=np.column_stack((si*vel,si*velder,ci*vel,np.zeros(len(vel)),si*(-cw*se-sw*h*ce)/den))
            if mass is None: mat=np.column_stack((mat,mat[:,0]*(1-2/3*m2/(self.m1+m2))))
            pred.append((TWOPI*au/(p*MS_TO_AUYR))*mat[sl])
        val=self.whiten@np.vstack(pred)
        val[:,0]-=self.y
        return val-self.Q@(self.Q.T@val)

    def solve(self,mass,starts,pmin=1.,pmax=300.,ecap=.95,max_nfev=220,inc_floor=None):
        bounds=([np.log(pmin),0.,-np.inf,-np.inf,-np.inf,-np.inf],[np.log(pmax),ecap,np.inf,np.inf,np.inf,np.inf])
        if inc_floor is not None:
            bounds[0][3],bounds[1][3]=inc_floor,np.pi-inc_floor
        if mass is None:
            bounds[0].append(np.log(.01))
            bounds[1].append(np.log(200.))
        best=None
        for s in starts:
            if inc_floor is not None:
                s=np.array(s).copy()
                s[3]%=TWOPI
                if s[3]>np.pi:
                    s[3]=TWOPI-s[3]
                    s[4:6]+=np.pi
            x=np.clip(s,np.array(bounds[0])+1e-8,np.array(bounds[1])-1e-8)
            last=None
            def calc(z):
                nonlocal last
                if last is None or not np.array_equal(last[0],z): last=(z.copy(),self.evaluate(z,mass))
                return last[1]
            sol=least_squares(lambda z:calc(z)[:,0],x,jac=lambda z:calc(z)[:,1:],bounds=bounds,max_nfev=max_nfev,ftol=2e-9,xtol=2e-10)
            if best is None or sol.cost<best.cost: best=sol
        return dict(chi2=float(2*best.cost),P=float(np.exp(best.x[0])),ecc=float(best.x[1]),mass=float(np.exp(best.x[6]) if mass is None else mass),
                    z=best.x.tolist(),parts=[float(sum(g*g)) for g in np.split(best.fun,[self.n,self.n+4] if self.has_hg else [self.n])])

def starts(p,m,rng,n):
    result=[]
    for j in range(n):
        p0=[p,p*.92,p*1.3,2*p,4*p,80,170,280][j%8]
        phase=rng.uniform(-np.pi,np.pi) if j%8<5 else rng.normal(0,.35)
        result.append([np.log(p0),rng.uniform(.05,.89),phase,rng.uniform(.05,3.1),rng.uniform(-np.pi,np.pi),rng.uniform(-np.pi,np.pi),np.log(m)])
    return result

def run(hd,mode):
    sid,m1,plx,p,m=TARGETS[hd]
    v=visits(ROOT/f"data/wave1/datalink/dr4_epoch_{sid}.xml",sid)
    jitter=brentq(lambda j: sum(poly(v,3,np.hypot(v[5],j))**2)-(len(v[0])-9),0,1)
    sigma=np.hypot(v[5],jitter)
    hg=get_hg(hd)
    rv=get_rvs(hd,mode)
    fit=Fit(v,m1,plx,hg,rv,jitter,mode=="archive")
    rng=np.random.default_rng(hd)
    seeds=starts(p,m,rng,32)
    free=fit.solve(None,seeds)
    fixed=[]
    for mass in [4,6,10,13,20,40,80]:
        seeds2=[free["z"][:6]]+[s[:6] for s in seeds[:24]]
        if fixed: seeds2.append(fixed[-1]["z"])
        row=fit.solve(mass,seeds2)
        fixed.append(row)
    free=fit.solve(None,[free["z"]]+[r["z"]+[np.log(r["mass"])] for r in fixed])
    no_hg=Fit(v,m1,plx,None,[],jitter)
    only=no_hg.solve(None,[free["z"]]+seeds[:16])
    polys=[sum(poly(v,d,sigma)**2) for d in [1,2,3]]
    psi=np.arctan2(v[1],v[2])
    scans=sum(poly(v,3,sigma,[np.sin(3*psi),np.cos(3*psi)])**2)
    out=dict(hd=hd,mode=mode,source_id=str(sid),n_visits=len(v[0]),n_ccd=int(sum(v[6])),baseline_yr=np.ptp(v[0]),jitter_mas=jitter,plx_for_scale=plx,
             any_blend=int(sum(v[7])),any_multipeak=int(sum(v[8])),
             rv=[dict(name=k,n=len(y),span_yr=np.ptp(j)/365.25,median_error_ms=np.median(err)) for k,j,y,err in rv],
             free=free,fixed=fixed,gaia_only=only,gaia_chi2_by_degree=polys,gaia_cubic_plus_scan3=scans)
    path=HERE/f"HD{hd}_{mode}.json"
    path.write_text(json.dumps(out,indent=2)+"\n")
    print(hd,mode,[(round(x["mass"],2),round(x["P"],2),round(x["chi2"]-free["chi2"],2)) for x in [free,*fixed]],flush=True)
if __name__=="__main__":
    args=argparse.ArgumentParser()
    args.add_argument("hd",type=int,choices=TARGETS)
    args.add_argument("mode",choices=["release","archive"])
    ns=args.parse_args()
    run(ns.hd,ns.mode)
