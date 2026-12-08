"""Evaluate competing physical orbits with the actual code and inputs in the GitHub zip files."""
import hashlib
import json
import sys
import ast
import math
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile
import numpy as np
from astropy.table import Table
from refit import HERE,ROOT,TARGETS,get_hg,get_rvs,TWOPI

def coefficients(row,m1,plx):
    p,e,m=row["P"],row["ecc"],row["mass"]/1047.3486
    phase,inc,node,peri=row["z"][2:6]
    a=m*(p/(m1+m))**(2/3)*plx
    sn,cn,ci,sw,cw=np.sin(node),np.cos(node),np.cos(inc),np.sin(peri),np.cos(peri)
    return a*np.array([cn*cw-sn*ci*sw,sn*cw+cn*ci*sw,-cn*sw-sn*ci*cw,-sn*sw+cn*ci*cw]),-phase/TWOPI*p*365.25

def main():
    o=ROOT/"outreach"
    out={}
    with TemporaryDirectory(dir=HERE) as work:
        root=Path(work)
        with ZipFile(next(o.glob("QUEEN*/reproducibility_bundle.zip"))) as bundle: bundle.extractall(root)
        sys.path.insert(0,str(root/"code"))
        import verify_hd17591_hd189987_full as vf
        for hd,folder in [(17591,"HD_17591_B"),(189987,"HD_189987_AB"),(45665,"HD_45665_B")]:
            sid,m1,plx,_,_=TARGETS[hd]
            if hd==45665:
                with ZipFile(next(o.glob("HD_45665*/reproducibility_bundle.zip"))) as bundle:
                    path=next(k for k in bundle.namelist() if k.endswith(".xml"))
                    bundle.extract(path,root)
                    filename="code/verify_hd45665_for_release.py"
                    tree=ast.parse(bundle.read(filename),filename)
                    # Isolate the published pure design function from the file's
                    # top-level plotting/writes and machine-specific import paths.
                    tree.body=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in ("solve_kepler_halley","build_joint_design")]
                    design=dict(np=np,math=math,T_HIP=np.linspace(-27.65*365.25,-24.29*365.25,40))
                    for key,ep in zip(["T_E_RA","T_H_RA","T_E_DE","T_H_DE"],[2016.1,1991.1,2016.3,1991.4]):
                        design[key]=(ep-2017.5)*365.25
                    exec(compile(tree,filename,"exec"),design)
                    vf.T_HIP=design["T_HIP"]
            path=next((root/"data"/folder).glob("*.xml"))
            ed=vf.eng.load_source_from_gaiasupdate(vf.normalize_dr4_votable(Table.read(path,format="votable")),sid)
            hg=get_hg(hd); keys=["pmRAhg","pmDEhg","pmRAhip","pmDEhip"]
            obs=np.array([float(hg[k]) for k in keys]);err=np.array([float(hg["e_"+k]) for k in keys])
            epochs=[(float(hg["Epoch"+k])-2017.5)*365.25 for k in ["RAgaia","RAhip","DEgaia","DEhip"]]
            if hd==45665:
                target=ed;sigma=np.hypot(ed.err_al,.071);reference=823.49
            else:
                st=vf.compute_transit_noise_stats(ed);target=st["tr"];sigma=st["err_tr"]
                rec=json.loads((path.parent/"record.json").read_text())
                reference=rec["verified_joint"]["transit_avg_12p"]["chi2_tot"]
            pre=vf._precompute_lin5(target,target.w_al,sigma,obs,err)
            rv=get_rvs(hd,"release")
            rvargs=(rv[0][1]-vf.BJD_J2017_5,rv[0][2],rv[0][3]) if rv else (None,None,None)
            tests=json.loads((HERE/f"stress_{hd}.json").read_text())["release"]["mass_tests"]
            cases=[]
            for r in tests:
                abfg,tp=coefficients(r,m1,plx)
                ans=vf.eval_given_abfg(target,pre,err,*epochs,*rvargs,r["P"]*365.25,r["ecc"],tp,abfg)
                if hd==45665:
                    full=design["build_joint_design"](target,r["P"]*365.25,r["ecc"],tp)
                    sig=np.r_[sigma,err]
                    reduced=(np.r_[target.w_al,obs]-full[:,5:]@abfg)/sig
                    linear=full[:,:5]/sig[:,None]
                    resid=reduced-linear@np.linalg.lstsq(linear,reduced,rcond=None)[0]
                    assert abs(resid@resid-ans[0])<1e-5
                a=vf.eng.thiele_innes_to_campbell(*abfg)["a0_mas"]
                actual=vf.eng.solve_dark_companion_mass(m1,a,float(ans[5][2]),r["P"])["m2_mjup"]
                cases.append(dict(mass=actual,target_mass=r["mass"],e_cap=r["cap"],P=r["P"],ecc=r["ecc"],
                    inc_deg=float(np.degrees(np.arccos(np.cos(r["z"][3])))),chi2=ans[0],delta=ans[0]-reference,
                    chi2_al=ans[1],chi2_hg=ans[2],chi2_rv=ans[3],abfg_mas=abfg.tolist(),tp_day=tp))
            out[hd]={"epoch_xml_sha256":hashlib.sha256(path.read_bytes()).hexdigest(),"reference_chi2":reference,"checks":cases}
    (HERE/"release_likelihood_check.json").write_text(json.dumps(out,indent=2)+"\n")
if __name__=="__main__": main()
