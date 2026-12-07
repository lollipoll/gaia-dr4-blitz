"""Test the published example with SDSS-V. Use each reduction of the visit separately."""
import csv
import json
from pathlib import Path
import sys

from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import brentq, least_squares

from predict_visits import bin_transits, design


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA = ROOT / "data/wave1b"
SOURCES = HERE / "sources"
sys.path.insert(0, str(ROOT / "scripts"))
from wave1b_remediated_analysis import _load_unrounded_wd_photometry


def run():
    sid = 3985781052856829440
    records = json.loads((DATA/"wave1b_remediated_results.json").read_text())["targets"]
    orbit = records[0]["orbit"]
    data = bin_transits(Table.read(DATA/f"datalink/dr4_epoch_{sid}.xml"))
    ext = DATA/"external_checks"
    grid = np.loadtxt(ext/"Table_DA",skiprows=2).reshape(5,59,50)
    atm = RegularGridInterpolator((grid[:,0,1],grid[0,:,0]),grid)
    massive = np.loadtxt(ext/"Table_Mass_1.30", skiprows=2,max_rows=59)
    secondary = massive[massive[:,0]==4000][0]
    bands = np.r_[25:35,17]
    mags, errors = _load_unrounded_wd_photometry(ext)
    obs, sigma = data[:,3], data[:,4]
    base = design(data)/sigma[:,None]
    q, _ = np.linalg.qr(base[:,:4])
    data_proj = obs/sigma-q@(q.T@(obs/sigma))
    par_proj = base[:,4]-q@(q.T@base[:,4])

    def joint(which, pipeline, terms):
        def residual(v, details=False):
            p,e,phase = v[:3]
            coeff = v[3:7]
            logg,teff = v[7:9]
            model = atm([[logg,teff]])[0]
            m1 = model[2]
            if which=="cool":
                m2 = 1.30
                flux = 10**(-0.4*(secondary[37]-model[38]))
                phot = -2.5*np.log10(10**(-0.4*model[bands])+10**(-0.4*secondary[bands-1]))
            else:
                m2,flux,phot = v[9],0.,model[bands]
            axis = ((m1+m2)*(p/365.25)**2)**(1/3)*abs(m2/(m1+m2)-flux/(1+flux))
            par = np.linalg.norm(coeff.reshape(2,2),ord=2)/axis
            pred = (design(data,(p,e,phase))[:,5:]/sigma[:,None])@coeff
            ast = data_proj - (pred-q@(q.T@pred)) - par_proj*par
            sed = (phot+5*np.log10(100/par)-mags)/errors
            extra = []
            if "g" in terms:
                extra.append((logg-pipeline["logg"])/pipeline["e_logg"])
            if "t" in terms:
                extra.append((teff-pipeline["teff"])/pipeline["e_teff"])
            if details:
                return dict(plx=par,m1=m1,m2=m2,teff=teff,logg=logg,
                            chi2_ast=ast@ast,chi2_sed=sed@sed,chi2_prior=np.dot(extra,extra))
            return np.r_[ast,sed,extra]
        start = [orbit["period_day"],orbit["ecc"],orbit["tp_day_rel_j2017p5"]/orbit["period_day"],
                 *[orbit["thiele_innes"][k] for k in "ABFG"],7.6,6200.]
        lower = [400,0,-2,*[-np.inf]*4,7,4000]
        upper = [1000,0.96,2,*[np.inf]*4,9,12000]
        if which=="dark":
            start.append(1.55)
            lower.append(0.4)
            upper.append(5)
        fit = least_squares(residual,start,bounds=(lower,upper),x_scale="jac",ftol=1e-12)
        assert fit.success
        return dict(chi2=2*fit.cost,**residual(fit.x,True))

    def solution(entry,terms):
        dark=joint("dark",entry,terms)
        cool=joint("cool",entry,terms)
        return dict(dark=dark,cool=cool,delta=cool["chi2"]-dark["chi2"])

    out = {"unrounded_baseline":solution({}, "")}
    for name in ("snowwhite","corv"):
        entry = json.loads((SOURCES/f"sdssv_{name}.json").read_text())
        m = float(atm([[entry["logg"],entry["teff"]]])[0,2])
        fm=(orbit["a0_mas"]/orbit["plx_mas"])**3/(orbit["period_day"]/365.25)**2
        out[name]=dict(primary_msun=m, conditional_secondary_msun=brentq(lambda x:x**3/(m+x)**2-fm,0,10),
                       logg_only=solution(entry,"g"), diagonal_teff_logg=solution(entry,"gt"))

    paths = [DATA/"sdss_spec_2593_54175_0120.fits", SOURCES/"sdssv_wd.fits"]
    epochs=[]
    fig, axes=plt.subplots(2,1,figsize=(8.0,5.1),sharex=True,layout="constrained")
    for ax, path in zip(axes,paths,strict=True):
        with fits.open(path) as hdus:
            # Both archives supply TAI seconds of observation in the primary header.
            epochs.append(Time(hdus[0].header["TAI"]/86400,format="mjd",scale="tai").tcb)
            spectrum = hdus[1].data
            wave = 10.**spectrum["loglam"].astype(float)
            mask = (spectrum["ivar"]>0) & (wave>6420) & (wave<6700)
            ax.plot(wave[mask],spectrum["flux"][mask],color="0.76",lw=0.7,label="Per pixel")
            # Weighted nonoverlapping wavelength bins for display only.
            index=np.digitize(wave,np.arange(6420,6704,4))
            xx,yy,ee=[],[],[]
            for group in np.unique(index[mask]):
                sub=mask&(index==group)
                w=spectrum["ivar"][sub]
                xx.append(np.average(wave[sub],weights=w))
                yy.append(np.average(spectrum["flux"][sub],weights=w))
                ee.append(w.sum()**-0.5)
            ax.errorbar(xx,yy,yerr=ee,fmt="o",ms=2.3,lw=0.7,label="4 Å bins")
            ax.axvline(6564.61,ls="--",lw=1,color="#a23d32",label="Vacuum Hα")
            ax.set_title(f"SDSS {'DR17' if path==paths[0] else 'DR20 / BOSS'}    MJD {hdus[0].header['MJD']}",loc="left",fontsize=11)
    axes[0].legend(ncol=3,fontsize=8)
    axes[1].set_xlabel("Vacuum wavelength (Å)")
    fig.supylabel("Flux density ($10^{-17}$ erg s$^{-1}$ cm$^{-2}$ Å$^{-1}$)",fontsize=10)
    fig.savefig(HERE/"flagship_spectra.png",dpi=150)
    plt.close(fig)

    def velocity(time):
        days = (time-Time(2017.5,format="jyear",scale="tcb")).to_value("day")-orbit["tp_day_rel_j2017p5"]
        mean = 2*np.pi*(days/orbit["period_day"] % 1)
        e = orbit["ecc"]
        E = brentq(lambda x:x-e*np.sin(x)-mean,-1,2*np.pi+1)
        nu=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2))
        w=np.deg2rad(orbit["omega_deg"])
        return orbit["k1_pred_kms"]*(np.cos(nu+w)+e*np.cos(w))
    # Sky-position astrometry leaves the ascending node ambiguous.
    corv = json.loads((SOURCES/"sdssv_corv.json").read_text())
    section=(ext/"kepler_cfa.tsv").read_text().split("#Name: J/MNRAS/486/2169/table3\n")[1]
    lines=section[section.index("_r\trecno"):].splitlines()
    row=dict(zip(lines[0].split("\t"),lines[3].split("\t"),strict=True))
    assert row["P-M-F"].strip()=="2593-54175-0120"
    out["RV"]=dict(days=(epochs[1]-epochs[0]).to_value("day"),
                   predicted_abs_delta=abs(velocity(epochs[1])-velocity(epochs[0])),
                   measured_delta=corv["v_rad"]-float(row["RV"]),
                   err_delta=np.hypot(corv["e_v_rad"],float(row["e_RV"])))
    with (SOURCES/"MWM_WD_eSDSS_DA_df.csv").open() as handle:
        legacy, = csv.DictReader(line for line in handle if not line.startswith("#"))
    assert int(legacy["gaia_dr3_source_id"]) == sid
    assert (legacy["plate"],legacy["mjd"],legacy["fiber"]) == ("2593","54175","120")
    out["RV"]["corv_to_corv_delta"] = corv["v_rad"] - float(legacy["rv_corv_coadd"])
    out["RV"]["corv_to_corv_error"] = np.hypot(corv["e_v_rad"],float(legacy["e_rv_corv_coadd_full"]))
    out["RV"]["utc_visits"] = [epoch.utc.isot for epoch in epochs]
    out["legacy_catalogue"] = {name: float(legacy[name])
                               for name in ("ruwe","binary_flag","eta","gaia_g_ext_med")}
    return out


if __name__ == "__main__":
    (HERE/"flagship_results.json").write_text(json.dumps(run(),indent=2,allow_nan=False)+"\n")
