"""Compare the received packet with independent fits and the cached primary records."""
import csv
import hashlib
import json
import math
import re
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
AUDIT = HERE.parent
ROOT = HERE.parents[2]
PACKET = ROOT / "outreach/WAVE1B_COMPACT_REMNANTS_20261202"
sys.path.insert(0, str(AUDIT))
import flagship
import packet_checks
from astropy.io import fits

PDF = "336d4c5e8e891f8dde8516870b95235906ae942aff7c0623823c56276f5745f7"
ZIP = "b78cb6ba2de3047c2dce06cd074e41dee69262a74557ddfd5aed7984823c8b10"


def digest(blob):
    return hashlib.sha256(blob).hexdigest()


def check():
    ledger = (PACKET / "RESPONSE_TO_AUDIT.md").read_text().split("## Round-3 Independent")[0]
    artifact = {}
    for name, stated, size in re.findall(r"\| `([a-zA-Z0-9_.]+)`[^|]*\| `([a-f0-9]{64})` \| ([\d,]+) \|", ledger):
        b = (PACKET/name).read_bytes()
        assert (digest(b),len(b)) == (stated,int(size.replace(",","")))
        artifact[name] = dict(sha256=digest(b), byte_size=len(b))
    assert len(artifact) == 6 and artifact["paper.pdf"]["sha256"] == PDF and artifact["reproducibility_bundle.zip"]["sha256"] == ZIP

    rows = {Path(r["output_path"]).name:r for r in map(json.loads,(AUDIT/"source_receipts.jsonl").read_text().splitlines())}
    with ZipFile(PACKET / "reproducibility_bundle.zip") as z, TemporaryDirectory(dir=ROOT, prefix=".wave1b-science-") as tmp:
        tmp = Path(tmp)
        z.extractall(tmp)
        inputs = tmp/"data"
        ext = inputs/"external_checks"
        new_sources = sorted(file.name for file in ext.iterdir() if file.name in rows)
        assert len(new_sources) == 13
        for name in new_sources:
            blob = (ext/name).read_bytes()
            assert blob == (AUDIT/"sources"/name).read_bytes()
            assert rows[name]["sha256"] == digest(blob) and rows[name]["byte_size"] == len(blob)
        for name in ("paper.pdf","paper.tex","rnaas_draft.tex", *packet_checks.FIGURES, "social_hero_card.png"):
            assert (tmp/name).read_bytes() == (PACKET/name).read_bytes()
        for script in (tmp/"code").glob("*.py"):
            assert script.read_bytes() == (ROOT/"scripts"/script.name).read_bytes()
        for image in (tmp/"cutouts").iterdir():
            assert image.read_bytes() == (ROOT/"candidates/WAVE1B_ELITE/cutouts"/image.name).read_bytes()
        assert (tmp/"WAVE1B_DISCOVERY_DOSSIER.md").read_bytes() == (ROOT/"WAVE1B_DISCOVERY_DOSSIER.md").read_bytes()
        data = json.loads((inputs/"wave1b_remediated_results.json").read_text())
        targets = data["targets"]
        independent = json.loads((AUDIT/"visit_results.json").read_text())
        # Refit the joint models independently from the extracted data. The older
        # audit module normally writes its plot to its own directory.
        flagship.DATA, flagship.SOURCES, flagship.HERE = inputs,ext,tmp
        fresh = flagship.run()
        fresh_modes = {"none":fresh["unrounded_baseline"]["delta"]}
        for name in ("snowwhite","corv"):
            for terms in ("logg_only","diagonal_teff_logg"):
                fresh_modes[f"sdssv_{name}_{terms}"] = fresh[name][terms]["delta"]
        joint = targets[0]["joint_orbit_and_sed"]["unrounded_archive_photometry_check"]
        assert all(abs(delta-joint[key]["delta_chi2_luminous_minus_dark"]) < 0.0015 for key,delta in fresh_modes.items())
        official = {int(r["source_id"]):r for r in csv.DictReader((ext/"esa_nss_orbits.csv").open())}
        assert set(official) == {int(t["source_id"]) for t in targets}
        orbits = []
        for t in targets:
            sid = str(t["source_id"])
            cat = official[int(sid)]
            entry = dict(source_id=sid, refit_period=t["orbit"]["period_day"], catalogue_period=float(cat["period"]), catalogue_period_err=float(cat["period_error"]))
            if sid in independent:
                fit = independent[sid]
                assert abs(fit["full"]["period"]-entry["refit_period"]) < 0.01
                assert abs(fit["full"]["m2"]-t["orbit"]["m2_dark_msun"]) < 0.001
                entry["independent_period"] = fit["full"]["period"]
                entry["folds_favoring_orbit"] = sum(f["gain"] > 0 for f in fit["folds"])
            orbits.append(entry)
        for r in orbits[:3]:
            assert r["folds_favoring_orbit"] == 5 and abs(r["refit_period"]-r["catalogue_period"]) < r["catalogue_period_err"]
        fluxes = packet_checks.pair_fluxes(targets)
        for target in targets[:3]:
            sid = str(target["source_id"])
            vals = fluxes[sid]
            vals["comparison_extinction"] = vals.pop("adopted_extinction")
            vals["release_extinction"] = target["ms_pair_luminosity_exclusion"]["ag_adopted_mag"]
            independent_ratio = vals.get("zero_extinction_ratio",vals["direct_sequence_ratio"])
            assert abs(independent_ratio-vals["release_ratio"]) < 0.1
        source = json.loads((ext/"sdssv_pipelines.json").read_text())
        astra_source = source["astra"]["source"]
        assert (astra_source["sdss_id"],astra_source["gaia_dr3_source_id"],astra_source["n_boss_visits"]) == (80722127,3985781052856829440,1)
        assert sorted((d["coadd"],d["mjd"]) for d in source["boss"]) == [("daily",60678),("epoch",60678)]
        spectra = []
        for path in (inputs/"sdss_spec_2593_54175_0120.fits",ext/"sdssv_wd.fits"):
            with fits.open(path) as hdus:
                hdr = hdus[0].header
                spectra.append(dict(mjd=hdr["MJD"], exposures=hdr["NEXP_B1"] if hdr["MJD"]==54175 else hdr["NEXP"],
                                    exptime_s=hdr["EXPTIME"], sn_median_all=float(hdus[2].data["SN_MEDIAN_ALL"][0])))
        searches = {}
        for suffix in ("wd","m","k"):
            raw = json.loads((ext/f"sparcl_api_{suffix}.json").read_text())
            assert raw[0]["META"]["endpoint"]=="sparc/find"
            searches[suffix] = dict(sparcl_records=len(raw)-1, search=raw[0]["PARAMETERS"]["json_payload"]["search"])
            if suffix != "wd":
                assert json.loads((ext/f"valis_{suffix}.json").read_text()) == [] and len(raw)==1
                searches[suffix]["valis_rows"]=0
                ra, dec, _ = searches[suffix]["search"]
                sky_halfwidths = [(ra[2]-ra[1])*1800*math.cos(math.radians((dec[1]+dec[2])/2)),
                                  (dec[2]-dec[1])*1800]
                assert min(sky_halfwidths) > 6
                searches[suffix]["box_halfwidths_on_sky_arcsec"] = sky_halfwidths
        paper = (tmp/"paper.tex").read_text()
        abstract = paper.split(r"\begin{abstract}")[1].split(r"\end{abstract}")[0]
        return dict(artifact=artifact,new_source_receipts=new_sources,spectra=spectra,rv=fresh["RV"],
                    flag=fresh["legacy_catalogue"], independent_sed_dchi2=fresh_modes,
                    release_sed_corv_diagonal=joint["sdssv_corv_diagonal_teff_logg"]["delta_chi2_luminous_minus_dark"],
                    fits=orbits, equal_mass_pair_fluxes=fluxes, searches=searches, source_abstract_credits_crumpler="crumpler" in abstract.lower(),
                    meta_abstract_credits_crumpler="crumpler" in (PACKET/"meta_abstract.txt").read_text().lower(),
                    fixed_k_at_two=targets[2]["delta_chi2_fixed_mass"]["2.00"], flagship_cycles=targets[0]["cycles"])


if __name__ == "__main__":
    (HERE/"science_checks.json").write_text(json.dumps(check(), indent=2,allow_nan=False)+"\n")
