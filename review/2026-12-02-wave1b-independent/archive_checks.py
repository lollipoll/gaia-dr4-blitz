"""Cache targeted read-only catalogue checks, including any service error receipts."""
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path

import requests


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SOURCES = {
    "wd": (159.804039, 17.653766),
    "m": (191.931446, -12.124912),
    "k": (259.510239, 36.521124),
}


def fetch(name, url, params, summary, headers=None, search=None):
    path = HERE / "sources" / name
    if path.exists():
        return
    try:
        response = requests.request("POST" if search else "GET", url, params=params,
                                    json=search, headers=headers, timeout=45)
    except requests.RequestException as exc:
        print(name, str(exc), flush=True)
        return
    path.parent.mkdir(exist_ok=True)
    path.write_bytes(response.content)
    record = dict(utc=datetime.now(timezone.utc).isoformat(), endpoint=response.url,
                  query_summary=summary, output_path=str(path.relative_to(ROOT)),
                  byte_size=path.stat().st_size, sha256=sha256(response.content).hexdigest(),
                  http_status=response.status_code)
    with (ROOT / "data/provenance.jsonl").open("a") as log:
        log.write(json.dumps(record) + "\n")
    print(name, response.status_code, len(response.content), flush=True)


if __name__ == "__main__":
    fetch("warwick_J1039.html", "https://cygnus.astro.warwick.ac.uk/phsdaj/WhiteDwarfs/J1039/index.html",
          {}, "Swan et al. DESI DR1 white dwarf catalogue index for RA 10h39m")
    fetch("mamajek.txt", "https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt",
          {}, "Author's empirical dwarf sequence to cross-check G-band flux estimates")
    for label, (ra, dec) in SOURCES.items():
        fetch(f"valis_{label}.json", "https://api.sdss.org/valis/query/cone",
              dict(ra=ra, dec=dec, radius=0.00167, units="degree", release="DR20"),
              f"SDSS-V DR20 6-arcsec spectroscopic cone for {label}")
    sql = ("select top 25 plate,mjd,fiberid,ra,dec,class,subclass,z,zerr,snMedian "
           "from SpecObjAll where " + " or ".join(
               f"(ra between {ra-0.002} and {ra+0.002} and dec between {dec-0.002} and {dec+0.002})"
               for ra, dec in SOURCES.values()))
    fetch("sdss17.csv", "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch",
          dict(cmd=sql, format="csv"), sql)
    cones = " OR ".join(f"q3c_radial_query(target_ra,target_dec,{ra},{dec},0.00167)"
                        for ra, dec in SOURCES.values())
    desi = ("SELECT targetid,target_ra,target_dec,survey,program,healpix,spectype,subtype,"
            "z,zerr,zwarn,coadd_numexp FROM desi_dr1.zpix WHERE " + cones + " LIMIT 30")
    fetch("desi_dr1.csv", "https://datalab.noirlab.edu/query/query",
          dict(sql=desi, ofmt="csv"), desi)
    fetch("valis_schema.json", "https://api.sdss.org/valis/openapi.json", {},
          "SDSS Valis public API schema to locate the observing records for SDSS ID 80722127")
    for label, route in [("pipelines", "pipelines"), ("boss", "pipe/boss"),
                         ("snowwhite", "astra/snow_white"), ("ids", "ids"),
                         ("corv", "astra/corv"), ("bossnet", "astra/boss_net")]:
        fetch(f"sdssv_{label}.json", f"https://api.sdss.org/valis/target/{route}/80722127",
              dict(release="DR20"), f"DR20 {label} for SDSS ID 80722127")
    products = json.loads((HERE / "sources/sdssv_pipelines.json").read_text())
    for name, location in [("sdssv_wd.fits", products["boss"][0]["location"]),
                           ("snowwhite_wd.fits", next(x["location"] for x in products["astra"]["products"]
                                                      if x["product"] == "astraStarSnowWhite"))]:
        fetch(name, "https://dr20.sdss.org/sas/" + location, {},
              f"DR20 flagship MJD 60678 public {name} product")
    # Use the public anonymous query client identity documented by Astro Data Lab.
    fetch("desi_dr1_anon.csv", "https://datalab.noirlab.edu/query/query",
          dict(sql=desi, ofmt="csv"), desi, {"X-DL-AuthToken":"anonymous.0.0.anon_access"})
    fetch("crumpler.tsv", "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
          {"-source": "J/ApJ/989/24", "-c": "159.804039 +17.653766", "-c.rs": "6",
           "-out.max": "25", "-out.all": "1"}, "Crumpler et al. legacy/SDSS-V WD spectra, flagship 6 arcsec")
    fetch("crumpler_cds.tsv", "https://vizier.cds.unistra.fr/viz-bin/asu-tsv",
          {"-source": "J/ApJ/989/24", "-c": "159.804039 +17.653766", "-c.rs": "6",
           "-out.max": "25", "-out.all": "1"}, "CDS mirror, Crumpler et al., flagship 6 arcsec")
    for table in ("MWM_WD_eSDSS_DA_df", "MWM_WD_SDSSV_DA_df"):
        sql_wd = f"select top 5 * from {table} where gaia_dr3_source_id = 3985781052856829440"
        fetch(table+".csv", "https://skyserver.sdss.org/dr19/SkyServerWS/SearchTools/SqlSearch",
              dict(cmd=sql_wd,format="csv"), sql_wd)
    for label,(ra,dec) in SOURCES.items():
        constraints = [["ra",ra-0.0025,ra+0.0025],["dec",dec-0.002,dec+0.002]]
        fetch(f"sparcl_api_{label}.json", "https://astrosparcl.datalab.noirlab.edu/api/find/",
              dict(limit=20), "SPARCL public lookup "+json.dumps(constraints),
              search=dict(outfields=["ra","dec","specid"],search=constraints))
    ids = "3985781052856829440,3529448096281322368,1339962382546739072,3431656505612377856,2820326936759269760,2909342818326298112"
    orbit_query = ("SELECT source_id,period,period_error,eccentricity FROM "
                   f"gaiadr4.nss_two_body_orbit WHERE source_id IN ({ids})")
    for mirror in ("https://gea.esac.esa.int/tap-server/tap/sync",
                   "https://gaia.ari.uni-heidelberg.de/tap/sync", "https://gaia.aip.de/tap/sync"):
        filename = "gaia_orbits_" + mirror.split("/")[2] + ".csv"
        fetch(filename, mirror, dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=orbit_query),orbit_query)
        path = HERE / "sources" / filename
        if path.exists() and "3985781052856829440" in path.read_text() and "period_error" in path.read_text().splitlines()[0]:
            break
