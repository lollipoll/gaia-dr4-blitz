"""Archive read-only catalog queries and releases used for the December 2 audit."""
from pathlib import Path
import hashlib
import json
import time
from datetime import datetime, timezone
import requests

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
IDS = "2892003932273326208,467468196170006144,4219998165113880192"
VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
SRC = HERE / "sources"
AIP = "https://gaia.aip.de/tap/sync"
ARI = "https://gaia.ari.uni-heidelberg.de/tap/sync"
ESA = "https://gea.esac.esa.int/tap-server/tap/sync"

def cache(name, url, params=None, query=None, headers=None):
    path = SRC / name
    if path.exists():
        return
    for attempt in range(2):
        try:
            resp = requests.get(url, params=params if query is None else dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query), headers=headers, timeout=32)
            resp.raise_for_status()
            raw = resp.content
            if name.endswith(".csv") and (raw.lstrip().startswith(b"<") or not raw.strip()):
                raise ValueError(resp.text[:450])
            if len(raw) > 3_000_000:
                raise ValueError("Oversize response")
            if name.endswith(".tsv") and (b"VizieR" not in raw or b"**ERROR" in raw or b"#INFO\tError=" in raw):
                raise ValueError(resp.text[-400:])
            path.write_bytes(raw)
            entry = dict(utc=datetime.now(timezone.utc).isoformat(), endpoint=resp.url, query_summary=query or str(params or name),
                         output_path=str(path.relative_to(ROOT)), byte_size=len(raw), sha256=hashlib.sha256(raw).hexdigest())
            with (ROOT / "data/provenance.jsonl").open("a") as f:
                f.write(json.dumps(entry)+"\n")
            print(name,len(raw),flush=True)
            return
        except (requests.RequestException, ValueError) as exc:
            print(name,str(exc)[:500],flush=True)
            if isinstance(exc, requests.ConnectionError) and "NameResolutionError" in str(exc):
                raise
            if attempt==0: time.sleep(1.5)

def main():
    import sys
    group = sys.argv[1]
    if group == "external":
        cache("github_releases.json", "https://api.github.com/repos/lollipoll/gaia-dr4-blitz/releases")
        cache("nasa.csv","https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
              {"query":"select hostname,pl_name,pl_orbper from pscomppars where hostname in ('HD 45665','HD 17591','HD 189987','HD 189987 A') or hip_name in ('HIP 30729','HIP 13394','HIP 98723')","format":"csv"})
        cache("simbad.csv","https://simbad.cfa.harvard.edu/simbad/sim-tap/sync",query="SELECT b.main_id,b.otype,b.ra,b.dec,i.id FROM basic AS b JOIN ident AS i ON b.oid=i.oidref WHERE i.id IN ('HD 45665','HD 17591','HD 189987','HIP 30729','HIP 13394','HIP 98723','HD 45665 b','HD 17591 b','HD 189987 Ab')")
    elif group == "spectra":
        for hd,ra,dec in [(45665,96.83610,-33.11401),(189987,300.771946,-6.288018),(17591,43.095053,63.409793)]:
            cache(f"eso_{hd}.csv","https://archive.eso.org/tap_obs/sync",query=f"SELECT TOP 500 target_name,instrument_name,t_min,t_max,obs_collection FROM ivoa.ObsCore WHERE 1=CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',{ra},{dec},0.008333)) AND dataproduct_type='spectrum' ORDER BY t_min")
    elif group == "gaia":
        for table in ("gaia_exoplanet_candidates","nss_two_body_orbit","nss_multiple_orbits","nss_non_linear_spectro","nss_acceleration_astro"):
            for ep in (AIP, ARI, ESA):
                fname=table+".csv"
                cache(fname,ep,query=f"SELECT TOP 10 * FROM gaiadr4.{table} WHERE source_id IN ({IDS})")
                if (SRC/fname).exists(): break
    elif group == "rvs":
        cache("rvs.csv",AIP,query=f"SELECT TOP 500 source_id,obs_time_rv,radial_velocity,radial_velocity_error,rv_validity_flag,rv_assumed_sb2,outlier_status FROM gaiadr4.rvs_epoch_parameters_single WHERE source_id IN ({IDS})")
if __name__ == "__main__": main()
