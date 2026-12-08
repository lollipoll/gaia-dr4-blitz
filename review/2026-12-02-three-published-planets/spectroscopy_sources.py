"""Inspect the public DACE client endpoint and query observation indexes."""
import sys
import json
from fetch import cache,SRC,VIZ

if sys.argv[1]=="client":
    cache("dace-package.json","https://pypi.org/pypi/dace-query/3.0.1/json")
    whl=next(r for r in json.loads((SRC/"dace-package.json").read_text())["urls"] if r["filename"].endswith(".whl"))
    cache("dace-client.whl",whl["url"])
elif sys.argv[1]=="eso":
    cache("eso_harps_named.csv","https://archive.eso.org/tap_obs/sync",query="SELECT TOP 1000 target, instrument, mjd_obs, dp_id FROM dbo.raw WHERE target IN ('HD45665','HD 45665','HD17591','HD 17591','HD189987','HD 189987','HIP30729','HIP13394','HIP98723') AND dp_cat='SCIENCE'")
elif sys.argv[1]=="dace":
    for hd in [45665,189987,17591]:
        cache(f"dace_{hd}_timeseries.json",f"https://spectroscopy-webapp-pg.obsuksprd2.unige.ch/target/HD{hd}/timeseries/radial-velocities",{"limit":"1000","filters":json.dumps({"is_latest_drs":{"is":True}}),"sort":"{}"},headers={"Accept":"application/json"})
