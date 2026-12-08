"""Inspect the cited imaging sample and source IDs in the cached day-one catalogs."""
import json
from fetch import HERE,ROOT,SRC,VIZ,cache
import pandas as pd
from pathlib import Path

if __name__=="__main__":
    cache("meshkat.tsv",VIZ,{"-source":"J/AJ/154/245","-c":"96.8361004 -33.1140120","-c.rs":"20","-out":"**","-out.max":"60"})
    ids=[2892003932273326208,467468196170006144,4219998165113880192]
    entries={}
    for path in [ROOT/"data/caches/dr4_official_exoplanet_candidates.parquet",ROOT/"data/wave1/dr4_clean_single_star_accelerators.parquet",ROOT/"data/wave1/dr4_50pc_accel_enriched.parquet"]:
        df=pd.read_parquet(path)
        entries[path.name]={"rows":len(df),"target_ids":[str(i) for i in ids if i in df.source_id.values]}
    cache_file=json.loads((ROOT/"data/caches/day1_announced_source_ids.json").read_text())
    entries["day1"]={k:cache_file[k] for k in ["utc","n_papers","n_unique_source_ids","source_ids","source_errors"]}
    (HERE/"catalogs.json").write_text(json.dumps(entries,indent=2)+"\n")
