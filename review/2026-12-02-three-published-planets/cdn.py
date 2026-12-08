"""Targeted Gaia DR4 Parquet row-group reads from the ESA CDN; archive byte provenance."""
import io
import json
import time
import hashlib
from datetime import datetime, timezone
from pathlib import Path
import pandas as pd
import pyarrow.compute as pc
import pyarrow.parquet as pq
import requests
from fetch import HERE, ROOT, SRC, cache

CDN="https://cdn.gea.esac.esa.int/Gaia/gdr4/"
IDS=[2892003932273326208,467468196170006144,4219998165113880192]
def log(path,url,query):
    raw=path.read_bytes()
    entry=dict(utc=datetime.now(timezone.utc).isoformat(),endpoint=url,query_summary=query,
        output_path=str(path.relative_to(ROOT)),byte_size=len(raw),sha256=hashlib.sha256(raw).hexdigest())
    with (ROOT/"data/provenance.jsonl").open("a") as f: f.write(json.dumps(entry)+"\n")
class RangeFile(io.RawIOBase):
    def __init__(self,url,size):
        self.url,self.size,self.pos=url,size,0
    def readable(self): return True
    def seekable(self): return True
    def tell(self): return self.pos
    def seek(self,offset,whence=0):
        self.pos=(0,self.pos,self.size)[whence]+offset
        return self.pos
    def read(self,n=-1):
        a=self.pos;b=min(a+n if n>=0 else self.size,self.size)
        if b<=a: return b""
        assert b-a<16_000_000
        path=SRC/"ranges"/(self.url.split("/")[-1]+f".{a}-{b-1}")
        if not path.exists():
            for retry in range(3):
                try:
                    with requests.get(self.url,headers={"Range":f"bytes={a}-{b-1}","Accept-Encoding":"identity"},timeout=45,stream=True) as r:
                        r.raise_for_status()
                        assert r.status_code==206 and r.headers["Content-Range"]==f"bytes {a}-{b-1}/{self.size}"
                        raw=r.content
                    assert len(raw)==b-a
                    path.write_bytes(raw)
                    log(path,self.url,f"Gaia exact-source lookup byte range {a}-{b-1}")
                    break
                except requests.RequestException:
                    if retry==2: raise
                    time.sleep(2**retry)
        self.pos=b
        return path.read_bytes()
def read_table(name,folder,manifest,cols=None):
    (SRC/"ranges").mkdir(exist_ok=True)
    allrows=[]
    for sid in IDS:
        h=sid>>35
        region=format(h>>24,"X")+"".join(str((h>>(2*k))&3) for k in reversed(range(12)))
        for line in manifest.read_text().splitlines():
            path,sz=line.split()
            segments=path.split("region=")
            if len(segments)>1 and not region.startswith(segments[1].split("/")[0]): continue
            url=CDN+folder+"/"+path.removeprefix("./")
            pf=pq.ParquetFile(RangeFile(url,int(sz)))
            for i in range(pf.num_row_groups):
                grp=pf.metadata.row_group(i); st=grp.column(pf.schema.names.index("source_id")).statistics
                if st and not st.min<=sid<=st.max: continue
                mask=pc.equal(pf.read_row_group(i,columns=["source_id"],use_threads=False)["source_id"],sid)
                if not pc.any(mask).as_py(): continue
                fields=cols or pf.schema_arrow.names
                selected={k:pf.read_row_group(i,columns=[k],use_threads=False)[k].filter(mask).to_pylist() for k in fields}
                allrows.extend(dict(zip(fields,r)) for r in zip(*selected.values()))
        print(name,sid,len(allrows),flush=True)
    out=SRC/(name+".csv")
    pd.DataFrame(allrows,columns=cols).to_csv(out,index=False)
    log(out,CDN+folder+"/","Exact source_id IN "+str(IDS))
if __name__=="__main__":
    import sys
    if sys.argv[1]=="rvs":
        read_table("rvs","Spectroscopy/RvsEpochParametersSingle",HERE.parent/"2026-12-02-hd25311b-independent/sources/rvs_manifest.txt",
        ["source_id","obs_time_rv","radial_velocity","radial_velocity_error","rv_validity_flag","rv_assumed_sb2","outlier_status"])
