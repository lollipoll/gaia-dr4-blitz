"""Retrieve and validate bounded HEASARC VOTables for the three published targets."""
import hashlib
import io
import json
from datetime import datetime, timezone
from pathlib import Path
from xml.etree import ElementTree

import requests
from astropy.table import Table

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ENDPOINT = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"
SOURCES = json.loads((ROOT/"data/wave1b/wave1b_champions_skeptic_audit.json").read_text())["results"][:3]

def run():
    out = HERE/"heasarc"
    out.mkdir(exist_ok=True)
    filters = [f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{t['gaia']['ra']:.8f},{t['gaia']['dec']:.8f},0.01666667))" for t in SOURCES]
    tables = ["sdssdr7wd", "atnfpulsar","fermilpsc","rass2rxs","xmmmaster","chanmaster","nvss","first","xmmssc","csc"]
    summary = {}
    for table in tables:
        where = " OR ".join(filters)
        columns = "ra,dec"
        if table == "sdssdr7wd":
            columns = "*"
            where = "1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',159.8037955,17.6537110,0.00138889))"
        q = f"SELECT TOP 30 {columns} FROM {table} WHERE {where}"
        p = out/(table+".xml")
        if not p.exists():
            r = requests.get(ENDPOINT,params=dict(REQUEST="doQuery", LANG="ADQL", QUERY=q),timeout=40)
            r.raise_for_status()
            p.write_bytes(r.content)
            entry=dict(utc=datetime.now(timezone.utc).isoformat(),endpoint=ENDPOINT,query_summary=q,
                       output_path=str(p.relative_to(ROOT)),byte_size=len(r.content),
                       sha256=hashlib.sha256(r.content).hexdigest(),status="response_cached")
            with (ROOT/"data/provenance.jsonl").open("a") as f:
                print(json.dumps(entry), file=f)
        root=ElementTree.parse(p)
        statuses=[(i.get("value"), i.text or "") for i in root.findall(".//{*}INFO[@name='QUERY_STATUS']")]
        if not statuses or any(s!="OK" for s,_ in statuses):
            summary[table]=dict(status=statuses)
            continue
        rows=Table.read(io.BytesIO(p.read_bytes()),format="votable")
        summary[table]=dict(status=statuses,rows=len(rows))
    (out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")

if __name__=="__main__":
    run()
