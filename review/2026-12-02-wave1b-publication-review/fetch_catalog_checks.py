"""Cache the Gaia neighbour cones for the five Wave 1B candidates."""
import hashlib
import json
import time
from datetime import datetime, timezone
from pathlib import Path

import requests

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
targets = json.loads((ROOT/"data/wave1b/wave1b_champions_skeptic_audit.json").read_text())["results"][:5]
def capture(tag, endpoint, params, expected):
    path = HERE/(tag + ".txt")
    if path.exists():
        return
    resp = requests.get(endpoint, params=params, timeout=45)
    resp.raise_for_status()
    if (expected.lower() not in resp.text.lower() or "<html" in resp.text.lower()
            or "QUERY_STATUS=ERROR" in resp.text or 'value="ERROR"' in resp.text):
        raise ValueError(f"Invalid response for {tag} at {endpoint}: {resp.text[:250]}")
    path.write_bytes(resp.content)
    entry = dict(utc=datetime.now(timezone.utc).isoformat(), endpoint=endpoint, query_summary=params,
                 output_path=str(path.relative_to(ROOT)), byte_size=len(resp.content),
                 sha256=hashlib.sha256(resp.content).hexdigest(), status="ok")
    with (ROOT/"data/provenance.jsonl").open("a") as f:
        print(json.dumps(entry),file=f)

def bounded_query(tag,endpoints,params,expected):
    for i, endpoint in enumerate(endpoints):
        try:
            capture(tag,endpoint,params,expected)
            return
        except (requests.RequestException, ValueError) as e:
            print(f"{tag}: {e}",flush=True)
            if i+1==len(endpoints):
                raise
            time.sleep(2**i)

if __name__ == "__main__":
    cones = [f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r['gaia']['ra']:.8f},{r['gaia']['dec']:.8f},0.001666667))" for r in targets]
    q = "SELECT TOP 100 source_id,ra,dec,phot_g_mean_mag FROM gaiadr4.gaia_source WHERE " + " OR ".join(cones)
    mirrors=["https://gaia.ari.uni-heidelberg.de/tap/sync","https://gea.esac.esa.int/tap-server/tap/sync"]
    bounded_query("gaia_neighbours",mirrors,dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=q),"source_id")
