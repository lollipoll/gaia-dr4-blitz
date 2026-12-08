"""Compare assets to GitHub's published digests and exercise the packaged entry points."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
def main():
    releases=json.loads((HERE/"sources/github_releases.json").read_text())
    env={**os.environ, "PYTHONPATH":"", "PYTHONDONTWRITEBYTECODE":"1", "OPENBLAS_NUM_THREADS":"1",
         "OMP_NUM_THREADS":"1","MKL_NUM_THREADS":"1","MPLCONFIGDIR":str(ROOT/"logs/mplconfig")}
    env["PYTHONNOUSERSITE"]="1"
    for tag, folder in [("v-hd-45665-b-20261202","HD_45665_B_20261202"),("v-queen-wilma-and-shadow-20261202","QUEEN_WILMA_AND_WILMAS_SHADOW_20261202")]:
        release=next(r for r in releases if r["tag_name"]==tag)
        out=ROOT/"outreach"/folder
        asset_hashes={}
        for asset in release["assets"]:
            digest=hashlib.sha256((out/asset["name"]).read_bytes()).hexdigest()
            assert asset["digest"]=="sha256:"+digest
            asset_hashes[asset["name"]]=digest
        with TemporaryDirectory(dir=HERE) as staged:
            with ZipFile(out/"reproducibility_bundle.zip") as z: z.extractall(staged)
            proc=subprocess.run([sys.executable,"replay.py"],cwd=staged,env=env,capture_output=True,text=True)
        result=dict(tag=tag,url=release["html_url"],assets=asset_hashes,returncode=proc.returncode,stdout=proc.stdout,stderr=proc.stderr)
        (HERE/(folder+"_replay.json")).write_text(json.dumps(result,indent=2)+"\n")
        print(tag,proc.returncode,proc.stdout,proc.stderr[-350:],flush=True)
        if proc.returncode: raise SystemExit(proc.returncode)
if __name__ == "__main__": main()
