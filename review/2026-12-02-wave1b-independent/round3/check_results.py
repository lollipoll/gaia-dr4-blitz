"""Rebuild the complete shipped science JSON using only files in the signed ZIP."""
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
ZIP = ROOT / "outreach/WAVE1B_COMPACT_REMNANTS_20261202/reproducibility_bundle.zip"


def check():
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1", ARROW_NUM_THREADS="1",
               MPLCONFIGDIR=str(ROOT/"logs/mplconfig"))
    # Importing replay installs the network block; the analysis gets explicit bundle paths.
    run = """
import replay
import sys
sys.argv = ["wave1b_remediated_analysis", "--data-dir", "data", "--out-json", "recomputed.json"]
replay.w1b.main()
"""
    with ZipFile(ZIP) as z, TemporaryDirectory(dir=ROOT, prefix=".wave1b-compare-") as folder:
        work = Path(folder)
        z.extractall(work)
        cmd = subprocess.run([sys.executable, "-c", run], cwd=work, env=env, text=True, capture_output=True, check=True)
        (HERE / "analysis.log").write_text(cmd.stdout + cmd.stderr)
        new = json.loads((work/"recomputed.json").read_bytes())
        ref = json.loads(z.read("data/wave1b_remediated_results.json"))
        new.pop("utc")
        ref.pop("utc")
        assert new == ref
        canonical = json.dumps(new,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
        return dict(equal_after_excluding=["utc"], compared_sections=sorted(new), targets=len(new["targets"]),
                    common_canonical_sha256=hashlib.sha256(canonical).hexdigest())


if __name__ == "__main__":
    (HERE/"full_results_comparison.json").write_text(json.dumps(check(),indent=2)+"\n")
