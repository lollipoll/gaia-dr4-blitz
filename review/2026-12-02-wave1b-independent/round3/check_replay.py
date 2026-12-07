"""Run the two documented commands and rehashed failure controls in fresh extractions."""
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
PACKET = ROOT / "outreach/WAVE1B_COMPACT_REMNANTS_20261202"
SCIENCE = "data/wave1b_remediated_results.json"
FIGURES = {
    "main_figure.png": "wave1b_main_3systems.png",
    "fig2_wd_sed_and_dilution.png": "wave1b_wd_sed_and_dilution.png",
    "fig3_adversarial_audit.png": "wave1b_adversarial_audit.png",
}
CONTROLS = {
    "bootstrap_median": ("bootstrap_300", "m2_p50", "Bootstrap m2_p50 mismatch"),
    "loto_max": ("loto", "m2_max", "LOTO m2_max mismatch"),
    "loto_null": ("loto", None, "Missing shipped LOTO record"),
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def run(case):
    env = dict(os.environ, MPLCONFIGDIR=str(ROOT / "logs/mplconfig"), PYTHONDONTWRITEBYTECODE="1",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               ARROW_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
    with TemporaryDirectory(dir=ROOT, prefix=".wave1b-replay-") as temp, ZipFile(PACKET / "reproducibility_bundle.zip") as z:
        work = Path(temp)
        manifest = json.loads(z.read("SHA256_MANIFEST.json"))
        assert len(z.namelist()) == len(set(z.namelist())) == 78
        assert set(manifest) == set(z.namelist()) - {"SHA256_MANIFEST.json"}
        assert all(sha(z.read(k)) == v for k,v in manifest.items())
        assert all(not Path(name).is_absolute() and ".." not in Path(name).parts for name in z.namelist())
        z.extractall(work)
        if case in CONTROLS:
            section, field, error = CONTROLS[case]
            ref = json.loads((work / SCIENCE).read_text())
            target = next(t for t in ref["targets"] if int(t["source_id"]) == 3985781052856829440)
            if field is None:
                target[section] = None
            else:
                target[section][field] = 99.0
            (work / SCIENCE).write_text(json.dumps(ref))
            manifest[SCIENCE] = sha((work / SCIENCE).read_bytes())
            (work / "SHA256_MANIFEST.json").write_text(json.dumps(manifest))

        cmd = [sys.executable, "replay.py"]
        if case != "default":
            cmd.append("--full")
        proc = subprocess.run(cmd, cwd=work, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        (HERE / f"{case}.log").write_text(proc.stdout)
        rec = dict(exit_code=proc.returncode, passes=proc.stdout.count("[PASS]"))
        assert "[PASS] Verified SHA-256 integrity of 77 bundled files." in proc.stdout
        if case in CONTROLS:
            assert proc.returncode != 0 and f"AssertionError: {error}" in proc.stdout
            rec["error"] = proc.stdout.strip().splitlines()[-1]
        else:
            assert proc.returncode == 0 and "ALL WAVE 1B OFFLINE COLD-START REPLAY CHECKS PASSED." in proc.stdout
            assert rec["passes"] == (10 if case == "default" else 11)
        if case == "full":
            rec["figure_sha256"] = {k: sha((work / "replay_figures" / v).read_bytes()) for k,v in FIGURES.items()}
            assert all(h == manifest[k] == sha((PACKET / k).read_bytes()) for k,h in rec["figure_sha256"].items())
        print(case, rec, flush=True)
        return rec


if __name__ == "__main__":
    from concurrent.futures import ThreadPoolExecutor

    cases = ["default", "full", *CONTROLS]
    with ThreadPoolExecutor(max_workers=3) as pool:
        results = dict(zip(cases, pool.map(run, cases), strict=True))
    (HERE / "replay_checks.json").write_text(json.dumps(results, indent=2) + "\n")
