"""Exercise the unchanged ZIP entry point and the explicitly invoked offline tests."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RELEASE = ROOT/"outreach/WAVE1B_COMPACT_REMNANTS_20261202"
ZIP = RELEASE/"reproducibility_bundle.zip"
OFFLINE_IMPORT = """
import replay
from unittest.mock import patch
# astroquery's optional import-time status check handles OSError.
with patch('socket.create_connection', side_effect=OSError('offline')), patch('socket.getaddrinfo', side_effect=OSError('offline')):
    from gaiasupdate.epoch_astrometry import GaiaEpochAstrometryArchive
"""
FULL_SUITE = """
from pathlib import Path
replay.rk.DL_DIR = Path('data').resolve()
replay.rk.AUDIT_DIR = Path.cwd()
replay.rk.main()
"""


def run():
    result = {"zip_sha256": hashlib.sha256(ZIP.read_bytes()).hexdigest()}
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               MPLCONFIGDIR=str(ROOT/"logs/mplconfig"), PYTHONDONTWRITEBYTECODE="1")
    cases = [
        ("documented", ["replay.py"], None),
        ("explicit", ["-c", "import replay; replay.main()"], "replay-explicit.log"),
        ("explicit_with_offline_import", ["-c", OFFLINE_IMPORT+"\nreplay.main()"], "replay-with-offline-import.log"),
        ("full_suite_with_offline_import", ["-c", OFFLINE_IMPORT+FULL_SUITE], "killtest-rerun.log"),
    ]
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        with zipfile.ZipFile(ZIP) as archive:
            archive.extractall(tmp)
        for name,args,log in cases:
            p = subprocess.run([sys.executable, "-u", *args], env=env, cwd=tmp,
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=300)
            if log:
                (HERE/log).write_text(p.stdout)
            result[name] = dict(returncode=p.returncode, output_length=len(p.stdout),
                                replay_pass_lines=p.stdout.count("[PASS]"))
        raw = Path(tmp)/"wave1b_adversarial_killtests.json"
        ref = Path(tmp)/"data"/raw.name
        result["suite_matches_shipped_result_rows"] = (raw.exists() and
                json.loads(raw.read_text())["results"] == json.loads(ref.read_text())["results"])
    (HERE/"bundle_checks.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__ == "__main__":
    run()
