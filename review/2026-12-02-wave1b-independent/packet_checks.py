"""Verify the frozen ZIP, replay its science, and test its flux calibration."""
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PACKET = ROOT / "outreach/WAVE1B_COMPACT_REMNANTS_20261202"
EXPECTED = {
    "paper.pdf": "deaac42d903b51823bf9ed350b29d259312c93f4d2edf952632a286c5e638d5a",
    "reproducibility_bundle.zip": "a727aaed3f84f9c1e976aa9bf39beced25083a085fdb08396eeeb38043b85df7",
}
FIGURES = {
    "main_figure.png": "wave1b_main_3systems.png",
    "fig2_wd_sed_and_dilution.png": "wave1b_wd_sed_and_dilution.png",
    "fig3_adversarial_audit.png": "wave1b_adversarial_audit.png",
}


def digest(blob):
    return hashlib.sha256(blob).hexdigest()


def verify_zip():
    actual = {name: digest((PACKET / name).read_bytes()) for name in EXPECTED}
    assert actual == EXPECTED
    with TemporaryDirectory(dir=HERE) as directory, ZipFile(PACKET / "reproducibility_bundle.zip") as z:
        stage = Path(directory)
        names = z.namelist()
        manifest = json.loads(z.read("SHA256_MANIFEST.json"))
        assert len(set(names)) == len(names)
        assert set(names) == set(manifest) | {"SHA256_MANIFEST.json"}
        assert all(digest(z.read(name)) == checksum for name, checksum in manifest.items())
        assert all(not Path(name).is_absolute() and ".." not in Path(name).parts for name in names)
        z.extractall(stage)
        targets = json.loads(z.read("data/wave1b_remediated_results.json"))["targets"]
        heavy = [str(t["source_id"]) for t in targets if t["bootstrap_300"] and t["loto"]]
        assert len(heavy) == 4
        env = os.environ.copy()
        env.update(MPLCONFIGDIR=str(ROOT / "logs/mplconfig"), PYTHONDONTWRITEBYTECODE="1",
                   OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
                   NUMEXPR_NUM_THREADS="1", ARROW_NUM_THREADS="1")
        with (HERE / "replay.log").open("w") as log:
            subprocess.run([sys.executable, "replay.py", "--full"], cwd=stage, env=env,
                           stdout=log, stderr=subprocess.STDOUT, check=True)
        generated = {name: digest((stage / "replay_figures" / rebuilt).read_bytes())
                     for name, rebuilt in FIGURES.items()}
        for name, value in generated.items():
            assert value == manifest[name] == digest((PACKET / name).read_bytes())
        return dict(signed=actual, members=len(names), verified_entries=len(manifest),
                    heavy_targets=heavy, regenerated_figures=generated), targets


def dwarf_sequence():
    table = (HERE / "sources/mamajek.txt").read_text().splitlines()
    header = next(s.split() for s in table if s.startswith("#SpT"))
    records = []
    for line in table:
        columns = line.split()
        if len(columns) != len(header) or not re.fullmatch(r"[FGK][0-9](?:\.[0-9])?V", columns[0]):
            continue
        try:
            records.append((float(columns[header.index("Msun")]), float(columns[header.index("M_G")])))
        except ValueError:
            continue
    return np.asarray(sorted(records)).T


def pair_fluxes(targets):
    masses, magnitudes = dwarf_sequence()
    fits = json.loads((HERE / "visit_results.json").read_text())
    catalog_ext = json.loads((HERE / "flagship_results.json").read_text())["legacy_catalogue"]["gaia_g_ext_med"]
    values = {}
    for target, g_obs, ag in zip(targets[:3], (19.119, 18.114, 17.261), (0.458, 0.217, 0.198), strict=True):
        sid = str(target["source_id"])
        fit = fits[sid]["full"]
        mass = fit["m2"] / 2
        assert masses.min() < mass < masses.max()
        abs_g = np.interp(mass, masses, magnitudes)
        dist_mod = 5 * math.log10(100 / fit["plx"])

        def pair_ratio(extinction):
            return 2 * 10 ** (0.4 * (g_obs - dist_mod - extinction - abs_g))

        values[sid] = dict(component_msun=mass, primary_app_g=g_obs, adopted_extinction=ag,
                           component_abs_g=abs_g, direct_sequence_ratio=pair_ratio(ag),
                           release_ratio=target["ms_pair_luminosity_exclusion"]["equal_ms_pair_flux_ratio"])
        if sid == "3985781052856829440":
            values[sid].update(zero_extinction_ratio=pair_ratio(0),
                               legacy_extinction=catalog_ext, legacy_extinction_ratio=pair_ratio(catalog_ext))
    return values


def verify_sources():
    directory = HERE / "sources"
    entries = {}
    for line in (ROOT / "data/provenance.jsonl").open():
        if str(directory.relative_to(ROOT)) in line:
            record = json.loads(line)
            path = ROOT / record["output_path"]
            entries[path] = record
    files = sorted(f for f in directory.rglob("*") if f.is_file())
    assert set(files) == set(entries)
    for file in files:
        assert entries[file]["sha256"] == digest(file.read_bytes())
        assert entries[file]["byte_size"] == file.stat().st_size
    (HERE / "source_receipts.jsonl").write_text("".join(json.dumps(entries[f])+"\n" for f in files))
    return len(files)


if __name__ == "__main__":
    receipt, target_records = verify_zip()
    receipt["equal_mass_pair_fluxes"] = pair_fluxes(target_records)
    receipt["verified_source_receipts"] = verify_sources()
    (HERE / "packet_checks.json").write_text(json.dumps(receipt, indent=2, allow_nan=False)+"\n")
