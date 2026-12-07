"""Retrieve exact NSS catalogue rows from ESA's partitioned public DR4 Parquet."""
import csv
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
EXISTING_READER = HERE.parent / "2026-12-02-three-published-planets"
sys.path.insert(0, str(EXISTING_READER))
import cdn

if __name__ == "__main__":
    cdn.SRC = HERE / "sources"
    cdn.IDS = [3985781052856829440, 3529448096281322368, 1339962382546739072,
               3431656505612377856, 2820326936759269760, 2909342818326298112]
    cdn.read_table("esa_nss_orbits", "Non-single_stars/NssTwoBodyOrbit",
                   EXISTING_READER / "sources/NssTwoBodyOrbit_manifest.txt",
                   ["source_id", "period", "period_error", "eccentricity"])
    with (cdn.SRC / "esa_nss_orbits.csv").open() as handle:
        rows = list(csv.DictReader(handle))
    assert {int(row["source_id"]) for row in rows} == set(cdn.IDS)
