"""Pre-fetch Wave 2 reference catalogs (known MW dwarfs/GCs + bright Euclid-footprint QSOs)."""

from __future__ import annotations

import io
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am

WAVE2_DIR = am.ROOT / "data" / "wave2"


def query_simbad_df(adql: str, timeout: int = 45) -> pd.DataFrame:
    body, _ = am.tap_sync_query("https://simbad.cfa.harvard.edu/simbad/sim-tap/sync", adql, fmt="csv", timeout=timeout, retries=1)
    return pd.read_csv(io.StringIO(body.decode("utf-8")), low_memory=False)


def main() -> None:
    WAVE2_DIR.mkdir(parents=True, exist_ok=True)
    manifest: dict = {"utc": datetime.now(timezone.utc).isoformat(), "catalogs": {}}

    # 1. Known Globular Clusters & Dwarf Galaxies from CfA SIMBAD (novelty blocklist for Prong 2A!)
    print("1/2 Fetching known Globular Clusters & Dwarf Galaxies from CfA SIMBAD...")
    adql_clusters = (
        "SELECT TOP 10000 main_id, otype, ra, dec, plx_value, rvz_radvel "
        "FROM basic WHERE otype IN ('GlC', 'Gl?', 'OpC', 'Cl*', 'dSph', 'G') "
        "AND (otype IN ('GlC', 'Gl?', 'OpC', 'Cl*') OR (otype = 'G' AND rvz_radvel < 500 AND rvz_radvel > -500))"
    )
    df_cl = query_simbad_df(adql_clusters, timeout=45)
    p_cl = WAVE2_DIR / "known_clusters_and_local_galaxies.parquet"
    df_cl.to_parquet(p_cl, index=False)
    manifest["catalogs"]["known_clusters_and_local_galaxies"] = {
        "rows": int(len(df_cl)),
        "size_mb": round(p_cl.stat().st_size / 1048576, 3),
        "otypes": df_cl["otype"].value_counts().to_dict(),
    }
    print(f"  [OK] {len(df_cl):,} known clusters/local galaxies -> {p_cl.name}")

    # 2. Known gravitational lenses & confirmed dual quasars from CfA SIMBAD (for Prong 2B controls + novelty!)
    print("2/2 Fetching known gravitational lenses & QSO benchmarks from CfA SIMBAD...")
    adql_lens = (
        "SELECT TOP 10000 main_id, otype, ra, dec, rvz_redshift "
        "FROM basic WHERE otype IN ('LeQ', 'LeG', 'LeI', 'grv', 'GLe')"
    )
    df_lens = query_simbad_df(adql_lens, timeout=45)
    p_lens = WAVE2_DIR / "known_gravitational_lenses.parquet"
    df_lens.to_parquet(p_lens, index=False)
    manifest["catalogs"]["known_gravitational_lenses"] = {
        "rows": int(len(df_lens)),
        "size_mb": round(p_lens.stat().st_size / 1048576, 3),
        "otypes": df_lens["otype"].value_counts().to_dict(),
    }
    print(f"  [OK] {len(df_lens):,} known lenses/lensed QSOs -> {p_lens.name}")

    out = WAVE2_DIR / "wave2_reference_manifest.json"
    out.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Saved Wave 2 reference manifest -> {out}")


if __name__ == "__main__":
    main()
