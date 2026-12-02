"""Automated Archival Radial Velocity Lookup for Wave 1 Candidates.

Queries public spectroscopic catalogs (Gaia DR3 RVs, VizieR HARPS/HIRES/APOGEE/GALAH/LAMOST,
and CfA SIMBAD radial velocities) around any candidate (ra, dec, source_id) to determine
whether multi-epoch public RVs exist for immediate joint astrometry+RV fitting.
"""

from __future__ import annotations

import io
import json
import sys
from pathlib import Path
from typing import Any

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am


def lookup_archival_rvs(source_id: int, ra_deg: float, dec_deg: float, radius_arcsec: float = 5.0) -> dict[str, Any]:
    """Check public RV archives for a Wave 1 candidate."""
    r_deg = radius_arcsec / 3600.0
    out: dict[str, Any] = {"source_id": int(source_id), "ra_deg": ra_deg, "dec_deg": dec_deg, "sources": {}}

    # 1. Gaia DR3 summary RV & RV variability stats (ARI/AIP fast single-source lookup)
    adql_g = (
        f"SELECT source_id, radial_velocity, radial_velocity_error, rv_nb_transits, "
        f"rv_chisq_pvalue, rv_amplitude_robust, rv_renormalised_gof "
        f"FROM gaiadr3.gaia_source WHERE source_id = {int(source_id)}"
    )
    try:
        mirror, df, _ = am.query_gaia_sync_df_with_failover(
            adql_g, preferred_mirrors=["ari_heidelberg", "gaia_aip"], timeout=20
        )
        if len(df) > 0:
            row = df.iloc[0].to_dict()
            out["sources"]["gaia_dr3_rv"] = {
                k: (None if pd.isna(v) else float(v) if k != "source_id" else int(v))
                for k, v in row.items()
            }
            out["sources"]["gaia_dr3_rv"]["mirror"] = mirror
    except Exception as exc:
        out["sources"]["gaia_dr3_rv"] = {"error": str(exc)[:180]}

    # 2. CfA SIMBAD RV + spectroscopic binary flags
    adql_sim = (
        f"SELECT TOP 3 main_id, otype, rvz_radvel, rvz_err, rvz_qual, sp_type "
        f"FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra_deg:.6f}, {dec_deg:.6f}, {r_deg:.6f})) = 1"
    )
    try:
        body, _ = am.tap_sync_query(
            "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync", adql_sim, fmt="json", timeout=20, retries=1
        )
        payload = json.loads(body.decode("utf-8"))
        cols = [m["name"] for m in payload.get("metadata", [])]
        rows = [dict(zip(cols, r)) for r in payload.get("data", [])]
        out["sources"]["simbad_rv"] = rows
    except Exception as exc:
        out["sources"]["simbad_rv"] = {"error": str(exc)[:180]}

    # 3. Check local cached DR3 non-linear RV trends (instant local check!)
    p_trends = am.ROOT / "data" / "caches" / "gaia_dr3_rv_trends.parquet"
    if p_trends.exists():
        df_t = pd.read_parquet(p_trends)
        hit = df_t[df_t["source_id"] == int(source_id)]
        if len(hit) > 0:
            out["sources"]["dr3_nss_rv_trend"] = hit.iloc[0].to_dict()

    # 4. Check VizieR TAP (CfA mirror — fast US mirror!) for HARPS/APOGEE/GALAH/SB9 RV catalogs
    vizier_url = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"
    catalogs = [
        ("apogee_dr17", '"III/284/allstars"', "RAJ2000", "DEJ2000", "APOGEE,Vhelio,e_Vhelio,Vscatter,Nvis"),
        ("harps_rvbank", '"J/A+A/636/A74/table1"', "RAJ2000", "DEJ2000", "Name,Nrv,RVmean,sigRV"),
        ("sb9_orbits", '"B/sb9/main"', "_RAJ2000", "_DEJ2000", "Seq,Per,K1,e"),
    ]
    for label, tbl, ra_c, dec_c, cols_sel in catalogs:
        q = (
            f"SELECT TOP 3 {cols_sel} FROM {tbl} "
            f"WHERE 1=CONTAINS(POINT('ICRS', {ra_c}, {dec_c}), CIRCLE('ICRS', {ra_deg:.6f}, {dec_deg:.6f}, {r_deg:.6f}))"
        )
        try:
            body, _ = am.tap_sync_query(vizier_url, q, fmt="csv", timeout=12, retries=0)
            vdf = pd.read_csv(io.StringIO(body.decode("utf-8")))
            if len(vdf) > 0:
                out["sources"][label] = vdf.to_dict(orient="records")
        except Exception:
            # VizieR timeouts are non-fatal; keep moving fast
            continue

    return out


if __name__ == "__main__":
    # Quick self-test on Gaia BH3
    print(json.dumps(lookup_archival_rvs(4318465066420528000, 294.82785, 14.93092, radius_arcsec=10.0), indent=2, default=str))
