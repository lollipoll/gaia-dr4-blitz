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
import gaia_id_utils as gid

_DR3_TRENDS_MEMO: pd.DataFrame | None = None


def _load_dr3_rv_trends() -> pd.DataFrame:
    global _DR3_TRENDS_MEMO
    if _DR3_TRENDS_MEMO is not None:
        return _DR3_TRENDS_MEMO
    p_trends = am.ROOT / "data" / "caches" / "gaia_dr3_rv_trends.parquet"
    if p_trends.exists():
        df_t = pd.read_parquet(p_trends)
        if "source_id" in df_t.columns:
            df_t = df_t.copy()
            df_t["_dr3_sid"] = gid.extract_gaia_id_series(df_t["source_id"])
        _DR3_TRENDS_MEMO = df_t
    else:
        _DR3_TRENDS_MEMO = pd.DataFrame()
    return _DR3_TRENDS_MEMO


def lookup_archival_rvs(
    source_id: int,
    ra_deg: float,
    dec_deg: float,
    radius_arcsec: float = 5.0,
    dr3_source_id: int | None = None,
) -> dict[str, Any]:
    """Check public RV archives for a Wave 1 candidate using release-qualified IDs and published VizieR tables."""
    r_deg = radius_arcsec / 3600.0
    out: dict[str, Any] = {
        "source_id": int(source_id),
        "dr3_source_id": int(dr3_source_id) if dr3_source_id is not None else None,
        "ra_deg": ra_deg,
        "dec_deg": dec_deg,
        "sources": {},
    }

    # 1. Gaia DR3 summary RV & RV variability stats (use verified dr3_source_id, else tight 2" cone)
    if dr3_source_id is not None:
        adql_g = (
            f"SELECT source_id, radial_velocity, radial_velocity_error, rv_nb_transits, "
            f"rv_chisq_pvalue, rv_amplitude_robust, rv_renormalised_gof "
            f"FROM gaiadr3.gaia_source WHERE source_id = {int(dr3_source_id)}"
        )
    else:
        cone_deg = 2.0 / 3600.0
        adql_g = (
            f"SELECT TOP 1 source_id, radial_velocity, radial_velocity_error, rv_nb_transits, "
            f"rv_chisq_pvalue, rv_amplitude_robust, rv_renormalised_gof, "
            f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra_deg:.6f}, {dec_deg:.6f}))*3600.0 AS sep_arcsec "
            f"FROM gaiadr3.gaia_source "
            f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra_deg:.6f}, {dec_deg:.6f}, {cone_deg:.6f})) "
            f"ORDER BY sep_arcsec ASC"
        )
    try:
        mirror, df, _ = am.query_gaia_sync_df_with_failover(
            adql_g, preferred_mirrors=["ari_heidelberg", "gaia_aip"], timeout=20
        )
        if len(df) > 0:
            # Extract column-wise so mixed int64+float64 iloc[0] NEVER rounds 64-bit source_id!
            dr3_sid_found = gid.parse_gaia_source_id(df["source_id"].iloc[0])
            rec_rv: dict[str, Any] = {"status": "ok", "source_id": dr3_sid_found, "mirror": mirror}
            for col in df.columns:
                if col == "source_id":
                    continue
                val = df[col].iloc[0]
                rec_rv[col] = None if pd.isna(val) else float(val)
            out["sources"]["gaia_dr3_rv"] = rec_rv
        else:
            out["sources"]["gaia_dr3_rv"] = {"status": "empty", "mirror": mirror}
    except Exception as exc:
        out["sources"]["gaia_dr3_rv"] = {"status": "error", "error": str(exc)[:180]}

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
        out["sources"]["simbad_rv"] = {"status": "ok" if rows else "empty", "rows": rows}
    except Exception as exc:
        out["sources"]["simbad_rv"] = {"status": "error", "error": str(exc)[:180]}

    # 3. Check memoized local DR3 non-linear RV trends using DR3 source_id (instant local check!)
    dr3_lookup_id = dr3_source_id
    if dr3_lookup_id is None and isinstance(out["sources"].get("gaia_dr3_rv"), dict):
        dr3_lookup_id = out["sources"]["gaia_dr3_rv"].get("source_id")
    df_t = _load_dr3_rv_trends()
    if dr3_lookup_id is not None and len(df_t) > 0 and "_dr3_sid" in df_t.columns:
        hit = df_t[(df_t["_dr3_sid"] == int(dr3_lookup_id)).fillna(False)]
        if len(hit) > 0:
            row_dict = {col: (None if pd.isna(hit[col].iloc[0]) else hit[col].iloc[0]) for col in hit.columns if col != "_dr3_sid"}
            row_dict["source_id"] = int(dr3_lookup_id)
            out["sources"]["dr3_nss_rv_trend"] = {"status": "ok", "row": row_dict}
        else:
            out["sources"]["dr3_nss_rv_trend"] = {"status": "empty"}

    # 4. Check VizieR TAP using verified published table names (HARPS RVBANK `list`, SB9 `main`+`orbits`, APOGEE DR16)
    vizier_url = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"
    catalogs = [
        ("apogee_dr16", '"III/284/allstars"', "RAJ2000", "DEJ2000", "APOGEE,Vhelio,e_Vhelio,Vscatter,Nvis"),
        ("harps_rvbank", '"J/A+A/636/A74/list"', "RAJ2000", "DEJ2000", "*"),
        ("sb9_main", '"B/sb9/main"', "_RAJ2000", "_DEJ2000", "*"),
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
                recs = vdf.to_dict(orient="records")
                out["sources"][label] = {"status": "ok", "rows": recs}
                if label == "sb9_main" and "Seq" in vdf.columns and pd.notna(vdf["Seq"].iloc[0]):
                    seq_id = int(vdf["Seq"].iloc[0])
                    try:
                        q_orb = f'SELECT TOP 3 * FROM "B/sb9/orbits" WHERE Seq = {seq_id}'
                        obody, _ = am.tap_sync_query(vizier_url, q_orb, fmt="csv", timeout=12, retries=0)
                        odf = pd.read_csv(io.StringIO(obody.decode("utf-8")))
                        out["sources"]["sb9_orbits"] = {"status": "ok" if len(odf) else "empty", "rows": odf.to_dict(orient="records")}
                    except Exception as oexc:
                        out["sources"]["sb9_orbits"] = {"status": "error", "error": str(oexc)[:160]}
            else:
                out["sources"][label] = {"status": "empty", "rows": []}
        except Exception as exc:
            out["sources"][label] = {"status": "error", "error": str(exc)[:160]}

    return out


if __name__ == "__main__":
    # Quick self-test on Gaia BH3
    print(json.dumps(lookup_archival_rvs(4318465066420528000, 294.82785, 14.93092, radius_arcsec=10.0), indent=2, default=str))
