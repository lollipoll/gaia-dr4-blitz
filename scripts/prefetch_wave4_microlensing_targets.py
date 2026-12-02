"""Pre-fetch Wave 4 Microlensing Target Hit-Lists (Gaia DR3 vari_microlensing + Gaia Science Alerts).

Builds a unified, prioritized catalog of microlensing events occurring inside Gaia DR4's
66-month observational baseline (2014-07-25 to 2020-01-20; JD 2456863 to 2458868) so on
Dec 2+ we can immediately pull DataLink DR4 epoch astrometry and weigh isolated dark lenses!
"""

from __future__ import annotations

import io
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am

WAVE4_DIR = am.ROOT / "data" / "wave4"
# Gaia DR4 nominal observation window: ~2014-07-25 to ~2020-01-20 (BJD-2455197.5 = 1666 to 3671)
DR4_START_GDAY = 1666.0
DR4_END_GDAY = 3671.0


def main() -> None:
    WAVE4_DIR.mkdir(parents=True, exist_ok=True)
    manifest: dict = {"utc": datetime.now(timezone.utc).isoformat(), "catalogs": {}}

    # 1. ALL Gaia DR3 confirmed microlensing events (gaiadr3.vari_microlensing JOIN gaia_source)
    print("1/2 Fetching ALL Gaia DR3 microlensing events (gaiadr3.vari_microlensing) via ARI/AIP...")
    adql_ml = (
        "SELECT m.source_id, g.ra, g.dec, g.parallax, g.parallax_error, g.pmra, g.pmdec, "
        "g.phot_g_mean_mag, g.bp_rp, g.ruwe, "
        "m.paczynski0_g0 AS g0, m.paczynski0_u0 AS u0, m.paczynski0_te AS te, "
        "m.paczynski0_tmax AS t0, m.paczynski1_fs_g AS fs0, "
        "m.paczynski1_te AS te_blend, m.paczynski0_chi2_dof, m.paczynski1_chi2_dof "
        "FROM gaiadr3.vari_microlensing AS m "
        "JOIN gaiadr3.gaia_source AS g ON m.source_id = g.source_id"
    )
    mirror, df_ml, elapsed = am.query_gaia_sync_df_with_failover(
        adql_ml, preferred_mirrors=["ari_heidelberg", "gaia_aip"], timeout=60
    )
    df_ml = df_ml.sort_values("te", ascending=False).reset_index(drop=True)
    p_ml = WAVE4_DIR / "gaia_dr3_vari_microlensing.parquet"
    df_ml.to_parquet(p_ml, index=False)
    n_long = int((df_ml["te"] >= 50.0).sum()) if "te" in df_ml.columns else 0
    n_short = int((df_ml["te"] <= 10.0).sum()) if "te" in df_ml.columns else 0
    manifest["catalogs"]["gaia_dr3_vari_microlensing"] = {
        "mirror": mirror,
        "elapsed_s": round(elapsed, 2),
        "rows": int(len(df_ml)),
        "long_timescale_te_ge_50d_bh_pool": n_long,
        "short_timescale_te_le_10d_ffp_pool": n_short,
        "file": str(p_ml),
    }
    print(f"  [OK] {len(df_ml):,} DR3 microlensing events ({n_long} long t_E>=50d BH candidates, {n_short} short t_E<=10d) -> {p_ml.name}")

    # 2. Public Gaia Photometric Science Alerts (Cambridge GSA) filtered for microlensing in DR4 window (2014-2020)
    print("2/2 Fetching public Gaia Photometric Science Alerts (gsaweb.ast.cam.ac.uk) for 2014-2020 microlensing...")
    gsa_url = "https://gsaweb.ast.cam.ac.uk/alerts/alerts.csv"
    try:
        body, el = am.http_fetch(gsa_url, timeout=60, retries=2)
        gsa = pd.read_csv(io.StringIO(body.decode("utf-8", errors="replace")), low_memory=False)
        # Filter alerts mentioning microlensing in Class/Comment during 2014-2020 (DR4 baseline!)
        text_cols = [c for c in gsa.columns if any(k in c.lower() for k in ("class", "comment"))]
        is_ml = pd.Series(False, index=gsa.index)
        for c in text_cols:
            is_ml |= gsa[c].astype(str).str.contains("microlens|ulens", case=False, na=False)
        date_col = next((c for c in gsa.columns if "date" in c.lower()), None)
        if date_col is not None:
            dt = pd.to_datetime(gsa[date_col], errors="coerce")
            in_dr4 = (dt >= "2014-07-01") & (dt <= "2020-03-01")
        else:
            in_dr4 = pd.Series(True, index=gsa.index)

        gsa_ml = gsa[is_ml & in_dr4].reset_index(drop=True)
        p_gsa = WAVE4_DIR / "gsa_microlensing_dr4_window.parquet"
        gsa_ml.to_parquet(p_gsa, index=False)
        am.log_provenance(gsa_url, "Gaia Science Alerts microlensing (2014-2020)", p_gsa, len(body), am.sha256_bytes(body))
        manifest["catalogs"]["gsa_microlensing_dr4_window"] = {
            "total_gsa_alerts": int(len(gsa)),
            "microlensing_in_dr4_window": int(len(gsa_ml)),
            "elapsed_s": round(el, 2),
            "file": str(p_gsa),
            "sample_names": gsa_ml.iloc[:10, 0].astype(str).tolist() if len(gsa_ml) else [],
        }
        print(f"  [OK] {len(gsa_ml):,} Gaia Science Alerts microlensing events in 2014-2020 DR4 window (out of {len(gsa):,} total alerts) -> {p_gsa.name}")
    except Exception as exc:
        manifest["catalogs"]["gsa_microlensing_dr4_window"] = {"error": str(exc)[:200]}
        print(f"  [WARN] GSA fetch failed: {exc}")

    out = WAVE4_DIR / "wave4_target_manifest.json"
    out.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved Wave 4 target manifest -> {out}")


if __name__ == "__main__":
    main()
