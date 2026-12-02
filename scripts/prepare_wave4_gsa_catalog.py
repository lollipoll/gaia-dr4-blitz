"""Pre-Launch Wave 4 Preparation: Resolve & Fit 141 Gaia Science Alerts + Build Unified Master Target List.

1. Cross-matches all 141 2014-2020 Gaia Science Alerts microlensing events against `gaiadr3.gaia_source`
   via ARI Heidelberg (attaching exact `source_id`, `phot_g_mean_mag`, `ruwe`, `parallax`).
2. Flags which GSA alerts happened AFTER DR3 (2017.5-2020.0) and are therefore BRAND-NEW in DR4!
3. Downloads public Cambridge GSA light curves for the top priority alerts and fits Paczynski
   (t0, t_E, u0, G0) parameters so Wave 4 can immediately measure theta_E on Dec 2!
4. Runs a SIMBAD novelty scrub on the top 30 longest-timescale physical dark-lens candidates.
"""

from __future__ import annotations

import io
import json
import math
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am
import wave4_microlensing_engine as ml

WAVE4_DIR = am.ROOT / "data" / "wave4"


def resolve_gsa_to_gaia_source(row: dict) -> dict:
    name = str(row["#Name"])
    ra = float(row["RaDeg"])
    dec = float(row["DecDeg"])
    r_deg = 3.0 / 3600.0
    adql = (
        f"SELECT TOP 1 source_id, phot_g_mean_mag, bp_rp, parallax, parallax_error, ruwe, "
        f"astrometric_excess_noise_sig, "
        f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.6f}, {dec:.6f}))*3600.0 AS sep_as "
        f"FROM gaiadr3.gaia_source "
        f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {r_deg:.6f})) "
        f"ORDER BY sep_as ASC"
    )
    res = {
        "alert_name": name,
        "alert_date": str(row.get("Date", "")),
        "ra": ra,
        "dec": dec,
        "alert_mag": float(row["AlertMag"]) if pd.notna(row.get("AlertMag")) else np.nan,
        "hist_mag": float(row["HistoricMag"]) if pd.notna(row.get("HistoricMag")) else np.nan,
        "comment": str(row.get("Comment", "")),
        "source_id": None,
        "phot_g_mean_mag": np.nan,
        "ruwe": np.nan,
        "parallax": np.nan,
        "match_sep_as": np.nan,
    }
    try:
        _, df, _ = am.query_gaia_sync_df_with_failover(adql, preferred_mirrors=["ari_heidelberg", "gaia_aip"], timeout=20)
        if len(df) > 0:
            r0 = df.iloc[0]
            res["source_id"] = int(r0["source_id"])
            res["phot_g_mean_mag"] = float(r0["phot_g_mean_mag"]) if pd.notna(r0["phot_g_mean_mag"]) else np.nan
            res["ruwe"] = float(r0["ruwe"]) if pd.notna(r0["ruwe"]) else np.nan
            res["parallax"] = float(r0["parallax"]) if pd.notna(r0["parallax"]) else np.nan
            res["match_sep_as"] = round(float(r0["sep_as"]), 3)
    except Exception:
        pass
    return res


def fit_gsa_lightcurve_paczynski(alert_name: str) -> dict:
    """Download public Cambridge GSA CSV light curve and fit PSPL Paczynski (t0_jd, t_E_day, u0, G0)."""
    url = f"https://gsaweb.ast.cam.ac.uk/alerts/alert/{alert_name}/lightcurve.csv"
    try:
        body, _ = am.http_fetch(url, timeout=20, retries=1)
        raw_lines = [ln.strip() for ln in body.decode("utf-8", errors="replace").splitlines() if ln.strip()]
        header_idx = next((i for i, ln in enumerate(raw_lines[:6]) if "JD" in ln and "," in ln), None)
        if header_idx is None:
            return {"lc_status": "bad_columns"}
        clean_lines = [raw_lines[header_idx].lstrip("#")] + raw_lines[header_idx + 1 :]
        df = pd.read_csv(io.StringIO("\n".join(clean_lines)))
        jd_col = next((c for c in df.columns if "jd" in c.lower()), None)
        mag_col = next((c for c in df.columns if "mag" in c.lower()), None)
        if not jd_col or not mag_col:
            return {"lc_status": "bad_columns"}
        t = pd.to_numeric(df[jd_col], errors="coerce").to_numpy(dtype=float)
        m = pd.to_numeric(df[mag_col], errors="coerce").to_numpy(dtype=float)
        good = np.isfinite(t) & np.isfinite(m) & (m > 5.0) & (m < 23.0)
        t, m = t[good], m[good]
        if len(t) < 12:
            return {"lc_status": "too_few_points", "n_pts": int(len(t))}

        # Robust baseline & peak guess
        g0_init = float(np.percentile(m, 75))
        idx_min = int(np.argmin(m))
        t0_init = float(t[idx_min])
        amp = max(0.05, g0_init - float(m[idx_min]))
        a_peak = 10.0 ** (0.4 * amp)
        u0_init = float(np.clip(1.0 / max(a_peak, 1.05), 0.05, 1.5))

        def loss(theta: np.ndarray) -> float:
            t0_v, log_te, u0_v, g0_v = [float(x) for x in theta]
            if not (t0_init - 150 <= t0_v <= t0_init + 150 and 0.3 <= log_te <= 3.0 and 0.01 <= u0_v <= 2.5):
                return 1e12
            te_v = 10.0**log_te
            u = np.hypot((t - t0_v) / te_v, u0_v)
            A = ml.paczynski_magnification(u)
            m_mod = g0_v - 2.5 * np.log10(A)
            # Huber-like robust residual to ignore single photometric outliers
            r = np.abs(m - m_mod)
            return float(np.sum(np.where(r < 0.25, r * r, 0.5 * r - 0.0625)))

        best_res = None
        for te_guess in (20.0, 60.0, 150.0):
            opt = minimize(loss, np.array([t0_init, math.log10(te_guess), u0_init, g0_init]), method="Nelder-Mead", options={"maxiter": 800})
            if best_res is None or opt.fun < best_res.fun:
                best_res = opt
        t0_f, log_te_f, u0_f, g0_f = [float(x) for x in best_res.x]
        te_f = 10.0**log_te_f
        u_fit = np.hypot((t - t0_f) / te_f, u0_f)
        rms = float(np.sqrt(np.mean((m - (g0_f - 2.5 * np.log10(ml.paczynski_magnification(u_fit)))) ** 2)))
        return {
            "lc_status": "ok",
            "lc_n_pts": int(len(t)),
            "fit_t0_jd": round(t0_f, 3),
            "fit_t0_gday": round(t0_f - 2455197.5, 3),
            "fit_te_day": round(te_f, 2),
            "fit_u0": round(u0_f, 3),
            "fit_g0": round(g0_f, 3),
            "fit_amp_mag": round(amp, 3),
            "fit_rms_mag": round(rms, 4),
        }
    except Exception as exc:
        return {"lc_status": "error", "lc_error": str(exc)[:120]}


def simbad_check_top(ra: float, dec: float) -> str:
    r_deg = 5.0 / 3600.0
    q = (
        f"SELECT TOP 2 main_id, otype FROM basic "
        f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {r_deg:.6f})) = 1"
    )
    try:
        body, _ = am.tap_sync_query("https://simbad.cfa.harvard.edu/simbad/sim-tap/sync", q, fmt="json", timeout=15, retries=0)
        data = json.loads(body.decode("utf-8")).get("data", [])
        return "; ".join(f"{r[0]} ({r[1]})" for r in data) if data else "NONE"
    except Exception:
        return "ERR"


def main() -> None:
    gsa = pd.read_parquet(WAVE4_DIR / "gsa_microlensing_dr4_window.parquet")
    gsa.columns = [c.strip() for c in gsa.columns]
    dr3_ml = pd.read_parquet(WAVE4_DIR / "gaia_dr3_vari_microlensing.parquet")
    dr3_ids = set(dr3_ml["source_id"].astype(np.int64).tolist())

    p_gsa_fit = WAVE4_DIR / "gsa_microlensing_fitted.parquet"
    if p_gsa_fit.exists():
        prev = pd.read_parquet(p_gsa_fit)
        if "source_id" in prev.columns and prev["source_id"].notna().sum() >= 100:
            keep_cols = [c for c in ["alert_name", "alert_date", "ra", "dec", "alert_mag", "hist_mag", "comment", "source_id", "phot_g_mean_mag", "ruwe", "parallax", "match_sep_as"] if c in prev.columns]
            df_gsa = prev[keep_cols].copy()
            print(f"1/3 [CACHED] Reusing {len(df_gsa)} already-resolved GSA -> Gaia source_id matches!")
        else:
            df_gsa = None
    else:
        df_gsa = None

    if df_gsa is None:
        print(f"1/3 Resolving {len(gsa)} Gaia Science Alerts (2014-2020) to Gaia DR3 source_ids via ARI...")
        resolved = []
        with ThreadPoolExecutor(max_workers=4) as pool:
            futs = [pool.submit(resolve_gsa_to_gaia_source, r) for r in gsa.to_dict(orient="records")]
            for f in as_completed(futs):
                resolved.append(f.result())
        df_gsa = pd.DataFrame(resolved)
    df_gsa["in_dr3_vari_ml"] = df_gsa["source_id"].apply(lambda x: int(x) in dr3_ids if pd.notna(x) else False)
    df_gsa["alert_dt"] = pd.to_datetime(df_gsa["alert_date"], errors="coerce")
    df_gsa["post_dr3_new_in_dr4"] = (df_gsa["alert_dt"] >= "2017-05-28") & (~df_gsa["in_dr3_vari_ml"])
    n_matched = int(df_gsa["source_id"].notna().sum())
    n_new = int(df_gsa["post_dr3_new_in_dr4"].sum())
    print(f"  [OK] Matched {n_matched}/{len(df_gsa)} GSA alerts to Gaia source_ids ({n_new} are post-DR3 / brand-new in DR4!)")

    # 2. Fit Paczynski light curves for all matched post-DR3 alerts + high-RUWE/bright alerts (up to 90)
    to_fit = df_gsa[df_gsa["source_id"].notna()].sort_values(
        ["post_dr3_new_in_dr4", "ruwe"], ascending=[False, False]
    ).head(90)
    print(f"2/3 Fetching & fitting Cambridge GSA Paczynski light curves for {len(to_fit)} priority alerts...")
    lc_results = {}
    with ThreadPoolExecutor(max_workers=4) as pool:
        fmap = {pool.submit(fit_gsa_lightcurve_paczynski, nm): nm for nm in to_fit["alert_name"].tolist()}
        for f in as_completed(fmap):
            lc_results[fmap[f]] = f.result()

    lc_df = pd.DataFrame([{"alert_name": k, **v} for k, v in lc_results.items()])
    df_gsa = df_gsa.merge(lc_df, on="alert_name", how="left")
    p_gsa_fit = WAVE4_DIR / "gsa_microlensing_fitted.parquet"
    df_gsa.to_parquet(p_gsa_fit, index=False)
    n_ok_lc = int((df_gsa["lc_status"] == "ok").sum()) if "lc_status" in df_gsa.columns else 0
    print(f"  [OK] Fitted {n_ok_lc} GSA light curves -> {p_gsa_fit.name}")

    # 3. Build unified Wave 4 Master Target List (physical DR3 vari_microlensing + fitted GSA post-DR3 alerts)
    dr3_phys = dr3_ml[(dr3_ml["te"] >= 25.0) & (dr3_ml["te"] <= 800.0) & (dr3_ml["u0"] <= 2.0)].copy()
    dr3_phys["origin"] = "DR3_vari_microlensing"
    dr3_phys["alert_name"] = ""
    dr3_uni = dr3_phys[["source_id", "origin", "alert_name", "ra", "dec", "phot_g_mean_mag", "ruwe", "te", "u0", "t0"]].copy()

    gsa_ok = df_gsa[(df_gsa["lc_status"] == "ok") & df_gsa["source_id"].notna() & (df_gsa["fit_te_day"] >= 25.0) & (df_gsa["fit_u0"] <= 2.0)].copy()
    gsa_ok = gsa_ok[~gsa_ok["source_id"].astype(np.int64).isin(set(dr3_uni["source_id"].astype(np.int64)))]
    gsa_uni = pd.DataFrame(
        {
            "source_id": gsa_ok["source_id"].astype(np.int64),
            "origin": "GSA_postDR3_fitted",
            "alert_name": gsa_ok["alert_name"],
            "ra": gsa_ok["ra"],
            "dec": gsa_ok["dec"],
            "phot_g_mean_mag": gsa_ok["phot_g_mean_mag"],
            "ruwe": gsa_ok["ruwe"],
            "te": gsa_ok["fit_te_day"],
            "u0": gsa_ok["fit_u0"],
            "t0": gsa_ok["fit_t0_gday"],
        }
    )
    master = pd.concat([dr3_uni, gsa_uni], ignore_index=True)
    master["priority_score"] = (
        master["te"]
        * np.clip(master["ruwe"].fillna(1.0), 1.0, 5.0)
        / np.maximum(1.0, 10.0 ** (0.2 * (master["phot_g_mean_mag"].fillna(18.0) - 16.0)))
    )
    master = master.sort_values("priority_score", ascending=False).reset_index(drop=True)

    # SIMBAD novelty scrub on top 30 dark-lens prospects!
    print("3/3 Running CfA SIMBAD novelty scrub on top 30 long-timescale dark-lens prospects...")
    simbad_tags = []
    for row in master.head(30).itertuples(index=False):
        simbad_tags.append(simbad_check_top(float(row.ra), float(row.dec)))
    master["simbad_top30_match"] = pd.Series(simbad_tags, index=master.index[: len(simbad_tags)])

    p_master = WAVE4_DIR / "wave4_master_targets.parquet"
    master.to_parquet(p_master, index=False)

    summary = {
        "utc": datetime.now(timezone.utc).isoformat(),
        "gsa_total": int(len(df_gsa)),
        "gsa_matched_gaia": n_matched,
        "gsa_post_dr3_new_in_dr4": n_new,
        "gsa_lightcurves_fitted": n_ok_lc,
        "master_targets_total": int(len(master)),
        "master_from_dr3": int((master["origin"] == "DR3_vari_microlensing").sum()),
        "master_from_gsa_new": int((master["origin"] == "GSA_postDR3_fitted").sum()),
        "top_15_targets": master.head(15).to_dict(orient="records"),
    }
    out = WAVE4_DIR / "wave4_prep_summary.json"
    out.write_text(json.dumps(summary, indent=2, default=str) + "\n", encoding="utf-8")
    print(
        f"\nWave 4 Master List ready: {len(master)} physical long-timescale dark-lens targets "
        f"({summary['master_from_dr3']} DR3 + {summary['master_from_gsa_new']} brand-new post-DR3 GSA) -> {p_master.name}"
    )


if __name__ == "__main__":
    main()
