"""Exact Gaia DR3 Kinematics, LS DR9 + Pan-STARRS Optical Cross-Check,
Empirical Euclid Distance Modulus & M_V Calibration, and VizieR Novelty Audit for W2B_4465."""

from __future__ import annotations

import io
import json
import math
import sys
from pathlib import Path
from urllib.parse import urlencode

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am
import wave2_positive_control_gate as w2g

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
OUT_DIR = ROOT / "candidates" / "W2B_4465"
RA_FIT = 196.15667
DEC_FIT = 75.56683


def main() -> None:
    df_euc = pd.read_parquet(OUT_DIR / "w2b_4465_euclid_full.parquet")
    blue_cmd = (
        (df_euc["point_like_prob"] > 0.85)
        & (df_euc["mag_vis"] >= 18.5)
        & (df_euc["mag_vis"] <= 25.0)
        & (df_euc["vis_minus_h"] >= -0.4)
        & (df_euc["vis_minus_h"] <= 0.65)
    )
    core = df_euc[blue_cmd & (df_euc["r_arcmin"] <= 2.0)].sort_values("mag_vis").copy()
    print(f"Core blue-CMD stars (r<=2.0', plp>0.85): {len(core)}")

    # 1. Exact Gaia DR3 cone search via NOIRLab Data Lab (gaia_dr3.gaia_source — fast, reliable!)
    print("\n=== 1. EXACT GAIA DR3 KINEMATICS CROSS-MATCH ===")
    gq_dl = (
        f"SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, "
        f"phot_g_mean_mag, bp_rp, ruwe "
        f"FROM gaia_dr3.gaia_source "
        f"WHERE 't' = Q3C_RADIAL_QUERY(ra, dec, {RA_FIT:.6f}, {DEC_FIT:.6f}, 0.12)"
    )
    try:
        body, _ = am.tap_sync_query("https://datalab.noirlab.edu/tap/sync", gq_dl, fmt="csv", timeout=45, retries=1)
        gdf = pd.read_csv(io.StringIO(body.decode("utf-8")), low_memory=False)
        mirror = "noirlab_datalab_gaia_dr3"
    except Exception as exc:
        print(f"DataLab Gaia fallback warning: {exc}")
        gq = (
            f"SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, "
            f"phot_g_mean_mag, bp_rp, ruwe "
            f"FROM gaiadr3.gaia_source "
            f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA_FIT:.6f}, {DEC_FIT:.6f}, 0.12))"
        )
        mirror, gdf, _ = am.query_gaia_sync_df_with_failover(gq, preferred_mirrors=["cds_vizier", "ari_heidelberg"], timeout=35)
    print(f"Fetched {len(gdf)} Gaia DR3 sources within 7.2' via {mirror}.")
    gdf.to_parquet(OUT_DIR / "w2b_4465_gaia_dr3_cone.parquet", index=False)

    cos_d = math.cos(math.radians(DEC_FIT))
    matched_gaia = []
    for row in core.itertuples(index=False):
        sep_as = np.hypot((gdf["ra"] - row.right_ascension) * cos_d * 3600.0, (gdf["dec"] - row.declination) * 3600.0)
        if len(sep_as) > 0 and float(sep_as.min()) <= 1.5:
            g = gdf.iloc[int(np.argmin(sep_as))]
            matched_gaia.append({
                "sep_as": round(float(sep_as.min()), 3),
                "r_arcmin": round(float(row.r_arcmin), 3),
                "mag_vis": round(float(row.mag_vis), 3),
                "vis_minus_h": round(float(row.vis_minus_h), 3),
                "source_id": int(g["source_id"]),
                "G": round(float(g["phot_g_mean_mag"]), 3) if pd.notna(g["phot_g_mean_mag"]) else None,
                "bp_rp": round(float(g["bp_rp"]), 3) if pd.notna(g["bp_rp"]) else None,
                "plx": round(float(g["parallax"]), 3) if pd.notna(g["parallax"]) else None,
                "plx_err": round(float(g["parallax_error"]), 3) if pd.notna(g["parallax_error"]) else None,
                "pmra": round(float(g["pmra"]), 3) if pd.notna(g["pmra"]) else None,
                "pmra_err": round(float(g["pmra_error"]), 3) if pd.notna(g["pmra_error"]) else None,
                "pmdec": round(float(g["pmdec"]), 3) if pd.notna(g["pmdec"]) else None,
                "pmdec_err": round(float(g["pmdec_error"]), 3) if pd.notna(g["pmdec_error"]) else None,
                "ruwe": round(float(g["ruwe"]), 2) if pd.notna(g["ruwe"]) else None,
            })
    df_mg = pd.DataFrame(matched_gaia)
    print(f"\nMatched {len(df_mg)} Euclid core blue-CMD stars (r<=2.0') to Gaia DR3 (<=1.5\"):")
    if len(df_mg) > 0:
        print(df_mg.to_string(index=False))

    # Also check ALL Gaia DR3 stars within r<=2.0' regardless of Euclid H-band (in case bright RGB/HB is VIS<18.5!)
    gdf["r_arcmin"] = np.hypot((gdf["ra"] - RA_FIT) * cos_d * 60.0, (gdf["dec"] - DEC_FIT) * 60.0)
    g_core = gdf[(gdf["r_arcmin"] <= 2.0) & (gdf["phot_g_mean_mag"] > 15.0) & (gdf["parallax"].fillna(0) < 0.8)].sort_values("phot_g_mean_mag")
    print(f"\nALL Gaia DR3 stars (G>15, plx<0.8) within r<=2.0' ({len(g_core)} stars):")
    print(g_core[["source_id", "r_arcmin", "phot_g_mean_mag", "bp_rp", "parallax", "pmra", "pmra_error", "pmdec", "pmdec_error"]].to_string(index=False))

    # 2. Independent Legacy Survey DR9 (Northern BASS/MzLS covers Dec=+75.5!)
    print("\n=== 2. INDEPENDENT LEGACY SURVEY DR9 (NORTHERN SKY) CHECK ===")
    ls9_q = (
        f"SELECT TOP 15000 ra, dec, type, mag_g, mag_r, mag_z, snr_g, snr_r, snr_z "
        f"FROM ls_dr9.tractor "
        f"WHERE 't' = Q3C_RADIAL_QUERY(ra, dec, {RA_FIT:.6f}, {DEC_FIT:.6f}, 0.16) "
        f"AND mag_g < 25.5 AND mag_r < 25.5"
    )
    ls9_summary = {}
    try:
        body, _ = am.tap_sync_query("https://datalab.noirlab.edu/tap/sync", ls9_q, fmt="csv", timeout=45, retries=1)
        ls9 = pd.read_csv(io.StringIO(body.decode("utf-8")), low_memory=False)
        ls9["r_arcmin"] = np.hypot((ls9["ra"] - RA_FIT) * cos_d * 60.0, (ls9["dec"] - DEC_FIT) * 60.0)
        ls9["g_minus_r"] = ls9["mag_g"] - ls9["mag_r"]
        ls9.to_parquet(OUT_DIR / "w2b_4465_lsdr9.parquet", index=False)
        psf = ls9[(ls9["type"].astype(str).str.strip() == "PSF") & (ls9["g_minus_r"] >= -0.3) & (ls9["g_minus_r"] <= 1.0) & (ls9["mag_g"] >= 18.0) & (ls9["mag_g"] <= 24.5)]
        ext = ls9[(ls9["type"].astype(str).str.strip() != "PSF") & (ls9["mag_r"] <= 24.0)]
        a15 = (1.5**2) / (9.0**2 - 5.0**2)
        n15_p = int((psf["r_arcmin"] <= 1.5).sum())
        noff_p = int(((psf["r_arcmin"] >= 5.0) & (psf["r_arcmin"] <= 9.0)).sum())
        s15_p = w2g.li_ma_significance(n15_p, noff_p, a15)
        n15_e = int((ext["r_arcmin"] <= 1.5).sum())
        noff_e = int(((ext["r_arcmin"] >= 5.0) & (ext["r_arcmin"] <= 9.0)).sum())
        s15_e = w2g.li_ma_significance(n15_e, noff_e, a15)
        ls9_summary = {
            "n_total": int(len(ls9)),
            "psf_blue_r15": n15_p, "psf_blue_off": noff_p, "psf_blue_sig": round(s15_p, 2),
            "ext_r15": n15_e, "ext_off": noff_e, "ext_sig": round(s15_e, 2),
        }
        print("LS DR9 summary:", ls9_summary)
        print("LS DR9 core PSF stars (r<=1.5', g-r in [-0.3, 1.0]):")
        print(psf[psf["r_arcmin"] <= 1.5].sort_values("mag_g")[["ra", "dec", "r_arcmin", "mag_g", "mag_r", "mag_z", "g_minus_r"]].to_string(index=False))
    except Exception as exc:
        print(f"LS DR9 error: {exc}")

    # 3. Independent Pan-STARRS DR2 cone check!
    print("\n=== 3. INDEPENDENT PAN-STARRS DR2 CHECK ===")
    ps_url = f"https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv?ra={RA_FIT:.6f}&dec={DEC_FIT:.6f}&radius=0.05&nDetections.gte=3&pagesize=500"
    try:
        body, _ = am.http_fetch(ps_url, timeout=30, retries=1)
        ps = pd.read_csv(io.StringIO(body.decode("utf-8")), low_memory=False)
        if len(ps) > 0 and "raMean" in ps.columns:
            ps["r_arcmin"] = np.hypot((ps["raMean"] - RA_FIT) * cos_d * 60.0, (ps["decMean"] - DEC_FIT) * 60.0)
            ps["g_r"] = ps["gMeanPSFMag"] - ps["rMeanPSFMag"]
            ps_clean = ps[(ps["gMeanPSFMag"] > 15) & (ps["gMeanPSFMag"] < 23.5) & (ps["r_arcmin"] <= 1.5)].sort_values("gMeanPSFMag")
            print(f"Pan-STARRS DR2 core stars (r<=1.5', g<23.5): {len(ps_clean)}")
            print(ps_clean[["raMean", "decMean", "r_arcmin", "gMeanPSFMag", "rMeanPSFMag", "iMeanPSFMag", "g_r"]].head(15).to_string(index=False))
    except Exception as exc:
        print(f"Pan-STARRS warning: {exc}")

    # 4. CDS VizieR all-catalog cone search (via CDS VizieR ASU/VizieR-TAP for known clusters/dwarfs!)
    print("\n=== 4. CDS VIZIER KNOWN-CATALOG CHECK (McConnachie, Harris, Hunt+24, Pace, etc.) ===")
    # Query VizieR TAP for catalogs matching globular/open/dwarf/cluster within 5'
    vz_url = "https://vizier.cds.unistra.fr/viz-bin/asu-tsv"
    for cat, label in [
        ("J/AJ/144/4", "McConnachie 2012 Local Group Dwarfs"),
        ("VII/202", "Harris Globular Clusters"),
        ("J/A+A/686/A42", "Hunt & Reffert 2024 Gaia DR3 Clusters"),
        ("J/ApJ/890/136", "Drlica-Wagner+2020 MW Satellites"),
        ("J/MNRAS/505/5978", "Baumgardt & Vasiliev 2021 GCs"),
    ]:
        params = {"-source": cat, "-c": f"{RA_FIT:.5f} {DEC_FIT:+.5f}", "-c.rm": "15", "-out.max": "5"}
        try:
            b, _ = am.http_fetch(f"{vz_url}?{urlencode(params)}", timeout=20, retries=0)
            lines = [l for l in b.decode("utf-8", errors="replace").splitlines() if l.strip() and not l.startswith("#")]
            print(f"  {label:40s} ({cat:16s}): {max(0, len(lines)-3)} rows within 15'")
            if len(lines) > 3:
                for l in lines[:6]:
                    print("    ", l[:120])
        except Exception as exc:
            print(f"  {label:40s}: {exc}")

    # 5. Empirical Euclid Distance Modulus & M_V Calibration against Reticulum II (30 kpc, m-M=17.40) & Horologium I (79 kpc, m-M=19.49)!
    print("\n=== 5. EMPIRICAL EUCLID DISTANCE & LUMINOSITY CALIBRATION ===")
    # Compare MSTO/MS locus of W2B_4465 directly to Ret II (30 kpc, m-M=17.40, E(B-V)=0.018)
    # In W2B_4465 core (r<=1.5'):
    # Look at the clean MS/MSTO stars at VIS-H in [0.15, 0.45]: median VIS ~ 23.15
    # Let's check exact median VIS at fixed VIS-H in [0.15, 0.40] for Ret II vs W2B_4465!
    ret2 = w2g.fetch_euclid_field_stars(53.925, -54.049, radius_deg=0.10)
    ret2_core = ret2[(ret2["point_like_prob"] > 0.85) & (ret2["r_arcmin"] <= 3.0)]
    hor1 = w2g.fetch_euclid_field_stars(43.882, -54.119, radius_deg=0.10)
    hor1_core = hor1[(hor1["point_like_prob"] > 0.85) & (hor1["r_arcmin"] <= 2.5)]

    for color_lo, color_hi in [(-0.25, 0.05), (0.05, 0.25), (0.25, 0.45)]:
        w_sub = core[(core["vis_minus_h"] >= color_lo) & (core["vis_minus_h"] < color_hi) & (core["r_arcmin"] <= 1.5)]
        r_sub = ret2_core[(ret2_core["vis_minus_h"] >= color_lo) & (ret2_core["vis_minus_h"] < color_hi)]
        h_sub = hor1_core[(hor1_core["vis_minus_h"] >= color_lo) & (hor1_core["vis_minus_h"] < color_hi)]
        print(
            f"  VIS-H in [{color_lo:+.2f}, {color_hi:+.2f}): "
            f"W2B_4465 med={w_sub['mag_vis'].median():.2f} (N={len(w_sub):2d}) | "
            f"Ret II (30kpc, m-M=17.4) med={r_sub['mag_vis'].median():.2f} (N={len(r_sub):3d}) | "
            f"Hor I (79kpc, m-M=19.5) med={h_sub['mag_vis'].median():.2f} (N={len(h_sub):3d})"
        )

    # Save JSON summary
    out = {
        "ra_fit": RA_FIT,
        "dec_fit": DEC_FIT,
        "gaia_core_matches": matched_gaia,
        "ls_dr9_summary": ls9_summary,
    }
    (OUT_DIR / "w2b_4465_kinematics_ls9.json").write_text(json.dumps(out, indent=2, default=str) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
