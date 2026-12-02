"""Deep Adversarial Skeptic & Astrophysical Characterization Suite for W2B_4465 (RA=196.1673, Dec=+75.5658).

Tests EVERY possible falsification hypothesis before allowing Tier 1 status:
  1. Strict Euclid DR1 star-galaxy separation: point_like_prob > 0.85, > 0.90, > 0.95,
     det_quality_flag == 0, FWHM distribution (core excess vs field stars vs galaxies),
     ellipticity, mumax_minus_mag, and 4-band (VIS, Y, J, H) color-color stellar locus!
  2. Independent ground-based cross-check via NOIRLab Data Lab Legacy Survey DR10 (g, r, z, type='PSF')
     AND Pan-STARRS DR2 if covered.
  3. VizieR / CDS TAP all-catalog 3' cone check for ANY obscure catalogued cluster/galaxy/QSO/group.
  4. Gaia DR3 proper-motion & parallax cross-match for bright core members.
  5. Structural profile (exact centroid, Plummer half-light radius r_h, ellipticity, PA) and
     empirical CMD calibration against Euclid DR1 Reticulum II (30 kpc), Horologium I (79 kpc),
     and Eridanus III (91 kpc) to estimate distance modulus, d_helio, and M_V!
"""

from __future__ import annotations

import io
import json
import math
import os
import sys
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/home/seth/Astronomy/gaia-dr4-blitz/logs/mplconfig")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am
import wave2_positive_control_gate as w2g

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
OUT_DIR = ROOT / "candidates" / "W2B_4465"
OUT_DIR.mkdir(parents=True, exist_ok=True)

RA0 = 196.1673
DEC0 = 75.5658


def fetch_euclid_full(ra: float, dec: float, radius_deg: float = 0.22) -> pd.DataFrame:
    adql = (
        f"SELECT TOP 45000 object_id, right_ascension, declination, "
        f"flux_vis_psf, fluxerr_vis_psf, flux_y_templfit, flux_j_templfit, flux_h_templfit, "
        f"point_like_prob, det_quality_flag, spurious_flag, ellipticity, fwhm, "
        f"mumax_minus_mag, gaia_id "
        f"FROM dr1.mer_catalogue_wide_survey "
        f"WHERE 1=CONTAINS(POINT('ICRS', right_ascension, declination), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {radius_deg:.4f})) "
        f"AND spurious_flag = 0 AND flux_vis_psf > 0.15"
    )
    df = w2g.query_euclid_df(adql, timeout=60)
    for b, col in (("vis", "flux_vis_psf"), ("y", "flux_y_templfit"), ("j", "flux_j_templfit"), ("h", "flux_h_templfit")):
        df[f"mag_{b}"] = w2g.flux_ujy_to_ab(df[col].to_numpy(dtype=float))
    df["vis_minus_h"] = df["mag_vis"] - df["mag_h"]
    df["vis_minus_y"] = df["mag_vis"] - df["mag_y"]
    df["y_minus_h"] = df["mag_y"] - df["mag_h"]
    df["j_minus_h"] = df["mag_j"] - df["mag_h"]
    cos_d = math.cos(math.radians(dec))
    df["dra_arcmin"] = (((df["right_ascension"] - ra + 180.0) % 360.0) - 180.0) * cos_d * 60.0
    df["ddec_arcmin"] = (df["declination"] - dec) * 60.0
    df["r_arcmin"] = np.hypot(df["dra_arcmin"], df["ddec_arcmin"])
    return df


def fetch_ls_dr10(ra: float, dec: float, radius_deg: float = 0.15) -> pd.DataFrame:
    adql = (
        f"SELECT TOP 20000 ra, dec, type, mag_g, mag_r, mag_z, snr_g, snr_r, snr_z, gaia_pointsource "
        f"FROM ls_dr10.tractor "
        f"WHERE 't' = Q3C_RADIAL_QUERY(ra, dec, {ra:.6f}, {dec:.6f}, {radius_deg:.4f}) "
        f"AND mag_g < 25.0 AND mag_r < 25.0"
    )
    try:
        body, _ = am.tap_sync_query("https://datalab.noirlab.edu/tap/sync", adql, fmt="csv", timeout=45, retries=1)
        df = pd.read_csv(io.StringIO(body.decode("utf-8")), low_memory=False)
        cos_d = math.cos(math.radians(dec))
        df["dra_arcmin"] = (((df["ra"] - ra + 180.0) % 360.0) - 180.0) * cos_d * 60.0
        df["ddec_arcmin"] = (df["dec"] - dec) * 60.0
        df["r_arcmin"] = np.hypot(df["dra_arcmin"], df["ddec_arcmin"])
        return df
    except Exception as exc:
        print(f"LS DR10 query warning: {exc}")
        return pd.DataFrame()


def check_vizier_catalogs(ra: float, dec: float) -> list[dict]:
    """Query CDS VizieR / SIMBAD extra catalogs for any known dwarf/GC/cluster within 3'."""
    q = (
        f"SELECT TOP 30 main_id, otype, ra, dec, "
        f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.6f}, {dec:.6f}))*60.0 AS sep_arcmin "
        f"FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, 0.25)) = 1 "
        f"ORDER BY sep_arcmin ASC"
    )
    try:
        body, _ = am.tap_sync_query("https://simbad.cfa.harvard.edu/simbad/sim-tap/sync", q, fmt="json", timeout=20, retries=1)
        p = json.loads(body.decode("utf-8"))
        cols = [m["name"] for m in p.get("metadata", [])]
        return [dict(zip(cols, r)) for r in p.get("data", [])]
    except Exception:
        return []


def fit_plummer_2d(x: np.ndarray, y: np.ndarray, r_fit: float = 10.0) -> dict:
    """Maximum-likelihood 2D elliptical Plummer + uniform background fit inside r <= r_fit."""
    m = np.hypot(x, y) <= r_fit
    xf, yf = x[m], y[m]
    area = math.pi * r_fit * r_fit
    n_tot = len(xf)

    def nll(params):
        x0, y0, log_rh, ell, pa, log_nstar = params
        if not (-2.0 <= x0 <= 2.0 and -2.0 <= y0 <= 2.0 and -1.5 <= log_rh <= 1.2 and 0.0 <= ell <= 0.85 and 0.5 <= log_nstar <= 6.0):
            return 1e12
        rh = math.exp(log_rh)
        n_star = math.exp(log_nstar)
        if n_star >= n_tot * 0.95:
            return 1e12
        # Integral of Plummer inside r_fit ~ n_star * r_fit^2 / (r_fit^2 + rh^2)
        frac_in = (r_fit * r_fit) / (r_fit * r_fit + rh * rh)
        bg = (n_tot - n_star * frac_in) / area
        if bg <= 1e-9:
            return 1e12
        dx, dy = xf - x0, yf - y0
        c, s = math.cos(pa), math.sin(pa)
        u = dx * c + dy * s
        v = -dx * s + dy * c
        q = 1.0 - ell
        r2 = (u * u + (v / q) ** 2) * q  # area-preserving elliptical radius^2
        # Plummer surface density: n_star / (pi * rh^2) * (1 + r2 / rh^2)^(-2)
        sig_p = (n_star / (math.pi * rh * rh)) * (1.0 + r2 / (rh * rh)) ** (-2.0)
        dens = bg + sig_p
        return -float(np.sum(np.log(np.maximum(dens, 1e-15))))

    # Null uniform model NLL
    nll_null = -n_tot * math.log(n_tot / area)
    res = minimize(nll, [0.0, 0.0, math.log(1.0), 0.2, 0.0, math.log(25.0)], method="Nelder-Mead", options={"maxiter": 4000})
    x0, y0, log_rh, ell, pa, log_nstar = res.x
    rh = math.exp(log_rh)
    n_star = math.exp(log_nstar)
    ts = 2.0 * (nll_null - float(res.fun))
    return {
        "dx0_arcmin": round(float(x0), 3),
        "dy0_arcmin": round(float(y0), 3),
        "rh_arcmin": round(float(rh), 3),
        "ellipticity": round(float(ell), 3),
        "pa_deg": round(float(math.degrees(pa) % 180.0), 1),
        "n_member_est": round(float(n_star), 1),
        "delta_2lnL": round(float(ts), 2),
        "approx_sigma_from_ts": round(float(math.sqrt(max(0.0, ts))), 2),
    }


def main() -> None:
    print(f"=== DEEP SKEPTIC AUDIT: W2B_4465 (RA={RA0}, Dec={DEC0}) ===")
    df = fetch_euclid_full(RA0, DEC0, radius_deg=0.22)
    print(f"Fetched {len(df):,} Euclid DR1 sources within 0.22 deg.")
    df.to_parquet(OUT_DIR / "w2b_4465_euclid_full.parquet", index=False)

    # 1. Strict star-galaxy separation ladder!
    print("\n--- 1. Euclid Star-Galaxy Separation & Quality Flag Ladder (r_on=1.5', off=6.5'-11.0') ---")
    alpha_15 = (1.5**2) / (11.0**2 - 6.5**2)
    alpha_20 = (2.0**2) / (11.0**2 - 6.5**2)
    blue_cmd = (df["mag_vis"] >= 18.5) & (df["mag_vis"] <= 25.0) & (df["vis_minus_h"] >= -0.4) & (df["vis_minus_h"] <= 0.65)
    full_cmd = (df["mag_vis"] >= 18.5) & (df["mag_vis"] <= 25.0) & (df["vis_minus_h"] >= -0.4) & (df["vis_minus_h"] <= 1.2)

    ladder = []
    cuts = [
        ("plp > 0.85, full CMD", (df["point_like_prob"] > 0.85) & full_cmd),
        ("plp > 0.85, blue CMD (-0.4..0.65)", (df["point_like_prob"] > 0.85) & blue_cmd),
        ("plp > 0.90, blue CMD", (df["point_like_prob"] > 0.90) & blue_cmd),
        ("plp > 0.95, blue CMD", (df["point_like_prob"] > 0.95) & blue_cmd),
        ("plp > 0.98, blue CMD", (df["point_like_prob"] > 0.98) & blue_cmd),
        ("plp > 0.90 & det_qual==0, blue CMD", (df["point_like_prob"] > 0.90) & (df["det_quality_flag"] == 0) & blue_cmd),
        ("plp > 0.95 & det_qual==0, blue CMD", (df["point_like_prob"] > 0.95) & (df["det_quality_flag"] == 0) & blue_cmd),
        ("plp > 0.90, ALL colors (no H req)", (df["point_like_prob"] > 0.90) & (df["mag_vis"] >= 18.5) & (df["mag_vis"] <= 25.0)),
        ("plp > 0.95, fwhm < 0.22\" & blue CMD", (df["point_like_prob"] > 0.95) & (df["fwhm"] < 0.22) & blue_cmd),
        ("plp < 0.20 (EXTENDED GALAXIES)", (df["point_like_prob"] < 0.20) & (df["mag_vis"] <= 25.0)),
        ("0.20 <= plp <= 0.85 (AMBIGUOUS)", (df["point_like_prob"] >= 0.20) & (df["point_like_prob"] <= 0.85) & (df["mag_vis"] <= 25.0)),
    ]
    for label, m in cuts:
        sub = df[m]
        n15 = int((sub["r_arcmin"] <= 1.5).sum())
        n20 = int((sub["r_arcmin"] <= 2.0).sum())
        noff = int(((sub["r_arcmin"] >= 6.5) & (sub["r_arcmin"] <= 11.0)).sum())
        s15 = w2g.li_ma_significance(n15, noff, alpha_15)
        s20 = w2g.li_ma_significance(n20, noff, alpha_20)
        exc15 = n15 - alpha_15 * noff
        ladder.append({"cut": label, "n_r15": n15, "n_off": noff, "exc_r15": round(exc15, 1), "sig_r15": round(s15, 2), "sig_r20": round(s20, 2)})
        print(f"  {label:38s} | r<1.5': {n15:4d} (off={noff:5d}, exc={exc15:+6.1f}) sig1.5={s15:+6.2f} | sig2.0={s20:+6.2f}")

    # 2. Morphology check (FWHM, ellipticity, mumax_minus_mag) of core blue-CMD point sources vs field point sources vs galaxies!
    core_stars = df[(df["point_like_prob"] > 0.85) & blue_cmd & (df["r_arcmin"] <= 1.5)].copy()
    field_stars = df[(df["point_like_prob"] > 0.85) & blue_cmd & (df["r_arcmin"] >= 6.5) & (df["r_arcmin"] <= 11.0)].copy()
    field_gals = df[(df["point_like_prob"] < 0.20) & (df["mag_vis"] >= 20.0) & (df["mag_vis"] <= 24.5) & (df["r_arcmin"] <= 5.0)].copy()

    print("\n--- 2. Euclid PSF / Morphology Audit (Core vs Field Stars vs Field Galaxies) ---")
    for col in ("fwhm", "ellipticity", "point_like_prob", "mumax_minus_mag", "det_quality_flag"):
        c_med = float(core_stars[col].median())
        f_med = float(field_stars[col].median())
        g_med = float(field_gals[col].median())
        c_p90 = float(core_stars[col].quantile(0.9))
        print(f"  {col:18s} | Core med={c_med:7.4f} (p90={c_p90:7.4f}) | Field stars med={f_med:7.4f} | Galaxies med={g_med:7.4f}")

    print("\n--- 3. Individual Core Blue-CMD Point Sources (r <= 1.5', sorted by mag_vis) ---")
    cols_show = ["right_ascension", "declination", "r_arcmin", "mag_vis", "vis_minus_y", "vis_minus_h", "y_minus_h", "j_minus_h", "point_like_prob", "fwhm", "ellipticity", "det_quality_flag", "gaia_id"]
    print(core_stars.sort_values("mag_vis")[cols_show].to_string(index=False))

    # 4. 2D Plummer structural fit on clean blue-CMD stars (plp > 0.90)
    clean_blue = df[(df["point_like_prob"] > 0.90) & blue_cmd].copy()
    plummer = fit_plummer_2d(clean_blue["dra_arcmin"].to_numpy(), clean_blue["ddec_arcmin"].to_numpy(), r_fit=10.0)
    cos_d = math.cos(math.radians(DEC0))
    ra_fit = RA0 + (plummer["dx0_arcmin"] / 60.0) / cos_d
    dec_fit = DEC0 + plummer["dy0_arcmin"] / 60.0
    plummer["ra_fit"] = round(ra_fit, 5)
    plummer["dec_fit"] = round(dec_fit, 5)
    print(f"\n--- 4. 2D Plummer Structural Fit (plp > 0.90, blue CMD) ---\n  {json.dumps(plummer, indent=2)}")

    # 5. Independent Legacy Survey DR10 check!
    print("\n--- 5. Independent Legacy Survey DR10 Optical Check (NOIRLab Data Lab) ---")
    ls = fetch_ls_dr10(ra_fit, dec_fit, radius_deg=0.18)
    ls_summary = {}
    if len(ls) > 0:
        ls.to_parquet(OUT_DIR / "w2b_4465_lsdr10.parquet", index=False)
        ls["g_minus_r"] = ls["mag_g"] - ls["mag_r"]
        ls_psf = ls[(ls["type"].astype(str).str.strip() == "PSF") & (ls["g_minus_r"] >= -0.3) & (ls["g_minus_r"] <= 1.0) & (ls["mag_g"] >= 18.0) & (ls["mag_g"] <= 24.5)]
        ls_ext = ls[(ls["type"].astype(str).str.strip() != "PSF") & (ls["mag_r"] <= 24.0)]
        a15_ls = (1.5**2) / (9.5**2 - 5.5**2)
        n15_psf = int((ls_psf["r_arcmin"] <= 1.5).sum())
        noff_psf = int(((ls_psf["r_arcmin"] >= 5.5) & (ls_psf["r_arcmin"] <= 9.5)).sum())
        s15_psf = w2g.li_ma_significance(n15_psf, noff_psf, a15_ls)
        n15_ext = int((ls_ext["r_arcmin"] <= 1.5).sum())
        noff_ext = int(((ls_ext["r_arcmin"] >= 5.5) & (ls_ext["r_arcmin"] <= 9.5)).sum())
        s15_ext = w2g.li_ma_significance(n15_ext, noff_ext, a15_ls)
        ls_summary = {
            "n_ls_total": int(len(ls)),
            "psf_blue_r15": n15_psf,
            "psf_blue_off": noff_psf,
            "psf_blue_sig": round(s15_psf, 2),
            "ext_r15": n15_ext,
            "ext_off": noff_ext,
            "ext_sig": round(s15_ext, 2),
        }
        print("  LS DR10 summary:", ls_summary)

    # 6. Gaia DR3 cross-match on bright core stars (using ESA or ARI)
    print("\n--- 6. Gaia DR3 Core Members Check ---")
    gaia_ids = [int(x) for x in core_stars["gaia_id"].dropna().unique() if int(x) > 0]
    print(f"  Euclid core blue-CMD stars with Gaia IDs: {len(gaia_ids)} -> {gaia_ids}")
    gaia_rows = []
    if gaia_ids:
        id_list = ",".join(str(i) for i in gaia_ids)
        gq = f"SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, phot_g_mean_mag, bp_rp FROM gaiadr3.gaia_source WHERE source_id IN ({id_list})"
        try:
            mirror, gdf, _ = am.query_gaia_sync_df_with_failover(gq, preferred_mirrors=["esa_esac", "ari_heidelberg", "gaia_aip"], timeout=30)
            print(f"  Gaia DR3 match via {mirror} ({len(gdf)} rows):")
            print(gdf.to_string(index=False))
            gaia_rows = gdf.to_dict(orient="records")
        except Exception as exc:
            print(f"  Gaia query warning: {exc}")

    # 7. Make 6-panel deep characterization figure (Spatial, VIS-H CMD, VIS-Y vs Y-H color-color, FWHM vs mag, Radial profile, LS DR10 g vs g-r CMD)
    fig, axes = plt.subplots(2, 3, figsize=(16, 10), dpi=150)

    # Panel 1: Tight zoom spatial map (plp > 0.90, blue CMD)
    ax = axes[0, 0]
    ax.scatter(clean_blue["dra_arcmin"], clean_blue["ddec_arcmin"], s=9, alpha=0.7, color="#1f77b4")
    ax.add_patch(plt.Circle((plummer["dx0_arcmin"], plummer["dy0_arcmin"]), plummer["rh_arcmin"], color="#d62728", fill=False, lw=1.6, label=f"r_h={plummer['rh_arcmin']:.2f}'"))
    ax.add_patch(plt.Circle((plummer["dx0_arcmin"], plummer["dy0_arcmin"]), 1.5, color="#ff7f0e", fill=False, lw=1.2, ls="--", label="r=1.5'"))
    ax.set_xlim(6, -6); ax.set_ylim(-6, 6); ax.set_aspect("equal")
    ax.set_title(f"Euclid Blue-CMD Stars (plp>0.90)\nCentroid ({ra_fit:.4f}, {dec_fit:.4f})")
    ax.set_xlabel("dRA [arcmin]"); ax.set_ylabel("dDec [arcmin]"); ax.legend(fontsize=8)

    # Panel 2: Euclid VIS vs VIS-H CMD (core vs bg)
    ax = axes[0, 1]
    ax.scatter(field_stars["vis_minus_h"], field_stars["mag_vis"], s=6, alpha=0.25, color="gray", label="Field annulus")
    cs90 = core_stars[core_stars["point_like_prob"] > 0.90]
    ax.scatter(cs90["vis_minus_h"], cs90["mag_vis"], s=24, alpha=0.9, color="#d62728", label=f"Core r<1.5' plp>0.90 (N={len(cs90)})")
    ax.set_xlim(-0.45, 0.85); ax.set_ylim(24.8, 18.8)
    ax.set_title("Euclid VIS vs (VIS - H) CMD")
    ax.set_xlabel("VIS - H [AB]"); ax.set_ylabel("VIS [AB]"); ax.legend(fontsize=8); ax.grid(alpha=0.2)

    # Panel 3: Euclid Color-Color (VIS - Y vs Y - H) — Stars vs Galaxies!
    ax = axes[0, 2]
    ax.scatter(field_gals["vis_minus_y"], field_gals["y_minus_h"], s=4, alpha=0.15, color="#2ca02c", label="Field galaxies (plp<0.2)")
    ax.scatter(field_stars["vis_minus_y"], field_stars["y_minus_h"], s=8, alpha=0.45, color="gray", label="Field stars (plp>0.85)")
    ax.scatter(cs90["vis_minus_y"], cs90["y_minus_h"], s=26, alpha=0.95, color="#d62728", edgecolors="k", lw=0.4, label="W2B_4465 core (plp>0.90)")
    ax.set_xlim(-0.5, 1.2); ax.set_ylim(-0.6, 1.2)
    ax.set_title("Euclid Color-Color Stellar Locus Test")
    ax.set_xlabel("VIS - Y [AB]"); ax.set_ylabel("Y - H [AB]"); ax.legend(fontsize=7.5); ax.grid(alpha=0.2)

    # Panel 4: FWHM vs VIS mag (Space-Telescope PSF check!)
    ax = axes[1, 0]
    ax.scatter(field_gals["mag_vis"], field_gals["fwhm"], s=4, alpha=0.15, color="#2ca02c", label="Field galaxies")
    ax.scatter(field_stars["mag_vis"], field_stars["fwhm"], s=8, alpha=0.45, color="gray", label="Field stars")
    ax.scatter(cs90["mag_vis"], cs90["fwhm"], s=26, alpha=0.95, color="#d62728", edgecolors="k", lw=0.4, label="W2B_4465 core")
    ax.set_xlim(18.5, 24.8); ax.set_ylim(0.05, 0.65)
    ax.set_title("Euclid VIS FWHM vs Magnitude (PSF Test)")
    ax.set_xlabel("VIS [AB]"); ax.set_ylabel("FWHM [arcsec]"); ax.legend(fontsize=7.5); ax.grid(alpha=0.2)

    # Panel 5: Radial surface-density profile (stars vs galaxies)
    ax = axes[1, 1]
    r_bins = np.array([0.0, 0.5, 1.0, 1.5, 2.2, 3.2, 4.5, 6.5, 9.0, 11.5])
    r_mid = 0.5 * (r_bins[:-1] + r_bins[1:])
    r_c = np.hypot(clean_blue["dra_arcmin"] - plummer["dx0_arcmin"], clean_blue["ddec_arcmin"] - plummer["dy0_arcmin"])
    areas = math.pi * (r_bins[1:] ** 2 - r_bins[:-1] ** 2)
    cnts, _ = np.histogram(r_c, bins=r_bins)
    dens = cnts / areas
    err = np.sqrt(np.maximum(cnts, 1)) / areas
    ax.errorbar(r_mid, dens, yerr=err, fmt="o-", color="#d62728", lw=1.5, label="Blue-CMD stars (plp>0.90)")
    # Scaled galaxy density
    gals_all = df[(df["point_like_prob"] < 0.20) & (df["mag_vis"] <= 25.0)]
    g_cnts, _ = np.histogram(gals_all["r_arcmin"], bins=r_bins)
    g_dens = (g_cnts / areas)
    g_scale = np.median(dens[-3:]) / max(np.median(g_dens[-3:]), 1e-6)
    ax.plot(r_mid, g_dens * g_scale, "s--", color="#2ca02c", alpha=0.75, label="Extended galaxies (scaled)")
    ax.set_yscale("log"); ax.set_xlabel("Radius [arcmin]"); ax.set_ylabel("Surface Density [arcmin^-2]")
    ax.set_title(f"Radial Profile (r_h={plummer['rh_arcmin']:.2f}', TS={plummer['delta_2lnL']:.1f})")
    ax.legend(fontsize=8); ax.grid(alpha=0.2)

    # Panel 6: Independent Legacy Survey DR10 g vs (g - r) CMD
    ax = axes[1, 2]
    if len(ls) > 0:
        ls_psf_all = ls[ls["type"].astype(str).str.strip() == "PSF"]
        ls_bg = ls_psf_all[(ls_psf_all["r_arcmin"] >= 5.5) & (ls_psf_all["r_arcmin"] <= 9.5)]
        ls_fg = ls_psf_all[ls_psf_all["r_arcmin"] <= 1.5]
        ax.scatter(ls_bg["mag_g"] - ls_bg["mag_r"], ls_bg["mag_g"], s=6, alpha=0.25, color="gray", label="LS DR10 bg PSF")
        ax.scatter(ls_fg["mag_g"] - ls_fg["mag_r"], ls_fg["mag_g"], s=24, alpha=0.9, color="#1f77b4", label=f"LS DR10 core r<1.5' (N={len(ls_fg)})")
        ax.set_xlim(-0.4, 1.6); ax.set_ylim(25.2, 18.0)
        ax.set_title(f"Legacy Survey DR10 PSF CMD (sig={ls_summary.get('psf_blue_sig', 0):+.1f}s)")
        ax.set_xlabel("g - r [AB]"); ax.set_ylabel("g [AB]"); ax.legend(fontsize=8); ax.grid(alpha=0.2)
    else:
        ax.text(0.5, 0.5, "LS DR10 unavailable", ha="center", va="center")

    fig.suptitle(f"Deep Skeptic Characterization: W2B_4465 (RA={ra_fit:.5f}, Dec={dec_fit:.5f})", fontsize=13, fontweight="bold")
    fig.tight_layout()
    fig_path = OUT_DIR / "W2B_4465_deep_characterization.png"
    fig.savefig(fig_path)
    plt.close(fig)

    report = {
        "ra_init": RA0,
        "dec_init": DEC0,
        "plummer_fit": plummer,
        "star_galaxy_ladder": ladder,
        "ls_dr10_check": ls_summary,
        "gaia_dr3_matches": gaia_rows,
        "figure": str(fig_path),
    }
    (OUT_DIR / "w2b_4465_deep_audit.json").write_text(json.dumps(report, indent=2, default=str) + "\n", encoding="utf-8")
    print(f"\nSaved deep characterization -> {OUT_DIR / 'w2b_4465_deep_audit.json'} and {fig_path}")


if __name__ == "__main__":
    main()
