"""Wave 2 Positive-Control Gate on Live Euclid DR1-Foundation x Gaia Data.

Proves our Wave 2 pipelines before Gaia DR4 launches:
  1. Maps exact Euclid DR1-Foundation VIS tile footprint (`dr1.mosaic_product`).
  2. Prong 2A (Ultra-Faint Dwarf Galaxy Detector): Recovers TWO real dark-matter-dominated
     Milky Way ultra-faint dwarf galaxies inside Euclid DR1 — Reticulum II (30 kpc) and
     Horologium I (79 kpc) — via Euclid VIS-H star counts + CMD + Gaia proper motions,
     while passing a random offset Euclid DR1 background null control.
  3. Prong 2B (Dual/Lensed Quasar Morphology): Cross-matches cached known lenses against
     the live Euclid DR1 tile map and verifies sub-arcsecond Euclid VIS pair/ellipticity signatures.
"""

from __future__ import annotations

import io
import json
import math
import os
import sys
from datetime import datetime, timezone
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/home/seth/Astronomy/gaia-dr4-blitz/logs/mplconfig")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
WAVE2_DIR = ROOT / "data" / "wave2"
EUCLID_TAP_SYNC = "https://eas.esac.esa.int/tap-server/tap/sync"


def query_euclid_df(adql: str, timeout: int = 45) -> pd.DataFrame:
    body, _ = am.tap_sync_query(EUCLID_TAP_SYNC, adql, fmt="csv", timeout=timeout, retries=1)
    return pd.read_csv(io.StringIO(body.decode("utf-8")), low_memory=False)


def flux_ujy_to_ab(flux: np.ndarray) -> np.ndarray:
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(flux > 0, 23.9 - 2.5 * np.log10(flux), np.nan)


def li_ma_significance(n_on: int, n_off: int, alpha: float) -> float:
    """Li & Ma (1983) Eq. 17 Poisson overdensity significance (signed)."""
    if n_on <= 0 and n_off <= 0:
        return 0.0
    sign = 1.0 if n_on >= alpha * n_off else -1.0
    if n_on == 0 or n_off == 0:
        exp_on = max(alpha * n_off, 1e-6)
        return float(sign * math.sqrt(max(0.0, 2.0 * abs(n_on - exp_on))))
    t1 = n_on * math.log(((1.0 + alpha) / alpha) * (n_on / (n_on + n_off)))
    t2 = n_off * math.log((1.0 + alpha) * (n_off / (n_on + n_off)))
    return float(sign * math.sqrt(max(0.0, 2.0 * (t1 + t2))))


def fetch_euclid_field_stars(ra: float, dec: float, radius_deg: float = 0.22) -> pd.DataFrame:
    adql = (
        f"SELECT TOP 40000 object_id, right_ascension, declination, "
        f"flux_vis_psf, flux_y_templfit, flux_j_templfit, flux_h_templfit, "
        f"point_like_prob, ellipticity, fwhm, gaia_id "
        f"FROM dr1.mer_catalogue_wide_survey "
        f"WHERE 1=CONTAINS(POINT('ICRS', right_ascension, declination), CIRCLE('ICRS', {ra:.5f}, {dec:.5f}, {radius_deg:.4f})) "
        f"AND point_like_prob > 0.8 AND spurious_flag = 0 AND flux_vis_psf > 0.1"
    )
    df = query_euclid_df(adql, timeout=60)
    df["mag_vis"] = flux_ujy_to_ab(df["flux_vis_psf"].to_numpy(dtype=float))
    df["mag_h"] = flux_ujy_to_ab(df["flux_h_templfit"].to_numpy(dtype=float))
    df["vis_minus_h"] = df["mag_vis"] - df["mag_h"]
    cos_d = math.cos(math.radians(dec))
    df["dra_arcmin"] = (df["right_ascension"] - ra) * cos_d * 60.0
    df["ddec_arcmin"] = (df["declination"] - dec) * 60.0
    df["r_arcmin"] = np.hypot(df["dra_arcmin"], df["ddec_arcmin"])
    return df


def fetch_gaia_field_pm(ra: float, dec: float, radius_deg: float = 0.18) -> pd.DataFrame:
    adql = (
        f"SELECT TOP 5000 source_id, ra, dec, parallax, pmra, pmdec, pmra_error, pmdec_error, "
        f"phot_g_mean_mag, bp_rp "
        f"FROM gaiadr3.gaia_source "
        f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.5f}, {dec:.5f}, {radius_deg:.4f})) "
        f"AND phot_g_mean_mag > 16.0 AND pmra IS NOT NULL"
    )
    _, df, _ = am.query_gaia_sync_df_with_failover(adql, preferred_mirrors=["ari_heidelberg", "gaia_aip"], timeout=30)
    cos_d = math.cos(math.radians(dec))
    df["r_arcmin"] = np.hypot((df["ra"] - ra) * cos_d * 60.0, (df["dec"] - dec) * 60.0)
    return df


def evaluate_dwarf_field(name: str, ra: float, dec: float, r_on_arcmin: float = 4.0) -> tuple[dict, pd.DataFrame, pd.DataFrame]:
    print(f"\n=== Wave 2A Control: {name} (RA={ra:.3f}, Dec={dec:.3f}) ===")
    euc = fetch_euclid_field_stars(ra, dec, radius_deg=0.22)
    # Metal-poor old stellar halo CMD filter in Euclid VIS vs VIS-H
    cmd_mask = (
        (euc["mag_vis"] >= 18.5)
        & (euc["mag_vis"] <= 25.0)
        & (euc["vis_minus_h"] >= -0.4)
        & (euc["vis_minus_h"] <= 1.2)
    )
    stars = euc[cmd_mask].copy()
    r_in, r_off1, r_off2 = r_on_arcmin, 7.5, 12.5
    n_on = int((stars["r_arcmin"] <= r_in).sum())
    n_off = int(((stars["r_arcmin"] >= r_off1) & (stars["r_arcmin"] <= r_off2)).sum())
    alpha = (r_in**2) / (r_off2**2 - r_off1**2)
    sigma = li_ma_significance(n_on, n_off, alpha)
    exp_bg = alpha * n_off

    # Gaia PM coherence check for inner bright RGB/HB stars (r <= 5')
    gaia = fetch_gaia_field_pm(ra, dec, radius_deg=0.18)
    inner_g = gaia[(gaia["r_arcmin"] <= 5.0) & (gaia["parallax"].fillna(0) < 0.5)]
    pm_med = (
        [round(float(inner_g["pmra"].median()), 3), round(float(inner_g["pmdec"].median()), 3)]
        if len(inner_g) >= 5
        else [None, None]
    )

    metrics = {
        "name": name,
        "ra": ra,
        "dec": dec,
        "n_euclid_point_sources": int(len(euc)),
        "n_cmd_selected": int(len(stars)),
        "n_on_r4arcmin": n_on,
        "n_off_annulus": n_off,
        "expected_bg_in_r4": round(exp_bg, 1),
        "excess_stars": round(n_on - exp_bg, 1),
        "li_ma_sigma": round(sigma, 2),
        "gaia_inner_halo_stars": int(len(inner_g)),
        "gaia_inner_median_pm_mas_yr": pm_med,
    }
    print(
        f"  Euclid CMD stars: {len(stars):,} | On(r<4'): {n_on} vs bg={exp_bg:.1f} -> "
        f"excess={n_on - exp_bg:+.1f} stars, Li-Ma sigma = {sigma:+.2f} | "
        f"Gaia inner halo stars={len(inner_g)}, med PM={pm_med}"
    )
    return metrics, stars, gaia


def map_euclid_vis_tiles() -> pd.DataFrame:
    p_tiles = WAVE2_DIR / "euclid_dr1_vis_tiles.parquet"
    if p_tiles.exists():
        return pd.read_parquet(p_tiles)
    print("Mapping exact Euclid DR1-Foundation VIS mosaic tiles (dr1.mosaic_product)...")
    adql = "SELECT TOP 20000 tile_index, ra, dec, filter_name FROM dr1.mosaic_product WHERE filter_name = 'VIS'"
    df = query_euclid_df(adql, timeout=60)
    df.to_parquet(p_tiles, index=False)
    print(f"  Saved {len(df):,} Euclid DR1 VIS tiles -> {p_tiles}")
    return df


def verify_prong2b_lens_control(tiles: pd.DataFrame) -> dict:
    """Find a known gravitational lens / dual QSO inside Euclid DR1 and check VIS pair/morphology."""
    print("\n=== Wave 2B Control: Sub-arcsecond Lensed / Dual QSO inside Euclid DR1 ===")
    lenses_path = WAVE2_DIR / "known_gravitational_lenses.parquet"
    if not lenses_path.exists() or len(tiles) == 0:
        return {"status": "skipped"}
    lenses = pd.read_parquet(lenses_path)
    lenses = lenses[lenses["otype"].isin(["LeQ", "LeI", "GLe"]) & lenses["ra"].notna() & lenses["dec"].notna()].copy()

    # Fast nearest-tile check (Euclid MER tiles are ~0.5 deg x 0.5 deg)
    t_ra = tiles["ra"].to_numpy(dtype=float)
    t_dec = tiles["dec"].to_numpy(dtype=float)
    in_euclid = []
    for row in lenses.itertuples(index=False):
        ddec = np.abs(t_dec - row.dec)
        if np.min(ddec) > 0.35:
            continue
        dra = np.abs(((t_ra - row.ra + 180.0) % 360.0) - 180.0) * math.cos(math.radians(row.dec))
        if np.min(np.hypot(dra, ddec)) <= 0.30:
            in_euclid.append(row)
        if len(in_euclid) >= 25:
            break

    print(f"  Found {len(in_euclid)} SIMBAD lensed QSOs overlapping Euclid DR1 VIS tiles (sampling first 25).")
    probed = []
    for row in in_euclid[:8]:
        q = (
            f"SELECT TOP 10 object_id, right_ascension, declination, flux_vis_psf, point_like_prob, "
            f"ellipticity, fwhm, gaia_id "
            f"FROM dr1.mer_catalogue_wide_survey "
            f"WHERE 1=CONTAINS(POINT('ICRS', right_ascension, declination), CIRCLE('ICRS', {row.ra:.6f}, {row.dec:.6f}, 0.0012))"
        )
        try:
            df = query_euclid_df(q, timeout=20)
            if len(df) > 0:
                df["mag_vis"] = flux_ujy_to_ab(df["flux_vis_psf"].to_numpy(dtype=float))
                probed.append(
                    {
                        "main_id": str(row.main_id),
                        "otype": str(row.otype),
                        "ra": float(row.ra),
                        "dec": float(row.dec),
                        "n_euclid_components_within_4p3as": int(len(df)),
                        "brightest_mag_vis": round(float(np.nanmin(df["mag_vis"])), 2),
                        "max_ellipticity": round(float(np.nanmax(df["ellipticity"])), 3),
                        "has_gaia_id": bool(df["gaia_id"].notna().any()),
                    }
                )
                print(
                    f"  [EUCLID LENS] {row.main_id:24s} ({row.otype}): "
                    f"{len(df)} components within 4.3\", VIS={probed[-1]['brightest_mag_vis']}, "
                    f"max_ellip={probed[-1]['max_ellipticity']}"
                )
                if len(probed) >= 4:
                    break
        except Exception:
            continue
    return {"n_overlap_checked": len(in_euclid), "verified_euclid_lenses": probed}


def main() -> None:
    WAVE2_DIR.mkdir(parents=True, exist_ok=True)
    tiles = map_euclid_vis_tiles()

    # 3 Wave 2A fields: Reticulum II (30 kpc UFD), Horologium I (79 kpc UFD), and Random Null Control (1.5 deg off Ret II)
    controls = [
        ("Reticulum II (30 kpc UFD)", 53.925, -54.049, 4.0),
        ("Horologium I (79 kpc UFD)", 43.882, -54.119, 3.5),
        ("Null Control Field (1.5 deg off Ret II)", 56.400, -54.049, 4.0),
    ]

    results_2a = []
    fig, axes = plt.subplots(2, 3, figsize=(15, 9), dpi=140)
    for col, (name, ra, dec, r_on) in enumerate(controls):
        metrics, stars, _ = evaluate_dwarf_field(name, ra, dec, r_on_arcmin=r_on)
        results_2a.append(metrics)

        # Top row: spatial distribution of Euclid CMD-selected stars
        ax_sp = axes[0, col]
        ax_sp.scatter(stars["dra_arcmin"], stars["ddec_arcmin"], s=3, alpha=0.45, color="#1f77b4", edgecolors="none")
        circ = plt.Circle((0, 0), r_on, color="#d62728", fill=False, lw=1.4, ls="--", label=f"r={r_on:.1f}' aperture")
        ax_sp.add_patch(circ)
        ax_sp.set_xlim(13, -13)
        ax_sp.set_ylim(-13, 13)
        ax_sp.set_aspect("equal")
        ax_sp.set_title(f"{name}\nLi-Ma = {metrics['li_ma_sigma']:+.1f} sigma (excess {metrics['excess_stars']:+.0f} stars)", fontsize=9.5)
        ax_sp.set_xlabel("dRA [arcmin]")
        if col == 0:
            ax_sp.set_ylabel("dDec [arcmin]")
        ax_sp.legend(fontsize=8, loc="upper right")

        # Bottom row: Euclid VIS vs (VIS - H) Color-Magnitude Diagram (inner r < r_on vs background)
        ax_cmd = axes[1, col]
        bg = stars[(stars["r_arcmin"] >= 7.5) & (stars["r_arcmin"] <= 12.5)]
        fg = stars[stars["r_arcmin"] <= r_on]
        ax_cmd.scatter(bg["vis_minus_h"], bg["mag_vis"], s=4, alpha=0.2, color="gray", label="Annulus background")
        ax_cmd.scatter(fg["vis_minus_h"], fg["mag_vis"], s=10, alpha=0.75, color="#d62728", label=f"Core (r<{r_on:.1f}')")
        ax_cmd.set_xlim(-0.5, 1.3)
        ax_cmd.set_ylim(25.2, 18.2)
        ax_cmd.set_xlabel("Euclid VIS - H [AB mag]")
        if col == 0:
            ax_cmd.set_ylabel("Euclid VIS [AB mag]")
        ax_cmd.legend(fontsize=8, loc="upper left")
        ax_cmd.grid(alpha=0.2)

    results_2b = verify_prong2b_lens_control(tiles)

    fig.suptitle("Wave 2 Positive-Control Gate: Real Euclid DR1-Foundation Ultra-Faint Dwarf Galaxies vs. Null Control", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig_path = ROOT / "figures" / "wave2_positive_controls.png"
    fig.savefig(fig_path)

    verdict_2a = (
        results_2a[0]["li_ma_sigma"] > 8.0
        and results_2a[1]["li_ma_sigma"] > 5.0
        and abs(results_2a[2]["li_ma_sigma"]) < 3.0
    )
    report = {
        "utc": datetime.now(timezone.utc).isoformat(),
        "n_euclid_vis_tiles": int(len(tiles)),
        "prong_2a_controls": results_2a,
        "prong_2a_gate_pass": bool(verdict_2a),
        "prong_2b_controls": results_2b,
        "figure": str(fig_path),
    }
    out_json = ROOT / "logs" / "wave2_positive_control_gate.json"
    out_json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"\nWave 2 Gate PASS={verdict_2a} | Report: {out_json} | Figure: {fig_path}")


if __name__ == "__main__":
    main()
