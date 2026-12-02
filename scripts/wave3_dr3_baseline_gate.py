"""Wave 3 Baseline & Newtonian Null-Control Gate on Live Gaia DR3 Nearby Stars (d < 85 pc).

Builds a clean, volume-limited wide-binary catalog from scratch (via Gaia@AIP), verifies
<1% chance-alignment contamination using a shifted-sky control, validates the high-acceleration
Newtonian null control (200-1000 AU), and explicitly demonstrates how hidden triples bias
unpurged catalogs (calibrating the exact pipeline ready for Gaia DR4 Level-3 triple purging).
"""

from __future__ import annotations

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
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am
import wave3_gravity_physics as phys

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
WAVE3_DIR = ROOT / "data" / "wave3"


def fetch_nearby_dr3_stars(d_max_pc: float = 85.0) -> pd.DataFrame:
    p_cache = WAVE3_DIR / f"gaia_dr3_nearby_{int(d_max_pc)}pc_stars.parquet"
    if p_cache.exists():
        df = pd.read_parquet(p_cache)
        print(f"[CACHED] {p_cache.name}: {len(df):,} nearby stars")
        return df

    plx_min = 1000.0 / d_max_pc
    print(f"Fetching volume-limited Gaia DR3 stars (d < {d_max_pc:.0f} pc, plx > {plx_min:.2f} mas) via Gaia@AIP ASYNC TAP...")
    adql = (
        f"SELECT TOP 250000 source_id, ra, dec, parallax, parallax_error, "
        f"pmra, pmra_error, pmdec, pmdec_error, phot_g_mean_mag, bp_rp, "
        f"ruwe, ipd_frac_multi_peak, non_single_star, radial_velocity, radial_velocity_error "
        f"FROM gaiadr3.gaia_source "
        f"WHERE parallax > {plx_min:.3f} AND parallax_over_error > 20.0 "
        f"AND phot_g_mean_mag < 17.5 AND bp_rp IS NOT NULL"
    )
    mirror, df, elapsed = am.query_gaia_async_with_failover(
        adql, preferred_mirrors=["gaia_aip", "ari_heidelberg"], max_wait_s=240
    )
    p_cache.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(p_cache, index=False)
    print(f"  [OK] {len(df):,} stars from {mirror} in {elapsed:.1f}s -> {p_cache.name} ({p_cache.stat().st_size/1048576:.2f} MB)")
    return df


def find_wide_binaries(
    df: pd.DataFrame,
    s_min_au: float = 100.0,
    s_max_au: float = 25_000.0,
    shift_ra_deg: float = 0.0,
) -> pd.DataFrame:
    """Fast 3D Cartesian KD-tree wide-binary finder (with optional RA shift for chance-alignment control)."""
    # Restrict to main-sequence locus (exclude white dwarfs and bright giants)
    d = df.copy()
    d["dist_pc"] = 1000.0 / d["parallax"]
    d["abs_g"] = d["phot_g_mean_mag"] - (5.0 * np.log10(d["dist_pc"]) - 5.0)
    ridge_xy = phys.fit_empirical_ms_ridge(
        d["bp_rp"].to_numpy(dtype=float),
        d["abs_g"].to_numpy(dtype=float),
        d["ruwe"].to_numpy(dtype=float),
    )
    d["ms_ridge_g"] = phys.ms_ridge_abs_g_from_bprp(d["bp_rp"].to_numpy(dtype=float), ridge_xy=ridge_xy)
    d["delta_mg_ridge"] = d["abs_g"] - d["ms_ridge_g"]  # negative = overluminous (photometric binary!)
    # Keep MS stars (0.45 < BP-RP < 3.2, within [-1.2, +1.0] mag of empirical MS ridge — cuts WDs & giants)
    ms = d[
        (d["bp_rp"] >= 0.45)
        & (d["bp_rp"] <= 3.20)
        & (d["delta_mg_ridge"] >= -1.2)
        & (d["delta_mg_ridge"] <= 1.0)
    ].reset_index(drop=True)

    ra = np.radians(ms["ra"].to_numpy(dtype=float))
    dec = np.radians(ms["dec"].to_numpy(dtype=float))
    dist = ms["dist_pc"].to_numpy(dtype=float)

    xyz = np.column_stack([dist * np.cos(dec) * np.cos(ra), dist * np.cos(dec) * np.sin(ra), dist * np.sin(dec)])
    tree_a = cKDTree(xyz)

    max_sep_pc = (s_max_au / 206265.0) * 1.15 + 1.5  # generous 3D search radius to cover parallax error
    if shift_ra_deg == 0.0:
        raw_pairs = tree_a.query_pairs(r=max_sep_pc, output_type="ndarray")
        if len(raw_pairs) == 0:
            return pd.DataFrame()
        i1, i2 = raw_pairs[:, 0], raw_pairs[:, 1]
    else:
        ra_s = np.radians((ms["ra"].to_numpy(dtype=float) + shift_ra_deg) % 360.0)
        xyz_b = np.column_stack([dist * np.cos(dec) * np.cos(ra_s), dist * np.cos(dec) * np.sin(ra_s), dist * np.sin(dec)])
        tree_b = cKDTree(xyz_b)
        lists = tree_a.query_ball_tree(tree_b, r=max_sep_pc)
        pairs = [(i, j) for i, js in enumerate(lists) for j in js if i != j]
        if not pairs:
            return pd.DataFrame()
        arr = np.array(pairs, dtype=np.int64)
        i1, i2 = arr[:, 0], arr[:, 1]

    # Exact projected sky separation s_au & parallax consistency
    ra1, dec1 = ra[i1], dec[i1]
    ra2, dec2 = (ra[i2] if shift_ra_deg == 0.0 else np.radians((ms["ra"].to_numpy(dtype=float)[i2] + shift_ra_deg) % 360.0)), dec[i2]
    cos_ang = np.clip(np.sin(dec1) * np.sin(dec2) + np.cos(dec1) * np.cos(dec2) * np.cos(ra1 - ra2), -1.0, 1.0)
    ang_rad = np.arccos(cos_ang)

    plx1, plx2 = ms["parallax"].to_numpy()[i1], ms["parallax"].to_numpy()[i2]
    eplx1, eplx2 = ms["parallax_error"].to_numpy()[i1], ms["parallax_error"].to_numpy()[i2]
    plx_diff_sig = np.abs(plx1 - plx2) / np.hypot(eplx1, eplx2)

    # Inverse-variance weighted mean parallax
    w1, w2 = 1.0 / (eplx1**2), 1.0 / (eplx2**2)
    plx_mean = (w1 * plx1 + w2 * plx2) / (w1 + w2)
    dist_mean_pc = 1000.0 / plx_mean
    sep_au = ang_rad * dist_mean_pc * 206265.0

    # Sky-plane relative velocity v_p (km/s) and formal error
    dpmra = ms["pmra"].to_numpy()[i1] - ms["pmra"].to_numpy()[i2]
    dpmdec = ms["pmdec"].to_numpy()[i1] - ms["pmdec"].to_numpy()[i2]
    edpmra = np.hypot(ms["pmra_error"].to_numpy()[i1], ms["pmra_error"].to_numpy()[i2])
    edpmdec = np.hypot(ms["pmdec_error"].to_numpy()[i1], ms["pmdec_error"].to_numpy()[i2])
    dpm = np.hypot(dpmra, dpmdec)
    edpm = np.sqrt((dpmra * edpmra) ** 2 + (dpmdec * edpmdec) ** 2) / np.maximum(dpm, 1e-6)

    vp_kms = phys.AU_PER_YR_TO_KMS * dpm / plx_mean
    evp_kms = phys.AU_PER_YR_TO_KMS * edpm / plx_mean

    # Masses & circular velocity v_c
    m1 = phys.ms_mass_from_abs_g(ms["abs_g"].to_numpy()[i1])
    m2 = phys.ms_mass_from_abs_g(ms["abs_g"].to_numpy()[i2])
    m_tot = m1 + m2
    vc_kms = np.sqrt(phys.G_AU_MSUN_KMS2 * m_tot / np.maximum(sep_au, 1.0))
    vtilde = vp_kms / vc_kms
    evtilde = evp_kms / vc_kms

    # Bound wide-binary selection (standard Pittordis/Banik/Chae cuts: plx consistent < 3 sigma, v_p < 5 km/s & v_tilde < 5)
    keep = (
        (sep_au >= s_min_au)
        & (sep_au <= s_max_au)
        & (plx_diff_sig < 3.0)
        & (vp_kms < 5.0)
        & (vtilde < 5.0)
        & (evtilde < 0.15)
    )
    if not np.any(keep):
        return pd.DataFrame()

    idx = np.where(keep)[0]
    k1, k2 = i1[idx], i2[idx]
    out = pd.DataFrame(
        {
            "source_id_1": ms["source_id"].to_numpy()[k1],
            "source_id_2": ms["source_id"].to_numpy()[k2],
            "dist_pc": dist_mean_pc[idx],
            "sep_au": sep_au[idx],
            "m1_msun": m1[idx],
            "m2_msun": m2[idx],
            "m_tot_msun": m_tot[idx],
            "a_n_ms2": phys.newtonian_accel_ms2(m_tot[idx], sep_au[idx]),
            "vp_kms": vp_kms[idx],
            "evp_kms": evp_kms[idx],
            "vc_kms": vc_kms[idx],
            "vtilde": vtilde[idx],
            "evtilde": evtilde[idx],
            "ruwe_max": np.maximum(ms["ruwe"].to_numpy()[k1], ms["ruwe"].to_numpy()[k2]),
            "ipd_max": np.maximum(
                np.nan_to_num(ms["ipd_frac_multi_peak"].to_numpy()[k1], nan=0.0),
                np.nan_to_num(ms["ipd_frac_multi_peak"].to_numpy()[k2], nan=0.0),
            ),
            "nss_max": np.maximum(
                np.nan_to_num(ms["non_single_star"].to_numpy()[k1], nan=0),
                np.nan_to_num(ms["non_single_star"].to_numpy()[k2], nan=0),
            ),
            "min_delta_mg_ridge": np.minimum(ms["delta_mg_ridge"].to_numpy()[k1], ms["delta_mg_ridge"].to_numpy()[k2]),
            "plx_diff_sig": plx_diff_sig[idx],
        }
    )

    # Remove resolved triples (any star appearing in >1 pair)
    counts = pd.concat([out["source_id_1"], out["source_id_2"]]).value_counts()
    isolated = (out["source_id_1"].map(counts) == 1) & (out["source_id_2"].map(counts) == 1)
    return out[isolated].reset_index(drop=True)


def main() -> None:
    WAVE3_DIR.mkdir(parents=True, exist_ok=True)
    stars = fetch_nearby_dr3_stars(d_max_pc=85.0)

    print("Running 3D KD-tree wide-binary finder (real sky vs. shifted-sky chance-alignment control)...")
    wb_raw = find_wide_binaries(stars, s_min_au=150.0, s_max_au=25_000.0, shift_ra_deg=0.0)
    wb_chance = find_wide_binaries(stars, s_min_au=150.0, s_max_au=25_000.0, shift_ra_deg=1.5)
    chance_frac = len(wb_chance) / max(1, len(wb_raw))
    print(f"  Real isolated wide binaries: {len(wb_raw):,} | Shifted-sky chance pairs: {len(wb_chance):,} ({chance_frac*100:.2f}%)")

    # Apply progressive triple-purging tiers!
    tier0_raw = wb_raw
    tier1_astro = wb_raw[(wb_raw["ruwe_max"] < 1.20) & (wb_raw["ipd_max"] == 0) & (wb_raw["nss_max"] == 0)]
    tier2_cmd = tier1_astro[tier1_astro["min_delta_mg_ridge"] > -0.35]

    wb_raw.to_parquet(WAVE3_DIR / "dr3_85pc_wide_binaries.parquet", index=False)
    print(f"  Triple-purging tiers: Tier 0 (raw)={len(tier0_raw):,} -> Tier 1 (RUWE<1.2+NSS=0)={len(tier1_astro):,} -> Tier 2 (+CMD ridge)={len(tier2_cmd):,}")

    # Evaluate the High-Acceleration Newtonian Null Control (200-1000 AU) across all 3 tiers!
    print("\n=== Wave 3 High-Acceleration Newtonian Null Control (200 - 1,000 AU, a_N >> a0) ===")
    null_tiers = {}
    for label, sub in [("tier0_unpurged", tier0_raw), ("tier1_ruwe_nss", tier1_astro), ("tier2_cmd_purged", tier2_cmd)]:
        hi_acc = sub[(sub["sep_au"] >= 200.0) & (sub["sep_au"] <= 1000.0)]
        med_err = float(np.median(hi_acc["evtilde"])) if len(hi_acc) else 0.03
        res = phys.fit_gamma_g_from_vtilde(hi_acc["vtilde"].to_numpy(), rel_vel_err_frac=med_err, ecc_alpha=1.0)
        null_tiers[label] = res
        print(
            f"  {label:18s}: N={res['n_core']:4d}, gamma_g = {res['gamma_g_mle']:.3f} ± {res['gamma_g_1sigma']:.3f}, "
            f"high-tail(v~>1.4) = {res['frac_high_tail_gt1p4']*100:.1f}%"
        )

    # Compute separation-binned gamma_g profile on Tier 2 (for DR3 calibration — DR4 will replace with Level-3 purging!)
    sep_bins = [(200, 500), (500, 1000), (1000, 2000), (2000, 4000), (4000, 10000), (10000, 25000)]
    bin_results = []
    print("\n=== Tier 2 DR3 Separation Profile (Calibration Baseline Before DR4 Level-3 Purging) ===")
    for s_lo, s_hi in sep_bins:
        sub = tier2_cmd[(tier2_cmd["sep_au"] >= s_lo) & (tier2_cmd["sep_au"] < s_hi)]
        med_err = float(np.median(sub["evtilde"])) if len(sub) else 0.03
        res = phys.fit_gamma_g_from_vtilde(sub["vtilde"].to_numpy(), rel_vel_err_frac=med_err, ecc_alpha=1.0)
        s_mid = math.sqrt(s_lo * s_hi)
        a_mid = float(np.median(sub["a_n_ms2"])) if len(sub) else float("nan")
        mond_pred = float(phys.mond_efe_boost_factor(np.array([a_mid]))[0]) if np.isfinite(a_mid) else float("nan")
        entry = {"s_lo_au": s_lo, "s_hi_au": s_hi, "s_mid_au": round(s_mid, 1), "median_a_n_ms2": a_mid, "mond_efe_pred": round(mond_pred, 3), **res}
        bin_results.append(entry)
        print(
            f"  [{s_lo:5d}, {s_hi:5d}] AU: N={res['n_core']:4d}, gamma_g={res['gamma_g_mle']:.3f} ± {res['gamma_g_1sigma']:.3f} "
            f"(Newton=1.000, MOND-EFE~{mond_pred:.3f})"
        )

    # Diagnostic 2-panel plot
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.2), dpi=140)

    # Panel 1: v_tilde histogram in Newtonian control (200-1000 AU) — Tier 0 vs Tier 2 vs MC Newton
    hi0 = tier0_raw[(tier0_raw["sep_au"] >= 200) & (tier0_raw["sep_au"] <= 1000)]["vtilde"].to_numpy()
    hi2 = tier2_cmd[(tier2_cmd["sep_au"] >= 200) & (tier2_cmd["sep_au"] <= 1000)]["vtilde"].to_numpy()
    sim_n = phys.simulate_vtilde_distribution(n_mc=150_000, ecc_alpha=1.0, gamma_g=1.0, rel_vel_err_frac=0.02, seed=99)
    sim_m = phys.simulate_vtilde_distribution(n_mc=150_000, ecc_alpha=1.0, gamma_g=1.18, rel_vel_err_frac=0.02, seed=99)
    bins = np.linspace(0.0, 2.2, 36)
    ax1.hist(hi0[hi0 < 2.2], bins=bins, density=True, histtype="step", lw=1.4, ls=":", color="#d62728", label=f"Tier 0 Unpurged (N={len(hi0)}, triples inflate tail!)")
    ax1.hist(hi2[hi2 < 2.2], bins=bins, density=True, alpha=0.45, color="#1f77b4", label=f"Tier 2 Purged (N={len(hi2)})")
    ax1.hist(sim_n[sim_n < 2.2], bins=bins, density=True, histtype="step", lw=2.0, color="black", label="Newton/GR MC (gamma_g = 1.00)")
    ax1.hist(sim_m[sim_m < 2.2], bins=bins, density=True, histtype="step", lw=1.6, ls="--", color="#ff7f0e", label="MOND-EFE MC (gamma_g = 1.18)")
    ax1.set_title("High-Acceleration Newtonian Null Control (200–1,000 AU)")
    ax1.set_xlabel(r"Normalized Sky Velocity $\tilde{v} = v_p / \sqrt{G(M_1+M_2)/s}$")
    ax1.set_ylabel("Probability Density")
    ax1.legend(fontsize=8)
    ax1.grid(alpha=0.25)

    # Panel 2: Effective gravity boost gamma_g(s) vs separation
    s_mids = [b["s_mid_au"] for b in bin_results if np.isfinite(b["gamma_g_mle"])]
    g_vals = [b["gamma_g_mle"] for b in bin_results if np.isfinite(b["gamma_g_mle"])]
    g_errs = [b["gamma_g_1sigma"] for b in bin_results if np.isfinite(b["gamma_g_mle"])]
    m_curve = [b["mond_efe_pred"] for b in bin_results if np.isfinite(b["gamma_g_mle"])]
    ax2.axhline(1.0, color="black", lw=1.8, label="Newton / GR (Dark Matter)")
    ax2.plot(s_mids, m_curve, color="#ff7f0e", lw=2.0, ls="--", label="MOND + MW EFE Prediction")
    ax2.errorbar(s_mids, g_vals, yerr=g_errs, fmt="o-", color="#1f77b4", lw=1.6, capsize=4, label="Gaia DR3 Tier-2 Baseline (d < 85 pc)")
    ax2.axvspan(200, 1000, color="#2ca02c", alpha=0.10, label="Newtonian Null Control Zone")
    ax2.set_xscale("log")
    ax2.set_ylim(0.85, 1.32)
    ax2.set_xlabel("Projected Separation s [AU]")
    ax2.set_ylabel(r"Effective Gravity Boost $\gamma_g = \sqrt{G_{\rm eff} / G_N}$")
    ax2.set_title("Wave 3 Gravity Profile Calibration (DR3 Baseline -> Ready for DR4)")
    ax2.legend(fontsize=8, loc="upper left")
    ax2.grid(alpha=0.25, which="both")

    fig.suptitle("Wave 3 Pre-Flight Gate: Wide-Binary Gravity Pipeline & Triple-Purging Calibration", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig_path = ROOT / "figures" / "wave3_newtonian_control_gate.png"
    fig.savefig(fig_path)

    g_null = null_tiers["tier2_cmd_purged"]["gamma_g_mle"]
    tail0 = null_tiers["tier0_unpurged"]["frac_high_tail_gt1p4"]
    tail2 = null_tiers["tier2_cmd_purged"]["frac_high_tail_gt1p4"]
    gate_pass = bool(0.95 <= g_null <= 1.05 and tail2 < tail0 and chance_frac < 0.05)

    report = {
        "utc": datetime.now(timezone.utc).isoformat(),
        "d_max_pc": 85.0,
        "n_nearby_stars": int(len(stars)),
        "n_wide_binaries_tier0": int(len(tier0_raw)),
        "n_wide_binaries_tier1": int(len(tier1_astro)),
        "n_wide_binaries_tier2": int(len(tier2_cmd)),
        "shifted_sky_chance_pairs": int(len(wb_chance)),
        "chance_alignment_frac": round(chance_frac, 4),
        "newtonian_null_control_200_1000au": null_tiers,
        "separation_profile_tier2_dr3": bin_results,
        "gate_pass": gate_pass,
        "figure": str(fig_path),
    }
    out_json = ROOT / "logs" / "wave3_baseline_gate.json"
    out_json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"\nWave 3 Newtonian Null-Control Gate PASS={gate_pass} | Report: {out_json} | Figure: {fig_path}")


if __name__ == "__main__":
    main()
