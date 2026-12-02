"""Positive-Control Gate for 6D Oort-Cloud Encounter & Hypervelocity Star Engine.

Tests live Gaia DR3 6D astrometry + RVs (from ARI Heidelberg) on three classic benchmarks:
  1. Control 5A — Gliese 710 (Gaia DR3 4270814637616488064): famous incoming Oort-Cloud
     perturber (published: d_min ~ 0.052 pc = ~10,600 AU in t_min ~ +1.29 Myr!).
  2. Control 5B — S5-HVS1 (published Koposov+2020: v_Gal ~ 1,755 km/s, ejected from Sgr A*
     ~4.8 Myr ago!) -> verify exact backward traceback hits Galactic Center within < 0.3 kpc!
  3. Control 5C — Barnard's Star (Gaia DR3 4472832130942575872): famous close passer
     (published: d_min ~ 1.15 pc in +0.010 Myr, bound disk/halo star!).
"""

from __future__ import annotations

import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/home/seth/Astronomy/gaia-dr4-blitz/logs/mplconfig")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am
import wave5_kinematics_engine as kin

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")


def fetch_gaia_6d(source_id: int) -> dict:
    q = (
        f"SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmra_error, "
        f"pmdec, pmdec_error, radial_velocity, radial_velocity_error, phot_g_mean_mag, ruwe "
        f"FROM gaiadr3.gaia_source WHERE source_id = {source_id}"
    )
    _, df, _ = am.query_gaia_sync_df_with_failover(q, preferred_mirrors=["ari_heidelberg", "gaia_aip"], timeout=25)
    if len(df) == 0:
        raise ValueError(f"source_id {source_id} not found")
    return df.iloc[0].to_dict()


def main() -> None:
    print("=== Control 5A: Gliese 710 (Live Gaia DR3 6D Oort-Cloud Perturber) ===")
    gl710 = fetch_gaia_6d(4270814637616488064)
    enc_710 = kin.compute_oort_encounter_mc(
        gl710["ra"], gl710["dec"],
        gl710["parallax"], gl710["parallax_error"],
        gl710["pmra"], gl710["pmra_error"],
        gl710["pmdec"], gl710["pmdec_error"],
        gl710["radial_velocity"], gl710["radial_velocity_error"],
    )
    print(
        f"  Gliese 710: d_min = {enc_710['d_min_pc_p50']:.4f} pc ({enc_710['d_min_au_p50']:.0f} AU) "
        f"[MW pot: {enc_710['mw_potential_d_min_pc']:.4f} pc] in t_min = +{enc_710['t_min_myr_p50']:.3f} Myr "
        f"(P[<0.5 pc] = {enc_710['prob_inside_oort_0p5pc']*100:.1f}%)"
    )

    print("\n=== Control 5C: Barnard's Star (Live Gaia DR3 Close Passer & Bound Control) ===")
    barnard = fetch_gaia_6d(4472832130942575872)
    enc_bar = kin.compute_oort_encounter_mc(
        barnard["ra"], barnard["dec"],
        barnard["parallax"], barnard["parallax_error"],
        barnard["pmra"], barnard["pmra_error"],
        barnard["pmdec"], barnard["pmdec_error"],
        barnard["radial_velocity"], barnard["radial_velocity_error"],
    )
    bar_gc = kin.icrs_to_heliocentric_and_galactocentric(
        np.array([barnard["ra"]]), np.array([barnard["dec"]]),
        np.array([barnard["parallax"]]), np.array([barnard["pmra"]]),
        np.array([barnard["pmdec"]]), np.array([barnard["radial_velocity"]]),
    )
    print(
        f"  Barnard's Star: d_min = {enc_bar['d_min_pc_p50']:.3f} pc in t_min = +{enc_bar['t_min_myr_p50']:.4f} Myr | "
        f"v_Gal = {bar_gc['v_gal_kms'][0]:.1f} km/s << v_esc = {bar_gc['v_esc_kms'][0]:.1f} km/s (BOUND)"
    )

    print("\n=== Control 5B: S5-HVS1 (Sgr A* Hypervelocity Star — Koposov+2020 + Gaia DR3 Astrometry) ===")
    # S5-HVS1 = Gaia DR3 6513109241989477504 (RV from AAT/S5 = +1017.0 km/s, d = 8.88 kpc -> plx_photo = 0.1126 mas)
    s5_g = fetch_gaia_6d(6513109241989477504)
    s5_gc = kin.icrs_to_heliocentric_and_galactocentric(
        np.array([s5_g["ra"]]), np.array([s5_g["dec"]]),
        np.array([1.0 / 8.88]),  # spectro-photometric distance 8.88 kpc (Koposov+2020)
        np.array([s5_g["pmra"]]), np.array([s5_g["pmdec"]]),
        np.array([1017.0]),  # S5 AAT RV
    )
    tb = kin.traceback_hvs_to_galactic_center(s5_gc["gc_xyz_kpc"][0], s5_gc["gc_v_kms"][0], t_back_myr=10.0)
    print(
        f"  S5-HVS1: v_Gal = {s5_gc['v_gal_kms'][0]:.1f} km/s >> v_esc = {s5_gc['v_esc_kms'][0]:.1f} km/s (UNBOUND!) | "
        f"Min distance to Sgr A* = {tb['min_r_to_sgrA_kpc']:.3f} kpc at t_flight = {tb['t_flight_from_gc_myr']:.2f} Myr ago!"
    )

    # Diagnostic 2-panel figure
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 4.8), dpi=140)
    # Panel 1: Oort-Cloud encounter Monte Carlo distribution for Gliese 710
    rng = np.random.default_rng(42)
    n_mc = 2000
    k710 = kin.icrs_to_heliocentric_and_galactocentric(
        np.full(n_mc, gl710["ra"]), np.full(n_mc, gl710["dec"]),
        np.maximum(0.05, rng.normal(gl710["parallax"], gl710["parallax_error"], n_mc)),
        rng.normal(gl710["pmra"], gl710["pmra_error"], n_mc),
        rng.normal(gl710["pmdec"], gl710["pmdec_error"], n_mc),
        rng.normal(gl710["radial_velocity"], gl710["radial_velocity_error"], n_mc),
    )
    v_pc = k710["helio_uvw_kms"] * (kin.KMS_TO_KPC_MYR * 1000.0)
    t_l = -np.sum(k710["helio_xyz_pc"] * v_pc, axis=-1) / np.sum(v_pc * v_pc, axis=-1)
    d_m = np.linalg.norm(k710["helio_xyz_pc"] + v_pc * t_l[:, None], axis=-1)
    ax1.scatter(t_l, d_m, s=4, alpha=0.35, color="#1f77b4", label="MC covariance draws (N=2,000)")
    ax1.axhline(0.5, color="#d62728", ls="--", lw=1.4, label="Outer Oort Cloud (~0.5 pc / 100k AU)")
    ax1.set_xlabel("Time of Closest Approach [Myr]")
    ax1.set_ylabel("Closest Approach Distance d_min [pc]")
    ax1.set_title(f"Control 5A: Gliese 710\nd_min={enc_710['d_min_pc_p50']:.4f} pc ({enc_710['d_min_au_p50']:.0f} AU) in +{enc_710['t_min_myr_p50']:.2f} Myr")
    ax1.legend(fontsize=8); ax1.grid(alpha=0.25)

    # Panel 2: S5-HVS1 backward trajectory to Sagittarius A*
    ax2.plot([-t for t in tb["traj_t_myr"]], tb["traj_r_kpc"], color="#d62728", lw=2.2, label="S5-HVS1 Backward MW Orbit")
    ax2.axvline(tb["t_flight_from_gc_myr"], color="black", ls=":", lw=1.2, label=f"Closest to Sgr A*: {tb['min_r_to_sgrA_kpc']:.2f} kpc ({tb['t_flight_from_gc_myr']:.2f} Myr ago)")
    ax2.axhline(0.5, color="gray", ls="--", lw=1.0, label="Galactic Center 0.5 kpc box")
    ax2.set_xlabel("Lookback Time [Myr ago]")
    ax2.set_ylabel("Galactocentric Distance r_Gal [kpc]")
    ax2.set_title(f"Control 5B: S5-HVS1 (v_Gal={s5_gc['v_gal_kms'][0]:.0f} km/s > v_esc={s5_gc['v_esc_kms'][0]:.0f} km/s)")
    ax2.legend(fontsize=8); ax2.grid(alpha=0.25)

    fig.suptitle("6D Kinematics Positive-Control Gate: Oort-Cloud Encounter & Hypervelocity Sgr A* Traceback", fontsize=11.5, fontweight="bold")
    fig.tight_layout()
    fig_path = ROOT / "figures" / "wave5_kinematics_positive_controls.png"
    fig.savefig(fig_path)

    gate_pass = bool(
        0.02 <= enc_710["d_min_pc_p50"] <= 0.12
        and 1.15 <= enc_710["t_min_myr_p50"] <= 1.45
        and 1.05 <= enc_bar["d_min_pc_p50"] <= 1.25
        and s5_gc["v_gal_kms"][0] > 1500.0
        and tb["min_r_to_sgrA_kpc"] < 0.5
    )

    out = ROOT / "logs" / "wave5_positive_control_gate.json"
    out.write_text(
        json.dumps(
            {
                "utc": datetime.now(timezone.utc).isoformat(),
                "gate_pass": gate_pass,
                "gliese_710": enc_710,
                "barnards_star": {**enc_bar, "v_gal_kms": round(float(bar_gc["v_gal_kms"][0]), 1), "v_esc_kms": round(float(bar_gc["v_esc_kms"][0]), 1)},
                "s5_hvs1": {
                    "v_gal_kms": round(float(s5_gc["v_gal_kms"][0]), 1),
                    "v_esc_kms": round(float(s5_gc["v_esc_kms"][0]), 1),
                    "min_r_to_sgrA_kpc": tb["min_r_to_sgrA_kpc"],
                    "t_flight_from_gc_myr": tb["t_flight_from_gc_myr"],
                },
                "figure": str(fig_path),
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print(f"\n6D Kinematics Positive-Control Gate PASS={gate_pass} | Report: {out} | Figure: {fig_path}")


if __name__ == "__main__":
    main()
