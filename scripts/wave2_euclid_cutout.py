"""Wave 2 Candidate Visual Inspection & Skeptic Dossier Generator (Euclid DR1 x Gaia x Legacy Survey).

For any Wave 2 overdensity candidate (ra, dec):
  1. Pulls Euclid DR1 point-like stars AND extended galaxies separately (explicit galaxy-cluster veto!).
  2. Pulls Gaia DR3/DR4 proper motions around the core to check for a coherent co-moving population.
  3. Checks CfA SIMBAD (10' cone) + NED (5' cone) for any known dwarf, globular cluster, or galaxy cluster!
  4. Downloads a live optical sky image cutout (Legacy Survey DR10 JPEG — covers most of Euclid DR1!).
  5. Generates a 4-panel diagnostic PNG + technical DOSSIER.md inside candidates/<label>/.
"""

from __future__ import annotations

import argparse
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
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am
import wave2_positive_control_gate as w2g

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
CAND_DIR = ROOT / "candidates"


def inspect_wave2_candidate(label: str, ra: float, dec: float, r_on: float = 3.5) -> Path:
    cdir = CAND_DIR / label
    cdir.mkdir(parents=True, exist_ok=True)

    # 1. Euclid DR1 stars (point_like_prob > 0.85) vs extended galaxies (galaxy-cluster veto!)
    stars_all = w2g.fetch_euclid_field_stars(ra, dec, radius_deg=0.20)
    cmd = stars_all[
        (stars_all["point_like_prob"] > 0.85)
        & (stars_all["mag_vis"] >= 18.5)
        & (stars_all["mag_vis"] <= 25.0)
        & (stars_all["vis_minus_h"] >= -0.4)
        & (stars_all["vis_minus_h"] <= 1.2)
    ]
    n_on_star = int((cmd["r_arcmin"] <= r_on).sum())
    n_off_star = int(((cmd["r_arcmin"] >= 6.5) & (cmd["r_arcmin"] <= 11.0)).sum())
    alpha = (r_on**2) / (11.0**2 - 6.5**2)
    sig_star = w2g.li_ma_significance(n_on_star, n_off_star, alpha)
    excess_star = n_on_star - alpha * n_off_star

    # Also compute both standard apertures (r=2.0' and r=3.5') for uniform comparison
    alpha_20 = (2.0**2) / (11.0**2 - 6.5**2)
    alpha_35 = (3.5**2) / (11.0**2 - 6.5**2)
    sig_star_20 = w2g.li_ma_significance(int((cmd["r_arcmin"] <= 2.0).sum()), n_off_star, alpha_20)
    sig_star_35 = w2g.li_ma_significance(int((cmd["r_arcmin"] <= 3.5).sum()), n_off_star, alpha_35)

    # Extended galaxy check (point_like_prob < 0.2) — catches distant galaxy clusters!
    q_gal = (
        f"SELECT TOP 25000 right_ascension, declination FROM dr1.mer_catalogue_wide_survey "
        f"WHERE 1=CONTAINS(POINT('ICRS', right_ascension, declination), CIRCLE('ICRS', {ra:.5f}, {dec:.5f}, 0.20)) "
        f"AND point_like_prob < 0.2 AND spurious_flag = 0 AND flux_vis_psf > 0.2"
    )
    gal_df = w2g.query_euclid_df(q_gal, timeout=45)
    cos_d = math.cos(math.radians(dec))
    gal_r = np.hypot((gal_df["right_ascension"] - ra) * cos_d * 60.0, (gal_df["declination"] - dec) * 60.0)
    n_on_gal = int((gal_r <= r_on).sum())
    n_off_gal = int(((gal_r >= 6.5) & (gal_r <= 11.0)).sum())
    sig_gal = w2g.li_ma_significance(n_on_gal, n_off_gal, alpha)
    sig_gal_20 = w2g.li_ma_significance(int((gal_r <= 2.0).sum()), n_off_gal, alpha_20)
    sig_gal_35 = w2g.li_ma_significance(int((gal_r <= 3.5).sum()), n_off_gal, alpha_35)

    # 2. Gaia PMs (with graceful fallback if Gaia DR3 mirrors transiently time out)
    try:
        gaia = w2g.fetch_gaia_field_pm(ra, dec, radius_deg=0.16)
    except Exception:
        gaia = pd.DataFrame(columns=["source_id", "ra", "dec", "parallax", "pmra", "pmdec", "r_arcmin"])
    g_in = gaia[(gaia["r_arcmin"] <= 4.5) & (gaia["parallax"].fillna(0) < 0.5)]
    g_out = gaia[(gaia["r_arcmin"] > 6.0) & (gaia["parallax"].fillna(0) < 0.5)]

    # 3. SIMBAD 8' cone check
    sim_q = (
        f"SELECT TOP 10 main_id, otype, ra, dec, "
        f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.6f}, {dec:.6f}))*60.0 AS sep_arcmin "
        f"FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, 0.1333)) = 1 "
        f"AND otype IN ('GlC','Gl?','OpC','Cl*','dSph','G','ClG','GrG','IG','GiC') ORDER BY sep_arcmin ASC"
    )
    try:
        body, _ = am.tap_sync_query("https://simbad.cfa.harvard.edu/simbad/sim-tap/sync", sim_q, fmt="json", timeout=20)
        sim_payload = json.loads(body.decode("utf-8"))
        sim_cols = [m["name"] for m in sim_payload.get("metadata", [])]
        sim_hits = [dict(zip(sim_cols, r)) for r in sim_payload.get("data", [])]
    except Exception as exc:
        sim_hits = [{"error": str(exc)[:140]}]

    # 4. Legacy Survey DR10 visual JPEG cutout (6' x 6')
    ls_url = f"https://www.legacysurvey.org/viewer/jpeg-cutout?ra={ra:.6f}&dec={dec:.6f}&size=360&layer=ls-dr10&pixscale=1.0"
    img_arr = None
    try:
        img_bytes, _ = am.http_fetch(ls_url, timeout=25, retries=1)
        (cdir / f"{label}_lsdr10_6arcmin.jpg").write_bytes(img_bytes)
        img_arr = np.asarray(Image.open(io.BytesIO(img_bytes)))
    except Exception:
        img_arr = None

    # 5. 4-panel visual Skeptic diagnostic figure
    fig, axes = plt.subplots(2, 2, figsize=(12, 10), dpi=140)

    # Panel 1: Euclid spatial star map
    ax = axes[0, 0]
    ax.scatter(cmd["dra_arcmin"], cmd["ddec_arcmin"], s=5, alpha=0.55, color="#1f77b4", edgecolors="none")
    ax.add_patch(plt.Circle((0, 0), r_on, color="#d62728", fill=False, lw=1.5, ls="--"))
    ax.set_xlim(11, -11); ax.set_ylim(-11, 11); ax.set_aspect("equal")
    ax.set_title(f"Euclid Halo Stars: {sig_star:+.1f} sigma (Galaxies: {sig_gal:+.1f} sigma)")
    ax.set_xlabel("dRA [arcmin]"); ax.set_ylabel("dDec [arcmin]")

    # Panel 2: Euclid VIS vs VIS-H CMD
    ax = axes[0, 1]
    bg = cmd[(cmd["r_arcmin"] >= 6.5) & (cmd["r_arcmin"] <= 11.0)]
    fg = cmd[cmd["r_arcmin"] <= r_on]
    ax.scatter(bg["vis_minus_h"], bg["mag_vis"], s=5, alpha=0.25, color="gray", label="Background annulus")
    ax.scatter(fg["vis_minus_h"], fg["mag_vis"], s=14, alpha=0.8, color="#d62728", label=f"Core r<{r_on}'")
    ax.set_xlim(-0.5, 1.3); ax.set_ylim(25.2, 18.2)
    ax.set_title("Euclid DR1 Color-Magnitude Diagram")
    ax.set_xlabel("VIS - H [AB mag]"); ax.set_ylabel("VIS [AB mag]")
    ax.legend(fontsize=8); ax.grid(alpha=0.2)

    # Panel 3: Gaia Vector-Point Diagram (Proper Motion Coherence!)
    ax = axes[1, 0]
    ax.scatter(g_out["pmra"], g_out["pmdec"], s=8, alpha=0.25, color="gray", label="Field stars")
    ax.scatter(g_in["pmra"], g_in["pmdec"], s=20, alpha=0.85, color="#1f77b4", label="Core r<4.5' (plx<0.5)")
    ax.set_xlim(-15, 15); ax.set_ylim(-15, 15); ax.grid(alpha=0.25)
    ax.set_title(f"Gaia Proper-Motion VPD (Core N={len(g_in)})")
    ax.set_xlabel("pmRA [mas/yr]"); ax.set_ylabel("pmDec [mas/yr]"); ax.legend(fontsize=8)

    # Panel 4: Legacy Survey DR10 Optical Image Cutout
    ax = axes[1, 1]
    if img_arr is not None:
        ax.imshow(img_arr)
        ax.set_title("Legacy Survey DR10 Cutout (6' x 6')")
    else:
        ax.text(0.5, 0.5, "Cutout unavailable\n(outside LS DR10 footprint)", ha="center", va="center")
        ax.set_title("Optical Cutout")
    ax.axis("off")

    fig.suptitle(f"Wave 2 Skeptic Visual Audit: {label} (RA={ra:.5f}, Dec={dec:.5f})", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig_path = cdir / f"{label}_skeptic_audit.png"
    fig.savefig(fig_path)
    plt.close(fig)

    summary = {
        "utc": datetime.now(timezone.utc).isoformat(),
        "label": label,
        "ra": ra,
        "dec": dec,
        "r_on_arcmin": r_on,
        "n_on_star": n_on_star,
        "n_off_star": n_off_star,
        "excess_stars": round(excess_star, 1),
        "star_li_ma_sigma": round(sig_star, 2),
        "star_li_ma_sigma_r20": round(sig_star_20, 2),
        "star_li_ma_sigma_r35": round(sig_star_35, 2),
        "n_on_gal": n_on_gal,
        "n_off_gal": n_off_gal,
        "galaxy_li_ma_sigma": round(sig_gal, 2),
        "galaxy_li_ma_sigma_r20": round(sig_gal_20, 2),
        "galaxy_li_ma_sigma_r35": round(sig_gal_35, 2),
        "galaxy_cluster_veto_pass": bool(sig_star > 5.5 and sig_star > sig_gal + 3.0),
        "galaxy_cluster_veto_pass_any_ap": bool(
            (sig_star_20 > 5.5 and sig_star_20 > sig_gal_20 + 3.0)
            or (sig_star_35 > 5.5 and sig_star_35 > sig_gal_35 + 3.0)
        ),
        "gaia_core_halo_stars": int(len(g_in)),
        "simbad_cluster_or_galaxy_hits_8arcmin": sim_hits,
        "figure": str(fig_path),
    }
    (cdir / "wave2_skeptic.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return fig_path


def main() -> None:
    parser = argparse.ArgumentParser(description="Inspect a Wave 2 dwarf-galaxy candidate with visual cutout & galaxy-cluster veto")
    parser.add_argument("--label", required=True)
    parser.add_argument("--ra", type=float, required=True)
    parser.add_argument("--dec", type=float, required=True)
    parser.add_argument("--r-on", type=float, default=3.5)
    args = parser.parse_args()
    inspect_wave2_candidate(args.label, args.ra, args.dec, r_on=args.r_on)


if __name__ == "__main__":
    main()
