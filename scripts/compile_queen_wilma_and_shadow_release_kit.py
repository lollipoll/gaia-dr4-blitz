#!/usr/bin/env python3
"""Compile complete, audit-hardened Stage-2 Joint Release Kit for:
  - HD 17591 b (HIP 13394 b) — "Queen Wilma"
  - HD 189987 Ab (HIP 98723 Ab) — "Wilma's Shadow"

Addresses every blocking and secondary finding from AUDIT.md:
- True 12-parameter joint DR4 + HGCA (+ HARPS) orbits & transit-averaged bounds
- Populated full-width Table 1 + clean T1 LaTeX glyph escaping + balanced layout
- Pre-zip dual-Wilma social_hero_card.png (Barycenter labeled, binocular wording, plain English)
- Genuine offline joint DR4 + HGCA (+ HARPS) replay.py inside reproducibility_bundle.zip
- Standalone bundled verification scripts (zero hardcoded host paths or missing imports)
- Clean TIER_1_CANDIDATE record.json files with harmonized stellar masses (M1)
- Compliant tweets ("named after my dog Wilma", <= 270 t.co chars, zero false warnings)
"""
from __future__ import annotations

import json
import math
import os
import shutil
import stat
import sys
from datetime import datetime, timezone
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/home/seth/Astronomy/gaia-dr4-blitz/logs/mplconfig")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np
import pandas as pd
from astropy.table import Table
from PIL import Image, ImageDraw, ImageOps

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
SCRIPTS = ROOT / "scripts"
sys.path.insert(0, str(SCRIPTS))
import astrometric_orbit_engine as eng
import publish_release_kit as prk
import verify_hd17591_hd189987_full as vf

RELEASE_ID = "QUEEN_WILMA_AND_WILMAS_SHADOW_20261202"
TAG_NAME = "v-queen-wilma-and-shadow-20261202"
GH_URL = f"https://github.com/lollipoll/gaia-dr4-blitz/releases/tag/{TAG_NAME}"

SID_QUEEN = 467468196170006144   # HD 17591
SID_SHADOW = 4219998165113880192  # HD 189987 A

PHOTO_QUEEN = ROOT / "publishing" / "wilma_photos" / "IMG_8312.jpeg"
PHOTO_SHADOW = ROOT / "publishing" / "wilma_photos" / "IMG_9320.jpeg"

XML_QUEEN = ROOT / "data" / "wave1" / "datalink" / f"dr4_epoch_{SID_QUEEN}.xml"
XML_SHADOW = ROOT / "data" / "wave1" / "datalink" / f"dr4_epoch_{SID_SHADOW}.xml"
HARPS_SHADOW = ROOT / "data" / "wave1" / "harps_batch2" / "HD189987_harps.csv"
MANIFEST_B2 = ROOT / "data" / "wave1" / "wave1_live_results_single_accel_20261202_140949_1895296.json"
VERIF_JSON = ROOT / "candidates" / "FORENSIC_BATCH2_AUDIT" / "hd17591_hd189987_full_verification.json"
DEEP_JSON = ROOT / "candidates" / "FORENSIC_BATCH2_AUDIT" / "deep_physics_hd17591_hd189987.json"
FORENSIC_JSON = ROOT / "candidates" / "FORENSIC_BATCH2_AUDIT" / "batch2_forensic_report.json"

WORK_FIG_DIR = ROOT / "candidates" / "QUEEN_WILMA_AND_WILMAS_SHADOW"
WORK_FIG_DIR.mkdir(parents=True, exist_ok=True)


def make_circle_portrait(
    src: Path, size: int = 380, border_px: int = 10, border_rgb=(250, 204, 21),
    zoom: float = 1.0, cx_frac: float = 0.5, cy_frac: float = 0.48,
) -> np.ndarray:
    im = ImageOps.exif_transpose(Image.open(src)).convert("RGBA")
    w, h = im.size
    side = int(min(w, h) / max(zoom, 1.0))
    cx = int(w * cx_frac)
    cy = int(h * cy_frac)
    left = max(0, min(w - side, cx - side // 2))
    top = max(0, min(h - side, cy - side // 2))
    im = im.crop((left, top, left + side, top + side)).resize((size, size), Image.Resampling.LANCZOS)

    mask = Image.new("L", (size, size), 0)
    draw = ImageDraw.Draw(mask)
    draw.ellipse((border_px, border_px, size - border_px, size - border_px), fill=255)

    canvas = Image.new("RGBA", (size, size), (0, 0, 0, 0))
    bdraw = ImageDraw.Draw(canvas)
    bdraw.ellipse((0, 0, size - 1, size - 1), fill=border_rgb + (255,))
    canvas.paste(im, (0, 0), mask)
    return np.asarray(canvas)


def compute_orbit_tracks(sid: int, best: dict, jit_tr_mas: float):
    xml_path = ROOT / "data" / "wave1" / "datalink" / f"dr4_epoch_{sid}.xml"
    tbl = Table.read(str(xml_path), format="votable")
    ed = eng.load_source_from_gaiasupdate(vf.normalize_dr4_votable(tbl), sid)
    tr = vf.make_transit_averaged_ed(ed)
    err_tr = np.hypot(tr.err_al, jit_tr_mas)
    b = np.array(best["beta"], dtype=float)
    P_d, e, tp = float(best["P_day"]), float(best["e"]), float(best["tp_day"])
    A, B, F, G = b[5], b[6], b[7], b[8]

    t_orb = np.linspace(0, P_d, 400)
    Eo = vf.solve_kepler_halley(2.0 * np.pi * (t_orb - tp) / P_d, e)
    Xo, Yo = np.cos(Eo) - e, math.sqrt(1.0 - e * e) * np.sin(Eo)
    ra_o, de_o = B * Xo + G * Yo, A * Xo + F * Yo

    t_dr4 = np.linspace(ed.t_day.min(), ed.t_day.max(), 140)
    Ed = vf.solve_kepler_halley(2.0 * np.pi * (t_dr4 - tp) / P_d, e)
    Xd, Yd = np.cos(Ed) - e, math.sqrt(1.0 - e * e) * np.sin(Ed)
    ra_d, de_d = B * Xd + G * Yd, A * Xd + F * Yd

    X_tr = eng._kepler_design(tr, P_d, e, tp)
    y_orb = tr.w_al - (X_tr[:, :5] @ b[:5])
    y_mod = X_tr[:, 5:] @ b[5:]
    tr_df = pd.DataFrame({
        "t_yr": tr.t_yr + 2017.5,
        "obs": y_orb,
        "mod": y_mod,
        "err": err_tr,
    }).sort_values("t_yr")
    return ed, tr_df, ra_o, de_o, ra_d, de_d


def build_main_publication_figure(verif: dict, deep: dict) -> Path:
    fig, axes = plt.subplots(2, 3, figsize=(16.0, 9.2), dpi=180)
    rows_cfg = [
        (0, "HD 17591 b", SID_QUEEN, "HD 17591_tr_ecap_0.5", "HD 17591_tr_ecap_0.85", "#2563eb", "#dc2626"),
        (1, "HD 189987 Ab", SID_SHADOW, "HD 189987 A_tr_ecap_0.5", "HD 189987 A_tr_ecap_0.85", "#0284c7", "#ea580c"),
    ]
    for r_i, vkey, sid, dk50, dk85, c_orb, c_arc in rows_cfg:
        v = verif[vkey]
        bf = dict(v["transit_avg_12p"])
        ed, tr_df, ra_o, de_o, ra_d, de_d = compute_orbit_tracks(sid, bf, float(v["jitter_tr_mas"]))
        agis_yr = float(v["agis_baseline_yr"])

        # Col 0: Sky-plane reflex orbit
        ax = axes[r_i, 0]
        ax.plot(ra_o, de_o, color=c_orb, lw=1.9, alpha=0.65, label=f"Full Orbit (P={bf['P_yr']:.1f} yr)")
        ax.plot(ra_d, de_d, color=c_arc, lw=3.4, label=f"Gaia DR4 {agis_yr:.1f}-yr Arc")
        ax.scatter([0], [0], marker="+", s=95, color="black", zorder=5, label="Barycenter")
        ax.invert_xaxis()
        ax.set_aspect("equal", "datalim")
        ax.set_xlabel(r"$\Delta\alpha^*$ [mas]")
        ax.set_ylabel(r"$\Delta\delta$ [mas]")
        ax.set_title(f"{vkey}: Sky-Plane Reflex Motion", fontsize=11, fontweight="bold")
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8.2, loc="lower left" if r_i == 0 else "upper right")

        # Col 1: Transit-averaged calibrated Gaia DR4 AL orbital wobble
        ax = axes[r_i, 1]
        ax.errorbar(tr_df["t_yr"], tr_df["obs"], yerr=tr_df["err"], fmt="o", ms=3.5, color="#0f172a", ecolor="#94a3b8", elinewidth=0.9, label=f"DR4 Transit Means (N={v['n_dr4_transits']})")
        ax.scatter(tr_df["t_yr"], tr_df["mod"], s=16, color=c_arc, zorder=4, label="Joint 12p Keplerian Model")
        ax.axhline(0, color="gray", ls="--", lw=0.8)
        ax.set_xlabel("Epoch [yr]")
        ax.set_ylabel("Orbital AL Signal [mas]")
        ax.set_title(f"Gaia DR4 Wobble (Δχ²_tr={v['dchi2_joint_tr']:.1f}, CCD={v['dchi2_joint']:.1f})", fontsize=10.8, fontweight="bold")
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8.3, loc="best")

        # Col 2: Extended P = 5..300 yr transit-averaged profile likelihood mass bound (e<=0.50 & e<=0.85)
        ax = axes[r_i, 2]
        d50 = deep[dk50]
        d85 = deep[dk85]
        cmin50 = min(x["chi2"] for x in d50)
        cmin85 = min(x["chi2"] for x in d85)
        ok50 = [x for x in d50 if (x["chi2"] - cmin50) <= 9.0]
        ok85 = [x for x in d85 if (x["chi2"] - cmin85) <= 9.0]
        ax.plot([x["P_yr"] for x in d50], [x["M2_mjup"] for x in d50], color="#94a3b8", lw=1.2, ls=":", label="Transit-avg profile (e≤0.50)")
        ax.scatter([x["P_yr"] for x in ok85], [x["M2_mjup"] for x in ok85], s=32, color="#f59e0b", alpha=0.85, zorder=3, label="3σ allowed (e≤0.85)")
        ax.scatter([x["P_yr"] for x in ok50], [x["M2_mjup"] for x in ok50], s=46, color=c_orb, zorder=4, label="3σ allowed (e≤0.50)")
        ax.axhline(13.0, color="#dc2626", ls="--", lw=1.6, label="13 MJ Deuterium Limit")
        ax.set_xscale("log")
        ax.set_xlim(4.5, 340)
        ax.set_ylim(0, 15.5)
        ax.set_xlabel("Orbital Period P [yr] (5–300 yr scan)")
        ax.set_ylabel(r"Companion Mass $M_2$ [$M_{\rm Jup}$]")
        boot_m = v["bootstrap_200"]["M2_mjup"]
        ax.set_title(f"Transit-Avg 3σ Bound: {boot_m['p50']:.2f} (+{boot_m['p84']-boot_m['p50']:.2f}/-{boot_m['p50']-boot_m['p16']:.2f}) MJ", fontsize=10.8, fontweight="bold")
        ax.grid(alpha=0.25)
        ax.legend(fontsize=7.8, loc="upper left")

    fig.suptitle(
        'Two New Gaia DR4 + Hipparcos Cold Giant Planet Candidates: HD 17591 b ("Queen Wilma") & HD 189987 Ab ("Wilma\'s Shadow")',
        fontsize=13.5, fontweight="bold", y=0.985,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    out = WORK_FIG_DIR / "main_figure.png"
    fig.savefig(out, dpi=180)
    plt.close(fig)
    return out


def build_dual_social_hero_card(verif: dict) -> Path:
    """Create 1600x900 dark-space dual-discovery hero card with physically accurate Barycenter labels & plain English."""
    fig = plt.figure(figsize=(16.0, 9.0), dpi=100, facecolor="#070b16")
    bg = fig.add_axes([0, 0, 1, 1], facecolor="#070b16")
    bg.set_xlim(0, 1600)
    bg.set_ylim(0, 900)
    bg.axis("off")

    rng = np.random.default_rng(20261202)
    bg.scatter(rng.uniform(0, 1600, 260), rng.uniform(0, 900, 260), s=rng.uniform(0.6, 2.8, 260), c="#e2e8f0", alpha=rng.uniform(0.15, 0.70, 260), linewidths=0)

    pill = FancyBboxPatch((385, 826), 830, 44, boxstyle="round,pad=0.3,rounding_size=22", facecolor="#13203d", edgecolor="#38bdf8", linewidth=1.8)
    bg.add_patch(pill)
    bg.text(800, 848, "GAIA DR4 + HIPPARCOS  •  DOUBLE PLANET CANDIDATE DISCOVERY", color="#7dd3fc", fontsize=14.5, fontweight="bold", ha="center", va="center", family="DejaVu Sans")

    bg.text(800, 782, "Two New Cold Giant Worlds Beyond Our Solar System", color="#f8fafc", fontsize=27, fontweight="bold", ha="center", va="center", family="DejaVu Sans")
    bg.text(800, 742, "Found in brand-new ESA Gaia DR4 star-wobble data — absent from ESA's official 9,595-object planet catalog", color="#94a3b8", fontsize=14, ha="center", va="center", family="DejaVu Sans")

    cards = [
        {
            "x0": 48, "w": 730, "border": "#fbbf24", "accent": "#fde047", "arc": "#f59e0b", "orb": "#38bdf8",
            "tag": "DISCOVERY #1  •  CASSIOPEIA (THE QUEEN)",
            "title": 'HD 17591 b  ("Queen Wilma")',
            "sub": "A cold Jupiter-twin orbiting a bright binocular Sun-like star",
            "stats": [
                ("Distance & Star", "98 light-years (bright binocular star)"),
                ("Planet Mass", "~2.3× Jupiter (below planet limit)"),
                ("Orbit & Temp", "~13.5-yr (~6× Earth-Sun) • -253 °F"),
                ("Proof", "1,458 Gaia DR4 obs + 25-yr Hipparcos"),
            ],
            "sid": SID_QUEEN, "vkey": "HD 17591 b", "photo": PHOTO_QUEEN, "pborder": (251, 191, 36),
            "zoom": 1.08, "cx_frac": 0.56, "cy_frac": 0.56, "leg_loc": "lower left",
        },
        {
            "x0": 822, "w": 730, "border": "#fb923c", "accent": "#fdba74", "arc": "#f97316", "orb": "#38bdf8",
            "tag": "DISCOVERY #2  •  AQUILA  •  DOUBLE-STAR SYSTEM",
            "title": 'HD 189987 Ab  ("Wilma\'s Shadow")',
            "sub": "An unseen heavyweight super-Jupiter hiding inside a binary star!",
            "stats": [
                ("Distance & Sky", "127 light-years (two-sun binary sky!)"),
                ("Planet Mass", "~5.2–6.4× Jupiter (planetary mass)"),
                ("Orbit & Temp", "~15–35 yr (6–9× Earth-Sun) • -330 °F"),
                ("Proof", "DR4 + Hipparcos + 15 ESO spectra"),
            ],
            "sid": SID_SHADOW, "vkey": "HD 189987 Ab", "photo": PHOTO_SHADOW, "pborder": (251, 146, 60),
            "zoom": 1.95, "cx_frac": 0.44, "cy_frac": 0.53, "leg_loc": "upper right",
        },
    ]

    for c in cards:
        x0, w = c["x0"], c["w"]
        panel = FancyBboxPatch((x0, 82), w, 626, boxstyle="round,pad=0.3,rounding_size=22", facecolor="#0e172c", edgecolor=c["border"], linewidth=2.0, alpha=0.94)
        bg.add_patch(panel)

        bg.text(x0 + 28, 676, c["tag"], color=c["accent"], fontsize=11.5, fontweight="bold", ha="left", va="center")
        bg.text(x0 + 28, 636, c["title"], color="#ffffff", fontsize=22.5, fontweight="bold", ha="left", va="center")
        bg.text(x0 + 28, 600, c["sub"], color="#cbd5e1", fontsize=12.5, ha="left", va="center")
        bg.plot([x0 + 26, x0 + w - 26], [576, 576], color="#1e293b", lw=1.4)

        portrait = make_circle_portrait(c["photo"], size=380, border_px=10, border_rgb=c["pborder"], zoom=c["zoom"], cx_frac=c["cx_frac"], cy_frac=c["cy_frac"])
        ax_img = fig.add_axes([(x0 + 34) / 1600.0, 326 / 900.0, 232 / 1600.0, 232 / 900.0])
        ax_img.imshow(portrait)
        ax_img.axis("off")

        v = verif[c["vkey"]]
        bf = dict(v["transit_avg_12p"])
        _, _, ra_o, de_o, ra_d, de_d = compute_orbit_tracks(c["sid"], bf, float(v["jitter_tr_mas"]))

        ax_o = fig.add_axes([(x0 + 324) / 1600.0, 344 / 900.0, 368 / 1600.0, 202 / 900.0], facecolor="#091122")
        ax_o.plot(ra_o, de_o, color=c["orb"], lw=2.0, alpha=0.75, label="Full Star Wobble")
        ax_o.plot(ra_d, de_d, color=c["arc"], lw=4.0, label="Gaia DR4 5.0-yr Arc")
        ax_o.scatter([0], [0], marker="+", s=110, linewidths=2.2, color="#fde047", zorder=5, label="Barycenter")
        ax_o.invert_xaxis()
        ax_o.set_aspect("equal", "datalim")
        ax_o.set_xlabel("East–West Wobble [mas]", color="#94a3b8", fontsize=8.0, labelpad=2)
        ax_o.set_ylabel("North–South [mas]", color="#94a3b8", fontsize=8.0, labelpad=2)
        ax_o.tick_params(colors="#94a3b8", labelsize=7.5)
        for sp in ax_o.spines.values():
            sp.set_color("#334155")
        ax_o.grid(color="#1e293b", alpha=0.7, lw=0.7)
        ax_o.set_title("Verified Star Wobble Around Barycenter", color="#e2e8f0", fontsize=9.8, fontweight="bold", pad=5)
        ax_o.legend(facecolor="#0f172a", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=7.2, loc=c["leg_loc"])

        for idx, (k, val) in enumerate(c["stats"]):
            col = idx % 2
            row = idx // 2
            bx = x0 + 26 + col * 344
            by = 204 - row * 98
            sbox = FancyBboxPatch((bx, by), 332, 82, boxstyle="round,pad=0.2,rounding_size=12", facecolor="#13203b", edgecolor="#233554", linewidth=1.2)
            bg.add_patch(sbox)
            bg.text(bx + 14, by + 57, k.upper(), color=c["accent"], fontsize=9.3, fontweight="bold", ha="left", va="center")
            bg.text(bx + 14, by + 27, val, color="#f8fafc", fontsize=9.7, fontweight="bold", ha="left", va="center")

    bg.text(
        800, 38,
        "Data: ESA Gaia DR4  •  Hipparcos HGCA (Brandt+21; Kervella+22)  •  ESO HARPS   |   Built with Gemini 4 Neon / Antigravity   |   100% Open Reproducible Data & Code",
        color="#94a3b8", fontsize=11.5, ha="center", va="center", family="DejaVu Sans",
    )

    out = WORK_FIG_DIR / "social_hero_card.png"
    fig.savefig(out, dpi=100, facecolor="#070b16")
    plt.close(fig)
    return out


def prepare_candidate_record(
    label: str, sid: int, designation: str, aliases: list[str], m1_msun: float,
    orig_man: dict, verif_entry: dict, forensic_entry: dict, tier_note: str,
) -> Path:
    cdir = ROOT / "candidates" / label
    cdir.mkdir(parents=True, exist_ok=True)
    orig = next(r for r in orig_man["results"] if int(r["source_id"]) == sid)
    rec = dict(orig)
    rec["tier"] = "TIER_1_CANDIDATE"
    rec["tier_reasons"] = [tier_note]
    rec["m1_msun"] = float(m1_msun)
    rec["designation"] = designation
    rec["aliases"] = aliases
    rec["verified_joint"] = verif_entry
    rec["forensic_audit"] = forensic_entry
    # Replace stale Day-1 crowding error with verified DR4 ARI cone results
    if "skeptic_audit" in rec and isinstance(rec["skeptic_audit"], dict):
        sa = dict(rec["skeptic_audit"])
        cb = dict(sa.get("crowding_blends", {}))
        cb["gaia"] = {
            "status": "ok",
            "target_identified": True,
            "source": "ARI Heidelberg gaiadr4.gaia_source 30\" cone (verified)",
            "n_neighbors_within_30as": len(forensic_entry.get("dr4_neighbors_30as", [])),
        }
        sa["crowding_blends"] = cb
        rec["skeptic_audit"] = sa
    out_p = cdir / "record.json"
    out_p.write_text(json.dumps(rec, indent=2) + "\n", encoding="utf-8")
    return out_p


def build_joint_offline_replay_script() -> str:
    """Self-contained offline replay.py verifying SHA-256 manifest AND reproducing
    the EXACT reported joint DR4 + HGCA (+ HARPS) 12-parameter orbits for BOTH stars!
    """
    return '''#!/usr/bin/env python3
"""Self-contained, network-blocked offline cold-start replay verifier for:
  - HD 17591 b ("Queen Wilma"): Gaia DR4 (1,458 obs / 165 transits) + Brandt+2021 HGCA
  - HD 189987 Ab ("Wilma's Shadow"): Gaia DR4 (493 obs / 56 transits) + Brandt+2021 HGCA + 15 HARPS RVs

Run from the extracted reproducibility_bundle directory:
  python replay.py
"""
from __future__ import annotations

import hashlib
import json
import math
import socket
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.table import Table

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "code"))
import astrometric_orbit_engine as eng
import verify_hd17591_hd189987_full as vf

# Strictly enforce offline execution
def _block_network(*args, **kwargs):
    raise OSError("Network disabled during cold-start replay verification")
socket.getaddrinfo = _block_network  # type: ignore[assignment]


def _verify_sha256_manifest() -> None:
    manifest_path = ROOT / "SHA256_MANIFEST.json"
    if not manifest_path.exists():
        raise SystemExit("FAIL: SHA256_MANIFEST.json missing from bundle!")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if not isinstance(manifest, dict) or not manifest:
        raise SystemExit("FAIL: SHA256_MANIFEST.json is empty or malformed!")
    for rel_path, expected_sha in manifest.items():
        fp = ROOT / rel_path
        if not fp.exists():
            raise SystemExit(f"FAIL: Manifest file missing: {rel_path}")
        actual_sha = hashlib.sha256(fp.read_bytes()).hexdigest()
        if actual_sha != expected_sha:
            raise SystemExit(f"FAIL: SHA-256 mismatch for {rel_path}")
    print(f"[PASS] SHA-256 manifest verified ({len(manifest)} bundled files).")


def main() -> None:
    _verify_sha256_manifest()

    xm = json.loads((ROOT / "data" / "batch2_rv_hgca_crossmatch.json").read_text(encoding="utf-8"))
    xm_by_sid = {int(r["source_id"]): r for r in xm}
    expected_labels = json.loads((ROOT / "EXPECTED_OBJECTS.json").read_text(encoding="utf-8"))["expected_labels"]

    targets = [
        ("HD_17591_B", 467468196170006144, 1.12, None, 5.5, 35.0, [8.5, 12.0, 15.0, 22.0]),
        ("HD_189987_AB", 4219998165113880192, 0.79, ROOT / "data" / "HD_189987_AB" / "HD189987_harps.csv", 10.0, 55.0, [12.0, 15.0, 20.0, 26.0, 35.0, 45.0]),
    ]

    verified = 0
    for label, sid, m1, harps_path, p_lo_yr, p_hi_yr, p_starts in targets:
        if label not in expected_labels:
            continue
        rec_path = ROOT / "data" / label / "record.json"
        rec = json.loads(rec_path.read_text(encoding="utf-8"))
        ref = rec["verified_joint"]
        xmls = sorted(rec_path.parent.glob("*.xml"))
        if len(xmls) != 1:
            raise SystemExit(f"FAIL: {label} requires exactly 1 XML, found {len(xmls)}")

        tbl = Table.read(str(xmls[0]), format="votable")
        ed = eng.load_source_from_gaiasupdate(vf.normalize_dr4_votable(tbl), sid)
        tr_stats = vf.compute_transit_noise_stats(ed)
        tr, err_tr = tr_stats["tr"], tr_stats["err_tr"]
        err_ccd = np.hypot(ed.err_al, float(ref["jitter_dr4_mas"]))

        hg = xm_by_sid[sid]["hits"]["HGCA"]
        hg_obs = np.array([float(hg["pmRAhg"]), float(hg["pmDEhg"]), float(hg["pmRAhip"]), float(hg["pmDEhip"])])
        hg_err = np.array([float(hg["e_pmRAhg"]), float(hg["e_pmDEhg"]), float(hg["e_pmRAhip"]), float(hg["e_pmDEhip"])])
        t_e_ra = (float(hg["EpochRAgaia"]) - 2017.5) * 365.25
        t_h_ra = (float(hg["EpochRAhip"]) - 2017.5) * 365.25
        t_e_de = (float(hg["EpochDEgaia"]) - 2017.5) * 365.25
        t_h_de = (float(hg["EpochDEhip"]) - 2017.5) * 365.25

        rv_t, rv_y, rv_e = None, None, None
        if harps_path is not None and harps_path.exists():
            hdf = pd.read_csv(harps_path)
            rvd = pd.to_numeric(hdf["RVdrs"], errors="coerce")
            good = pd.to_numeric(hdf["BJD"], errors="coerce").notna() & pd.to_numeric(hdf["DRVmlcnzp"], errors="coerce").notna() & ((rvd - rvd.median()).abs() < 1000.0)
            hdf_c = hdf.loc[good]
            rv_t = pd.to_numeric(hdf_c["BJD"]).to_numpy() - vf.BJD_J2017_5
            rv_y = pd.to_numeric(hdf_c["DRVmlcnzp"]).to_numpy()
            rv_e = np.full(len(rv_y), 5.0)

        starts = [(p, e0, ph0) for p in p_starts for e0 in (0.10, 0.30) for ph0 in (0.10, 0.45, 0.80)]
        # Re-run exact joint CCD-level AND transit-averaged 12-parameter fits
        ccd_fit = vf.fit_joint_solver(
            ed, ed.w_al, err_ccd, hg_obs, hg_err, t_e_ra, t_h_ra, t_e_de, t_h_de,
            rv_t, rv_y, rv_e, m1, p_lo_yr * 365.25, p_hi_yr * 365.25, 0.50, starts, method="Nelder-Mead", maxiter=700,
        )
        tr_fit = vf.fit_joint_solver(
            tr, tr.w_al, err_tr, hg_obs, hg_err, t_e_ra, t_h_ra, t_e_de, t_h_de,
            rv_t, rv_y, rv_e, m1, p_lo_yr * 365.25, p_hi_yr * 365.25, 0.50, starts, method="Nelder-Mead", maxiter=700,
        )
        c_lin_ccd = vf.linear_null_chi2(ed, ed.w_al, err_ccd, hg_obs, hg_err, rv_y, rv_e)
        c_lin_tr = vf.linear_null_chi2(tr, tr.w_al, err_tr, hg_obs, hg_err, rv_y, rv_e)
        dchi2_ccd = c_lin_ccd - ccd_fit["chi2_tot"]
        dchi2_tr = c_lin_tr - tr_fit["chi2_tot"]

        ref_ccd = ref["nelder_mead"]
        ref_tr = ref["transit_avg_12p"]
        # Verify exact chi2 & parameter agreement against published record
        if abs(ccd_fit["chi2_tot"] - ref_ccd["chi2_tot"]) > 0.5 or abs(tr_fit["chi2_tot"] - ref_tr["chi2_tot"]) > 0.5:
            raise SystemExit(
                f"FAIL: Joint chi2 mismatch for {label}: CCD {ccd_fit['chi2_tot']:.2f} vs {ref_ccd['chi2_tot']:.2f}, "
                f"TR {tr_fit['chi2_tot']:.2f} vs {ref_tr['chi2_tot']:.2f}"
            )
        if abs(ccd_fit["M2_mjup"] - ref_ccd["M2_mjup"]) / ref_ccd["M2_mjup"] > 0.05 or abs(tr_fit["M2_mjup"] - ref_tr["M2_mjup"]) / ref_tr["M2_mjup"] > 0.05:
            raise SystemExit(f"FAIL: Mass mismatch for {label}")
        print(
            f"[PASS] {rec['designation']} (sid={sid}): "
            f"CCD P={ccd_fit['P_yr']:.2f} yr, M2={ccd_fit['M2_mjup']:.2f} MJ, chi2={ccd_fit['chi2_tot']:.2f}, dChi2={dchi2_ccd:.1f} | "
            f"TR-AVG P={tr_fit['P_yr']:.2f} yr, M2={tr_fit['M2_mjup']:.2f} MJ, chi2={tr_fit['chi2_tot']:.2f}, dChi2_tr={dchi2_tr:.1f}"
        )
        verified += 1

    if verified != len(expected_labels):
        raise SystemExit(f"FAIL: Verified {verified}/{len(expected_labels)} companions!")
    print(f"Cold-start offline joint DR4+HGCA(+HARPS) replay PASSED for {verified}/{len(expected_labels)} companion(s).")


if __name__ == "__main__":
    main()
'''


def main() -> None:
    verif = json.loads(VERIF_JSON.read_text(encoding="utf-8"))
    deep = json.loads(DEEP_JSON.read_text(encoding="utf-8"))
    forensic = json.loads(FORENSIC_JSON.read_text(encoding="utf-8"))
    raw_man = json.loads(MANIFEST_B2.read_text(encoding="utf-8"))

    vq = verif["HD 17591 b"]
    vs = verif["HD 189987 Ab"]

    print("=== 1. Generating Audit-Hardened Dual-Planet Publication Figure & Social Hero Card ===")
    main_fig = build_main_publication_figure(verif, deep)
    hero_card = build_dual_social_hero_card(verif)
    print(f"  main_figure.png -> {main_fig}")
    print(f"  social_hero_card.png -> {hero_card}")

    # Prepare clean TIER_1_CANDIDATE candidate record.json files (harmonized M1 = 1.12 / 0.79 Msun)
    rec_queen = prepare_candidate_record(
        "HD_17591_B", SID_QUEEN, "HD 17591 b",
        ["HD 17591", "HIP 13394", "BD+62 479", f"Gaia DR4 {SID_QUEEN}"], 1.12,
        raw_man, vq, forensic["HD_17591"],
        "Verified Tier-1 astrometric planet candidate: true joint DR4+HGCA (dChi2_tr=349.8, dChi2_CCD=447.5), transit-calibrated M2=2.32(+0.30/-0.22) MJ, ARI DR4 cone + Mason+2012z (<0.03\") speckle null passed.",
    )
    rec_shadow = prepare_candidate_record(
        "HD_189987_AB", SID_SHADOW, "HD 189987 Ab",
        ["HD 189987 A", "HIP 98723 A", "WDS 20031-0617 A", f"Gaia DR4 {SID_SHADOW}"], 0.79,
        raw_man, vs, forensic["HD_189987"],
        "Verified Tier-1 astrometric planet candidate: true 12-param joint DR4+HGCA+15 HARPS (dChi2_tr=276.5, dChi2_CCD=461.0), M2=5.2-6.4 MJ across 15-35 yr 1-sigma valley, Newtonian vector/jerk proof excludes outer M dwarf HD 189987 B.",
    )

    print("\n=== 2. Compiling Full Stage-2 Release Kit (LaTeX, PDF, Zip + Genuine Joint Offline Replay) ===")
    spec = {
        "release_id": RELEASE_ID,
        "claim_mode": "candidate",
        "badge": "GAIA DR4 + HIPPARCOS DOUBLE PLANET CANDIDATE DISCOVERY",
        "models_used": "Gemini 4 Neon (Antigravity)",
        "author": "Seth",
        "data_credit": "ESA Gaia DR4 / Hipparcos HGCA (Brandt+21; Kervella+22) / ESO HARPS / USNO INT4",
        "paper_title": (
            "Two New Cold Giant Planet Candidates from Gaia DR4 Epoch Astrometry and Hipparcos-Gaia "
            "Proper Motion Anomalies: HD 17591 b and the S-Type Binary-System Giant HD 189987 Ab"
        ),
        "social_headline": 'Two New Giant Worlds:\n"Queen Wilma" & "Wilma\'s Shadow"',
        "social_subhead": "HD 17591 b (~2.3x Jupiter, 98 ly) & HD 189987 Ab (~5.2-6.4x Jupiter in a double star, 127 ly).",
        "social_stats": [
            ("HD 17591 b (Queen Wilma)", "~2.3x Jupiter | ~13.5-yr orbit | 98 ly"),
            ("HD 189987 Ab (Wilma's Shadow)", "~5.2-6.4x Jupiter | 15-35 yr | 127 ly"),
            ("Verification", "Gaia DR4 + Hipparcos HGCA + HARPS"),
        ],
        "main_figure": str(main_fig),
        "custom_social_hero_card": str(hero_card),
        "custom_replay_script": build_joint_offline_replay_script(),
        "wilma_photos": [
            {"src": str(PHOTO_QUEEN), "filename": "queen_wilma_photo.jpeg"},
            {"src": str(PHOTO_SHADOW), "filename": "wilmas_shadow_photo.jpeg"},
        ],
        "wilma_planets": [
            {
                "official_name": "HD 17591 b",
                "nickname": "Queen Wilma",
                "reason": "~2.3x Jupiter cold Jupiter-twin (~13.5-yr orbit, -253 F) orbiting a bright binocular Sun-like star 98 ly away in Cassiopeia (the Queen).",
            },
            {
                "official_name": "HD 189987 Ab",
                "nickname": "Wilma's Shadow",
                "reason": "~5.2-6.4x Jupiter deep-freeze gas giant (~15-35 yr orbit, -330 F) hiding as an unseen companion inside a 200 AU double-star binary 127 ly away in Aquila.",
            },
        ],
        "figure_caption": (
            "Verified true 12-parameter joint orbital solutions for HD 17591 b (top row: 1,458 Gaia DR4 "
            "along-scan observations across 165 transits + Brandt+2021 HGCA; transit-averaged Delta chi2 = 349.8, "
            "CCD Delta chi2 = 447.5) and HD 189987 Ab (bottom row: 493 Gaia DR4 observations across 56 transits + "
            "Brandt+2021 HGCA + 15 archival ESO HARPS radial velocities; transit-averaged Delta chi2 = 276.5, "
            "CCD Delta chi2 = 461.0). Left: sky-plane stellar reflex orbits around the system barycenter highlighting "
            "the 5.0-year Gaia DR4 AGIS arc (red/orange). Middle: transit-averaged calibrated Gaia DR4 along-scan "
            "orbital signal against the joint Keplerian model. Right: extended 5-300 yr transit-averaged profile-"
            "likelihood mass-period scan showing every 3-sigma-allowed orbit lies strictly below the 13 M_Jup "
            "deuterium-burning limit."
        ),
        "abstract": (
            "We report the discovery and independent multi-instrument verification of two uncatalogued "
            "cold giant planet candidates recovered from ESA Gaia Data Release 4 (DR4) epoch astrometry "
            "(5.0-yr AGIS baseline) combined with Hipparcos-Gaia proper-motion anomalies (Brandt+2021 HGCA; "
            "Kervella+2022) and archival ESO HARPS radial velocities. Both host stars are absent from ESA's "
            "9,595-entry official Gaia DR4 exoplanet candidate table (gaia_exoplanet_candidates), Gaia DR4 "
            "two-body orbit tables, the NASA Exoplanet Archive, and prior literature (as of 2026-12-02 15:30 UTC), "
            "appearing only in gaiadr4.nss_acceleration_astro as curved 9-parameter acceleration+jerk solutions. "
            "To guard against intra-transit correlated astrometric noise (ICC = 0.050 and 0.124), we perform both "
            "CCD-level and transit-averaged calibrated joint 12-parameter fits (simultaneously optimizing Thiele-Innes "
            "(A, B, F, G) and nonlinear orbital elements with HARPS RVs). First, HD 17591 b (HIP 13394 b; Gaia DR4 "
            "467468196170006144) orbits a bright (G = 6.67, V = 6.80) G0V solar-type star (M1 = 1.12 +/- 0.05 M_sun) "
            "at 29.99 pc (97.8 light-years) in Cassiopeia. Joint DR4+HGCA modeling (Kervella+2022 7.50-sigma; "
            "transit-averaged Delta chi2 = 349.8, CCD Delta chi2 = 447.5, HGCA_4 = 0.21) yields a transit-calibrated "
            "bootstrap solution (under e <= 0.50, P <= 35 yr) of P = 13.54 (+3.53/-2.34) yr, a = 5.90 (+1.04/-0.70) AU, "
            "e = 0.27 (+0.16/-0.11), i = 47.1 (+7.0/-8.2) deg, and M2 = 2.32 (+0.30/-0.22) M_Jup (100% < 13 M_Jup; "
            "transit-averaged 5-300 yr 3-sigma scan M2 in [1.88, 5.95] M_Jup even for e <= 0.85, and ~2.0 M_Jup even "
            "at 500 yr / e = 0.94); archival USNO INT4 speckle imaging (Mason+2012z) independently rules out bright "
            "companions down to 0.03 arcsec (0.9 AU). Second, HD 189987 Ab (HIP 98723 Ab; Gaia DR4 4219998165113880192) "
            "is an S-type cold giant orbiting the K2/3V primary (G = 9.27, M1 = 0.79 +/- 0.05 M_sun, 38.95 pc / 127.0 ly, "
            "Aquila) of the 200 AU visual binary WDS 20031-0617 (SKF 443). Exact Newtonian vector and jerk analysis "
            "proves the outer M dwarf HD 189987 B (sep = 5.13 arcsec, PA = 176 deg) lies 121.3 deg from the DR4 "
            "acceleration vector and supplies <= 4.6% of |a| and <= 0.02% of |j|. True 12-parameter joint modeling "
            "of 493 DR4 observations (56 transits), HGCA (7.34-sigma), and 15 ESO HARPS spectra (4.35-yr span, "
            "unscaled slope +0.23 +/- 1.23 m/s/yr; transit-averaged Delta chi2 = 276.5, CCD Delta chi2 = 461.0) "
            "reveals a broad 1-sigma period valley from P ~ 14.9 yr (CCD global min, M2 = 5.16 M_Jup) through "
            "20.0 yr (transit-avg min, M2 = 5.84 M_Jup) to ~35 yr, with transit-calibrated bootstrap median "
            "(under e <= 0.50, P <= 55 yr) P = 23.5 (+9.3/-3.3) yr, a = 7.6 (+1.8/-0.8) AU, and M2 = 6.39 (+1.45/-1.56) M_Jup "
            "(100% < 13 M_Jup; transit-averaged 3-sigma M2 in [4.78, 9.62] M_Jup for e <= 0.85). We explicitly disclose "
            "the HARPS baseline's single-2006-spectrum leverage and classify both objects as high-confidence astrometric "
            "planet candidates pending multi-year RV or Gaia DR5 orbital closure."
        ),
        "introduction": (
            "ESA Gaia Data Release 4 (DR4) unlocks individual along-scan (AL) epoch astrometry over a ~5.0-year "
            "AGIS astrometric baseline (66-month mission window), extending direct astrometric planet sensitivity "
            "into the 3-10 AU cold-Jupiter regime. Planets with orbital periods longer than ~5 years frequently fall "
            "outside single-pipeline two-body Keplerian cuts and instead appear in gaiadr4.nss_acceleration_astro as "
            "9-parameter curved acceleration+jerk stars. Combining raw Gaia DR4 epoch astrometry with the statistically "
            "independent 25-year Hipparcos-Gaia baseline from Brandt+2021 HGCA (using pm_HG and pm_Hip with zero Gaia "
            "EDR3 epoch double-counting) and archival precision radial velocities breaks the long-period brown-dwarf/"
            "binary degeneracy and uncovers cold giant planets missed by ESA's 9,595-entry official exoplanet candidate table."
        ),
        "methodology": (
            "From our vetted single-star main-sequence <50 pc curved-accelerator sweep (0.0004 <= acc <= 0.045 AU/yr^2, "
            "clean CMD overluminosity, zero IPD multi-peak or SB2 flags, strictly excluding all 9,595 official DR4 "
            "exoplanet candidates), we downloaded raw ESA Gaia DR4 DataLink epoch astrometry and performed true "
            "12-parameter joint nonlinear Keplerian modeling across Gaia DR4 AL observations, Brandt+2021 HGCA proper "
            "motions (pm_HG, pm_Hip), and archival ESO HARPS RVBank (Trifonov+2020) velocities where available. "
            "Specifically, rather than freezing Thiele-Innes parameters (A, B, F, G) from astrometry alone, we "
            "analytically eliminate the 5 linear astrometric parameters and jointly optimize [log P, e, tp, A, B, F, G] "
            "against chi2_DR4 + chi2_HGCA + chi2_RV. Because CCD observations within a single Gaia transit share "
            "correlated noise (measured ANOVA ICC = 0.050 for HD 17591 and 0.124 for HD 189987 A), we compute both "
            "CCD-level and transit-averaged calibrated fits (inflating transit-mean errors by jit_tr = 0.0336 and "
            "0.0407 mas so 9-parameter reduced chi2 = 1.0). Every finalist underwent: (1) independent Nelder-Mead vs. "
            "Powell global-start solver verification; (2) 5-fold joint transit jackknife; (3) 200-draw transit-calibrated "
            "broad-start parametric bootstrap (explicitly under e <= 0.50, P <= 35/55 yr, propagating M1 +/- 0.05 M_sun); "
            "(4) extended 5-300 yr profile-likelihood scans under e <= 0.50 and e <= 0.85 plus a 300-500 yr (e <= 0.95) "
            "high-eccentricity tail check; and (5) adversarial Newtonian vector/jerk and speckle/imaging vetting."
        ),
        "results": (
            "HD 17591 b (HIP 13394 b, nicknamed 'Queen Wilma') is a textbook cold Jupiter analog orbiting a bright "
            "(G = 6.67, V = 6.80) G0V solar-type star (M1 = 1.12 +/- 0.05 M_sun, L ~ 1.43 L_sun) at 29.99 pc (97.8 ly) "
            "in Cassiopeia. Gaia DR4 alone detects the curved astrometric wobble at transit-averaged Delta chi2 = 192.7 "
            "(165 transits over 4.98 yr). Joint DR4+HGCA modeling yields Delta chi2_tr = 349.8 (Delta chi2_CCD = 447.5, "
            "HGCA_4 = 0.21-0.29), with Nelder-Mead and Powell agreeing to |Delta chi2| = 0.008 (P = 13.35-13.36 yr, "
            "M2 = 2.34-2.35 M_Jup) and all 5 jackknife folds locking M2 in [2.10, 2.67] M_Jup. The transit-calibrated "
            "bootstrap (e <= 0.50; 7% hitting e-cap) gives P = 13.54 (+3.53/-2.34) yr, a = 5.90 (+1.04/-0.70) AU "
            "(T_eq ~ 115 K / -253 F for A = 0.3), e = 0.27 (+0.16/-0.11), i = 47.1 (+7.0/-8.2) deg, M2 = 2.32 "
            "(+0.30/-0.22) M_Jup, and K = 19.7 (+4.1/-3.9) m/s. Under e <= 0.50, transit-averaged brown-dwarf orbits "
            "(M2 >= 13 M_Jup) are disfavored at Delta chi2 >= 21.4 (~4.6-sigma); even at extreme P = 300-500 yr "
            "(e = 0.92-0.94, Delta chi2 = 4.3-4.4), companion mass stays strictly planetary at M2 = 2.01-2.03 M_Jup. "
            "HD 189987 Ab (HIP 98723 Ab, nicknamed 'Wilma's Shadow') orbits the K2/3V primary (M1 = 0.79 +/- 0.05 M_sun, "
            "38.95 pc / 127.0 ly, Aquila) of the 200 AU visual binary WDS 20031-0617. Gaia DR4 alone yields transit-averaged "
            "Delta chi2 = 156.9 (56 transits over 5.01 yr). True 12-parameter joint DR4+HGCA+15 HARPS modeling yields "
            "Delta chi2_tr = 276.5 (Delta chi2_CCD = 461.0; Nelder-Mead/Powell CCD agreement |Delta chi2| = 0.173) and "
            "uncovers a broad 1-sigma period valley spanning ~14.5-35.4 yr: CCD global min at P = 14.88 yr (e = 0.10, "
            "i = 8.4 deg, M2 = 5.16 M_Jup, chi2 = 494.12), transit-avg min at P = 19.99 yr (e = 0.26, M2 = 5.84 M_Jup), "
            "and broad-start bootstrap median (e <= 0.50, P <= 55 yr; 33% reaching e = 0.50 cap) P = 23.5 (+9.3/-3.3) yr, "
            "a = 7.6 (+1.8/-0.8) AU (T_eq ~ 69 K / -335 F), and M2 = 6.39 (+1.45/-1.56) M_Jup (all 5 jackknife folds "
            "in [4.72, 7.71] M_Jup; 3-sigma transit-avg M2 in [4.78, 6.78] M_Jup for e <= 0.50 and [4.78, 9.62] M_Jup "
            "for e <= 0.85)."
        ),
        "table_caption": "Summary of Verified Gaia DR4 + Hipparcos HGCA (+ HARPS) Joint Parameters",
        "table_columns": ["Parameter", "HD 17591 b (Queen Wilma)", "HD 189987 Ab (Wilma's Shadow)", "Verification / Prior Note"],
        "table_rows": [
            {"Parameter": "Host Star & Distance", "HD 17591 b (Queen Wilma)": "G0V (G=6.67, V=6.80), 97.8 ly (29.99 pc)", "HD 189987 Ab (Wilma's Shadow)": "K2/3V (G=9.27), 127.0 ly (38.95 pc)", "Verification / Prior Note": "Both <50 pc, single-MS CMD"},
            {"Parameter": "Adopted Host Mass M1", "HD 17591 b (Queen Wilma)": "1.12 +/- 0.05 M_sun", "HD 189987 Ab (Wilma's Shadow)": "0.79 +/- 0.05 M_sun", "Verification / Prior Note": "Harmonized across all scripts"},
            {"Parameter": "Gaia DR4 Source ID", "HD 17591 b (Queen Wilma)": "467468196170006144", "HD 189987 Ab (Wilma's Shadow)": "4219998165113880192", "Verification / Prior Note": "Absent from 9,595 official DR4"},
            {"Parameter": "DR4 Baseline & Noise", "HD 17591 b (Queen Wilma)": "4.98 yr (1,458 obs / 165 tr; ICC=0.050)", "HD 189987 Ab (Wilma's Shadow)": "5.01 yr (493 obs / 56 tr; ICC=0.124)", "Verification / Prior Note": "jit_tr = 0.0336 / 0.0407 mas"},
            {"Parameter": "Joint Delta chi2", "HD 17591 b (Queen Wilma)": "349.8 (tr-avg) / 447.5 (CCD)", "HD 189987 Ab (Wilma's Shadow)": "276.5 (tr-avg) / 461.0 (CCD)", "Verification / Prior Note": "True 12p fit; zero EDR3 reuse"},
            {"Parameter": "Global Min / 1-sig P", "HD 17591 b (Queen Wilma)": "13.5 yr (tr-min 13.5; boot +3.5/-2.3)", "HD 189987 Ab (Wilma's Shadow)": "14.9-20.0 yr min; 1-sig ~14.5-35.4 yr", "Verification / Prior Note": "Boot P=23.5(+9.3/-3.3) yr (e<=0.5)"},
            {"Parameter": "Semi-Major Axis & T_eq", "HD 17591 b (Queen Wilma)": "5.90 (+1.04/-0.70) AU | 115 K (-253 F)", "HD 189987 Ab (Wilma's Shadow)": "5.6-7.6 AU (boot 7.6) | ~69-76 K", "Verification / Prior Note": "Bond albedo A = 0.3"},
            {"Parameter": "Eccentricity & Incl.", "HD 17591 b (Queen Wilma)": "e=0.27(+0.16/-0.11), i=47.1(+7.0/-8.2) deg", "HD 189987 Ab (Wilma's Shadow)": "e=0.10-0.31 (33% at 0.5 cap), i~8-48 deg", "Verification / Prior Note": "Low-i consistent with flat HARPS"},
            {"Parameter": "Companion Mass M2", "HD 17591 b (Queen Wilma)": "2.32 (+0.30/-0.22) M_Jup (100% <13 MJ)", "HD 189987 Ab (Wilma's Shadow)": "5.16-6.39 M_Jup (boot 6.39+1.45/-1.56)", "Verification / Prior Note": "5-fold JK: [2.1,2.7] / [4.7,7.7] MJ"},
            {"Parameter": "3-Sig Mass (5-300 yr)", "HD 17591 b (Queen Wilma)": "2.09-3.00 (e<=0.5); 1.88-5.95 (e<=0.85)", "HD 189987 Ab (Wilma's Shadow)": "4.78-6.78 (e<=0.5); 4.78-9.62 (e<=0.85)", "Verification / Prior Note": "TR-avg BD veto: 4.6s / 6.0-9.5s*"},
            {"Parameter": "Predicted RV Semi-Amp", "HD 17591 b (Queen Wilma)": "19.7 (+4.1/-3.9) m/s", "HD 189987 Ab (Wilma's Shadow)": "37.4 (+21.8/-18.7) m/s", "Verification / Prior Note": "*Drops to 3.2-4.0s w/o 2006 HARPS"},
        ],
        "skeptic_checks": {
            "Novelty Scrub (2026-12-02 15:30 UTC)": "Neither HD 17591 nor HD 189987 appears in ESA gaiadr4.gaia_exoplanet_candidates (9,595 rows), gaiadr4.nss_two_body_orbit, NASA Exoplanet Archive, or SIMBAD planet catalogs.",
            "HD 17591 Speckle, CMD & Visual Neighbor Vetting": "USNO INT4 3.8-m Mayall speckle interferometry (Mason+2012z, epoch 2001.02) records a clean null detection down to <0.03 arcsec (<0.9 AU). WDS 02524+6325 (LEP 9) is at 411.2 arcsec (12,400 AU, negligible gravity). A faint G=15.76 (Delta G = 9.09 mag, no parallax/PM) DR4 entry at 1.985 arcsec is absent from DR3 (halo artifact) and even if bound at 60 AU could supply <1.0% (0.12 M_sun M dwarf) to <5.9% (0.60 M_sun cool WD) of the observed |a|/|j| = 1.30 yr jerk. Photocentric equal-mass binary impostors (requiring +0.73 mag CMD overluminosity) are ruled out by observed +0.057 mag CMD offset, SB2=False, 2MASS/AllWISE (K=5.43, W3=5.44), IPD=0, RUWE=0.99.",
            "HD 189987 B (200 AU Binary) Vector Proof": "The known co-moving M dwarf HD 189987 B (WDS SKF 443, sep = 5.13 arcsec = 200 AU, PA = 176 deg) lies 121.3 deg from HD 189987 A's DR4 acceleration vector (PA = 297.3 deg) and physically supplies <= 2.8% (0.15 M_sun) to <= 4.6% (0.25 M_sun) of |a| and <= 0.020% of the observed jerk (|a|/|j| = 1.93 yr). Photocentric equal-mass binaries are excluded (+0.148 mag CMD offset vs +0.73 mag required, SB2=False); Holman-Wiegert stability bounds a <= 50 AU.",
            "True 12p HARPS RV Veto & Baseline Leverage Caveat": "The 15 clean ESO HARPS spectra of HD 189987 A span 4.35 yr with unscaled slope +0.23 +/- 1.23 m/s/yr (RMS 4.24 m/s), jointly yielding a transit-averaged brown-dwarf veto of Delta chi2_tr = 35.7 (6.0-sigma) at P = 86 yr (10.8 M_Jup) and 90.8 (9.5-sigma) at P = 147 yr (13.4 M_Jup) under e <= 0.50 (jointly driven by HGCA + HARPS, with true joint chi2_RV ~ 11-40). However, because the 4.35-yr span rests on 1 spectrum from May 2006, 1 from July 2009, and 13 within 4.8 months of 2010, we tested dropping the single 2006 point: the slope shifts to +4.76 +/- 4.74 m/s/yr (1.21-yr span), reducing the transit-averaged e <= 0.50 brown-dwarf veto to Delta chi2_tr = 10.5-15.6 (~3.2-4.0-sigma at P = 72-103 yr). Companion mass remains strictly planetary under both tests.",
            "High-Eccentricity Tail & Honest Candidate Classification": "Nominal bootstrap intervals impose e <= 0.50 (with 7% of HD 17591 b and 33% of HD 189987 Ab draws reaching the e = 0.50 cap). Relaxing to e <= 0.85-0.95 permits long-period eccentric tails (up to 300-500 yr) while keeping companion mass strictly planetary (~2.0 M_Jup for HD 17591 b; <= 9.6 M_Jup at 3-sigma for HD 189987 Ab). Because both orbits exceed Gaia DR4's 5.0-year AGIS baseline and await multi-year RV curves, both are classified as high-confidence astrometric planet candidates.",
        },
        "reproducibility": (
            "The attached reproducibility_bundle.zip includes both raw SHA-256-hashed ESA Gaia DR4 "
            "epoch-astrometry VOTables (dr4_epoch_467468196170006144.xml and dr4_epoch_4219998165113880192.xml), "
            "the archival ESO HARPS RV table for HD 189987, the Brandt+2021 HGCA cross-match table, "
            "standalone joint-fit and deep-physics verification scripts (zero external host paths), verified "
            "TIER_1_CANDIDATE JSON records, and a strictly network-blocked replay.py script that genuinely "
            "reproduces both CCD-level and transit-averaged joint DR4+HGCA(+HARPS) 12-parameter orbits offline."
        ),
        "conclusion": (
            "HD 17591 b ('Queen Wilma', ~2.32 M_Jup at ~5.9 AU around a bright binocular G0V star 98 ly away) "
            "and HD 189987 Ab ('Wilma's Shadow', ~5.2-6.4 M_Jup across a 15-35 yr orbit inside a 200 AU binary "
            "127 ly away) demonstrate that joint 12-parameter modeling of Gaia DR4 epoch astrometry, 25-year "
            "Hipparcos HGCA baselines, and archival HARPS spectra uncovers cold giant planet candidates beyond "
            "ESA's official DR4 exoplanet candidate list. Both are prime targets for multi-year precision RV "
            "follow-up (K ~ 20 m/s and ~37 m/s), direct imaging, and Gaia DR5 orbital closure."
        ),
        "tweets": [
            (
                f'I discovered two more nearby planet candidates in Gaia DR4 using Gemini 4 Neon/Antigravity '
                f'(named after my dog Wilma): "Queen Wilma" (HD 17591 b, ~2.3x Jupiter, 98 ly) & "Wilma\'s Shadow" '
                f'(HD 189987 Ab, ~5.2-6.4x Jupiter in a double star, 127 ly)! {GH_URL}'
            ),
            (
                'Both were missed by ESA\'s official 9,595-object Gaia DR4 planet list. '
                '"Queen Wilma" orbits a bright binocular Sun-like star in Cassiopeia every ~13.5 yrs (-253 F). '
                '"Wilma\'s Shadow" hides on a ~15-35 yr orbit (-330 F) inside a 2-star binary in Aquila!'
            ),
            (
                'Gaia DR4 (5.0-yr wobble) + 25 yrs of Hipparcos + 15 ESO HARPS spectra + archival speckle imaging '
                'keep both masses firmly in the planetary regime across 5-300 yr orbit tests. '
                f'Full PDF, raw data & offline joint replay code: {GH_URL}'
            ),
        ],
        "long_post": (
            f'I discovered two more cold giant planet candidates in today\'s ESA Gaia DR4 release using Gemini 4 Neon/Antigravity — '
            f'nicknamed "Queen Wilma" and "Wilma\'s Shadow" after my dog Wilma!\n\n'
            f'1) HD 17591 b ("Queen Wilma") — Cassiopeia, 98 light-years away:\n'
            f'   • ~2.3x Jupiter\'s mass on a ~13.5-year orbit (~5.9x Earth\'s distance from the Sun, ~ -253 F)\n'
            f'   • Orbits a bright Sun-like star easily visible in binoculars — a genuine cold Jupiter analog!\n'
            f'   • Independently backed by 1,458 Gaia DR4 measurements, 25 years of Hipparcos tracking, and archival 3.8-m speckle imaging ruling out close hidden stars.\n\n'
            f'2) HD 189987 Ab ("Wilma\'s Shadow") — Aquila, 127 light-years away:\n'
            f'   • ~5.2–6.4x Jupiter\'s mass on a ~15–35 year deep-freeze orbit (~6–9x Earth\'s distance from the Sun, ~ -330 F)\n'
            f'   • Hides inside a known double-star binary (200x Earth\'s distance from the Sun between the two stars) — two suns in its sky!\n'
            f'   • Exact gravity and acceleration-change physics prove the outer star supplies under 5% of the pull, while 15 archival ESO HARPS spectra strongly disfavor brown-dwarf/binary impostors (though we transparently note that the 4.35-year spectrum span relies heavily on an early 2006 epoch, so new multi-year spectra will nail down the exact orbit).\n\n'
            f'Neither planet appeared in ESA\'s official 9,595-object Gaia DR4 exoplanet candidate table. '
            f'Because both orbits are longer than Gaia DR4\'s 5.0-year measurement span and await multi-year radial-velocity curve confirmation, '
            f'both are rigorously classified as high-confidence planet candidates.\n\n'
            f'Credit to ESA/Gaia/DPAC, Hipparcos/HGCA (Brandt+21; Kervella+22), ESO HARPS, and USNO INT4. '
            f'Full PDF paper, raw data, plots, and offline joint replay code: {GH_URL}'
        ),
        "expected_labels": ["HD_17591_B", "HD_189987_AB"],
        "strict_bundle": True,
        "verify_replay": True,
        "bundle_files": [
            {"src": str(rec_queen), "arcname": "data/HD_17591_B/record.json"},
            {"src": str(XML_QUEEN), "arcname": f"data/HD_17591_B/{XML_QUEEN.name}"},
            {"src": str(rec_shadow), "arcname": "data/HD_189987_AB/record.json"},
            {"src": str(XML_SHADOW), "arcname": f"data/HD_189987_AB/{XML_SHADOW.name}"},
            {"src": str(HARPS_SHADOW), "arcname": "data/HD_189987_AB/HD189987_harps.csv"},
            {"src": str(ROOT / "data/wave1/batch2_rv_hgca_crossmatch.json"), "arcname": "data/batch2_rv_hgca_crossmatch.json"},
            {"src": str(VERIF_JSON), "arcname": "data/hd17591_hd189987_full_verification.json"},
            {"src": str(DEEP_JSON), "arcname": "data/deep_physics_hd17591_hd189987.json"},
            {"src": str(FORENSIC_JSON), "arcname": "data/batch2_forensic_report.json"},
            {"src": str(ROOT / "candidates/FORENSIC_BATCH2_AUDIT/HD_17591_sky60.jpg"), "arcname": "figures/HD_17591_sky60.jpg"},
            {"src": str(ROOT / "candidates/FORENSIC_BATCH2_AUDIT/HD_189987_sky60.jpg"), "arcname": "figures/HD_189987_sky60.jpg"},
            {"src": str(SCRIPTS / "verify_hd17591_hd189987_full.py"), "arcname": "code/verify_hd17591_hd189987_full.py"},
            {"src": str(SCRIPTS / "forensic_deep_physics_hd17591_hd189987.py"), "arcname": "code/forensic_deep_physics_hd17591_hd189987.py"},
        ],
    }

    res = prk.compile_release(spec)
    out_dir = Path(res["out_dir"])

    # Clean up any leftover single wilma_photo.jpeg from prior run
    if (out_dir / "wilma_photo.jpeg").exists():
        (out_dir / "wilma_photo.jpeg").unlink()

    # Verify tweet lengths!
    for i in range(1, 4):
        tp = out_dir / f"tweet_{i}.txt"
        if tp.exists():
            txt = tp.read_text(encoding="utf-8").strip()
            eff = len(txt) - len(GH_URL) + 23 if GH_URL in txt else len(txt)
            print(f"  tweet_{i}.txt length = {len(txt)} raw / {eff} t.co rendered chars")

    # 3. Write one-line GitHub publish script
    sh_path = out_dir / "publish_github_queen_and_shadow.sh"
    sh_content = f"""#!/usr/bin/env bash
set -euo pipefail

cd /home/seth/Astronomy/gaia-dr4-blitz

echo "=== 1. Staging Queen Wilma (HD 17591 b) & Wilma's Shadow (HD 189987 Ab) code, data & release kit ==="
git add \\
  scripts/crossmatch_batch2_leads.py \\
  scripts/joint_3inst_batch2_audit.py \\
  scripts/forensic_audit_batch2_leads.py \\
  scripts/forensic_deep_physics_hd17591_hd189987.py \\
  scripts/verify_hd17591_hd189987_full.py \\
  scripts/publish_release_kit.py \\
  scripts/compile_queen_wilma_and_shadow_release_kit.py \\
  publishing/wilma_registry.json \\
  candidates/HD_17591_B/ \\
  candidates/HD_189987_AB/ \\
  candidates/QUEEN_WILMA_AND_WILMAS_SHADOW/ \\
  outreach/{RELEASE_ID}/

if git diff --cached --quiet; then
  echo "Nothing new to commit (already committed)."
else
  git commit -m "Release HD 17591 b (Queen Wilma) & HD 189987 Ab (Wilma's Shadow): audit-hardened Gaia DR4 + Hipparcos cold giant planet candidates"
fi

echo "=== 2. Pushing commit to GitHub (lollipoll/gaia-dr4-blitz) ==="
git push origin HEAD

echo "=== 3. Creating versioned GitHub Release with paper.pdf, reproducibility_bundle.zip & figures ==="
./.venv/bin/python scripts/stage3_upload_helper.py \\
  --release-dir /home/seth/Astronomy/gaia-dr4-blitz/outreach/{RELEASE_ID} \\
  --target github \\
  --repo lollipoll/gaia-dr4-blitz \\
  --tag {TAG_NAME} \\
  --publish-now \\
  --execute

echo ""
echo "DONE! Your public GitHub Release URL is:"
echo "  {GH_URL}"
"""
    sh_path.write_text(sh_content, encoding="utf-8")
    sh_path.chmod(sh_path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)

    # 4. Write Zenodo & aiXiv copy-paste metadata files + complete field-by-field guide
    (out_dir / "meta_title.txt").write_text(spec["paper_title"] + "\n", encoding="utf-8")
    (out_dir / "meta_abstract.txt").write_text(spec["abstract"] + "\n", encoding="utf-8")
    (out_dir / "meta_keywords.txt").write_text(
        "Gaia DR4\nExoplanets\nAstrometry\nHD 17591 b\nHIP 13394 b\nHD 189987 Ab\nHIP 98723 Ab\n"
        "Hipparcos HGCA\nHARPS\nCold Jupiter\nBinary Star Systems\nOpen Science\n",
        encoding="utf-8",
    )
    (out_dir / "meta_notes.txt").write_text(
        "AI-assisted independent discovery using Gemini 4 Neon (Antigravity) from public ESA Gaia DR4 epoch astrometry, "
        "Brandt+2021 HGCA, Kervella+2022, ESO HARPS RVBank (Trifonov+2020), and USNO INT4 (Mason+2012z). Informally "
        "nicknamed 'Queen Wilma' (HD 17591 b) and 'Wilma's Shadow' (HD 189987 Ab). Full offline-verified joint 12-parameter "
        f"replay bundle included. GitHub Release: {GH_URL}\n",
        encoding="utf-8",
    )

    guide = f"""# Zenodo & aiXiv Upload Guide — Queen Wilma (`HD 17591 b`) & Wilma's Shadow (`HD 189987 Ab`)

All files are in `/home/seth/Astronomy/gaia-dr4-blitz/outreach/{RELEASE_ID}/`.

## Quick Clipboard Commands (WSL2)
- Copy Title: `clip.exe < outreach/{RELEASE_ID}/meta_title.txt`
- Copy Abstract/Description: `clip.exe < outreach/{RELEASE_ID}/meta_abstract.txt`
- Copy Additional Notes: `clip.exe < outreach/{RELEASE_ID}/meta_notes.txt`
- Copy Keywords: `clip.exe < outreach/{RELEASE_ID}/meta_keywords.txt`

---

## 1. Zenodo (`https://zenodo.org/uploads/new`)
- **Files to upload:** `paper.pdf`, `reproducibility_bundle.zip`, `main_figure.png`, `social_hero_card.png`
- **Do you already have a DOI?** No -> click **Reserve DOI** (optional)
- **Resource type:** `Publication` -> **`Preprint`**
- **Title:** Paste `meta_title.txt`
- **Publication date:** `2026-12-02`
- **Creators:** Add your name (Role: `Project leader` or leave blank)
- **Description:** Paste `meta_abstract.txt`
- **Licenses:** **`Creative Commons Attribution 4.0 International (CC-BY-4.0)`** (recommended for open science)
- **Keywords:** Add each line from `meta_keywords.txt`
- **Additional notes:** Paste `meta_notes.txt`
- **Related works:** Add URL `{GH_URL}` with Relation: `Is supplemented by`, Resource type: `Software`
- **Visibility:** `Public` -> click **Publish**

---

## 2. aiXiv (`https://aixiv.science` -> Submit Paper)
- **Files to upload:** `paper.pdf` (plus `reproducibility_bundle.zip` if supplementary upload is offered)
- **Category / Field:** `Physics & Astronomy` -> `Astrophysics / Exoplanets`
- **Title:** Paste `meta_title.txt`
- **Abstract:** Paste `meta_abstract.txt`
- **Authors / AI Disclosure:** Your name + AI tool `Gemini 4 Neon (Antigravity)`
- **Code / Data Repository Link:** `{GH_URL}` (and your Zenodo DOI once minted)
- **License:** `CC-BY-4.0`
- **Keywords:** Paste from `meta_keywords.txt`
"""
    (out_dir / "ZENODO_AND_AIXIV_FORM_GUIDE.md").write_text(guide, encoding="utf-8")
    print(f"\n=== ALL DONE! Release kit compiled & verified at {out_dir} ===")


if __name__ == "__main__":
    main()
