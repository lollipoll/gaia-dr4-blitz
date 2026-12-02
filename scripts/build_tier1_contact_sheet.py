"""Tier-1 Visual Contact Sheet Builder (Token-Efficient Visual Audit).

Scans `candidates/*/record.json` for `TIER_1_*` finalists (ignoring PRERELEASE_/DEMO_/CONTROL_
unless `--include-demo` is passed), fetches/caches a 60"x60" Legacy Survey DR10 / DSS2 sky cutout
for each target (with graceful offline fallback), and stitches up to 4 candidates per contact-sheet
PNG (`logs/tier1_contact_sheet_<N>.png`) showing:
  [ Orbit Diagnostic Plot | 60" Sky Cutout w/ Crosshair | Key Metrics & Skeptic Box ]

This cuts visual inspection cost by 4x-8x (1-2 images total instead of 10-20 separate PNGs).

Usage:
  python scripts/build_tier1_contact_sheet.py
  python scripts/build_tier1_contact_sheet.py --include-demo --no-fetch
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

os.environ.setdefault("MPLCONFIGDIR", "/home/seth/Astronomy/gaia-dr4-blitz/logs/mplconfig")

import matplotlib
matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
CAND_DIR = ROOT / "candidates"
LOGS_DIR = ROOT / "logs"
PC_TO_LY = 3.26156


def fetch_or_load_sky_cutout(cdir: Path, label: str, ra_deg: float, dec_deg: float, allow_fetch: bool = True) -> tuple[Path | None, str]:
    """Return (cutout_path, source_tag) for a 60"x60" optical sky cutout, caching locally."""
    for existing_name in (f"{label}_sky_cutout.jpg", f"{label}_sky_cutout.png", "sky_cutout.jpg", "sky_cutout.png"):
        p = cdir / existing_name
        if p.exists() and p.stat().st_size > 1500:
            return p, "cached"

    if not allow_fetch:
        return None, "offline_skipped"

    out_jpg = cdir / f"{label}_sky_cutout.jpg"
    # 1. Legacy Survey DR10 JPEG cutout (~60"x60" at 0.33"/pix -> 180x180)
    urls = [
        ("LS-DR10", f"https://www.legacysurvey.org/viewer/jpeg-cutout?ra={ra_deg:.6f}&dec={dec_deg:.6f}&size=180&layer=ls-dr10&pixscale=0.33"),
        ("DSS2-Color", f"https://alasky.cds.unistra.fr/hips-image-services/hips2fits?hips=CDS/P/DSS2/color&width=180&height=180&fov=0.0167&projection=TAN&coordsys=icrs&ra={ra_deg:.6f}&dec={dec_deg:.6f}&format=jpg"),
    ]
    for tag, url in urls:
        try:
            body, _ = am.http_fetch(url, timeout=15, retries=0)
            if len(body) > 1500 and body[:2] == b"\xff\xd8":
                out_jpg.write_bytes(body)
                am.log_provenance(url, f"Sky cutout {tag} {label}", out_jpg, len(body), am.sha256_bytes(body))
                return out_jpg, tag
        except Exception:
            continue
    return None, "unavailable"


def load_candidates(
    include_demo: bool = False,
    include_tier2: bool = False,
    manifest_path: Path | None = None,
) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    allowed_prefixes = ("TIER_1_", "IMPOSTOR_", "TOI_MASS_CONFIRMATION")
    if manifest_path is not None:
        if not manifest_path.exists():
            raise FileNotFoundError(f"Contact-sheet manifest does not exist: {manifest_path}")
        payload = json.loads(manifest_path.read_text(encoding="utf-8"))
        arr = payload.get("results", []) if isinstance(payload, dict) else payload
        for rec in arr:
            label = str(rec.get("label", ""))
            if not include_demo and label.startswith(("PRERELEASE_", "DEMO_", "CONTROL_")):
                continue
            tier = str(rec.get("tier", ""))
            ok = tier.startswith(allowed_prefixes) or (include_tier2 and tier.startswith("TIER_2_"))
            if not ok:
                continue
            cdir = CAND_DIR / label
            figs = list(cdir.glob("*_orbit_diagnostic.png")) if cdir.exists() else []
            rec_copy = dict(rec)
            rec_copy["_cdir"] = str(cdir)
            rec_copy["_fig_path"] = str(figs[0]) if figs else ""
            records.append(rec_copy)
        return records

    if not CAND_DIR.exists():
        return records
    for rec_path in sorted(CAND_DIR.glob("*/record.json")):
        folder = rec_path.parent.name
        if not include_demo and folder.startswith(("PRERELEASE_", "DEMO_", "CONTROL_")):
            continue
        try:
            rec = json.loads(rec_path.read_text(encoding="utf-8"))
        except Exception:
            continue
        tier = str(rec.get("tier", ""))
        ok = tier.startswith(allowed_prefixes) or (include_tier2 and tier.startswith("TIER_2_"))
        if not ok:
            continue
        figs = list(rec_path.parent.glob("*_orbit_diagnostic.png"))
        rec["_cdir"] = str(rec_path.parent)
        rec["_fig_path"] = str(figs[0]) if figs else ""
        records.append(rec)
    return records


def build_sheets(
    records: list[dict[str, Any]],
    per_sheet: int = 4,
    allow_fetch: bool = True,
    prefix: str = "tier1_contact_sheet",
) -> list[dict[str, Any]]:
    LOGS_DIR.mkdir(parents=True, exist_ok=True)
    # Remove stale sheets with same prefix
    for old in LOGS_DIR.glob(f"{prefix}_*.png"):
        old.unlink()

    sheets_meta: list[dict[str, Any]] = []
    if not records:
        return sheets_meta

    for idx in range(0, len(records), per_sheet):
        batch = records[idx : idx + per_sheet]
        sheet_num = (idx // per_sheet) + 1
        n_rows = len(batch)
        fig = plt.figure(figsize=(16.5, 4.1 * n_rows), dpi=130, facecolor="#11141a")
        gs = fig.add_gridspec(n_rows, 3, width_ratios=[2.3, 1.0, 1.15], wspace=0.08, hspace=0.22)

        labels_on_sheet: list[str] = []
        for r_i, rec in enumerate(batch):
            label = str(rec.get("label", "UNKNOWN"))
            labels_on_sheet.append(label)
            cdir = Path(rec["_cdir"])
            ra_deg = float(rec.get("ra_deg", 0.0))
            dec_deg = float(rec.get("dec_deg", 0.0))

            # Col 0: Orbit diagnostic plot
            ax_orb = fig.add_subplot(gs[r_i, 0])
            ax_orb.set_facecolor("#181c24")
            fig_path = Path(rec["_fig_path"]) if rec.get("_fig_path") else None
            if fig_path and fig_path.exists():
                img = mpimg.imread(str(fig_path))
                ax_orb.imshow(img)
            else:
                ax_orb.text(0.5, 0.5, "No orbit diagnostic PNG", color="#cccccc", ha="center", va="center", fontsize=11)
            ax_orb.set_title(f"[{r_i+1}] {label} ({rec.get('tier', '')})", color="white", fontsize=10.5, fontweight="bold", loc="left")
            ax_orb.axis("off")

            # Col 1: 60" sky cutout
            ax_sky = fig.add_subplot(gs[r_i, 1])
            ax_sky.set_facecolor("#181c24")
            cut_path, cut_tag = fetch_or_load_sky_cutout(cdir, label, ra_deg, dec_deg, allow_fetch=allow_fetch)
            if cut_path and cut_path.exists():
                sky_img = mpimg.imread(str(cut_path))
                ax_sky.imshow(sky_img)
                h, w = sky_img.shape[:2]
                cx, cy = w / 2.0, h / 2.0
                r_box = min(h, w) * 0.09
                ax_sky.plot([cx - r_box * 2.2, cx - r_box], [cy, cy], color="#00ff88", lw=1.2)
                ax_sky.plot([cx + r_box, cx + r_box * 2.2], [cy, cy], color="#00ff88", lw=1.2)
                ax_sky.plot([cx, cx], [cy - r_box * 2.2, cy - r_box], color="#00ff88", lw=1.2)
                ax_sky.plot([cx, cx], [cy + r_box, cy + r_box * 2.2], color="#00ff88", lw=1.2)
                ax_sky.set_title(f"60\" Sky ({cut_tag})", color="#b8e2ff", fontsize=9.5)
            else:
                ax_sky.text(
                    0.5,
                    0.5,
                    f"Sky Cutout\n({cut_tag})\nRA={ra_deg:.4f}\nDec={dec_deg:.4f}",
                    color="#aaaaaa",
                    ha="center",
                    va="center",
                    fontsize=9.5,
                )
                ax_sky.set_title("60\" Sky Cutout", color="#b8e2ff", fontsize=9.5)
            ax_sky.axis("off")

            # Col 2: Compact skeptic & orbit stats card
            ax_txt = fig.add_subplot(gs[r_i, 2])
            ax_txt.set_facecolor("#181c24")
            for spine in ax_txt.spines.values():
                spine.set_edgecolor("#2f3848")
            ax_txt.set_xticks([])
            ax_txt.set_yticks([])

            kep = rec.get("keplerian", {})
            ast = kep.get("astrometry", {})
            dm = kep.get("dark_mass", {})
            camp = kep.get("campbell", {})
            audit = rec.get("skeptic_audit", {})
            sed = audit.get("sed_companion_test", {})
            scan = audit.get("scan_geometry", {})
            jk = audit.get("jackknife_5fold", {})
            gaia_nb = audit.get("crowding_blends", {}).get("gaia", {})

            plx = max(float(ast.get("plx_mas", 1e-4)), 1e-4)
            dist_ly = (1000.0 / plx) * PC_TO_LY
            lines = [
                f"Gaia DR4 {rec.get('source_id')}",
                f"Prong: {rec.get('prong')} | G={float(rec.get('g_mag', 0)):.2f}",
                f"Dist: {dist_ly:.0f} ly ({1000.0/plx:.1f} pc)",
                f"P={float(kep.get('period_day', 0)):.1f} d | e={float(kep.get('ecc', 0)):.2f}",
                f"a0={float(camp.get('a0_mas', 0)):.2f} mas | i={float(camp.get('inc_deg', 0)):.1f} deg",
                f"M2={float(dm.get('m2_msun', 0)):.3f} Msun ({float(dm.get('m2_mjup', 0)):.1f} MJ)",
                f"JK M2: {float(jk.get('m2_msun_min', 0)):.3f}-{float(jk.get('m2_msun_max', 0)):.3f} Msun",
                f"dChi2={float(rec.get('delta_chi2', 0)):.0f} | rChi2: {rec.get('single_star_red_chi2')}->{rec.get('keplerian_red_chi2')}",
                f"Scan: {scan.get('scan_geometry_flag')} (R2={scan.get('axial_scan_rayleigh_R2')})",
                f"SED: {sed.get('verdict', 'N/A')[:32]}",
                f"SIMBAD={audit.get('simbad', {}).get('n_matches')} | Exo={audit.get('exoplanet_archive', {}).get('n_planets')} | Day1={audit.get('day1_blocklisted')}",
                f"Gaia <6\": {gaia_nb.get('n_neighbors_0p3_to_6as')} | IPD={gaia_nb.get('target_ipd_frac_multi_peak')}",
            ]
            ax_txt.text(
                0.04,
                0.95,
                "\n".join(lines),
                color="#e6edf3",
                va="top",
                ha="left",
                fontsize=8.6,
                family="monospace",
                linespacing=1.32,
                transform=ax_txt.transAxes,
            )

        out_png = LOGS_DIR / f"{prefix}_{sheet_num}.png"
        fig.subplots_adjust(left=0.015, right=0.985, top=0.94, bottom=0.02)
        fig.suptitle(
            f"Gaia DR4 Tier-1 Visual Audit Contact Sheet #{sheet_num} ({len(batch)} candidates)",
            color="white",
            fontsize=13,
            fontweight="bold",
            y=0.985,
        )
        fig.savefig(out_png, facecolor=fig.get_facecolor())
        plt.close(fig)
        sheets_meta.append({"sheet": str(out_png), "candidates": labels_on_sheet})

    return sheets_meta


def main() -> None:
    parser = argparse.ArgumentParser(description="Build Tier-1 Visual Audit Contact Sheets")
    parser.add_argument("--manifest", type=str, default="", help="Read finalists strictly from a pass wave1_live_results_*.json manifest")
    parser.add_argument("--prefix", type=str, default="tier1_contact_sheet", help="Filename prefix (pass-scoped prefixes prevent clobbering prior passes)")
    parser.add_argument("--include-demo", action="store_true", help="Include PRERELEASE_/DEMO_ test candidates")
    parser.add_argument("--include-tier2", action="store_true", help="Also include TIER_2_ runners-up")
    parser.add_argument("--per-sheet", type=int, default=4, help="Candidates per contact sheet PNG")
    parser.add_argument("--no-fetch", action="store_true", help="Skip downloading remote sky cutouts (use cached/placeholder)")
    args = parser.parse_args()

    manifest_path = Path(args.manifest) if args.manifest else None
    records = load_candidates(include_demo=args.include_demo, include_tier2=args.include_tier2, manifest_path=manifest_path)
    sheets = build_sheets(records, per_sheet=args.per_sheet, allow_fetch=not args.no_fetch, prefix=args.prefix)
    manifest = {
        "utc": datetime.now(timezone.utc).isoformat(),
        "prefix": args.prefix,
        "source_manifest": str(manifest_path) if manifest_path else None,
        "n_candidates": len(records),
        "n_sheets": len(sheets),
        "sheets": sheets,
    }
    LOGS_DIR.mkdir(parents=True, exist_ok=True)
    # Write pass-scoped manifest when custom prefix is used, plus atomic latest pointer
    if args.prefix != "tier1_contact_sheet":
        scoped_manifest = LOGS_DIR / f"{args.prefix}.json"
        tmp_sc = scoped_manifest.with_name(f".{scoped_manifest.name}.tmp.{os.getpid()}")
        tmp_sc.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        os.replace(tmp_sc, scoped_manifest)
    out_manifest = LOGS_DIR / "tier1_contact_sheets.json"
    tmp_out = out_manifest.with_name(f".{out_manifest.name}.tmp.{os.getpid()}")
    tmp_out.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp_out, out_manifest)
    print(f"Contact sheets built: {len(records)} candidates -> {len(sheets)} sheet(s) ({out_manifest})")
    for s in sheets:
        print(f"  {s['sheet']}: {', '.join(s['candidates'])}")


if __name__ == "__main__":
    main()
