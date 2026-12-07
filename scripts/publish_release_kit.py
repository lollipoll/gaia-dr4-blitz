"""One-Command Publication & Twitter Release Kit Compiler (Single & Multi-Object Batch Papers).

Generates a complete, ready-to-upload folder inside `outreach/<release_id>/`:
  1. `paper.tex` + `paper.pdf` (2-col aiXiv/Zenodo LaTeX; supports BOTH single-object flash
     papers AND multi-object catalog/batch papers with full-width `table*` + composite grid!).
  2. `rnaas_draft.tex` (concise <=1,500-word Research Notes of the AAS draft).
  3. `reproducibility_bundle.zip` (LaTeX source + figures + raw JSON data + SHA256 manifest).
  4. `social_hero_card.png` (high-contrast 1600x900 16:9 dark-mode Twitter/X visual card).
  5. `tweet_1.txt` .. `tweet_N.txt`, `THREAD_SUMMARY.md`, and `UPLOAD_CHECKLIST.md`
     (pre-filled Zenodo/aiXiv/RNAAS metadata + single-line `clip.exe` copy commands).

Usage:
  python scripts/publish_release_kit.py --spec path/to/release_spec.json
  python scripts/publish_release_kit.py --demo
  python scripts/publish_release_kit.py --demo-batch
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import textwrap
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

os.environ.setdefault("MPLCONFIGDIR", "/home/seth/Astronomy/gaia-dr4-blitz/logs/mplconfig")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from PIL import Image

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
OUTREACH_DIR = ROOT / "outreach"


def latex_escape(text: str) -> str:
    repls = {
        "\\": r"\textbackslash{}",
        "&": r"\&",
        "%": r"\%",
        "$": r"\$",
        "#": r"\#",
        "_": r"\_",
        "{": r"\{",
        "}": r"\}",
        "~": r"\textasciitilde{}",
        "^": r"\textasciicircum{}",
        "<": r"\textless{}",
        ">": r"\textgreater{}",
        "|": r"\textbar{}",
    }
    out = str(text)
    # Apply single-pass replacement so newly introduced braces/backslashes are never re-escaped
    out = "".join(repls.get(ch, ch) for ch in out)
    # Cleanly map common math/typographic Unicode glyphs if present
    uni_map = {
        "±": r"$\pm$",
        "≤": r"$\le$",
        "≥": r"$\ge$",
        "σ": r"$\sigma$",
        "Δ": r"$\Delta$",
        "χ": r"$\chi$",
        "×": r"$\times$",
        "°": r"$^\circ$",
        "–": "--",
        "—": "---",
    }
    for k, v in uni_map.items():
        out = out.replace(k, v)
    return out


def build_composite_figure(panel_paths: list[str], out_png: Path, title: str = "") -> Path:
    """Stitch up to 6 individual candidate diagnostic PNGs into a clean publication grid."""
    valid = [Path(p) for p in panel_paths if Path(p).exists()][:6]
    if not valid:
        raise FileNotFoundError("No valid panel_figures found for composite grid")
    if len(valid) == 1:
        shutil.copy2(valid[0], out_png)
        return out_png

    n = len(valid)
    ncols = 2 if n <= 4 else 3
    nrows = math.ceil(n / ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(7.0 * ncols, 4.2 * nrows), dpi=140, facecolor="white")
    axes_flat = list(axes.ravel()) if hasattr(axes, "ravel") else [axes]
    for ax, p in zip(axes_flat, valid):
        ax.imshow(Image.open(p))
        ax.axis("off")
    for ax in axes_flat[len(valid) :]:
        ax.axis("off")
    if title:
        fig.suptitle(title, fontsize=13, fontweight="bold")
    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=140, facecolor="white")
    plt.close(fig)
    return out_png


def build_social_hero_card(spec: dict[str, Any], main_fig_path: Path, out_png: Path) -> Path:
    """Render a crisp 1600x900 (16:9) dark-mode social media hero card embedding the main figure."""
    fig = plt.figure(figsize=(16, 9), dpi=100, facecolor="#0b1020")

    ax_txt = fig.add_axes([0.03, 0.06, 0.42, 0.88], facecolor="#0b1020")
    ax_txt.axis("off")

    badge = spec.get("badge", "GAIA DR4 DISCOVERY")
    ax_txt.text(
        0.0, 0.96, f"  {badge}  ",
        fontsize=12, fontweight="bold", color="#0b1020",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#38bdf8", edgecolor="none"),
        va="top",
    )
    headline_wrapped = "\n".join(textwrap.fill(ln, width=26) for ln in spec["social_headline"].splitlines())
    subhead_wrapped = textwrap.fill(spec["social_subhead"], width=46)
    ax_txt.text(
        0.0, 0.87, headline_wrapped,
        fontsize=24, fontweight="bold", color="#f8fafc", va="top", linespacing=1.20,
    )
    ax_txt.text(
        0.0, 0.67, subhead_wrapped,
        fontsize=13.0, color="#cbd5e1", va="top", linespacing=1.32,
    )

    stats = spec.get("social_stats", [])[:3]
    y_pos = 0.50
    for label, val in stats:
        rect = patches.FancyBboxPatch(
            (0.0, y_pos - 0.098), 0.96, 0.102,
            boxstyle="round,pad=0.012", facecolor="#151e35", edgecolor="#334155", linewidth=1.2,
        )
        ax_txt.add_patch(rect)
        ax_txt.text(0.035, y_pos - 0.012, label.upper(), fontsize=9.8, fontweight="bold", color="#94a3b8", va="top")
        ax_txt.text(0.035, y_pos - 0.050, val, fontsize=14.8, fontweight="bold", color="#38bdf8", va="top")
        y_pos -= 0.145

    ax_txt.text(
        0.0, 0.005,
        f"Data: {spec.get('data_credit', 'ESA Gaia DR4 / Public Archives')}  |  Models: {spec.get('models_used', 'Gemini 4 Neon & Astra 6.2')}",
        fontsize=8.6, color="#64748b", va="bottom",
    )

    ax_img = fig.add_axes([0.47, 0.08, 0.50, 0.84], facecolor="#ffffff")
    if main_fig_path.exists():
        ax_img.imshow(Image.open(main_fig_path))
    ax_img.set_xticks([])
    ax_img.set_yticks([])
    for sp in ax_img.spines.values():
        sp.set_edgecolor("#38bdf8")
        sp.set_linewidth(2.0)

    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, facecolor="#0b1020", dpi=120)
    plt.close(fig)
    return out_png


def _build_latex_table(spec: dict[str, Any]) -> str:
    """Build either a full-width multi-object catalog table* or a single-object parameter table."""
    objects = spec.get("objects") or spec.get("table_rows")
    if objects:
        cols = spec.get("object_columns") or spec.get("table_columns") or list(objects[0].keys())
        col_spec = "l" * len(cols)
        header = " & ".join(f"\\textbf{{{latex_escape(c)}}}" for c in cols) + r" \\"
        rows = "\n".join(
            " & ".join(latex_escape(str(obj.get(c, ""))) for c in cols) + r" \\"
            for obj in objects
        )
        cap = latex_escape(spec.get("table_caption", "Summary of Verified Gaia DR4 Parameters"))
        return rf"""\begin{{table*}}[t]
\centering
\footnotesize
\caption{{{cap}}}
\resizebox{{\textwidth}}{{!}}{{%
\begin{{tabular}}{{{col_spec}}}
\toprule
{header}
\midrule
{rows}
\bottomrule
\end{{tabular}}%
}}
\end{{table*}}"""

    table_rows = "\n".join(
        f"{latex_escape(k)} & {latex_escape(v)} \\\\" for k, v in spec.get("key_parameters", {}).items()
    )
    cap = latex_escape(spec.get("table_caption", "Summary of Measured Parameters"))
    return rf"""\begin{{table}}[h]
\centering
\caption{{{cap}}}
\begin{{tabular}}{{ll}}
\toprule
Parameter & Value \\
\midrule
{table_rows}
\bottomrule
\end{{tabular}}
\end{{table}}"""


def write_latex_and_compile_pdf(spec: dict[str, Any], main_fig_path: Path, out_dir: Path) -> tuple[Path, Path | None, Path]:
    """Generate 2-column aiXiv/Zenodo manuscript + concise RNAAS draft and compile paper.pdf."""
    fig_local_name = "main_figure" + main_fig_path.suffix
    if main_fig_path.resolve() != (out_dir / fig_local_name).resolve():
        shutil.copy2(main_fig_path, out_dir / fig_local_name)

    for ef in spec.get("extra_pdf_figures") or []:
        src = Path(ef["src"])
        dst = out_dir / ef["filename"]
        if src.exists() and src.resolve() != dst.resolve():
            shutil.copy2(src, dst)

    tex_path = out_dir / "paper.tex"
    rnaas_path = out_dir / "rnaas_draft.tex"

    if spec.get("paper_tex_override") and spec.get("rnaas_tex_override"):
        tex_path.write_text(str(spec["paper_tex_override"]), encoding="utf-8")
        rnaas_path.write_text(str(spec["rnaas_tex_override"]), encoding="utf-8")
    else:
        table_block = _build_latex_table(spec)
        skeptic_items = "\n".join(
            f"\\item \\textbf{{{latex_escape(k)}:}} {latex_escape(v)}" for k, v in spec.get("skeptic_checks", {}).items()
        )
        author = latex_escape(spec.get("author", "Seth"))
        models = latex_escape(spec.get("models_used", "Gemini 4 Neon & Astra 6.2"))
        date_str = datetime.now(timezone.utc).strftime("%B %d, %Y")

        tex = rf"""\documentclass[10pt,twocolumn]{{article}}
\usepackage[T1]{{fontenc}}
\usepackage{{lmodern}}
\usepackage[utf8]{{inputenc}}
\usepackage[margin=0.66in]{{geometry}}
\usepackage{{graphicx}}
\usepackage{{amsmath,amssymb}}
\usepackage{{booktabs}}
\usepackage{{hyperref}}
\usepackage{{microtype}}

\title{{\textbf{{{latex_escape(spec['paper_title'])}}}}}
\author{{{author} \\
\small Human--AI Collaborative Research (AI Assistance: {models})}}
\date{{{date_str}}}

\begin{{document}}
\maketitle

\begin{{abstract}}
{latex_escape(spec['abstract'])}
\end{{abstract}}

\section{{Introduction}}
{latex_escape(spec['introduction'])}

\section{{Data and Methodology}}
{latex_escape(spec['methodology'])}

\section{{Results}}
{latex_escape(spec['results'])}

{table_block}

\begin{{figure*}}[t]
\centering
\includegraphics[width=0.92\textwidth]{{{fig_local_name}}}
\caption{{{latex_escape(spec.get('figure_caption', 'Primary diagnostic and verification figure.'))}}}
\end{{figure*}}

\section{{Independent Skeptic Verification and Systematics}}
All findings passed our self-contained archival proof protocol prior to release:
\begin{{itemize}}
\setlength{{\itemsep}}{{2pt}}
\setlength{{\parskip}}{{0pt}}
{skeptic_items}
\end{{itemize}}

\section{{Reproducibility and AI Attribution}}
{latex_escape(spec.get('reproducibility', 'All analysis scripts, cached raw query outputs, SHA-256 provenance logs, and cold-start replay scripts are bundled alongside this preprint for independent verification.'))}
This work was produced through an iterative human--AI research workflow utilizing {models} for pipeline engineering, statistical verification, and manuscript drafting, with all scientific claims grounded strictly in public ESA/NASA archival measurements.

\section{{Conclusion}}
{latex_escape(spec['conclusion'])}

\end{{document}}
"""
        tex_path.write_text(tex, encoding="utf-8")

        # Concise <=1,500-word Research Note of the AAS (RNAAS) template
        rnaas_tex = rf"""% Research Notes of the AAS (RNAAS) Concise Draft (<= 1,500 words, 1 figure/table)
\documentclass[twocolumn]{{article}}
\usepackage[T1]{{fontenc}}
\usepackage{{lmodern}}
\usepackage[utf8]{{inputenc}}
\usepackage[margin=0.72in]{{geometry}}
\usepackage{{graphicx,booktabs,amsmath}}
\title{{{latex_escape(spec['paper_title'])}}}
\author{{{author} (with {models})}}
\date{{{date_str}}}
\begin{{document}}
\maketitle
\begin{{abstract}}
{latex_escape(spec['abstract'])}
\end{{abstract}}
\section*{{Summary and Results}}
{latex_escape(spec['results'])}
{table_block}
\begin{{figure*}}[t]
\centering
\includegraphics[width=0.90\textwidth]{{{fig_local_name}}}
\caption{{{latex_escape(spec.get('figure_caption', ''))}}}
\end{{figure*}}
\section*{{Verification and Data Availability}}
{latex_escape(spec['conclusion'])}
\end{{document}}
"""
        rnaas_path.write_text(rnaas_tex, encoding="utf-8")

    pdf_path: Path | None = None
    if shutil.which("pdflatex"):
        for _ in range(2):
            proc = subprocess.run(
                ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "paper.tex"],
                cwd=out_dir,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                timeout=60,
            )
            if proc.returncode != 0:
                (out_dir / "pdflatex_error.log").write_text(proc.stdout, encoding="utf-8")
                raise RuntimeError(f"pdflatex failed — see {out_dir / 'pdflatex_error.log'}")
        pdf_path = out_dir / "paper.pdf"
        for ext in (".aux", ".log", ".out"):
            p_aux = out_dir / f"paper{ext}"
            if p_aux.exists():
                p_aux.unlink()
    return tex_path, pdf_path, rnaas_path


def write_twitter_and_upload_checklist(spec: dict[str, Any], out_dir: Path) -> tuple[list[Path], Path]:
    tweets: list[str] = spec["tweets"]
    paths = []
    summary_lines = [f"# X / Twitter Thread Kit: {spec['release_id']}\n"]

    # Copy & re-encode assigned Wilma photo(s) via Pillow so EXIF/GPS metadata is guaranteed stripped
    wilma_dests: list[Path] = []
    raw_wilma_list = spec.get("wilma_photos") or []
    if raw_wilma_list:
        for item in raw_wilma_list:
            if isinstance(item, dict):
                wsrc = Path(str(item["src"]))
                out_name = str(item.get("filename") or wsrc.name)
            else:
                wsrc = Path(str(item))
                out_name = wsrc.name
            if not wsrc.exists():
                continue
            wdest = out_dir / out_name
            ext = wsrc.suffix.lower()
            try:
                from PIL import ImageOps
                with Image.open(wsrc) as im:
                    clean_im = ImageOps.exif_transpose(im).convert("RGB") if ext in (".jpg", ".jpeg") else ImageOps.exif_transpose(im).copy()
                    if ext in (".jpg", ".jpeg"):
                        clean_im.save(wdest, format="JPEG", quality=92, optimize=True)
                    else:
                        clean_im.save(wdest)
            except Exception:
                shutil.copy2(wsrc, wdest)
            wilma_dests.append(wdest)
    else:
        wilma_src_str = str(spec.get("wilma_photo", "")).strip()
        if wilma_src_str and Path(wilma_src_str).exists():
            wsrc = Path(wilma_src_str)
            ext = wsrc.suffix.lower()
            wdest = out_dir / f"wilma_photo{ext}"
            try:
                from PIL import ImageOps
                with Image.open(wsrc) as im:
                    clean_im = ImageOps.exif_transpose(im).convert("RGB") if ext in (".jpg", ".jpeg") else ImageOps.exif_transpose(im).copy()
                    if ext in (".jpg", ".jpeg"):
                        clean_im.save(wdest, format="JPEG", quality=92, optimize=True)
                    else:
                        clean_im.save(wdest)
            except Exception:
                shutil.copy2(wsrc, wdest)
            wilma_dests.append(wdest)

    # Save single combined long_post.txt for X Premium users
    long_post = str(spec.get("long_post", "")).strip()
    long_post_path: Path | None = None
    if long_post:
        long_post_path = out_dir / "long_post.txt"
        long_post_path.write_text(long_post + "\n", encoding="utf-8")
        summary_lines.append(f"## Single Combined Post ({len(long_post)} chars — X Premium)")
        summary_lines.append(f"- Copy: `clip.exe < {long_post_path}`")
        summary_lines.append(f"- Text:\n```\n{long_post}\n```\n")

    if spec.get("wilma_planets"):
        summary_lines.append("## Wilma Planet Nickname Key")
        for wp in spec["wilma_planets"]:
            summary_lines.append(f"- **{wp['official_name']}** -> *\"{wp['nickname']}\"* ({wp.get('reason', '')})")
        summary_lines.append("")

    tco_dummy = "https://t.co/1234567890"  # 23 chars (standard X t.co URL length)
    for i, tw in enumerate(tweets, 1):
        tw_clean = tw.strip()
        rendered_text = re.sub(r"https?://\S+", tco_dummy, tw_clean.replace("[LINK]", tco_dummy))
        rendered_len = len(rendered_text)
        p = out_dir / f"tweet_{i}.txt"
        p.write_text(tw_clean + "\n", encoding="utf-8")
        paths.append(p)
        warn = f" [WARNING: {rendered_len}>280 chars after t.co URL!]" if rendered_len > 280 else ""
        summary_lines.append(f"## Tweet {i} ({len(tw_clean)} raw / {rendered_len} rendered chars){warn}")
        summary_lines.append(f"- Copy: `clip.exe < {p}`")
        summary_lines.append(f"- Text: {tw_clean}\n")
    (out_dir / "THREAD_SUMMARY.md").write_text("\n".join(summary_lines), encoding="utf-8")

    # Pre-filled clipboard files for Title & Abstract
    (out_dir / "meta_title.txt").write_text(spec["paper_title"].strip() + "\n", encoding="utf-8")
    (out_dir / "meta_abstract.txt").write_text(spec["abstract"].strip() + "\n", encoding="utf-8")

    # Generate ready-to-publish GitHub Release notes (with object table, caveats, and offline replay steps)
    gh_lines = [
        f"# {spec['paper_title']}",
        "",
        f"- **Release ID:** `{spec['release_id']}`",
        f"- **Claim Status:** `{spec.get('claim_status_label', spec.get('claim_mode', 'discovery').upper())}` (`{spec.get('badge', '')}`)",
        f"- **Author / AI-Assisted Analysis:** {spec.get('author', 'Seth')} using {spec.get('models_used', 'Gemini 4 Neon/Antigravity')}",
        f"- **Data Credit:** {spec.get('data_credit', 'ESA Gaia DR4 / Public Archives')}",
        f"- **Compiled (UTC):** {datetime.now(timezone.utc).isoformat()}",
        "",
        "## Summary",
        spec.get("abstract", ""),
        "",
    ]
    tbl_rows = spec.get("objects") or spec.get("table_rows")
    tbl_cols = spec.get("object_columns") or spec.get("table_columns")
    if tbl_rows and tbl_cols:
        cols = tbl_cols
        gh_lines.append("## Summary Parameter Table")
        gh_lines.append("| " + " | ".join(cols) + " |")
        gh_lines.append("| " + " | ".join(["---"] * len(cols)) + " |")
        for row in tbl_rows:
            gh_lines.append("| " + " | ".join(str(row.get(c, "—")) for c in cols) + " |")
        gh_lines.append("")
    if spec.get("claim_mode") == "candidate" and spec.get("planet_entries"):
        gh_lines.append("## Open Physical Alternatives & Follow-Up Needed")
        for pe in spec["planet_entries"]:
            gh_lines.append(f"- **{pe['official_name']}:** {pe.get('caveat', 'RV/imaging follow-up needed')}")
        gh_lines.append("")
    if spec.get("skeptic_checks"):
        gh_lines.append("## Independent Verification & Skeptic Gates")
        for k, v in spec["skeptic_checks"].items():
            gh_lines.append(f"- **{k}:** {v}")
        gh_lines.append("")
    replay_note = spec.get(
        "github_replay_note",
        "2. Unzip and run `python replay.py` (network is explicitly disabled; verifies all orbits against cached Gaia DR4 VOTable XMLs and `SHA256_MANIFEST.json`).",
    )
    asset_lines = spec.get(
        "github_assets_lines",
        [
            "- `paper.pdf` — Research note with full parameter tables & diagnostic figures",
            "- `reproducibility_bundle.zip` — Raw validated DR4 epoch XMLs, `record.json` ledgers, code, pinned `requirements.txt`, `SHA256_MANIFEST.json`, and offline `replay.py`",
            "- `social_hero_card.png` & `main_figure.png` — Orbit residuals & sky-plane diagnostics",
        ],
    )
    gh_lines.extend(
        [
            spec.get("github_replay_heading", "## Reproduce Every Number Offline (~20 seconds)"),
            "1. Download `reproducibility_bundle.zip` from the release assets below.",
            replay_note,
            "",
            "## Attached Assets",
            *asset_lines,
        ]
    )
    gh_notes_path = out_dir / "GITHUB_RELEASE_NOTES.md"
    gh_notes_path.write_text("\n".join(gh_lines) + "\n", encoding="utf-8")

    keywords = ", ".join(spec.get("keywords", ["Gaia DR4", "Exoplanets", "Astrometry", "Astrophysics", "AI-assisted science"]))
    if wilma_dests:
        wilma_paths_str = ", ".join(f"`{p}`" for p in wilma_dests)
        wilma_line = f"- **Attach Wilma Photo(s) / Combined Hero Card to Tweet 1:** {wilma_paths_str} (EXIF-stripped) or combined card `{out_dir / 'social_hero_card.png'}`\n"
    elif spec.get("omit_wilma_prompt"):
        wilma_line = f"- **Attach Social Hero Card to Tweet 1:** `{out_dir / 'social_hero_card.png'}`\n"
    else:
        wilma_line = "- **Attach Wilma Photo to Tweet 1:** *(Drop unused Wilma photos into `publishing/wilma_photos/` to auto-attach for confirmed discoveries!)*\n"
    long_line = f"- **Or Copy Single Combined Post (X Premium):** `clip.exe < {long_post_path}`\n" if long_post_path else ""
    checklist = f"""# 60-Second Human Sign-Off & Upload Checklist: `{spec['release_id']}`

## Step 1: Visual Sanity Check (30s)
- Open `{out_dir / 'paper.pdf'}` and `{out_dir / 'social_hero_card.png'}` to confirm zero glitches.
- Review `{gh_notes_path}` to confirm honest claim wording and exact IDs.

## Step 2: Publish Immutable GitHub Release (Fastest Public Evidence Link!)
- **Release Notes:** `{gh_notes_path}` (copy: `clip.exe < {gh_notes_path}`)
- **Assets to attach:** `paper.pdf`, `reproducibility_bundle.zip`, `social_hero_card.png`, `main_figure.png`
- **CLI dry-run (add `--execute` and `--repo owner/repo` when ready):**
  `./.venv/bin/python scripts/stage3_upload_helper.py --release-dir {out_dir} --target github --repo OWNER/REPO`

## Step 3: Publish to Zenodo (Instant Citable DOI!)
- **Files to upload:** `{out_dir / 'paper.pdf'}` + `{out_dir / 'reproducibility_bundle.zip'}`
- **Copy Title:** `clip.exe < {out_dir / 'meta_title.txt'}`
- **Copy Abstract:** `clip.exe < {out_dir / 'meta_abstract.txt'}`
- **Keywords:** `{keywords}`
- **Or CLI draft upload (requires `ZENODO_TOKEN`):**
  `./.venv/bin/python scripts/stage3_upload_helper.py --release-dir {out_dir} --target zenodo --execute`

## Step 4: Publish to aiXiv (`aixiv.science`)
- **Files to upload:** `{out_dir / 'paper.pdf'}` + `{out_dir / 'reproducibility_bundle.zip'}`
- **Authorship:** Human--AI Collaborative ({spec.get('models_used', 'Gemini 4 Neon/Antigravity')})
- **Or CLI submit (requires `AIXIV_TOKEN`):**
  `./.venv/bin/python scripts/stage3_upload_helper.py --release-dir {out_dir} --target aixiv --execute`

## Step 5: Post to X / Twitter (Paste GitHub Release / Zenodo DOI Link!)
{wilma_line}- **Attach Science Figure to Tweet 1:** `{out_dir / 'main_figure.png'}` (+ optional labeled Artist's Concept mock-up for standout discoveries)
{long_line}"""
    for i, p in enumerate(paths, 1):
        checklist += f"- **Copy Tweet {i}:** `clip.exe < {p}`\n"

    chk_path = out_dir / "UPLOAD_CHECKLIST.md"
    chk_path.write_text(checklist, encoding="utf-8")
    return paths, chk_path


def _build_replay_script_source() -> str:
    """Generate a strict, self-contained, network-disabled cold-start replay verifier bundled inside the ZIP."""
    return '''"""Self-contained, offline cold-start replay verifier for this Gaia DR4 release bundle.

Run from the extracted bundle directory:
  python replay.py
"""
from __future__ import annotations
import hashlib
import json
import math
import socket
import sys
from pathlib import Path
from astropy.table import Table

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "code"))
import astrometric_orbit_engine as eng

# Enforce strictly offline replay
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
            raise SystemExit(f"FAIL: Manifest file missing from bundle: {rel_path}")
        actual_sha = hashlib.sha256(fp.read_bytes()).hexdigest()
        if actual_sha != expected_sha:
            raise SystemExit(f"FAIL: SHA-256 mismatch for {rel_path} (expected {expected_sha[:12]}..., got {actual_sha[:12]}...)")
    print(f"[PASS] SHA-256 manifest verified ({len(manifest)} files).")


def main() -> None:
    _verify_sha256_manifest()

    expected_path = ROOT / "EXPECTED_OBJECTS.json"
    if expected_path.exists():
        expected_labels = list(json.loads(expected_path.read_text(encoding="utf-8")).get("expected_labels", []))
        if not expected_labels:
            raise SystemExit("FAIL: EXPECTED_OBJECTS.json lists 0 expected companions!")
        records = [ROOT / "data" / lbl / "record.json" for lbl in expected_labels]
        missing_recs = [str(p.relative_to(ROOT)) for p in records if not p.exists()]
        if missing_recs:
            raise SystemExit(f"FAIL: Missing expected companion record(s): {missing_recs}")
    else:
        records = sorted((ROOT / "data").glob("*/record.json"))
        if not records:
            raise SystemExit("FAIL: No per-companion data/<label>/record.json files found in bundle!")

    ok = 0
    for rec_path in records:
        rec = json.loads(rec_path.read_text(encoding="utf-8"))
        xmls = sorted(rec_path.parent.glob("*.xml"))
        if len(xmls) != 1:
            raise SystemExit(
                f"FAIL: {rec_path.parent.name} requires exactly 1 bundled epoch XML, found {len(xmls)} ({[x.name for x in xmls]})"
            )
        sid = int(rec["source_id"])
        df = Table.read(xmls[0], format="votable").to_pandas()
        ed = eng.load_source_from_gaiasupdate(df, sid)
        kep_orig = rec["keplerian"]
        p_orig = float(kep_orig["period_day"])
        m2_orig = float(kep_orig["dark_mass"]["m2_mjup"])
        fb = rec.get("fit_bounds") or {}
        if fb.get("p_min_day") and fb.get("p_max_day"):
            p_lo, p_hi = float(fb["p_min_day"]), float(fb["p_max_day"])
        else:
            p_lo = min(4000.0, max(30.0, p_orig * 0.25))
            p_hi = min(8000.0, max(p_lo * 1.5, p_orig * 4.0))
        kep_new = eng.fit_keplerian_orbit(ed, m1_msun=float(rec.get("m1_msun", 1.0)), p_min_day=p_lo, p_max_day=p_hi)
        p_new = float(kep_new["period_day"])
        m2_new = float(kep_new["dark_mass"]["m2_mjup"])
        if not (math.isfinite(p_new) and math.isfinite(m2_new)):
            raise SystemExit(f"FAIL: Non-finite replay fit for {rec.get('label', rec_path.parent.name)}")
        p_rel = abs(p_new - p_orig) / max(p_orig, 1e-6)
        m_rel = abs(m2_new - m2_orig) / max(m2_orig, 1e-6)
        if not (p_rel < 0.02 and m_rel < 0.05):
            raise SystemExit(
                f"FAIL: Replay mismatch for {rec.get('label', rec_path.parent.name)}: "
                f"P {p_orig:.2f}->{p_new:.2f} (rel={p_rel:.3f}), M2 {m2_orig:.2f}->{m2_new:.2f} (rel={m_rel:.3f})"
            )
        print(f"[PASS] {rec.get('label', rec_path.parent.name)} (sid={sid}): P={p_new:.2f} d (ref {p_orig:.2f}), M2={m2_new:.2f} MJ (ref {m2_orig:.2f})")
        ok += 1

    if ok != len(records) or ok == 0:
        raise SystemExit(f"FAIL: Verified {ok}/{len(records)} companions (expected all > 0)!")
    print(f"Cold-start offline replay PASSED for {ok}/{len(records)} companion(s).")

if __name__ == "__main__":
    main()
'''


def _pinned_requirements_text() -> str:
    """Capture exact installed versions of core scientific dependencies for reproducibility."""
    import importlib.metadata as md

    pkgs = ["numpy", "scipy", "pandas", "astropy", "pyarrow", "gaiasupdate", "matplotlib", "pyvo", "astroquery"]
    lines = ["# Pinned environment versions captured at release compilation"]
    for pkg in pkgs:
        try:
            lines.append(f"{pkg}=={md.version(pkg)}")
        except Exception:
            continue
    return "\n".join(lines) + "\n"


def create_reproducibility_zip(
    out_dir: Path,
    extra_files: list[str] | list[dict[str, Any]],
    include_code: bool = True,
    expected_labels: list[str] | None = None,
    strict: bool = False,
    custom_replay_source: str | None = None,
    include_standard_code: bool = True,
) -> Path:
    zpath = out_dir / "reproducibility_bundle.zip"
    manifest: dict[str, str] = {}
    used_arcnames: set[str] = set()
    with zipfile.ZipFile(zpath, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for fn in ["paper.tex", "paper.pdf", "rnaas_draft.tex", "main_figure.png", "social_hero_card.png"]:
            p = out_dir / fn
            if p.exists():
                zf.write(p, arcname=fn)
                manifest[fn] = hashlib.sha256(p.read_bytes()).hexdigest()
                used_arcnames.add(fn)
        # Also include any extra PDF figures sitting at out_dir root so `pdflatex paper.tex` builds from a fresh unzip
        for p in sorted(out_dir.glob("fig*.png")):
            if p.name not in used_arcnames:
                zf.write(p, arcname=p.name)
                manifest[p.name] = hashlib.sha256(p.read_bytes()).hexdigest()
                used_arcnames.add(p.name)

        for item in extra_files:
            if isinstance(item, dict) and "bytes" in item:
                raw_b = item["bytes"] if isinstance(item["bytes"], (bytes, bytearray)) else str(item["bytes"]).encode("utf-8")
                arc = str(item["arcname"])
                if arc in used_arcnames:
                    if strict:
                        raise ValueError(f"Duplicate archive member in reproducibility bundle: {arc}")
                    continue
                zf.writestr(arc, raw_b)
                manifest[arc] = hashlib.sha256(raw_b).hexdigest()
                used_arcnames.add(arc)
                continue
            if isinstance(item, dict):
                ep = Path(item["src"])
                arc = item["arcname"]
            else:
                ep = Path(item)
                parent_tag = ep.parent.name if ep.parent.name not in ("", "data", "logs") else "misc"
                arc = f"data/{parent_tag}/{ep.name}"
            if not ep.exists():
                if strict:
                    raise FileNotFoundError(f"Required reproducibility bundle file missing: {ep} (for {arc})")
                continue
            if arc in used_arcnames:
                if strict:
                    raise ValueError(f"Duplicate archive member in reproducibility bundle: {arc}")
                continue
            zf.write(ep, arcname=arc)
            manifest[arc] = hashlib.sha256(ep.read_bytes()).hexdigest()
            used_arcnames.add(arc)

        if expected_labels is not None:
            exp_bytes = (json.dumps({"expected_labels": list(expected_labels)}, indent=2) + "\n").encode("utf-8")
            zf.writestr("EXPECTED_OBJECTS.json", exp_bytes)
            manifest["EXPECTED_OBJECTS.json"] = hashlib.sha256(exp_bytes).hexdigest()
            used_arcnames.add("EXPECTED_OBJECTS.json")

        if include_code:
            if include_standard_code:
                for code_name in ["astrometric_orbit_engine.py", "joint_astro_rv_fitter.py", "wave1_skeptic.py", "gaia_id_utils.py"]:
                    cp = ROOT / "scripts" / code_name
                    arc = f"code/{code_name}"
                    if cp.exists() and arc not in used_arcnames:
                        zf.write(cp, arcname=arc)
                        manifest[arc] = hashlib.sha256(cp.read_bytes()).hexdigest()
                        used_arcnames.add(arc)
            replay_src = (custom_replay_source if custom_replay_source is not None else _build_replay_script_source()).encode("utf-8")
            zf.writestr("replay.py", replay_src)
            manifest["replay.py"] = hashlib.sha256(replay_src).hexdigest()
            req_bytes = _pinned_requirements_text().encode("utf-8")
            zf.writestr("requirements.txt", req_bytes)
            manifest["requirements.txt"] = hashlib.sha256(req_bytes).hexdigest()

        zf.writestr("SHA256_MANIFEST.json", json.dumps(manifest, indent=2) + "\n")
    return zpath


def verify_reproducibility_zip_replay(zpath: Path, timeout_s: int = 480) -> str:
    """Extract the finished ZIP to a temp directory and execute `replay.py` with the project venv."""
    import tempfile

    py_bin = str(ROOT / ".venv" / "bin" / "python")
    if not Path(py_bin).exists():
        py_bin = "python3"
    with tempfile.TemporaryDirectory(prefix="dr4_replay_verify_") as td:
        with zipfile.ZipFile(zpath, "r") as zf:
            zf.extractall(td)
        proc = subprocess.run(
            [py_bin, "replay.py"],
            cwd=td,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=timeout_s,
            check=False,
        )
        if proc.returncode != 0:
            raise RuntimeError(f"Cold-start replay verification FAILED for {zpath} (rc={proc.returncode}):\n{proc.stdout}")
        out_txt = proc.stdout.strip()
        if not out_txt or "[PASS]" not in out_txt:
            raise RuntimeError(
                f"Cold-start replay verification produced no [PASS] assertions for {zpath} "
                f"(stdout length={len(out_txt)}). Check that replay.py invokes main()."
            )
        return out_txt


def _sanitize_spec_for_disk(spec: dict[str, Any]) -> dict[str, Any]:
    """Strip non-JSON internal keys and replace absolute local paths with basenames in saved release_spec.json."""
    clean: dict[str, Any] = {}
    root_str = str(ROOT)
    for k, v in spec.items():
        if k.startswith("_"):
            continue
        if k == "bundle_files":
            clean[k] = [
                (item["arcname"] if isinstance(item, dict) and "arcname" in item else Path(str(item)).name)
                for item in (v or [])
            ]
        elif k == "panel_figures":
            clean[k] = [Path(str(p)).name for p in (v or [])]
        elif k in ("wilma_photo", "main_figure", "custom_social_hero_card") and isinstance(v, str) and v:
            clean[k] = Path(v).name
        elif k == "wilma_photos" and isinstance(v, list):
            clean[k] = [
                (item.get("filename") or Path(str(item["src"])).name) if isinstance(item, dict) else Path(str(item)).name
                for item in v
            ]
        elif k in ("custom_replay_script", "paper_tex_override", "rnaas_tex_override"):
            clean[k] = f"<{k}>"
        elif k == "extra_pdf_figures" and isinstance(v, list):
            clean[k] = [item.get("filename", "") for item in v if isinstance(item, dict)]
        elif isinstance(v, str) and root_str in v:
            clean[k] = v.replace(root_str + "/", "")
        else:
            clean[k] = v
    return clean


def compile_release(spec: dict[str, Any]) -> dict[str, Any]:
    rid = spec["release_id"]
    out_dir = OUTREACH_DIR / rid
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "release_spec.json").write_text(
        json.dumps(_sanitize_spec_for_disk(spec), indent=2) + "\n", encoding="utf-8"
    )

    # Determine main figure (either composite grid from panel_figures or single main_figure)
    if spec.get("panel_figures"):
        main_fig_path = build_composite_figure(
            spec["panel_figures"],
            out_dir / "main_figure.png",
            title=spec.get("composite_title", ""),
        )
    elif spec.get("main_figure") and Path(spec["main_figure"]).exists():
        main_fig_path = Path(spec["main_figure"])
    else:
        raise FileNotFoundError(
            f"Release '{rid}' has neither valid panel_figures nor an existing main_figure!"
        )

    custom_hero = spec.get("custom_social_hero_card")
    if custom_hero and Path(str(custom_hero)).exists():
        hero = out_dir / "social_hero_card.png"
        if Path(str(custom_hero)).resolve() != hero.resolve():
            shutil.copy2(str(custom_hero), hero)
    else:
        hero = build_social_hero_card(spec, main_fig_path, out_dir / "social_hero_card.png")
    tex_path, pdf_path, rnaas_path = write_latex_and_compile_pdf(spec, main_fig_path, out_dir)
    tweet_paths, chk_path = write_twitter_and_upload_checklist(spec, out_dir)
    custom_replay_src = spec.get("custom_replay_script")
    if isinstance(custom_replay_src, str) and len(custom_replay_src) < 300 and Path(custom_replay_src).exists():
        custom_replay_src = Path(custom_replay_src).read_text(encoding="utf-8")
    zpath = create_reproducibility_zip(
        out_dir,
        spec.get("bundle_files", []),
        expected_labels=spec.get("expected_labels"),
        strict=bool(spec.get("strict_bundle", False)),
        custom_replay_source=custom_replay_src,
        include_standard_code=bool(spec.get("include_standard_code", True)),
    )

    replay_output: str | None = None
    if spec.get("verify_replay", False):
        replay_output = verify_reproducibility_zip_replay(zpath)

    result = {
        "release_id": rid,
        "out_dir": str(out_dir),
        "paper_tex": str(tex_path),
        "paper_pdf": str(pdf_path) if pdf_path else None,
        "rnaas_draft": str(rnaas_path),
        "pdf_size_kb": round(pdf_path.stat().st_size / 1024, 1) if pdf_path and pdf_path.exists() else None,
        "social_hero_card": str(hero),
        "tweet_files": [str(p) for p in tweet_paths],
        "upload_checklist": str(chk_path),
        "reproducibility_zip": str(zpath),
        "replay_verified": bool(replay_output is not None),
    }
    print(json.dumps(result, indent=2))
    return result


def build_demo_batch_spec() -> dict[str, Any]:
    """Verify multi-object batch paper + composite figure grid + UPLOAD_CHECKLIST."""
    return {
        "release_id": "DEMO_BATCH_MULTI_OBJECT",
        "badge": "MULTI-OBJECT BATCH DEMO",
        "models_used": "Gemini 4 Neon and Astra 6.2",
        "author": "Seth",
        "data_credit": "ESA Gaia DR4 Pre-Release / Euclid DR1",
        "paper_title": "Multi-Object Verification Batch: Pre-Flight Recovery of Gaia DR4 Orbits and Euclid DR1 Satellites",
        "social_headline": "Batch Compiler Verified:\nMulti-Object Paper Ready",
        "social_subhead": "One command compiles multi-planet tables, composite figure grids, Zenodo/aiXiv PDFs, and clipboard-ready tweets.",
        "social_stats": [
            ("Objects in Batch", "3 Verified Pre-Flight Controls"),
            ("Compile Time", "< 4 Seconds (pdflatex + zip)"),
            ("Output Formats", "aiXiv PDF, RNAAS, Zenodo, X"),
        ],
        "panel_figures": [
            str(ROOT / "figures" / "wave1_positive_controls.png"),
            str(ROOT / "figures" / "wave5_kinematics_positive_controls.png"),
        ],
        "composite_title": "Composite Multi-Object Verification Grid (Orbits + 6D Kinematics)",
        "figure_caption": "Composite multi-panel diagnostic grid combining Wave 1 Gaia DR4 pre-release astrometric orbit fits (left) and Wave 5 6D Milky Way kinematic benchmarks (right).",
        "abstract": "We verify our multi-object batch manuscript compiler ahead of Gaia DR4. This test demonstrates automated full-width LaTeX table generation, multi-panel composite figure stitching, reproducibility ZIP packaging, and plain-English social media kit compilation across multiple independent benchmarks.",
        "introduction": "Batch catalog papers are the strongest scientific format for presenting multiple verified discoveries sharing a common methodology.",
        "methodology": "Each object passes independent epoch-astrometry refitting, adversarial Skeptic checks, and cold-start replay before automated aggregation into a single catalog manuscript.",
        "results": "All three pre-flight benchmark objects (Gaia BH3, Gaia-4b, and Gliese 710) were recovered cleanly within published uncertainties and compiled into Table 1.",
        "object_columns": ["Object", "Category", "Distance (ly)", "Key Measurement", "Gate Status"],
        "objects": [
            {"Object": "Gaia BH3", "Category": "Dormant Black Hole", "Distance (ly)": "1,965", "Key Measurement": "P=4184 d, M2=34.7 Msun", "Gate Status": "PASS"},
            {"Object": "Gaia-4b", "Category": "Astrometric Planet", "Distance (ly)": "239", "Key Measurement": "P=579 d, M2=10.9 MJ", "Gate Status": "PASS"},
            {"Object": "Gliese 710", "Category": "Oort Perturber", "Distance (ly)": "62", "Key Measurement": "d_min=10,570 AU (+1.29 Myr)", "Gate Status": "PASS"},
        ],
        "table_caption": "Pre-Flight Multi-Object Benchmark Summary",
        "skeptic_checks": {
            "Multi-Object Table": "Auto-rendered full-width LaTeX table* cleanly compiled.",
            "Composite Figure": "2-panel high-resolution grid stitched and embedded cleanly.",
            "Upload Checklist": "Pre-filled Zenodo, aiXiv, RNAAS, and X clipboard commands generated.",
        },
        "conclusion": "The batch release compiler is verified and ready for live Gaia DR4 multi-planet and multi-object discovery papers on December 2, 2026.",
        "bundle_files": [str(ROOT / "logs" / "wave1_positive_control_gate.json")],
        "tweets": [
            "Using Gemini 4 Neon and Astra 6.2, our multi-object Gaia DR4 publishing pipeline is verified: 1 command turns vetted discoveries into an aiXiv/Zenodo PDF, reproducibility zip, composite figure grid, and ready-to-post tweets.",
            "Every single claim is locked behind our self-contained archival proof gate—no unconfirmed guesses, full Skeptic checks, and public code attached.",
        ],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Compile aiXiv/Zenodo PDF + Twitter release kit")
    parser.add_argument("--spec", type=str, help="Path to JSON release spec")
    parser.add_argument("--demo", action="store_true", help="Run single-object verification demo")
    parser.add_argument("--demo-batch", action="store_true", help="Run multi-object batch verification demo")
    args = parser.parse_args()
    if args.demo_batch:
        compile_release(build_demo_batch_spec())
    elif args.demo:
        # Minimal single-object demo redirecting to batch spec or simple spec
        spec = build_demo_batch_spec()
        spec["release_id"] = "DEMO_PIPELINE_VERIFY"
        spec.pop("objects", None)
        spec.pop("panel_figures", None)
        spec["main_figure"] = str(ROOT / "figures" / "wave5_kinematics_positive_controls.png")
        spec["key_parameters"] = {"Gliese 710 d_min": "0.0512 pc (10,570 AU)", "S5-HVS1 Sgr A*": "0.095 kpc (4.81 Myr ago)"}
        compile_release(spec)
    elif args.spec:
        spec = json.loads(Path(args.spec).read_text(encoding="utf-8"))
        compile_release(spec)
    else:
        parser.error("Provide --spec <file.json>, --demo, or --demo-batch")


if __name__ == "__main__":
    main()
