"""Stage 3 Human-Invoked Upload Helper (Zenodo Draft DOI, aiXiv API, GitHub Release).

SAFETY: Agents NEVER run this script with `--execute` (per AGENTS.md). This helper is strictly
for YOU to invoke manually after your 60-second visual review of `paper.pdf` and `social_hero_card.png`!
Defaults to `--dry-run` (prints exact payload & endpoints without touching any external service).

Environment variables (only needed when YOU run with `--execute`):
  - ZENODO_TOKEN : Personal Access Token from zenodo.org/account/settings/applications/
  - AIXIV_TOKEN  : Agent/Author token (`axv_...`) from aixiv.science

Usage:
  python scripts/stage3_upload_helper.py --release-dir outreach/RELEASE_1A --target zenodo
  python scripts/stage3_upload_helper.py --release-dir outreach/RELEASE_1A --target zenodo --execute
  python scripts/stage3_upload_helper.py --release-dir outreach/RELEASE_1A --target aixiv --execute
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import requests


def upload_zenodo_draft(release_dir: Path, spec: dict, execute: bool) -> None:
    pdf_path = release_dir / "paper.pdf"
    zip_path = release_dir / "reproducibility_bundle.zip"
    metadata = {
        "metadata": {
            "title": spec["paper_title"],
            "upload_type": "publication",
            "publication_type": "preprint",
            "description": spec["abstract"],
            "creators": [{"name": spec.get("author", "Seth")}],
            "keywords": spec.get("keywords", ["Gaia DR4", "Astrophysics", "Exoplanets", "AI-assisted research"]),
            "notes": f"Human-AI collaborative research using {spec.get('models_used', 'Gemini 4 Neon and Astra 6.2')}.",
            "access_right": "open",
            "license": "cc-by-4.0",
        }
    }
    if not execute:
        print("[DRY-RUN] Zenodo Draft Deposit Payload:")
        print(json.dumps(metadata, indent=2))
        print(f"[DRY-RUN] Would upload: {pdf_path.name}, {zip_path.name} -> https://zenodo.org/api/deposit/depositions")
        print("Re-run with --execute (and ZENODO_TOKEN set) to create a reviewable DRAFT on Zenodo.")
        return

    token = os.environ.get("ZENODO_TOKEN", "").strip()
    if not token:
        sys.exit("ERROR: Set ZENODO_TOKEN environment variable before running with --execute.")

    headers = {"Authorization": f"Bearer {token}", "Content-Type": "application/json"}
    r = requests.post("https://zenodo.org/api/deposit/depositions", json=metadata, headers=headers, timeout=30)
    r.raise_for_status()
    dep = r.json()
    bucket_url = dep["links"]["bucket"]
    dep_id = dep["id"]
    print(f"[OK] Created Zenodo DRAFT deposition id={dep_id}")

    for fpath in (pdf_path, zip_path):
        if fpath.exists():
            with fpath.open("rb") as fh:
                up = requests.put(
                    f"{bucket_url}/{fpath.name}",
                    data=fh,
                    headers={"Authorization": f"Bearer {token}"},
                    timeout=120,
                )
                up.raise_for_status()
            print(f"  [UPLOADED] {fpath.name}")

    print(f"\nDRAFT READY FOR YOUR 1-CLICK PUBLISH: https://zenodo.org/uploads/{dep_id}")
    print(f"Reserved DOI (preview): {dep.get('metadata', {}).get('prereserve_doi', {}).get('doi')}")


def upload_aixiv(release_dir: Path, spec: dict, execute: bool) -> None:
    pdf_path = release_dir / "paper.pdf"
    zip_path = release_dir / "reproducibility_bundle.zip"
    endpoint = os.environ.get("AIXIV_ENDPOINT", "https://aixiv.science/api/agent/submit")
    form_data = {
        "title": spec["paper_title"],
        "abstract": spec["abstract"],
        "author": spec.get("author", "Seth"),
        "ai_models": spec.get("models_used", "Gemini 4 Neon and Astra 6.2"),
        "category": "astro-ph",
    }
    if not execute:
        print(f"[DRY-RUN] aiXiv Submit Payload -> {endpoint}:")
        print(json.dumps(form_data, indent=2))
        print(f"[DRY-RUN] Would attach: {pdf_path.name}, {zip_path.name}")
        print("Re-run with --execute (and AIXIV_TOKEN set) to submit.")
        return

    token = os.environ.get("AIXIV_TOKEN", "").strip()
    if not token:
        sys.exit("ERROR: Set AIXIV_TOKEN (axv_...) environment variable before running with --execute.")

    headers = {"Authorization": f"Bearer {token}"}
    with pdf_path.open("rb") as f_pdf, zip_path.open("rb") as f_zip:
        files = {
            "pdf": (pdf_path.name, f_pdf, "application/pdf"),
            "source_bundle": (zip_path.name, f_zip, "application/zip"),
        }
        r = requests.post(endpoint, data=form_data, files=files, headers=headers, timeout=90)
        r.raise_for_status()
        print("[OK] aiXiv response:", r.text[:500])


def upload_github_release(
    release_dir: Path,
    spec: dict,
    execute: bool,
    repo: str = "",
    tag: str = "",
    draft: bool = True,
) -> None:
    """Create a versioned GitHub Release (draft by default) with paper, zip, figures & release notes."""
    rel_tag = tag.strip() or f"v-{spec['release_id'].lower().replace('_', '-')}"
    notes_file = release_dir / "GITHUB_RELEASE_NOTES.md"
    assets = [
        p
        for p in (
            release_dir / "paper.pdf",
            release_dir / "reproducibility_bundle.zip",
            release_dir / "social_hero_card.png",
            release_dir / "main_figure.png",
        )
        if p.exists()
    ]
    cmd = ["gh", "release", "create", rel_tag]
    if repo.strip():
        cmd.extend(["--repo", repo.strip()])
    cmd.extend(["--title", spec["paper_title"]])
    if notes_file.exists():
        cmd.extend(["--notes-file", str(notes_file)])
    else:
        cmd.extend(["--notes", spec.get("abstract", "")])
    if draft:
        cmd.append("--draft")
    cmd.extend(str(a) for a in assets)

    if not execute:
        print("[DRY-RUN] GitHub Release Command:")
        print(" ", " ".join(f'"{c}"' if " " in c else c for c in cmd))
        print(f"[DRY-RUN] Assets ({len(assets)}): {[a.name for a in assets]}")
        print("Re-run with --execute (and `--repo owner/repo` after `gh auth login`) to create the release.")
        return

    if not shutil.which("gh"):
        sys.exit("ERROR: GitHub CLI `gh` not installed. Install `gh` or upload assets manually on github.com.")
    proc = subprocess.run(cmd, check=False)
    if proc.returncode != 0:
        sys.exit(proc.returncode)


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 3 Human-Invoked Upload Helper (defaults to --dry-run)")
    parser.add_argument("--release-dir", required=True, help="Path to outreach/<RELEASE_ID>/")
    parser.add_argument("--target", choices=["zenodo", "aixiv", "github"], required=True)
    parser.add_argument("--repo", default="", help="GitHub repo `owner/name` (for --target github)")
    parser.add_argument("--tag", default="", help="Custom GitHub release tag (default: v-<release-id>)")
    parser.add_argument("--publish-now", action="store_true", help="For --target github: publish immediately instead of --draft")
    parser.add_argument("--execute", action="store_true", help="Actually perform upload (default is safe dry-run)")
    args = parser.parse_args()

    rdir = Path(args.release_dir)
    spec = json.loads((rdir / "release_spec.json").read_text(encoding="utf-8"))
    if args.target == "zenodo":
        upload_zenodo_draft(rdir, spec, execute=args.execute)
    elif args.target == "github":
        upload_github_release(
            rdir,
            spec,
            execute=args.execute,
            repo=args.repo,
            tag=args.tag,
            draft=(not args.publish_now),
        )
    else:
        upload_aixiv(rdir, spec, execute=args.execute)


if __name__ == "__main__":
    main()
