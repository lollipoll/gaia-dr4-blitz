#!/usr/bin/env bash
set -euo pipefail

cd /home/seth/Astronomy/gaia-dr4-blitz

echo "=== 1. Verifying Round-3 Wave 1B artifact SHA-256 digests ==="
PDF_SHA=$(sha256sum outreach/WAVE1B_COMPACT_REMNANTS_20261202/paper.pdf | awk '{print $1}')
ZIP_SHA=$(sha256sum outreach/WAVE1B_COMPACT_REMNANTS_20261202/reproducibility_bundle.zip | awk '{print $1}')
if [[ "$PDF_SHA" != "336d4c5e8e891f8dde8516870b95235906ae942aff7c0623823c56276f5745f7" ]]; then
  echo "ERROR: paper.pdf SHA-256 mismatch ($PDF_SHA)" >&2
  exit 1
fi
if [[ "$ZIP_SHA" != "b78cb6ba2de3047c2dce06cd074e41dee69262a74557ddfd5aed7984823c8b10" ]]; then
  echo "ERROR: reproducibility_bundle.zip SHA-256 mismatch ($ZIP_SHA)" >&2
  exit 1
fi
echo "[OK] Round-3 PDF and ZIP hashes verified."

echo "=== 2. Staging Wave 1B code, dossier, data receipts, full audit evidence & release kit ==="
git add \
  scripts/publish_release_kit.py \
  scripts/wave1b_harvest_dark_remnants.py \
  scripts/wave1b_verify_champions_final.py \
  scripts/wave1b_remediated_analysis.py \
  scripts/plot_wave1b_publication_figures.py \
  scripts/compile_wave1b_release_kit.py \
  WAVE1B_DISCOVERY_DOSSIER.md \
  data/wave1b/dr4_official_bh_two_body_orbit.parquet \
  data/wave1b/sdss_spec_2593_54175_0120.fits \
  data/wave1b/wave1b_champions_skeptic_audit.json \
  data/wave1b/wave1b_remediated_results.json \
  data/wave1b/external_checks/ \
  review/2026-12-02-wave1b-audit/ \
  review/2026-12-02-wave1b-publication-review/ \
  review/2026-12-02-wave1b-response-review/ \
  review/2026-12-02-wave1b-final-clearance/ \
  review/2026-12-02-wave1b-independent/ \
  outreach/WAVE1B_COMPACT_REMNANTS_20261202/

echo "=== 3. Verifying zero broken relative links across staged Wave 1B markdown files ==="
./.venv/bin/python -c '
import re, subprocess, sys
from pathlib import Path
root = Path(".").resolve()
tracked = set(subprocess.check_output(["git", "ls-files", "--cached"], text=True).splitlines())
tracked_dirs = {str(Path(p).parent) for p in tracked}
md_files = [
    p for p in sorted(tracked)
    if p.endswith(".md") and (
        p == "WAVE1B_DISCOVERY_DOSSIER.md"
        or p.startswith("outreach/WAVE1B_COMPACT_REMNANTS_20261202/")
        or p.startswith("review/2026-12-02-wave1b-")
    )
]
broken = []
for rel_md in md_files:
    mf = root / rel_md
    for raw in re.findall(r"\[[^\]]*\]\(([^)]+)\)", mf.read_text(encoding="utf-8", errors="replace")):
        if raw.startswith(("http://", "https://", "mailto:", "#", "file://")):
            continue
        clean = raw.split("#", 1)[0]
        target = (mf.parent / clean).resolve()
        try:
            rel_t = str(target.relative_to(root))
        except ValueError:
            broken.append((rel_md, raw))
            continue
        if rel_t not in tracked and rel_t not in tracked_dirs:
            broken.append((rel_md, raw))
if broken:
    for b in broken:
        print("BROKEN RELATIVE LINK:", b, file=sys.stderr)
    sys.exit(1)
print(f"[OK] Verified 0 broken relative links across {len(md_files)} staged Wave 1B markdown files.")
'

if git diff --cached --quiet; then
  echo "Nothing new to commit (already committed)."
else
  git commit -m "Release Wave 1B compact-remnant candidates (Round-3): 2-epoch SDSS/SDSS-V spectroscopy, Crumpler+25 flag, Mamajek calibration & complete audit receipts"
fi

echo "=== 4. Pushing commit to GitHub (lollipoll/gaia-dr4-blitz) ==="
git push origin HEAD

echo "=== 5. Creating versioned GitHub Release with paper.pdf, reproducibility_bundle.zip & figures ==="
./.venv/bin/python scripts/stage3_upload_helper.py \
  --release-dir /home/seth/Astronomy/gaia-dr4-blitz/outreach/WAVE1B_COMPACT_REMNANTS_20261202 \
  --target github \
  --repo lollipoll/gaia-dr4-blitz \
  --tag v-wave1b-compact-remnants-20261202 \
  --publish-now \
  --execute

echo ""
echo "DONE! Your public GitHub Release URL is:"
echo "  https://github.com/lollipoll/gaia-dr4-blitz/releases/tag/v-wave1b-compact-remnants-20261202"
