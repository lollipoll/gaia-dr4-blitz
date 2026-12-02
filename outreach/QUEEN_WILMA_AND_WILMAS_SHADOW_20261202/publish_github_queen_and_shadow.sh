#!/usr/bin/env bash
set -euo pipefail

cd /home/seth/Astronomy/gaia-dr4-blitz

echo "=== 1. Staging Queen Wilma (HD 17591 b) & Wilma's Shadow (HD 189987 Ab) code, data & release kit ==="
git add \
  scripts/crossmatch_batch2_leads.py \
  scripts/joint_3inst_batch2_audit.py \
  scripts/forensic_audit_batch2_leads.py \
  scripts/forensic_deep_physics_hd17591_hd189987.py \
  scripts/verify_hd17591_hd189987_full.py \
  scripts/publish_release_kit.py \
  scripts/compile_queen_wilma_and_shadow_release_kit.py \
  publishing/wilma_registry.json \
  candidates/HD_17591_B/ \
  candidates/HD_189987_AB/ \
  candidates/QUEEN_WILMA_AND_WILMAS_SHADOW/ \
  outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/

if git diff --cached --quiet; then
  echo "Nothing new to commit (already committed)."
else
  git commit -m "Release HD 17591 b (Queen Wilma) & HD 189987 Ab (Wilma's Shadow): audit-hardened Gaia DR4 + Hipparcos cold giant planet candidates"
fi

echo "=== 2. Pushing commit to GitHub (lollipoll/gaia-dr4-blitz) ==="
git push origin HEAD

echo "=== 3. Creating versioned GitHub Release with paper.pdf, reproducibility_bundle.zip & figures ==="
./.venv/bin/python scripts/stage3_upload_helper.py \
  --release-dir /home/seth/Astronomy/gaia-dr4-blitz/outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202 \
  --target github \
  --repo lollipoll/gaia-dr4-blitz \
  --tag v-queen-wilma-and-shadow-20261202 \
  --publish-now \
  --execute

echo ""
echo "DONE! Your public GitHub Release URL is:"
echo "  https://github.com/lollipoll/gaia-dr4-blitz/releases/tag/v-queen-wilma-and-shadow-20261202"
