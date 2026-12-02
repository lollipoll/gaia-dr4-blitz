#!/usr/bin/env bash
set -euo pipefail

cd /home/seth/Astronomy/gaia-dr4-blitz

echo "=== 1. Staging HD 45665 b ('Frosty Wilma') code, verified records & release kit ==="
git add \
  scripts/wave1_launch_sweep.py \
  scripts/harvest_single_star_accelerators.py \
  scripts/run_single_star_accel_blitz.py \
  scripts/refine_hd45665_joint_hgca.py \
  scripts/verify_hd45665_for_release.py \
  scripts/compile_hd45665_release_kit.py \
  publishing/wilma_registry.json \
  candidates/HD_45665_B/ \
  outreach/HD_45665_B_20261202/

if git diff --cached --quiet; then
  echo "Nothing new to commit (already committed)."
else
  git commit -m "Release HD 45665 b (Frosty Wilma): Gaia DR4 + Hipparcos HGCA cold giant planet candidate"
fi

echo "=== 2. Pushing commit to GitHub (lollipoll/gaia-dr4-blitz) ==="
git push origin HEAD

echo "=== 3. Creating versioned GitHub Release with paper.pdf, reproducibility_bundle.zip & figures ==="
./.venv/bin/python scripts/stage3_upload_helper.py \
  --release-dir /home/seth/Astronomy/gaia-dr4-blitz/outreach/HD_45665_B_20261202 \
  --target github \
  --repo lollipoll/gaia-dr4-blitz \
  --tag v-hd-45665-b-20261202 \
  --publish-now \
  --execute

echo ""
echo "DONE! Your public GitHub Release URL is:"
echo "  https://github.com/lollipoll/gaia-dr4-blitz/releases/tag/v-hd-45665-b-20261202"
