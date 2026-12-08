#!/usr/bin/env bash
set -euo pipefail

cd /home/seth/Astronomy/gaia-dr4-blitz
ERR_DIR="outreach/THREE_PLANETS_ERRATUM_20261207"

echo "=== 1. Staging independent audit & erratum kit for the 3 published Day-1 planets ==="
git add \
  review/2026-12-02-three-published-planets/ \
  "${ERR_DIR}/"

if git diff --cached --quiet; then
  echo "Nothing new to commit (already committed)."
else
  git commit -m "Add independent post-release audit & erratum for HD 45665 b, HD 17591 b, and HD 189987 Ab (reclassifying Wilma's Shadow to unresolved mass)"
fi

echo "=== 2. Pushing audit & erratum commit to GitHub ==="
git push origin HEAD

echo "=== 3. Prepending erratum banners to both existing GitHub Releases (preserving all original assets) ==="
TMP_FROSTY=$(mktemp)
TMP_QUEEN=$(mktemp)
trap 'rm -f "$TMP_FROSTY" "$TMP_QUEEN"' EXIT

{
  cat "${ERR_DIR}/ERRATUM_FROSTY_WILMA.md"
  echo ""
  echo "---"
  echo ""
  cat "outreach/HD_45665_B_20261202/GITHUB_RELEASE_NOTES.md"
} > "$TMP_FROSTY"

{
  cat "${ERR_DIR}/ERRATUM_QUEEN_AND_SHADOW.md"
  echo ""
  echo "---"
  echo ""
  cat "outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/GITHUB_RELEASE_NOTES.md"
} > "$TMP_QUEEN"

gh release edit v-hd-45665-b-20261202 \
  --repo lollipoll/gaia-dr4-blitz \
  --notes-file "$TMP_FROSTY"

gh release edit v-queen-wilma-and-shadow-20261202 \
  --repo lollipoll/gaia-dr4-blitz \
  --notes-file "$TMP_QUEEN"

echo ""
echo "DONE! Updated both GitHub Releases with transparent audit errata:"
echo "  https://github.com/lollipoll/gaia-dr4-blitz/releases/tag/v-hd-45665-b-20261202"
echo "  https://github.com/lollipoll/gaia-dr4-blitz/releases/tag/v-queen-wilma-and-shadow-20261202"
echo ""
echo "Next manual steps:"
echo "  1) Post erratum update on aiXiv: aixiv.261202.000003 (clip.exe < ${ERR_DIR}/ERRATUM_FROSTY_WILMA.md)"
echo "  2) Post erratum update on aiXiv: aixiv.261202.000004 (clip.exe < ${ERR_DIR}/ERRATUM_QUEEN_AND_SHADOW.md)"
echo "  3) Post correction reply on X: clip.exe < ${ERR_DIR}/tweet_erratum.txt (or long_post_erratum.txt)"
