# 60-Second Human Sign-Off & Upload Checklist: `QUEEN_WILMA_AND_WILMAS_SHADOW_20261202`

## Step 1: Visual Sanity Check (30s)
- Open `/home/seth/Astronomy/gaia-dr4-blitz/outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/paper.pdf` and `/home/seth/Astronomy/gaia-dr4-blitz/outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/social_hero_card.png` to confirm zero glitches.
- Review `/home/seth/Astronomy/gaia-dr4-blitz/outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/GITHUB_RELEASE_NOTES.md` to confirm honest claim wording and exact IDs.

## Step 2: Publish Immutable GitHub Release (Fastest Public Evidence Link!)
- **Release Notes:** `/home/seth/Astronomy/gaia-dr4-blitz/outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/GITHUB_RELEASE_NOTES.md` (copy: `clip.exe < /home/seth/Astronomy/gaia-dr4-blitz/outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/GITHUB_RELEASE_NOTES.md`)
- **Assets to attach:** `paper.pdf`, `reproducibility_bundle.zip`, `social_hero_card.png`, `main_figure.png`
- **CLI dry-run (add `--execute` and `--repo owner/repo` when ready):**
  `./.venv/bin/python scripts/stage3_upload_helper.py --release-dir /home/seth/Astronomy/gaia-dr4-blitz/outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202 --target github --repo OWNER/REPO`

## Step 3: Publish to Zenodo (Instant Citable DOI!)
- **Files to upload:** `/home/seth/Astronomy/gaia-dr4-blitz/outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/paper.pdf` + `/home/seth/Astronomy/gaia-dr4-blitz/outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/reproducibility_bundle.zip`
- **Copy Title:** `clip.exe < /home/seth/Astronomy/gaia-dr4-blitz/outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/meta_title.txt`
- **Copy Abstract:** `clip.exe < /home/seth/Astronomy/gaia-dr4-blitz/outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/meta_abstract.txt`
- **Keywords:** `Gaia DR4, Exoplanets, Astrometry, Astrophysics, AI-assisted science`
- **Or CLI draft upload (requires `ZENODO_TOKEN`):**
  `./.venv/bin/python scripts/stage3_upload_helper.py --release-dir /home/seth/Astronomy/gaia-dr4-blitz/outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202 --target zenodo --execute`

## Step 4: Publish to aiXiv (`aixiv.science`)
- **Files to upload:** `/home/seth/Astronomy/gaia-dr4-blitz/outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/paper.pdf` + `/home/seth/Astronomy/gaia-dr4-blitz/outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/reproducibility_bundle.zip`
- **Authorship:** Human--AI Collaborative (Gemini 4 Neon (Antigravity))
- **Or CLI submit (requires `AIXIV_TOKEN`):**
  `./.venv/bin/python scripts/stage3_upload_helper.py --release-dir /home/seth/Astronomy/gaia-dr4-blitz/outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202 --target aixiv --execute`

## Step 5: Post to X / Twitter (Paste GitHub Release / Zenodo DOI Link!)
- **Attach Wilma Photo(s) / Combined Hero Card to Tweet 1:** `/home/seth/Astronomy/gaia-dr4-blitz/outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/queen_wilma_photo.jpeg`, `/home/seth/Astronomy/gaia-dr4-blitz/outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/wilmas_shadow_photo.jpeg` (EXIF-stripped) or combined card `/home/seth/Astronomy/gaia-dr4-blitz/outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/social_hero_card.png`
- **Attach Science Figure to Tweet 1:** `/home/seth/Astronomy/gaia-dr4-blitz/outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/main_figure.png` (+ optional labeled Artist's Concept mock-up for standout discoveries)
- **Or Copy Single Combined Post (X Premium):** `clip.exe < /home/seth/Astronomy/gaia-dr4-blitz/outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/long_post.txt`
- **Copy Tweet 1:** `clip.exe < /home/seth/Astronomy/gaia-dr4-blitz/outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/tweet_1.txt`
- **Copy Tweet 2:** `clip.exe < /home/seth/Astronomy/gaia-dr4-blitz/outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/tweet_2.txt`
- **Copy Tweet 3:** `clip.exe < /home/seth/Astronomy/gaia-dr4-blitz/outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/tweet_3.txt`
