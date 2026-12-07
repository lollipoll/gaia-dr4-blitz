# 60-Second Human Sign-Off & Upload Checklist: `WAVE1B_COMPACT_REMNANTS_20261202`

**Audit Status:** **CLEARED (Round-3)** — `review/2026-12-02-wave1b-independent/round3/AUDIT.md` (published strictly as a candidate orbital-refit analysis; all 5 remnant IDs retain `SIDELINED_NEEDS_FOLLOWUP`).
- `paper.pdf` SHA-256: `336d4c5e8e891f8dde8516870b95235906ae942aff7c0623823c56276f5745f7` (untouched)
- `reproducibility_bundle.zip` SHA-256: `b78cb6ba2de3047c2dce06cd074e41dee69262a74557ddfd5aed7984823c8b10` (untouched)

## Step 1: Publish Immutable GitHub Release (1 Command)
- Run: `bash outreach/WAVE1B_COMPACT_REMNANTS_20261202/publish_github_wave1b.sh`
- Verifies SHA-256 hashes, checks 0 broken relative Markdown links, commits all code/data/reviews, pushes to `origin/main`, and creates GitHub Release `v-wave1b-compact-remnants-20261202` with all 6 assets (`paper.pdf`, `reproducibility_bundle.zip`, `social_hero_card.png`, `main_figure.png`, `fig2_wd_sed_and_dilution.png`, `fig3_adversarial_audit.png`).

## Step 2: Publish to Zenodo (`https://zenodo.org/uploads/new`)
- Full field-by-field guide: `outreach/WAVE1B_COMPACT_REMNANTS_20261202/ZENODO_AND_AIXIV_FORM_GUIDE.md`
- Copy Title: `clip.exe < outreach/WAVE1B_COMPACT_REMNANTS_20261202/meta_title.txt`
- Copy Description: `clip.exe < outreach/WAVE1B_COMPACT_REMNANTS_20261202/meta_abstract.txt`
- Copy Additional Notes (includes Myung 2026 concurrent-work credit): `clip.exe < outreach/WAVE1B_COMPACT_REMNANTS_20261202/meta_notes.txt`
- Copy Keywords: `clip.exe < outreach/WAVE1B_COMPACT_REMNANTS_20261202/meta_keywords.txt`

## Step 3: Publish to aiXiv (`https://aixiv.science` -> Submit Paper)
- Upload `paper.pdf` (plus `reproducibility_bundle.zip` if offered) and paste `meta_title.txt`, `meta_abstract.txt`, `meta_keywords.txt`, GitHub Release URL, and your newly minted Zenodo DOI.

## Step 4: Post to X / Twitter
- **Single X Premium Post:** `clip.exe < outreach/WAVE1B_COMPACT_REMNANTS_20261202/long_post.txt` — attach `social_hero_card.png`, `main_figure.png`, `fig2_wd_sed_and_dilution.png`, `fig3_adversarial_audit.png`
- **Or 5-Tweet Thread:**
  - Tweet 1 (`<=270` X chars): `clip.exe < outreach/WAVE1B_COMPACT_REMNANTS_20261202/tweet_1.txt` (+ `social_hero_card.png`, `main_figure.png`)
  - Tweet 2: `clip.exe < outreach/WAVE1B_COMPACT_REMNANTS_20261202/tweet_2.txt`
  - Tweet 3: `clip.exe < outreach/WAVE1B_COMPACT_REMNANTS_20261202/tweet_3.txt` (+ `fig2_wd_sed_and_dilution.png`)
  - Tweet 4: `clip.exe < outreach/WAVE1B_COMPACT_REMNANTS_20261202/tweet_4.txt` (+ `fig3_adversarial_audit.png`)
  - Tweet 5: `clip.exe < outreach/WAVE1B_COMPACT_REMNANTS_20261202/tweet_5.txt`
