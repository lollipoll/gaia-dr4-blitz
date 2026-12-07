# Zenodo & aiXiv Upload Guide — Wave 1B Compact-Remnant Candidates (`WAVE1B_COMPACT_REMNANTS_20261202`)

All release files are in `/home/seth/Astronomy/gaia-dr4-blitz/outreach/WAVE1B_COMPACT_REMNANTS_20261202/`.

## Quick Clipboard Commands (WSL2)
- Copy Title: `clip.exe < outreach/WAVE1B_COMPACT_REMNANTS_20261202/meta_title.txt`
- Copy Abstract/Description: `clip.exe < outreach/WAVE1B_COMPACT_REMNANTS_20261202/meta_abstract.txt`
- Copy Additional Notes: `clip.exe < outreach/WAVE1B_COMPACT_REMNANTS_20261202/meta_notes.txt`
- Copy Keywords: `clip.exe < outreach/WAVE1B_COMPACT_REMNANTS_20261202/meta_keywords.txt`

---

## 1. Zenodo (`https://zenodo.org/uploads/new`)
- **Files to upload:**
  - `paper.pdf` (SHA-256: `336d4c5e8e891f8dde8516870b95235906ae942aff7c0623823c56276f5745f7`)
  - `reproducibility_bundle.zip` (SHA-256: `b78cb6ba2de3047c2dce06cd074e41dee69262a74557ddfd5aed7984823c8b10`)
  - `main_figure.png`
  - `fig2_wd_sed_and_dilution.png`
  - `fig3_adversarial_audit.png`
  - `social_hero_card.png`
- **Do you already have a DOI?** No -> click **Reserve DOI** (optional, lets you paste the DOI into aiXiv right away)
- **Resource type:** `Publication` -> **`Preprint`**
- **Title:** Paste `meta_title.txt`
- **Publication date:** `2026-12-07` *(or `2026-12-02` for original Round-3 clearance date; `meta_notes.txt` notes both dates plus concurrent independent work by Woojae Myung, `10.5281/zenodo.24789014`)*
- **Creators:** Add your name (Role: `Project leader` or leave blank)
- **Description:** Paste `meta_abstract.txt`
- **Licenses:** **`Creative Commons Attribution 4.0 International (CC-BY-4.0)`** (recommended for open science)
- **Keywords:** Add each line from `meta_keywords.txt`
- **Additional notes:** Paste `meta_notes.txt`
- **Related works:** Add URL `https://github.com/lollipoll/gaia-dr4-blitz/releases/tag/v-wave1b-compact-remnants-20261202` with Relation: `Is supplemented by`, Resource type: `Software`
- **Visibility:** `Public` -> click **Publish**

*(Optional CLI draft upload if `ZENODO_TOKEN` is set in your shell: `./.venv/bin/python scripts/stage3_upload_helper.py --release-dir /home/seth/Astronomy/gaia-dr4-blitz/outreach/WAVE1B_COMPACT_REMNANTS_20261202 --target zenodo --execute`)*

---

## 2. aiXiv (`https://aixiv.science` -> Submit Paper)
- **Files to upload:** `paper.pdf` (plus `reproducibility_bundle.zip` if supplementary upload is offered)
- **Category / Field:** `Physics & Astronomy` -> `Astrophysics / High Energy Astrophysical Phenomena` (or `Solar and Stellar Astrophysics` / `astro-ph.SR` / `astro-ph.HE`)
- **Title:** Paste `meta_title.txt`
- **Abstract:** Paste `meta_abstract.txt`
- **Authors / AI Disclosure:** Your name + AI tool `Gemini 4 Neon (Antigravity)` (note independent audit clearance in comments if prompted)
- **Code / Data Repository Link:** `https://github.com/lollipoll/gaia-dr4-blitz/releases/tag/v-wave1b-compact-remnants-20261202` (and your Zenodo DOI once minted)
- **License:** `CC-BY-4.0`
- **Keywords:** Paste from `meta_keywords.txt`

*(Optional CLI submit if `AIXIV_TOKEN` is set in your shell: `./.venv/bin/python scripts/stage3_upload_helper.py --release-dir /home/seth/Astronomy/gaia-dr4-blitz/outreach/WAVE1B_COMPACT_REMNANTS_20261202 --target aixiv --execute`)*

---

## 3. X / Twitter Posting Order (after GitHub Release is live)
- **Option A — 5-Tweet Thread:**
  - Tweet 1 (`clip.exe < outreach/WAVE1B_COMPACT_REMNANTS_20261202/tweet_1.txt`) — attach `social_hero_card.png` + `main_figure.png`
  - Tweet 2 (`clip.exe < outreach/WAVE1B_COMPACT_REMNANTS_20261202/tweet_2.txt`)
  - Tweet 3 (`clip.exe < outreach/WAVE1B_COMPACT_REMNANTS_20261202/tweet_3.txt`) — attach `fig2_wd_sed_and_dilution.png`
  - Tweet 4 (`clip.exe < outreach/WAVE1B_COMPACT_REMNANTS_20261202/tweet_4.txt`) — attach `fig3_adversarial_audit.png`
  - Tweet 5 (`clip.exe < outreach/WAVE1B_COMPACT_REMNANTS_20261202/tweet_5.txt`)
- **Option B — Single X Premium Long Post:**
  - `clip.exe < outreach/WAVE1B_COMPACT_REMNANTS_20261202/long_post.txt` — attach `social_hero_card.png`, `main_figure.png`, `fig2_wd_sed_and_dilution.png`, and `fig3_adversarial_audit.png`
