# Zenodo & aiXiv Upload Guide — Queen Wilma (`HD 17591 b`) & Wilma's Shadow (`HD 189987 Ab`)

All files are in `/home/seth/Astronomy/gaia-dr4-blitz/outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/`.

## Quick Clipboard Commands (WSL2)
- Copy Title: `clip.exe < outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/meta_title.txt`
- Copy Abstract/Description: `clip.exe < outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/meta_abstract.txt`
- Copy Additional Notes: `clip.exe < outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/meta_notes.txt`
- Copy Keywords: `clip.exe < outreach/QUEEN_WILMA_AND_WILMAS_SHADOW_20261202/meta_keywords.txt`

---

## 1. Zenodo (`https://zenodo.org/uploads/new`)
- **Files to upload:** `paper.pdf`, `reproducibility_bundle.zip`, `main_figure.png`, `social_hero_card.png`
- **Do you already have a DOI?** No -> click **Reserve DOI** (optional)
- **Resource type:** `Publication` -> **`Preprint`**
- **Title:** Paste `meta_title.txt`
- **Publication date:** `2026-12-02`
- **Creators:** Add your name (Role: `Project leader` or leave blank)
- **Description:** Paste `meta_abstract.txt`
- **Licenses:** **`Creative Commons Attribution 4.0 International (CC-BY-4.0)`** (recommended for open science)
- **Keywords:** Add each line from `meta_keywords.txt`
- **Additional notes:** Paste `meta_notes.txt`
- **Related works:** Add URL `https://github.com/lollipoll/gaia-dr4-blitz/releases/tag/v-queen-wilma-and-shadow-20261202` with Relation: `Is supplemented by`, Resource type: `Software`
- **Visibility:** `Public` -> click **Publish**

---

## 2. aiXiv (`https://aixiv.science` -> Submit Paper)
- **Files to upload:** `paper.pdf` (plus `reproducibility_bundle.zip` if supplementary upload is offered)
- **Category / Field:** `Physics & Astronomy` -> `Astrophysics / Exoplanets`
- **Title:** Paste `meta_title.txt`
- **Abstract:** Paste `meta_abstract.txt`
- **Authors / AI Disclosure:** Your name + AI tool `Gemini 4 Neon (Antigravity)`
- **Code / Data Repository Link:** `https://github.com/lollipoll/gaia-dr4-blitz/releases/tag/v-queen-wilma-and-shadow-20261202` (and your Zenodo DOI once minted)
- **License:** `CC-BY-4.0`
- **Keywords:** Paste from `meta_keywords.txt`
