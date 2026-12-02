# Publication & Social Release Guidelines (`gaia-dr4-blitz`)

All future agents drafting papers or social posts for verified **Tier 1** discoveries MUST follow these standards.

## 1. Where to Publish (Zero-Gatekeeping + High-Credibility Stack)
1. **Zenodo (`zenodo.org`):** Upload `paper.pdf` + `reproducibility_bundle.zip` first to mint a **permanent citable DOI** in 60 seconds (link this DOI in the thread and inside the aiXiv/RNAAS metadata).
2. **aiXiv (`aixiv.science`):** Upload `paper.pdf` + LaTeX source bundle (`paper.tex`, `references.bib`, figures) with explicit human + AI collaboration attribution.
3. **GitHub Release:** Publish the exact scripts, data tables, and SHA256 `provenance.jsonl` entries so any astronomer can reproduce every number in under 2 minutes.
4. **Research Notes of the AAS (RNAAS):** For major standalone discoveries (new planet, hidden galaxy, Oort-Cloud perturber, HVS, gravity constraint), export the concise `<= 1,500`-word RNAAS draft (`rnaas_draft.tex`) for official NASA ADS indexing.
5. **X / Twitter (and optional Bluesky `#astrosky`):** Post the plain-English announcement with a fresh Wilma photo, diagnostic/hero visual, and direct links to the Zenodo DOI / aiXiv paper / GitHub repo.

---

## 2. Planet Naming Convention — The Wilma Standard
Every verified **Tier 1 exoplanet** discovered in this project gets:
1. Its **official star-based designation** whenever resolvable from SIMBAD / NASA Exoplanet Archive (e.g., `HD 12345 b`, `GJ 4321 b`, `HIP 98765 b`, `TOI-1234 c` if the star already has a known inner planet; otherwise `Gaia DR4 <source_id> b`).
2. A **unique Wilma nickname** named after Seth's dog **Wilma**, strictly following one of two patterns:
   - **`<Adjective> Wilma`** (e.g., *Noisy Wilma*, *Calm Wilma*, *Beautiful Wilma*, *Goofball Wilma*, *Sweet Baby Wilma*, *Frosty Wilma*, *Cozy Wilma*, *Zoomies Wilma*)
   - **`Wilma's <Noun>`** (e.g., *Wilma's Playground*, *Wilma's Rock*, *Wilma's Backyard*, *Wilma's Boulder*, *Wilma's Snowball*)
3. **Physics-Matched Personality:** Tie each Wilma nickname to the planet's real physical attributes whenever possible:
   - **Habitable zone / temperate ($T_{\rm eq} \approx 220\text{–}320\text{ K}$):** *Cozy Wilma*, *Beautiful Wilma*, *Sweet Baby Wilma*, *Wilma's Backyard*, *Wilma's Oasis*
   - **High eccentricity ($e \ge 0.45$, wild slingshot orbit):** *Zoomies Wilma*, *Goofball Wilma*, *Wild Wilma*, *Wilma's Boomerang*
   - **Near-circular, steady orbit ($e < 0.12$):** *Calm Wilma*, *Chill Wilma*, *Steady Wilma*, *Wilma's Carousel*
   - **Very massive super-Jupiter ($M_2 \ge 7\,M_J$):** *Big Wilma*, *Mighty Wilma*, *Wilma's Boulder*, *Wilma's Heavyweight*
   - **Lighter Jupiter-class ($M_2 < 2.5\,M_J$):** *Tiny Wilma*, *Sweet Baby Wilma*, *Wilma's Pebble*, *Wilma's Marble*
   - **Very cold / long outer orbit ($T_{\rm eq} < 140\text{ K}$ or $P > 1{,}500\text{ d}$):** *Frosty Wilma*, *Sleepy Wilma*, *Wilma's Snowball*, *Wilma's Icebox*
   - **Warm / fast short-period orbit ($T_{\rm eq} > 350\text{ K}$ or $P < 250\text{ d}$):** *Sunny Wilma*, *Speedy Wilma*, *Spicy Wilma*, *Wilma's Sunbeam*
   - **Huge astrometric wobble / loud signal ($\Delta\chi^2 > 5{,}000$ or $a_0 > 1.5\text{ mas}$):** *Noisy Wilma*, *Wobbly Wilma*, *Wilma's Megaphone*
   - **Outer companion in a multi-planet system (TESS / RV host):** *Wilma's Playground*, *Wilma's Clubhouse*, *Big Sister Wilma*
   - **Ultra-nearby ($d < 50\text{ ly}$):** *Neighbor Wilma*, *Wilma's Front Porch*, *Wilma's Block*
4. **No Duplicates:** Track all assigned Wilma nicknames and used Wilma photos in `publishing/wilma_registry.json` so every discovered planet gets a one-of-a-kind name and every planet announcement gets a brand-new Wilma photo.

---

## 3. X / Twitter Voice, Structure & Visual Rules
- **Planet Discovery Opening Hook (Always state they're named after your dog Wilma!):**
  - **First planet release:**
    `"I discovered <N> new nearby planet(s) using Gemini 4 Neon/Antigravity that I'm naming after my dog Wilma:"`
  - **Every follow-up planet release (Batch 2+):**
    `"I discovered <N> more nearby planet(s) using Gemini 4 Neon/Antigravity (also named after my dog Wilma):"`
  - Immediately list each planet with its official star-based designation and Wilma nickname in quotes:
    - `- HD 12345 b ("Calm Wilma")`
    - `- GJ 6789 b ("Wilma's Backyard")`
- **Plain English for normal people:** Avoid unexplained jargon (`mas`, `pc`, `RUWE`, `Thiele-Innes`, `M_Jup`). Always translate into human units:
  - Parsecs -> **light-years** (`1 pc = 3.26156 ly`)
  - Jupiter masses -> **"X times the mass of Jupiter"**
  - km/s -> **"X million miles per hour"** (`1 km/s = 2,236.94 mph`)
  - AU -> **"X times Earth's distance from the Sun"**
- **Still 100% honest (Self-Contained Proof Mandate):** Only use definitive claims ("I discovered...") on **Tier 1 findings with airtight self-contained archival proof** that passed every Skeptic gate + visual contact-sheet audit + cold-start replay. Keep informal nicknames clearly in quotes so they are never confused with official IAU designations.
- **Required Images for Planet Tweets:**
  1. **A brand-new photo of Wilma** pulled from `publishing/wilma_photos/` (never reuse a photo already logged in `publishing/wilma_registry.json`).
  2. **Meaningful science visual:** The 16:9 dark-mode hero card (`social_hero_card.png`) and/or clean orbit diagnostic plot (`main_figure.png`).
  3. **Optional planet mock-up:** For standout discoveries (especially habitable-zone or ultra-nearby planets), generate a physically grounded artist-concept mock-up matching the host star's color (`bp_rp`) and planet's equilibrium temperature (`T_eq`), clearly labeled `"Artist's Concept"`.
- **Length & Delivery:**
  - Keep every standard thread tweet strictly **<= 270 characters** (`tweet_1.txt`, `tweet_2.txt`, ... — auto-splitting long planet lists cleanly across consecutive tweets so nothing clips).
  - Also export a single combined **`long_post.txt`** inside `outreach/<RELEASE_ID>/` for X Premium single-post publishing, so either format can be copied cleanly via `clip.exe < ...` without terminal wrapping.
