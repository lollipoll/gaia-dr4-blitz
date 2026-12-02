# Goal: Wave 1 Gaia DR4 Launch-Day Full-Width Discovery Blitz (Nearby Exoplanets + Dormant/Mass-Gap Black Holes)

## Mission
Execute the **Wave 1** full-width discovery blitz on **ESA Gaia Data Release 4 (DR4)** (scheduled launch: **Wednesday, December 2, 2026 at 12:00 CET / 05:00 AM CST**) across two unified prongs:
- **Prong 1A (Nearby Exoplanets):** Discover brand-new nearby ($d < 100\text{ pc}$) cold-Jupiter / outer-giant exoplanets and hidden outer companions around known TESS/RV planet hosts.
- **Prong 1B (Dormant & Mass-Gap Black Holes / Compact Remnants):** Discover brand-new dormant black holes (especially rare $2\text{–}5\,M_\odot$ mass-gap remnants, nearby BHs $<500\text{ pc}$, and long-period orbits promoted from DR3 accelerations/RV trends).

Read `/home/seth/Astronomy/gaia-dr4-blitz/AGENTS.md` and `/home/seth/Astronomy/gaia-dr4-blitz/BLITZ_PLAN.md` first for guardrails (50 GB disk cap, <=2 GB RAM & <=4 threads/worker, ESA's 5-concurrent / 50-queued job cap, and honest tiering).

---

## Pre-Verified Assets Already on Disk
- **Python Environment:** `/home/seth/Astronomy/gaia-dr4-blitz/.venv/bin/python` (includes ESA `gaiasupdate 0.1.2`, `astropy`, `astroquery`, `pyvo`, `scipy`, `pandas`, `pyarrow`)
- **Core Orbit & Joint RV Engines:** `scripts/astrometric_orbit_engine.py`, `scripts/joint_astro_rv_fitter.py` (passed Gaia BH3 + Gaia-4b + HD 114762 + Single-Star Control Gate)
- **Independent Skeptic & Archival RV Harness:** `scripts/wave1_skeptic.py`, `scripts/wave1_archival_rv.py`, `scripts/generate_candidate_dossier.py`
- **Launch & Full-Width Sweep Scripts:** `scripts/wave1_launch_sweep.py`, `scripts/wave1_full_sweep.py`, `scripts/wave1_rank_candidates.py`, `scripts/fetch_day1_arxiv_blocklist.py`
- **Pre-Cached Sniper & Baseline Lists (`data/caches/`):**
  - `wave1a_confirmed_exo_ruwe_vip.parquet` (68 confirmed nearby exoplanet hosts with DR3 RUWE > 1.4)
  - `wave1a_tess_ruwe_vip.parquet` (nearby TESS TOIs with DR3 RUWE > 1.4)
  - `wave1b_bh_sniper_list.parquet` (DR3 Astrometric Acceleration x Non-Linear RV Trend overlap)
  - `exoplanet_hosts_150pc.parquet` (2,059), `tess_toi_nearby.parquet` (3,525), `gaia_dr3_nearby_high_ruwe_100pc.parquet` (44,115), `gaia_dr3_rv_trends.parquet` (56,808), `gaia_dr3_nss_baseline.parquet` (100,000), `gaia_dr3_nss_accelerations.parquet` (100,000)

---

## Core Mandate: Self-Contained, Airtight Proof Only
Focus relentlessly on findings we can **100% prove from Gaia DR4 + public archival data alone** (so they are genuinely ready to release without waiting on external astronomer review):
- **Prioritize:** (a) **Joint DR4 Astrometry + Archival RV / Transit** planets (true 3D masses, hidden outer companions, and "exoplanet demotions" proving $M\sin i$ RV planets are actually face-on stars/brown dwarfs), and (b) **Dormant/mass-gap compact objects** where multi-band SEDs (`F_triple/F_obs >> 1`), clean imaging, and archival RVs conclusively rule out luminous companions/triples.
- **Sideline:** Any ambiguous candidate that genuinely requires new private spectroscopy/imaging to prove—log it cleanly under `SIDELINED_NEEDS_FOLLOWUP` and spend your compute on airtight Tier-1 discoveries.

## Execution Plan

### Phase 1: Mirror Discovery & Day-1 Novelty De-Duplication (T+0 to T+20 min)
1. Run `./.venv/bin/python scripts/wave1_launch_sweep.py --mode probe` to identify which mirrors (`esa_esac`, `gaia_aip`, `ari_heidelberg`) have `gaiadr4` live and dump exact DR4 table & column names into `data/wave1/dr4_schema_probe.json`.
2. Run `./.venv/bin/python scripts/fetch_day1_arxiv_blocklist.py` (and also search web/arXiv for the *A&A* Gaia DR4 Special Issue BH/exoplanet release papers!) to populate `data/caches/day1_announced_source_ids.json` so we immediately steer around already-announced Day-1 discoveries.

### Phase 2: Priority Sniper Strikes First (Fastest Time-to-Discovery!)
Before running the full-sky queries, execute surgical DR4 lookups on our pre-built Sniper Lists:
1. Query DR4 `nss_*` orbital & acceleration tables for all `source_id`s in:
   - `wave1a_confirmed_exo_ruwe_vip.parquet` + `wave1a_tess_ruwe_vip.parquet` (instant check for hidden outer giants in known/TESS planetary systems!).
   - `wave1b_bh_sniper_list.parquet` (instant check for DR3 accelerations + RV trends that promoted into full DR4 Keplerian orbits!).
2. Immediately fetch DataLink DR4 epoch astrometry for every high-priority hit (`M2_dark > 1.8 M_sun` or `0.5 <= M2_dark <= 20 M_Jup`), refit from scratch, and run the Skeptic suite.

### Phase 3: Full-Width Sky Sweeps (Catch ALL Nearby Planets & ALL Dark Remnants!)
1. Adapt any final DR4 table/column names discovered in Phase 1 into `scripts/wave1_full_sweep.py` if needed, then execute:
   - **Prong 1A-Full:** ALL DR4 orbital solutions within `100 pc` (`parallax > 10 mas`), plus ALL `nss_nonlinear` accelerations within `50 pc` cross-matched against our TESS/Exoplanet/DR3-RUWE caches.
   - **Prong 1B-Full:** ALL DR4 orbital solutions across the full sky with `m2_dark_msun >= 1.8` (highlighting $2\text{–}5\,M_\odot$ mass-gap objects and nearby BHs $< 500\text{ pc}$) that are NOT in `gaia_dr3_nss_baseline.parquet` and NOT in `day1_announced_source_ids.json`.
2. Respect ESA's 5-concurrent / 50-queued job cap and prefer `gaia_aip` / `ari_heidelberg` mirrors for heavy SQL queries while using `esa_esac` DataLink for raw epoch astrometry VOTables.

### Phase 4: Adversarial Skeptic Audit, Joint RV Fitting & Visual Cutout Verification
For every candidate surviving triage (aim for top 30–60 across both prongs):
1. Refit raw DR4 epoch astrometry independently via `astrometric_orbit_engine.py` (and jointly with any public RVs via `joint_astro_rv_fitter.py` + `wave1_archival_rv.py`).
2. Run `wave1_skeptic.py`:
   - Day-1 arXiv / A&A / SIMBAD / NASA Exoplanet Archive novelty check.
   - UV–optical–IR SED luminous-companion & hierarchical-triple killer (`F_single/F_obs`, `F_triple/F_obs`).
   - Pan-STARRS DR2 + Gaia crowding/blend check (`ipd_frac_multi_peak`, `blended`, `multipeak` transit fraction).
   - Axial scan-angle uniformity (`R2 < 0.70`) + 5-fold transit jackknife stability.
3. For every **Tier 1** survivor, also visually inspect the Pan-STARRS/Legacy Survey sky cutout and orbit residual plot (`read_file`) before finalizing its dossier!

### Phase 5: Deliverables & Follow-Up Packages
1. Generate individual candidate packages in `candidates/<LABEL>/` (`DOSSIER.md`, `*_orbit_diagnostic.png`, `record.json`, and conservative `THREAD_DRAFT.txt`).
2. Compile the master campaign report `/home/seth/Astronomy/gaia-dr4-blitz/WAVE1_DOSSIER.md` with full denominators, rejection ledger, Tier-1 discoveries/candidates, Tier-2 notable runners-up (e.g., neutron stars, massive white dwarfs, brown dwarfs), and cold-start replay verification.
3. Strictly local research only—never submit papers, send emails, or post externally.
