# Pre-Launch Critical-Path Code Audit: Gaia DR4 Planets-First Blitz

You are auditing `/home/seth/Astronomy/gaia-dr4-blitz/` roughly 6–7 hours before the **ESA Gaia DR4 launch (Wednesday, Dec 2, 2026 — 05:00 AM CST / 11:00 UTC / 12:00 CET)**.

Our #1 goal tomorrow morning is **maximum proven exoplanet discoveries + vetted planet candidates** via an unattended 05:00 AM CST launch (Pass 1 → Pass 2 → Phase B visual audit, archival RV joint fitting, and GitHub/Twitter release kits).

## Scope (Focus Strictly on the Live Critical Path)
Read and audit these files end-to-end:
1. `scripts/run_dr4_blitz.py` (orchestrator, `--resume`, `--next-pass`, `logs/blitz_state.json`, `logs/BLITZ_STATUS_BRIEF.md`)
2. `scripts/wave1_launch_sweep.py` (mirror probe, canary check, smart column auto-mapper, `dr4_schema_map.json`, batched ESA DataLink fetcher & VOTable validator)
3. `scripts/wave1_full_sweep.py` (Pass 1 + Pass 2+ multi-pass flow, `--reuse-catalog`, `--skip-audited`, pre-DataLink novelty prioritization, DR3→DR4 mapping, 4-worker parallel refit/audit, dossier writing)
4. `scripts/archive_mirrors.py` (PyVO sync/async TAP failover, partner-first order, timeouts, auth headers)
5. `scripts/gaia_id_utils.py` (exact 64-bit IDs, `dr3_neighbourhood` resolution)
6. `scripts/wave1_rank_candidates.py`, `scripts/wave1_skeptic.py`, `scripts/wave1_archival_rv.py`, `scripts/astrometric_orbit_engine.py`, `scripts/joint_astro_rv_fitter.py`
7. `scripts/build_tier1_contact_sheet.py`, `scripts/stage1_to_stage2_packager.py`, `scripts/publish_release_kit.py`, `scripts/stage3_upload_helper.py`

*(Skip Waves 2, 3, 4, and 5—we are running strictly Planets-First `--prong 1a` tomorrow morning.)*

## Specific Bug Classes to Hunt For
1. **Implicit State Machines & Multi-Pass / Resume Collisions:**
   - Trace every stateful file across Pass 1, crash/timeout recovery (`--resume`), and Pass 2/3/4+ (`--next-pass`): `logs/blitz_state.json`, `data/wave1/dr4_schema_probe.json`, `data/wave1/dr4_schema_map.json`, `data/wave1/wave1_live_results_*.json`, `data/wave1/datalink/*.xml(.meta.json)`, `candidates/<LABEL>/`, `publishing/wilma_registry.json`.
   - Check multi-companion collisions on the same star (e.g., `label = f"{prefix}_{prong_tag}_{sid}"` without period—what happens if one star has two distinct orbits?).
   - Check empty-branch caching edge cases (e.g., if Pass 1 gets `0` sniper hits so a Parquet file is never written, does `--reuse-catalog` silently re-query TAP on every Pass 2+?).
   - Check stale `candidates/*/record.json` leakage into `build_tier1_contact_sheet.py`, `BLITZ_STATUS_BRIEF.md`, or `stage1_to_stage2_packager.py` when a target is re-run or demoted.
   - Check partial failure mid-DataLink or mid-`ProcessPoolExecutor` (e.g., 30-minute stage timeout in `run_dr4_blitz.py`—is partial progress lost if `wave1` times out?).
2. **Live Gaia DR4 Payload, Schema & Type Edge Cases:**
   - What if ESA DataLink returns string IDs (`"Gaia DR4 123456789"`) instead of `int64`, or scalar vs. array columns, or a ZIP with multiple XMLs where one star is missing, or `gaiasupdate` chokes on null/masked arrays?
   - What if `gaia_exoplanet_candidates` uses different column names (`source_id`, `period`, `orbital_period`) or `dr3_neighbourhood` uses `dr3_source_id`/`dr4_source_id` vs. `source_id`/`original_ext_source_id`?
   - Any `itertuples()`, `NaN`, `Int64` nullable pandas dtype, or empty-DataFrame crashes when any branch returns 0 rows.
   - Mirror inconsistency if `esa_esac` goes live first and `gaia_aip` / `ari_heidelberg` come online 10 minutes later (especially with `--reuse-catalog`).
3. **Publishing, Reproducibility & Privacy Safety:**
   - Check tweet character lengths **after** replacing `[LINK]` (6 chars) with a real 23-char `t.co` URL (tweets must stay `<= 255` chars with `[LINK]` placeholder).
   - Check offline `replay.py` inside `reproducibility_bundle.zip` for any edge case that could break cold-start verification (e.g., multi-companion bundles, missing metadata, period bounds).
   - Verify no personal info/credentials can leak into git or release bundles.

## Required Output Format
Save your full audit report to:
`/home/seth/Astronomy/gaia-dr4-blitz/review/2026-12-01-prelaunch-audit/ASTRA_AUDIT_REPORT.md`

Structure findings strictly by severity with exact `file:line` citations, trigger scenario, and minimal concrete fix:
- **P0 — Launch-Blocker / Data-Corrupting (Fix tonight before bed):** Bugs that can crash Pass 1/Pass 2, waste DataLink slots, corrupt state, or produce false claims.
- **P1 — Important Hardening (Fix tonight if quick, <10 min each):** Edge-case guards worth adding before launch.
- **P2 — Defer Until After Pass 1:** Nice-to-haves or refactors we should NOT touch tonight.

Do NOT modify any code files during the audit—report findings only so we can review and apply P0/P1 fixes cleanly and re-run `scripts/verify_p0_gates.py`.
