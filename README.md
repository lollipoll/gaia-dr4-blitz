# Gaia DR4 Multi-Wave Discovery Blitz

Three-wave observational astrophysics blitz for **ESA Gaia Data Release 4 (DR4)** (**Dec 2, 2026 — 12:00 CET / 05:00 AM CST**):
1. **Wave 1:** Nearby Exoplanets (`DR4 × TESS/RV`) + Dormant / Mass-Gap Black Holes (`DR4 × RV + SED Skeptic`).
2. **Wave 2:** Hidden Milky Way Satellite Galaxy & Dark-Matter Star Stream Gaps + Dual Quasars (`Euclid DR1-Foundation × Gaia DR4`).
3. **Wave 3:** Triple-Purged Wide-Binary Gravity Test (`Newton/GR vs. MOND`).

See [AGENTS.md](AGENTS.md) for guardrails (50 GB disk cap, 2 GB RAM/worker), [BLITZ_PLAN.md](BLITZ_PLAN.md) for the full operational plan, and [LAUNCH_DAY_RUNBOOK.md](LAUNCH_DAY_RUNBOOK.md) for the low-token Dec 2 agent protocol.

## Master Orchestrator (Recommended One-Line Commands)
- End-to-end dry run (Wave 1 pre-release + contact sheet + packager + `logs/BLITZ_STATUS_BRIEF.md`):
  `./.venv/bin/python scripts/run_dr4_blitz.py --mode dry-run`
- Launch-morning full live blitz (probe -> Day-1 blocklist -> Sniper VIPs + Waves 1/3/4/5 -> contact sheets -> release kits):
  `./.venv/bin/python scripts/run_dr4_blitz.py --mode live`
- Resume after fixing a DR4 schema override in `data/wave1/dr4_schema_map.json`:
  `./.venv/bin/python scripts/run_dr4_blitz.py --mode live --resume`
- Build Tier-1 visual audit contact sheets directly (4 candidates per PNG):
  `./.venv/bin/python scripts/build_tier1_contact_sheet.py`

## Quick Commands (Single-Line)
- Run archive mirror & external endpoint preflight:
  `./.venv/bin/python scripts/preflight_check.py`
- Run Wave 1 positive-control gate (ESA DR4 Pre-Release: Gaia BH3, Gaia-4b, HD 114762, single-star control):
  `./.venv/bin/python scripts/wave1_positive_control_gate.py`
- Verify Wave 1 Skeptic harness & joint astrometry+RV fitter:
  `./.venv/bin/python scripts/verify_wave1_skeptic.py`
- Pre-fetch / refresh Wave 1 external caches (NASA Exoplanet Archive, TESS TOIs, Gaia DR3 baselines):
  `./.venv/bin/python scripts/prefetch_wave1_caches.py`
- Build Wave 1 sniper lists (TESS-RUWE VIPs + DR3 Acc x RV-Trend BH pool):
  `./.venv/bin/python scripts/build_wave1_sniper_lists.py`
- Refresh Day-1 arXiv Gaia DR4 novelty blocklist:
  `./.venv/bin/python scripts/fetch_day1_arxiv_blocklist.py`
- Probe which Gaia mirrors have `gaiadr4` live on launch morning:
  `./.venv/bin/python scripts/wave1_launch_sweep.py --mode probe`
- Run Wave 1 Full-Width Sweep dry-run (on ESA DR4 pre-release) or live on launch day:
  `./.venv/bin/python scripts/wave1_full_sweep.py --mode dry-run`
  `./.venv/bin/python scripts/wave1_full_sweep.py --mode live --max-datalink 40`
- Run Wave 2 Euclid DR1-Foundation positive-control gate (Reticulum II + Horologium I UFDs + lensed QSOs):
  `./.venv/bin/python scripts/wave2_positive_control_gate.py`
- Run Wave 2 resumable full-width Euclid DR1 high-latitude dwarf-galaxy sweep (can run BEFORE Dec 2!):
  `./.venv/bin/python scripts/wave2_euclid_full_sweep.py --max-tiles 500 --workers 4`
- Run visual cutout + galaxy-cluster Skeptic inspection on any Wave 2 candidate:
  `./.venv/bin/python scripts/wave2_euclid_cutout.py --label CAND_NAME --ra 53.925 --dec -54.049`
- Run Wave 3 Newtonian null-control & triple-purging calibration gate (Gaia DR3 <85 pc baseline):
  `./.venv/bin/python scripts/wave3_dr3_baseline_gate.py`
- Run Wave 3 blinded Gaia DR4 triple-purged wide-binary gravity test (add `--unblind` after null check passes):
  `./.venv/bin/python scripts/wave3_dr4_gravity_test.py --d-max-pc 180`
- Run Wave 4 astrometric microlensing positive-control gate (Rogue BH + Lone NS + Null on real DR4 scan law):
  `./.venv/bin/python scripts/wave4_positive_control_gate.py`
- Pre-fetch Wave 4 microlensing hit-lists (DR3 `vari_microlensing` + Gaia Science Alerts 2014–2020):
  `./.venv/bin/python scripts/prefetch_wave4_microlensing_targets.py`
- Run Wave 4 live Gaia DR4 astrometric microlensing mass sweep (Dec 2+):
  `./.venv/bin/python scripts/wave4_launch_sweep.py --min-te 40 --max-targets 60`
- Run Wave 1A RV Exoplanet True-Mass & Hidden-Star Impostor screener:
  `./.venv/bin/python scripts/wave1_rv_impostor_screener.py`
- Run 6D Kinematics Positive-Control Gate (Gliese 710 Oort-Cloud + S5-HVS1 Sgr A* traceback):
  `./.venv/bin/python scripts/wave5_positive_control_gate.py`
- Run live Gaia DR4 6D Oort-Cloud Encounter & Hypervelocity Star Blitz (Dec 2+):
  `./.venv/bin/python scripts/wave5_kinematics_launch.py --schema gaiadr4`
- Compile a complete aiXiv/Zenodo PDF + reproducibility zip + 16:9 Twitter release kit from a JSON spec:
  `./.venv/bin/python scripts/publish_release_kit.py --spec path/to/release_spec.json`
- Auto-package all verified Tier-1 Wave 1 candidates into ready-to-upload batch papers + Twitter threads:
  `./.venv/bin/python scripts/stage1_to_stage2_packager.py --models "Gemini 4 Neon and Astra 6.2"`
- Dry-run or execute Stage 3 Zenodo draft / aiXiv upload (human-run only, requires `ZENODO_TOKEN` / `AIXIV_TOKEN`):
  `./.venv/bin/python scripts/stage3_upload_helper.py --release-dir outreach/<RELEASE_ID> --target zenodo`
