# Gaia DR4 Launch-Morning Autonomous Session Kickoff (Dec 2, 2026 — 05:00 AM CST)

Please read `/home/seth/Astronomy/gaia-dr4-blitz/AGENTS.md`, `/home/seth/Astronomy/gaia-dr4-blitz/LAUNCH_DAY_RUNBOOK.md`, and `/home/seth/Astronomy/gaia-dr4-blitz/review/2026-11-29-planet-readiness/ROLLING_RELEASE.md` to load our guardrails and Planets-First strategy.

We are setting up **this fresh session** to wake up automatically at **05:00:00 AM CST (11:00 UTC / 12:00 CET) on Wednesday, December 2, 2026** so I can sleep until ~5:20–5:30 AM while you execute Pass 1, fix any launch-day surprises, launch Pass 2, and prepare a morning triage brief.

## Step 1: Tonight's 10-Second Pre-Flight Verification (Run Now!)
1. Run this exact command (with network access outside the sandbox if needed) so I can confirm `"Always allow"` is active on the `/home/seth/Astronomy/gaia-dr4-blitz/.venv/bin/python` command prefix:
   `/home/seth/Astronomy/gaia-dr4-blitz/.venv/bin/python /home/seth/Astronomy/gaia-dr4-blitz/scripts/wave1_launch_sweep.py --mode probe`
   *(Expected tonight: DR4 not live yet -> exits cleanly with `live_dr4_mirrors: []`. Always invoke Python directly as `/home/seth/Astronomy/gaia-dr4-blitz/.venv/bin/python <abs_script_path> ...` with NO `cd &&` wrappers so prefix auto-approval matches every 5:00 AM command!)*
2. Immediately after that test succeeds, arm a **single exact-timing wakeup schedule** using your `schedule` tool:
   - `CronExpression`: `"0 5 2 12 *"` (05:00:00 AM local CST on December 2)
   - `MaxIterations`: `1`
   - `ExactTiming`: `true`
   - `Prompt`: Include the exact autonomous 5:00 AM protocol below.
3. Confirm the schedule is active, then stop calling tools so this terminal stays awake waiting for 5:00 AM.

## Step 2: Autonomous 5:00 AM CST Launch Protocol (Execute When Woken by Schedule!)
When the 05:00:00 AM CST timer fires:
1. **Poll until `gaiadr4` goes live:**
   - Run `/home/seth/Astronomy/gaia-dr4-blitz/.venv/bin/python /home/seth/Astronomy/gaia-dr4-blitz/scripts/wave1_launch_sweep.py --mode probe`.
   - If `live_dr4_mirrors` is still empty, schedule a 45-second one-shot timer (never use shell `sleep`) and retry until at least one mirror (`gaia_aip`, `ari_heidelberg`, `esa_esac`, `cds_vizier`) responds with `gaiadr4` live.
2. **Execute Pass 1 (Planets-First, `--prong 1a`):**
   - Run `/home/seth/Astronomy/gaia-dr4-blitz/.venv/bin/python /home/seth/Astronomy/gaia-dr4-blitz/scripts/run_dr4_blitz.py --mode live`.
   - **Self-heal any launch surprises automatically:**
     - If `probe` halts on a schema/column mismatch, read `logs/schema_diff.md`, patch `data/wave1/dr4_schema_map.json`, and re-run with `--resume`.
     - If full-sky TAP queues are severely congested/timing out, fall back to `--sniper-only` first so we get fast VIP planet hits, then follow with the full `<100 pc` sweep once partner mirrors stabilize.
     - If any script hits an unexpected DR4 format/DataLink/pandas bug, inspect ONLY the failing `logs/run_<stage>.log`, apply a minimal clean fix, verify, and `--resume`.
3. **As soon as Pass 1 finishes (~5:10–5:18 AM CST):**
   - Read `logs/BLITZ_STATUS_BRIEF.md` (and note the frozen Pass 1 brief `logs/BLITZ_STATUS_BRIEF_<pass_id>.md`, Pass 1 manifest `data/wave1/wave1_live_results_<pass_id>.json`, live control check, and pass-scoped contact sheet paths `logs/tier1_contact_sheet_<pass_id>_*.png`).
   - **Immediately start Pass 2 in the background** (Pass 2 writes its own pass-scoped logs, manifest, brief, and contact sheet prefix so Pass 1 outputs remain untouched while you review them):
     `/home/seth/Astronomy/gaia-dr4-blitz/.venv/bin/python /home/seth/Astronomy/gaia-dr4-blitz/scripts/run_dr4_blitz.py --mode live --next-pass`
   - Visually inspect Pass 1's contact sheet PNG(s) listed in Section 5 of the Pass 1 brief via `read_file` for all Tier-1 planet finalists (plus any `TOI_MASS_CONFIRMATION_CANDIDATE` or `IMPOSTOR_DEMOTION_CANDIDATE` hits).
   - For the strongest visual survivors (plus any `TOI_MASS_CONFIRMATION_CANDIDATE` or `IMPOSTOR_DEMOTION_CANDIDATE` hits):
     - Run live web/arXiv/*A&A* DR4 Special Issue novelty checks on star aliases (`HD`, `HIP`, `GJ`, `TOI`, `TIC`, DR3/DR4 IDs).
     - Inspect `archival_rvs` in each survivor's `record.json` and check whether downloadable per-epoch public RVs exist (HARPS/DACE, HIRES/CLS, ExoFOP-TESS, VizieR) for immediate joint fitting with `scripts/joint_astro_rv_fitter.py`.
4. **Prepare a crisp Morning Briefing for when I arrive (~5:20–5:30 AM CST):**
   - Summarize: live mirror & canary status, Pass 1 funnel counts, Pass 2 live status, visual audit results, top **Proven Planet** vs. **Vetted Planet Candidate** vs. **Confirmation/Impostor** leads, and recommended next actions.
   - **Hard Safety Rule:** Strictly local research only—NEVER push to GitHub, upload to Zenodo/aiXiv, or post externally while I'm asleep! Wait for my review and sign-off in Phase B.
