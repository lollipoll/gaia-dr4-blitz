# Gaia DR4 Launch-Day Runbook (Low-Token Agent Protocol)

**Target Launch:** Wednesday, December 2, 2026 — **12:00 CET / 05:00 AM CST**

Follow this protocol so the agent can run the entire blitz with minimal token burn.

---

## Golden Rules for Wednesday's Agent
1. **Fire the conveyor belt in ONE command** — never step through individual wave scripts turn-by-turn unless debugging a specific failure.
2. **Read ONLY `logs/BLITZ_STATUS_BRIEF.md` first** (~50 lines). Do **not** read raw `logs/run_*.log` files or full `wave*_results_*.json` files unless a stage is marked `FAILED` or a target made `TIER_1_*`.
3. **Fix schema surprises in ONE JSON file** — if `probe` halts with a schema mismatch, read `logs/schema_diff.md`, update `data/wave1/dr4_schema_map.json`, and re-run with `--resume`.
4. **Inspect Contact Sheets, NOT individual PNGs** — open `logs/tier1_contact_sheet_*.png` (4 finalists per image: orbit plot + 60" sky cutout + stats card). Only open an individual full-res PNG if a finalist looks suspicious.
5. **Split Phase A (Sweeps) and Phase B (Deep Vetting/Polishing) with `/compact` or a fresh chat** — once the sweeps finish, the next phase only needs `logs/BLITZ_STATUS_BRIEF.md` to pick up cleanly with minimal context.

---

## Launch-Morning Execution Sequence

### Phase A: Launch & Automated Conveyor Belt (1–3 turns)
1. **Run the full orchestrator:**
   ```bash
   ./.venv/bin/python scripts/run_dr4_blitz.py --mode live
   ```
   *(If full-sky async TAP queues are congested at 05:00 AM CST, run fast Priority Sniper Strikes first:)*
   ```bash
   ./.venv/bin/python scripts/run_dr4_blitz.py --mode live --sniper-only
   ```
2. **When it finishes, read `logs/BLITZ_STATUS_BRIEF.md`** (and `logs/schema_diff.md` ONLY if `probe` halted).
3. If `probe` flagged a renamed DR4 table/column, patch `data/wave1/dr4_schema_map.json` and resume:
   ```bash
   ./.venv/bin/python scripts/run_dr4_blitz.py --mode live --resume
   ```

### Phase B: Tier-1 Visual Audit, Unblinding & Release Polish
*(Recommend `/compact` or a fresh chat here if Phase A involved multiple retries.)*
1. Open `logs/tier1_contact_sheet_*.png` via `read_file` to audit orbit residuals + 60" sky cutouts for all Tier-1 finalists in 1–2 image reads.
2. Verify Day-1 arXiv / *A&A* DR4 Special Issue novelty for each Tier-1 survivor.
3. Check Wave 3's Newtonian null control (`gamma_g ~ 1.00`) in `logs/BLITZ_STATUS_BRIEF.md`; if clean, unblind Wave 3:
   ```bash
   ./.venv/bin/python scripts/wave3_dr4_gravity_test.py --schema gaiadr4 --d-max-pc 180 --unblind
   ```
4. For any Tier-1 survivor needing extra proof (e.g., joint archival RV refit or blend check), write a focused audit script; otherwise your `outreach/<RELEASE_ID>/` kits (`paper.pdf`, `reproducibility_bundle.zip`, `social_hero_card.png`, `tweet_*.txt`) are already compiled and ready for Stage 3 human review/upload!
