# Goal: Wave 2 Pre-Launch Full-Width Euclid DR1-Foundation Hidden Milky Way Satellite Galaxy Sweep

## Mission
Execute the complete, resumable, full-width pre-launch sweep of **Euclid DR1-Foundation** across all remaining high-Galactic-latitude VIS tiles (`|b| >= 30 deg`, 9,667 total tiles; 100 already checkpointed) to build a **Skeptic-vetted, visually inspected shortlist of candidate uncatalogued Milky Way ultra-faint dwarf galaxies (and faint halo star clusters)** ready for instant **Gaia DR4** faint-star proper-motion confirmation on **December 2, 2026**.

Read `/home/seth/Astronomy/gaia-dr4-blitz/AGENTS.md` and `/home/seth/Astronomy/gaia-dr4-blitz/BLITZ_PLAN.md` first for all workspace guardrails, disk/RAM caps (50 GB disk cap, <=2 GB RAM & <=4 threads per worker), and verified archive endpoints.

---

## Pre-Verified Assets Already on Disk
- **Python Environment:** `/home/seth/Astronomy/gaia-dr4-blitz/.venv/bin/python`
- **Euclid DR1 VIS Tile Map:** `/home/seth/Astronomy/gaia-dr4-blitz/data/wave2/euclid_dr1_vis_tiles.parquet` (9,667 unique tiles with `|b| >= 30 deg`)
- **Known Clusters/Galaxies Blocklist:** `/home/seth/Astronomy/gaia-dr4-blitz/data/wave2/known_clusters_and_local_galaxies.parquet`
- **Resumable Sweep Engine (already includes 4-quadrant survey-edge guard):** `/home/seth/Astronomy/gaia-dr4-blitz/scripts/wave2_euclid_full_sweep.py`
- **Checkpoint Log:** `/home/seth/Astronomy/gaia-dr4-blitz/data/wave2/euclid_tile_scan_checkpoint.jsonl`
- **Novel Hits Output:** `/home/seth/Astronomy/gaia-dr4-blitz/data/wave2/euclid_novel_overdensities.jsonl`
- **Visual Skeptic & Cutout Inspector:** `/home/seth/Astronomy/gaia-dr4-blitz/scripts/wave2_euclid_cutout.py`
- **Verified Positive Controls:** Reticulum II (`+23.7σ` star excess, `-4.6σ` galaxy veto, PASS) & Horologium I (`+12.9σ`, PASS) in `/home/seth/Astronomy/gaia-dr4-blitz/logs/wave2_positive_control_gate.json`.

---

## Execution Plan (Phased & Checkpointed)

### Phase 1: Full-Width Resumable Euclid DR1 Sweep (~9,567 Remaining Tiles)
1. Run `wave2_euclid_full_sweep.py` in clean resumable batches (e.g., `--max-tiles 1500 --workers 4 --min-gal-b 30 --sigma-thresh 6.0` per batch, repeating until all 9,667 high-latitude tiles are covered).
   - *Expected runtime:* ~1.2 tiles/sec (~20 min per 1,500-tile batch; ~2.2 hours total).
   - *Resilience:* If any transient Euclid TAP errors occur (`status == "error"` in checkpoint), retry failed tiles at the end of the sweep (checkpoint only skips `status == "ok"`).
   - Monitor disk usage periodically to stay comfortably below the 50 GB cap (expected data usage <1 GB).

### Phase 2: Spatial De-Duplication & Known-Object Deep Scrub
1. Load all hits from `data/wave2/euclid_novel_overdensities.jsonl` and cluster/deduplicate adjacent hits within `5 arcmin` (keeping the highest-significance peak per sky region).
2. Cross-match every unique peak against:
   - **CfA SIMBAD** (`10'` cone — all object types, not just clusters!)
   - **IPAC NED** (`8'` cone — catches known ultra-faint dwarfs, globular clusters, foreground galaxies, and Abell/ACT/SPT/eROSITA galaxy clusters!)
   - **Published Milky Way dwarf galaxy & halo star cluster catalogs** (including recent 2023–2026 UNIONS/DELVE/DES/HSC/Euclid discoveries via literature/web search for top survivors!).
   - *Do not claim any known dwarf galaxy, globular cluster, open cluster, background galaxy, or galaxy cluster as novel.*

### Phase 3: Independent Visual & Multi-Wavelength Skeptic Audit (Every Unmatched Peak)
For every deduplicated peak surviving Phase 2 (especially those with `li_ma_sigma >= 6.5` and `excess_stars >= 35`):
1. Run `wave2_euclid_cutout.py --label <CAND_ID> --ra <RA> --dec <DEC>` to produce the 4-panel visual Skeptic card:
   - Euclid halo star map (`point_like_prob > 0.85`) vs. extended galaxy map (`point_like_prob < 0.2`) — **must pass galaxy-cluster veto** (`star_li_ma_sigma > 5.5` AND `star_li_ma_sigma > galaxy_li_ma_sigma + 3.0`).
   - Euclid `VIS` vs `VIS - H` Color-Magnitude Diagram — check for a coherent old metal-poor stellar sequence (RGB/MSTO/HB) rather than random color scatter or saturated bright-star artifacts.
   - Preliminary Gaia DR3 proper-motion VPD (checking if bright RGB/HB members already cluster in PM space — noting which ones await deeper Gaia DR4 proper motions on Dec 2!).
   - Legacy Survey DR10 optical sky cutout (`6' x 6'`).
2. **MANDATORY Visual Inspection:** Open EVERY surviving candidate's `*_skeptic_audit.png` using `read_file` and inspect all 4 panels with your own eyes! Reject any subtle footprint edge, diffraction spike / bright star halo, satellite trail, shredded foreground spiral galaxy, or faint background galaxy cluster.
3. For top Tier-1 survivors, also verify **star-vs-galaxy separation** across stricter Euclid cuts (`point_like_prob > 0.90`, `det_quality_flag == 0`) and estimate approximate **half-light radius $r_h$**, **ellipticity**, **approximate distance modulus** from the Euclid VIS–H CMD, and **absolute magnitude $M_V$**.

### Phase 4: Final Deliverables & Gaia DR4 Readiness Handoff
1. Write a clean, honest, reproducible report at `/home/seth/Astronomy/gaia-dr4-blitz/WAVE2_EUCLID_PRESCAN_DOSSIER.md` containing:
   - Full sweep denominator (exact tiles scanned, sky area covered in deg², error rate, total raw hits, rejection ledger by failure mode).
   - Recovered known dwarfs/clusters inside the swept tiles (additional real-time positive controls!).
   - Ranked **Tier 1** (strong novel ultra-faint dwarf / halo cluster candidates passing visual + galaxy-cluster + CMD + literature vetoes) and **Tier 2** (notable runners-up) tables with exact coordinates, Li-Ma significance, and clickable paths to each diagnostic PNG.
2. Save the clean top-candidate coordinate list to `/home/seth/Astronomy/gaia-dr4-blitz/data/wave2/wave2_dr4_day1_followup_targets.parquet` so that on **December 2, 2026**, we can immediately pull **Gaia DR4** proper motions for every candidate in under 60 seconds!
3. Never make any external submissions, uploads, emails, or social posts—strictly local research and report generation.
