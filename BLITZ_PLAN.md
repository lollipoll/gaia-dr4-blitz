# Gaia DR4 Multi-Wave Blitz — Master Plan

**Target Release:** Gaia DR4 — **Wednesday, December 2, 2026 at 12:00 CET (05:00 AM CST)**  
**Workspace:** `/home/seth/Astronomy/gaia-dr4-blitz/`  
**Hard Caps:** ≤ 50 GB disk | ≤ 2 GB RAM/worker | ≤ 4 CPU threads/worker | Python default (Rust only if hot loop demands it)

---

## Pre-Launch Phase (Nov 27 – Dec 1)
- [ ] **Environment & DR4 Toolchain:** Dedicated `.venv` with `astropy`, `astroquery`, `pyvo`, `scipy`, `numpy`, `pandas`, `matplotlib`, `pyarrow`, `gaiasupdate` (`esa/gaia-supdate`), and `gaiaxpy`.
- [ ] **ESA DR4 Pre-Release Ingestion:** Fetch ESA's official 12-source DR4 epoch astrometry dataset (including **Gaia BH3**), `esa/gaia-bhthree` (`gaia-dr4-prerelease` branch), and DR4 tutorial notebooks.
- [ ] **Wave 1 Positive-Control Gate (BH3):** Fit raw DR4-format epoch astrometry for **Gaia BH3** and independently recover its period, eccentricity, inclination, and dark-companion mass before release day.
- [ ] **Endpoint & Mirror Preflight:** Smoke-test ARI Heidelberg, Gaia@AIP, Euclid DR1, NASA Exoplanet Archive, NOIRLab Data Lab (APOGEE/DESI/Legacy Survey), MAST, IRSA, and CfA SIMBAD.
- [ ] **Pre-Fetch External Wave 1 Caches:**
  - NASA Exoplanet Archive (`pscomppars` + TESS TOIs within 100 pc) with Gaia DR3 `source_id` mappings.
  - High-value spectroscopic RV baselines (APOGEE DR17 / GALAH / DESI / LAMOST stars with multi-epoch RV scatter or nearby bright stars).
  - Gaia DR3 high-RUWE / acceleration baseline sample (via ARI TAP) for instant **DR3 → DR4** diffing.
- [ ] **Pre-Build Wave 1 Skeptic Harness:** Automated UV–optical–IR SED companion checker, Pan-STARRS cutout blend checker, leave-one-out transit jackknife, and Day-1 arXiv/A&A novelty scraper.

---

## Wave 1: Nearby Exoplanets + Dormant / Mass-Gap Black Holes
*(Shared Epoch-Astrometry + Archival RV + SED-Skeptic Engine)*
1. **T+0h (Launch Morning):** Verify active DR4 mirrors, check final table/column names (`gaiadr4.gaia_source`, `nss_*`, DataLink epoch astrometry), and pull Day-1 A&A/arXiv source list for novelty filtering.
2. **Prong 1A (Nearby Exoplanets):**
   - Query DR4 `nss_*` + `nss_nonlinear` + high-significance epoch astrometry residuals for nearby stars ($d < 50\text{–}100\text{ pc}$) cross-matched against our pre-cached **TESS + RV planet hosts** and quiet nearby dwarfs.
   - Jointly fit DR4 epoch astrometry + public RV/transit constraints to identify unannounced outer giant companions or break $\sin i$ degeneracies.
3. **Prong 1B (Dormant / Mass-Gap Black Holes & Neutron Stars):**
   - Mine DR4 `nss_two_body_orbit` (filtering out Day-1 papers), **`nss_nonlinear` accelerations**, and **RV-variable stars** for large dark-companion mass functions ($M_2 \gtrsim 1.4\,M_\odot$, spotlighting $2\text{–}5\,M_\odot$ mass-gap objects and nearby BHs).
   - Pull raw DataLink epoch astrometry for top candidates and refit jointly with public RVs.
4. **Skeptic Gate & Deliverables:** Run SED luminous-companion falsification, blend imaging audit, transit jackknife, and cold-start replay → produce `WAVE1_DOSSIER.md` + follow-up target briefs.

---

## Wave 2: Hidden Milky Way Galaxy + Dark-Matter Stream Gaps (+ Dual Quasars)
*(Euclid DR1-Foundation × Gaia DR4 Discovery Wave)*
1. **Positive-Control Gate:** Recover a known ultra-faint dwarf satellite and known dual quasar using Euclid DR1 + Gaia DR4.
2. **Prong 2A (Ultra-Faint Dwarf Galaxies & Stream Gaps):**
   - Run matched-filter overdensity searches across the **Euclid DR1-Foundation** (~1,900 deg²) footprint and Legacy Survey DR10 high-latitude sky, combining deep Euclid/DECam color-magnitude filtering with Gaia DR4 faint-star proper motions to isolate co-moving bound stellar systems and stream density discontinuities.
3. **Prong 2B (Dual Supermassive Black Holes):**
   - Flag DR4 quasars with significant epoch-astrometry centroid jitter ("varstrometry") inside Euclid DR1's footprint and inspect Euclid VIS high-resolution cutouts (~0.16" PSF) for resolved sub-arcsecond dual cores.
4. **Skeptic Gate & Deliverables:** Background galaxy-cluster & star-galaxy separation vetting → `WAVE2_DOSSIER.md`.

---

## Wave 3: Math of Dark Matter & Gravity (Triple-Purged Wide-Binary Test)
*(Newton/GR vs. MOND Empirical Constraint)*
1. **Catalog Construction:** Build a clean volume-limited ($d < 200\text{ pc}$) wide-binary catalog from Gaia DR4 ($100\text{ AU} < s < 30{,}000\text{ AU}$) with precision 3D separation/velocity cuts.
2. **DR4 Triple-Purging (The Breakthrough Step):** Systematically remove hidden inner binaries/triples using DR4 `nss_*`, `nss_nonlinear`, epoch-astrometry excess noise, RVS RV scatter, and BP/RP + 2MASS/WISE CMD excess.
3. **Blinded Null-Control Validation:** Validate pipeline on the high-acceleration Newtonian regime ($s < 500\text{ AU}$) with full Monte Carlo projection/eccentricity forward modeling before unblinding $s > 2{,}000\text{ AU}$.
4. **Deliverables:** Publication-grade statistical analysis, systematic error budget, and reproducible notebooks → `WAVE3_DOSSIER.md`.

---

## Wave 4: Isolated "Rogue" Black Holes & Free-Floating Planets (Astrometric Microlensing)
*(Gaia DR4 Epoch Astrometry + Epoch Photometry × Gaia Science Alerts / OGLE)*
1. **Target List:** Pre-compile published microlensing alerts (2014–2020 DR4 baseline) from Gaia Photometric Science Alerts + OGLE/ZTF.
2. **Joint Astrometric + Photometric Lensing Fit:** Pull DataLink DR4 epoch astrometry + photometry to measure simultaneous magnification $A(t)$ and astrometric centroid shift $\delta\theta(t) \propto \theta_E$, directly solving for the mass of dark isolated lenses.
3. **Deliverables:** `WAVE4_DOSSIER.md`.
