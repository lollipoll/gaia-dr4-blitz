# Gaia DR4 Multi-Wave Discovery Blitz (`gaia-dr4-blitz`)

## Mission
Execute a disciplined, three-wave scientific discovery campaign exploiting **ESA Gaia Data Release 4 (DR4)** (scheduled launch: **2026-12-02 12:00 CET / 11:00 UTC / 05:00 CST**; ~400 TB, 66-month baseline, ~2.8B processed sources, epoch astrometry/photometry/spectra) combined with live external archives (**Euclid DR1-Foundation**, **TESS/MAST**, **NASA Exoplanet Archive**, **APOGEE/LAMOST/GALAH/DESI**, **IRSA NEOWISE/AllWISE/ZTF**, **NOIRLab Legacy Survey DR10**, **Pan-STARRS**, **SIMBAD/NED**).

### Three-Wave Execution Order
1. **Wave 1 — Time-Sensitive Discovery Blitz (Unified Epoch-Astrometry + RV + SED Engine):**
   - **Prong 1A (Nearby Exoplanets):** Discover new cold-Jupiter / outer-giant companions (or nail down true 3D masses/inclinations) around nearby stars & known TESS/RV hosts by jointly modeling Gaia DR4 epoch astrometry + archival RVs.
   - **Prong 1B (Dormant & Mass-Gap Black Holes / Compact Remnants):** Hunt non-accreting black holes (especially $2\text{–}5\,M_\odot$ mass-gap remnants, nearby BHs $<500\text{ pc}$, and long-period/eccentric orbits missed by DPAC's single-pipeline Keplerian cuts) using DR4 `nss_*` + `nss_nonlinear` + epoch astrometry + archival spectroscopic RVs + multi-band SED companion vetting.
2. **Wave 2 — Euclid DR1-Foundation × Gaia DR4 Discovery Wave:**
   - **Prong 2A (Hidden Milky Way Satellite Dwarf Galaxy & Dark-Matter Star Stream Gaps):** Combine DR4 faint-star proper motions with deep Euclid DR1-Foundation & Legacy Survey DR10 / Pan-STARRS photometry to uncover uncatalogued ultra-faint Milky Way satellites or dark-matter subhalo perturbations in tidal streams.
   - **Prong 2B (Side-Sweep — Dual / Binary Supermassive Black Holes):** Cross-match Gaia DR4 epoch-astrometry quasar jitter ("varstrometry") against Euclid DR1 high-resolution VIS imaging.
3. **Wave 3 — Fundamental Physics & Math of Dark Matter / Gravity:**
   - **Triple-Purged Wide-Binary Gravity Test (Newton/GR vs. MOND):** Exploit DR4's `nss_*` tables, epoch astrometry, RVs, and multi-band SEDs to purge hidden hierarchical triples from wide-binary catalogs and test low-acceleration gravity ($a < a_0 \approx 1.2 \times 10^{-10}\text{ m s}^{-2}$) with blind null controls at high acceleration.
4. **Wave 4 — Isolated Dark Compact Objects (Astrometric Microlensing):**
   - **Rogue Black Holes, Neutron Stars & Free-Floating Planets:** Cross-match Gaia DR4 epoch astrometry + epoch photometry against Gaia Photometric Science Alerts / OGLE microlensing events to directly measure Einstein radii $\theta_E$ and weigh completely invisible, isolated dark lenses.

---

## Guardrails & Resource Caps
- **Workspace:** Write all code, data, figures, and reports strictly inside `/home/seth/Astronomy/gaia-dr4-blitz/`.
- **Strict Disk Cap:** **≤ 50 GB total** across the entire project (real host free disk is ~60 GB; do NOT trust WSL2's virtual `df` ceiling). Always push filtering server-side via ADQL (`WHERE ...`) and store compact Parquet/CSV/JSON tables plus targeted epoch cutouts only.
- **Compute Cap:** Keep individual Python workers under **2 GB RAM** and **≤ 4 CPU threads** (system total: 10 GB RAM, 12 CPU threads, no GPU in WSL). Set `MPLCONFIGDIR=/home/seth/Astronomy/gaia-dr4-blitz/logs/mplconfig`.
- **Rust Escalation Rule:** Use Python (`astropy`, `astroquery`, `pyvo`, `scipy`, `numpy`, `gaiasupdate`, `gaiaxpy`) by default. Introduce a focused Rust CLI worker crate *only* if a local inner loop (e.g., >50k epoch-astrometry orbit fits or MCMC grids) proves CPU- or RAM-bound in benchmarks.
- **Network Safety & Rate Limits:**
  - Respect ESA Gaia Archive limits (**≤ 5 concurrent running jobs, ≤ 50 queued jobs**; use polite sequential/bounded-concurrency queries with explicit `timeout=30–90` and exponential backoff).
  - Use mirror failover across Partner Data Centres so Day-1 traffic does not stall progress.
  - Cache every downloaded catalog/time-series locally before analysis.
- **Provenance:** Append every downloaded file or remote query artifact to `data/provenance.jsonl` (UTC timestamp, endpoint, query summary, byte size, SHA256).
- **External Actions:** Strictly local research only. Never create accounts, submit papers, send emails, or upload data externally.
- **Publication & Social Release Kit:** When any finding clears all Tier-1 self-contained proof gates, compile a release bundle via `scripts/publish_release_kit.py` (produces `paper.pdf`, `paper.tex`, `reproducibility_bundle.zip`, `social_hero_card.png`, and individual `tweet_*.txt` files) following the plain-English voice rules in `publishing/TWITTER_AND_RELEASE_GUIDELINES.md`.

---

## Scientific Discipline & Self-Contained Proof Mandate
- **CORE MANDATE — Self-Contained, Publication-Ready Proof Without External Review:** The goal of every wave is **definitive, airtight results that can be proven 100% from public archival data alone** (Gaia DR4 + Euclid DR1 + TESS/Kepler + archival RVs/HST/Pan-STARRS/Legacy Survey/NEOWISE/ZTF) so we are genuinely confident releasing findings publicly without waiting on private astronomer review or new telescope time.
  - **Sideline ambiguous / follow-up-dependent claims:** If a candidate cannot be conclusively proven from public data alone (e.g., an astrometry-only wobble where a hierarchical triple or blend cannot be ruled out without new Keck/VLT spectra), **demote it to `SIDELINED_NEEDS_FOLLOWUP`** and prioritize findings with airtight, self-contained proof.
  - **Every release-ready claim MUST pass:** (1) Positive-control + null-control gate, (2) Day-1 arXiv / A&A / SIMBAD / NED / Exoplanet Archive novelty scrub, (3) Adversarial Skeptic falsification audit, (4) Visual inspection of every diagnostic plot & sky image cutout (`read_file`), and (5) Cold-start reproducibility from cached raw files.
- **Positive-Control Gate First:** Before blind DR4 discovery sweeps, every wave must recover known benchmark objects from real/pre-release data:
  - *Wave 1:* Recover **Gaia BH3** (from ESA's official DR4 pre-release epoch astrometry) and known astrometric exoplanets/binaries (e.g., $\beta$ Pic / HD 114762 / known DR3 NSS benchmarks).
  - *Wave 2:* Recover a known ultra-faint Milky Way dwarf galaxy (e.g., Tucana II / Reticulum II / Boötes I) and a known dual quasar in Euclid DR1 / Legacy Survey.
  - *Wave 3:* Pass the **high-acceleration Newtonian null control** ($s \lesssim 500\text{ AU}$) and reproduce the known hidden-triple contamination curve before unblinding the $s > 2{,}000\text{ AU}$ MOND regime.
- **Day-1 Novelty De-duplication:** On Dec 2 release day, immediately ingest the titles/source IDs from the *A&A* Gaia DR4 Special Issue and arXiv Day-1 drop so we filter out already-announced discoveries and target genuine whitespace.
- **Independent Discovery vs. Skepticism:** Every candidate surviving discovery triage must face an adversarial **Skeptic** audit:
  - *Wave 1 Skeptic:* UV-to-mid-IR SED fitting (ruling out main-sequence companions and hierarchical inner triples), Pan-STARRS/Euclid/2MASS blend & crowding checks, leave-one-out transit jackknife & scan-angle alias checks, literature/SIMBAD/Exoplanet Archive novelty checks.
  - *Wave 2 Skeptic:* Background galaxy-cluster contamination check, Euclid/DECam PSF star-galaxy separation, isochrone & CMD significance Monte Carlo, known-object catalog checks (SIMBAD/NED/McConnachie dwarf catalog/Galstreams).
  - *Wave 3 Skeptic:* Selection-function forward modeling, RUWE/NSS/RV/CMD triple-contamination sensitivity curves, chance-alignment background subtraction, and metallicity/mass-luminosity systematics.
- **Honest Tiering:**
  - **Tier 1:** High-confidence novel discovery / clean empirical constraint passing all Skeptic gates and cold-start replay.
  - **Tier 2:** Strong astrophysical runner-up (e.g., neutron star / white dwarf binary, brown dwarf companion, rare hierarchical triple, candidate star cluster) worth reporting accurately—never oversell.
  - **Rejected:** Log full denominator and explicit falsification reason in `review/`.

---

## Archive Endpoints & Mirror Roster
### Gaia DR4 Mirrors (TAP / DataLink)
1. **ESA ESAC (Primary — opens Dec 2, 12:00 CET):** `https://gea.esac.esa.int/tap-server/tap` *(DataLink v3.15+ names: `DATAMODEL_GAIA`, `DATAMODEL_STANDARD`)*
2. **Gaia@AIP Potsdam (Fastest Partner Mirror for `gaia_source` — <1s indexed queries, supports Parquet):** `https://gaia.aip.de/tap`
3. **ARI Heidelberg (Fast Partner Mirror for `nss_*` & cone searches — <1s):** `https://gaia.ari.uni-heidelberg.de/tap`
4. **CDS Strasbourg / VizieR:** `https://tapvizier.cds.unistra.fr/TAPVizieR/tap`
5. **Flatiron / ASDC:** Backup mirrors as published at launch.

### External Cross-Match Archives (Pre-Verified Live)
- **Euclid DR1-Foundation TAP:** `https://eas.esac.esa.int/tap-server/tap/sync` (`dr1.mer_catalogue_wide_survey`, `dr1.mer_catalogue_deep_survey`, `dr1.mer_cutouts_wide_mode`)
- **NASA Exoplanet Archive TAP:** `https://exoplanetarchive.ipac.caltech.edu/TAP/sync` (`pscomppars`, `ps`, `toi`)
- **MAST (TESS, HST, JWST, Pan-STARRS):** `https://mast.stsci.edu/api/v0/invoke`, `https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv`
- **IRSA (NEOWISE, AllWISE, 2MASS, ZTF):** `https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query`, `https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves`
- **NOIRLab Data Lab (Legacy Survey DR10, DESI, APOGEE, GALAH):** `https://datalab.noirlab.edu/tap/sync`
- **SIMBAD (CfA Mirror):** `https://simbad.cfa.harvard.edu/simbad/sim-tap/sync`
- **NED:** `https://ned.ipac.caltech.edu/cgi-bin/objsearch`
