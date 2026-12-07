# Point-by-Point Response to Wave 1B Audits (`RESPONSE_TO_AUDIT.md`)

- **Audits Addressed:**
  - Round 1: [review/2026-12-02-wave1b-publication-review/AUDIT.md](../../review/2026-12-02-wave1b-publication-review/AUDIT.md) (2 December 2026)
  - Round 2: [review/2026-12-02-wave1b-response-review/AUDIT.md](../../review/2026-12-02-wave1b-response-review/AUDIT.md) (2 December 2026)
  - Prior Clearance: [review/2026-12-02-wave1b-final-clearance/AUDIT.md](../../review/2026-12-02-wave1b-final-clearance/AUDIT.md) (2 December 2026)
  - Round 3 (Independent Adversarial Audit): [review/2026-12-02-wave1b-independent/AUDIT.md](../../review/2026-12-02-wave1b-independent/AUDIT.md) (2 December 2026)
- **Release Package:** `outreach/WAVE1B_COMPACT_REMNANTS_20261202/`
- **Disposition:** All five proposed remnant identifications (`3985781052856829440`, `3529448096281322368`, `1339962382546739072`, `3431656505612377856`, `2820326936759269760`) remain formally assigned **`SIDELINED_NEEDS_FOLLOWUP`**. The entire package (`paper.tex`, `paper.pdf`, `rnaas_draft.tex`, Figures 1–3, `social_hero_card.png`, `GITHUB_RELEASE_NOTES.md`, `meta_title.txt`, `meta_abstract.txt`, `meta_notes.txt`, `tweet_1.txt`–`tweet_5.txt`, `long_post.txt`, `WAVE1B_DISCOVERY_DOSSIER.md`, `publish_github_wave1b.sh`, and `reproducibility_bundle.zip`) has been rebuilt incorporating every finding from the independent adversarial audit.
- **Hold / Clearance File Status:** `HOLD_SIDELINED.md` remains untouched for Astra to update with the Round-3 digests upon clearance.

---

## Summary of Rebuilt Artifact Hashes (Round-3 Final Build)

| Artifact | SHA-256 | Size (bytes) |
|---|---|---:|
| `paper.pdf` (7 pages, 0 overfull boxes) | `336d4c5e8e891f8dde8516870b95235906ae942aff7c0623823c56276f5745f7` | 2,660,067 |
| `reproducibility_bundle.zip` (78 members) | `b78cb6ba2de3047c2dce06cd074e41dee69262a74557ddfd5aed7984823c8b10` | 9,734,818 |
| `main_figure.png` (Fig 1) | `fb62fbb7b2776866727461f1be0c914196f9209db9f3b0de55ab31e565325137` | 1,453,744 |
| `fig2_wd_sed_and_dilution.png` (Fig 2) | `c8ecd58ec72e6039707c52667a2afe46e7d052816bcc2d8fb7bb8fc50b973e17` | 546,494 |
| `fig3_adversarial_audit.png` (Fig 3) | `32bf155b492cb528eae4cd5d3ea78ba1b78be5d152c0229bd11065e3944c45da` | 551,224 |
| `social_hero_card.png` | `0e2eec10f9f70ebdc6687e23e4741b89ebb758b65653679a6ebdd10f77fe3369` | 616,697 |

---

## Round-3 Independent Adversarial Audit Ledger (`review/2026-12-02-wave1b-independent/AUDIT.md`)

### 1. Second Flagship Spectroscopic Epoch (SDSS-V DR20, Jan 3, 2025) & Joint Atmospheric Sensitivity
- **Fix implemented:**
  - Copied `sdssv_wd.fits`, `sdssv_pipelines.json`, `sdssv_boss.json`, `sdssv_corv.json`, `sdssv_snowwhite.json`, `valis_m.json`, `valis_k.json`, `sparcl_api_*.json`, and `esa_nss_orbits.csv` into `data/wave1b/external_checks/` and bundled all of them inside `reproducibility_bundle.zip` (now 78 members / 77 manifest-verified files).
  - Updated `scripts/wave1b_remediated_analysis.py`, §4.1, Figure 2(a,b), `WAVE1B_DISCOVERY_DOSSIER.md`, `rnaas_draft.tex`, `tweet_3.txt`, `long_post.txt`, and `replay.py` to distinguish the two observing nights, coadds, and pipeline reductions:
    - **Night 1 (2007-03-16, SDSS DR17, Plate 2593, MJD 54175, Fiber 120; coadd of 3 dual-channel exposures, 2,403 s, median S/N `7.61`):** Kleinman+13 (`DA`, $0.83\pm0.17\,M_\odot$), Kepler+19 (`DA`, $0.257\pm0.060\,M_\odot$, RV $-22\pm26\,$km\,s$^{-1}$), Crumpler+25 CORV RV $-10.74\pm42.03\,$km\,s$^{-1}$, automated DR17 `STAR/CV`.
    - **Night 2 (2025-01-03, SDSS-V DR20, exact Gaia `3985781052856829440`, `sdss_id=80722127`, BOSS field `101455`, MJD `60678`, 1 BOSS visit / 3 exposures, 2,700 s, median S/N `10.22`, automated `WDcooler`):** Both nights show H$\alpha$ absorption without emission. SDSS-V SnowWhite (`DA`, $p_{\rm DA}=0.773$, $p_{\rm CV}=0.006$, $5{,}896\pm87\,$K, $\log g=7.720\pm0.126 \to M_1=0.447\,M_\odot \to M_2=1.58\,M_\odot$) and CORV ($6{,}223\pm104\,$K, $\log g=8.197\pm0.248 \to M_1=0.717\,M_\odot \to M_2=1.85\,M_\odot$, $v_{\rm rad}=-12.35\pm27.31\,$km\,s$^{-1}$) fit the same 2025 photons (not independent evidence; SnowWhite photometric selection and missing 3D convection corrections disclosed).
    - **Two-epoch RV comparison (`6,503.18` d = `9.07` orbital cycles):** CORV(2025) − CORV(2007) $= -1.6\pm50.1\,$km\,s$^{-1}$; CORV(2025) − Kepler(2007) $= +9.6\pm37.7\,$km\,s$^{-1}$; nominal orbit prediction $|\Delta\mathrm{RV}| = 2.3\,$km\,s$^{-1}$ at these similar phases (without ephemeris propagation or ascending-node resolution), so both a constant velocity and the fitted orbit remain consistent.
    - **Joint orbit + 11-band SED sensitivity across spectroscopic priors (unrounded photometry):** $\Delta\chi^2 = +2.54$ (no prior; $+2.64$ rounded), $+0.92$ (SnowWhite $\log g$), $+0.48$ (CORV $\log g$), $+0.26$ (Kleinman $\log g$), $+4.48$ (SnowWhite diagonal $T_{\rm eff},\log g$), and $+0.37$ (CORV diagonal $T_{\rm eff},\log g$) — confirming the $1.30\,M_\odot$, $4{,}000\,$K DA alternative remains credible.
  - Disclosed in §4.2 that $6''$ SDSS-V (`valis`) and SPARCL queries return zero archival spectra for the M and K dwarfs.

### 2. Published 2025 Pre-DR4 Binarity Flag (`Crumpler et al. 2025`)
- **Fix implemented:**
  - Bundled `MWM_WD_eSDSS_DA_df.csv` in `data/wave1b/external_checks/` and `reproducibility_bundle.zip`, verified `binary_flag == 2` and `ruwe == 2.868345` inside `wave1b_remediated_analysis.py` and `replay.py`, credited Crumpler et al. (2025, `arXiv:2508.00818`, SDSS DR19 VAC `10008`, noting Gaia RUWE-only binarity flag with no orbital period or companion ID) in §1, §4.1, Abstract, Bibliography, `WAVE1B_DISCOVERY_DOSSIER.md`, and `long_post.txt`.

### 3. Mamajek (2022-04-16) Main-Sequence Flux Ratio Calibration & Flagship Extinction Consistency
- **Fix implemented:**
  - Replaced the hand-tabulated 15-point lookup table in `scripts/wave1b_remediated_analysis.py` with direct linear interpolation of the bundled Pecaut & Mamajek (2013) / Mamajek (2022-04-16) dwarf sequence (`mamajek.txt`).
  - Removed the inconsistent flagship GSP-Phot extinction (`A_G = 0.458 mag`, from an unphysical $\log g = 1.11$ fit) in favor of $A_G = 0$ (consistent with the joint WD fit), while reporting sensitivity across Crumpler+25's $A_G = 0.041\,$mag (`1,318×` at $A_G=0$, `1,270×` at $A_G=0.041$, vs. `864×` at deprecated $A_G=0.458$).
  - Replaced false unit-precision ratios across Table 1, Abstract, §4.1, §4.2, Figures, Dossier, and social copy with rounded illustrative Mamajek-calibrated ratios: **`~1,300×`** (flagship), **`~165×`** (M dwarf; `~21×` at `p05`), and **`~26×`** (K dwarf; `~10×` at `p05`), plus `~6,300×`, `~330×`, and `~790×` for the two runners-up and WD control.

### 4. Staged GitHub Release Link Integrity, Unconditional Heavy-Replay Assertions & Last-Digit Rounding
- **Fix implemented:**
  - **GitHub staging script (`publish_github_wave1b.sh`):** Now stages all five complete Wave 1B review directories (`review/2026-12-02-wave1b-*`) plus every linked data and script file, and includes a pre-commit Python relative-link audit checking every staged markdown file against `git ls-files --cached` (verified **0 broken relative links** across all staged Wave 1B markdown files).
  - **Closed `loto=null` verifier gap:** `replay.py --full` now unconditionally asserts non-null `loto` AND `bootstrap_300` for all four required heavy targets (`3985781052856829440`, `3529448096281322368`, `1339962382546739072`, `2909342818326298112`). Verified from a fresh temp extraction:
    - `python replay.py`: exit `0` (10 `[PASS]` lines, 77 manifest hashes).
    - `python replay.py --full`: exit `0` (11 `[PASS]` lines, 4/4 bootstraps + 4/4 LOTO verified, all 3 regenerated PNGs match bundled figures byte-for-byte).
    - Negative Control A (`bootstrap_300.m2_p50 = 99.0`, rehashed): exit `1` (`AssertionError: Bootstrap m2_p50 mismatch for 3985781052856829440: 1.597 vs 99.0`).
    - Negative Control B (`loto.m2_max = 99.0`, rehashed): exit `1` (`AssertionError: LOTO m2_max mismatch for 3985781052856829440: 1.662 vs 99.0`).
    - Negative Control C (`loto = null`, rehashed): exit `1` (`AssertionError: Missing shipped LOTO record for required heavy target 3985781052856829440`).
  - **Eliminated last-digit double-rounding:** Stored `delta_chi2_fixed_mass` to 6 decimals and `cycles` to 5 decimals so Table 1, Figure 3, and dossier agree everywhere (`0.66` for K-dwarf at `2.00 M☉`, `75/2.61` cycles for flagship, `+9.6 ± 37.7 km/s` for CORV−Kepler RV).
  - **Two-pass `pdflatex`:** Exit `0` on both passes with **0 `Overfull \vbox`**, **0 `Overfull \hbox`**, and **0 undefined references/citations** across all 7 visually inspected pages.

---

## Round-2 Response Review Ledger (`review/2026-12-02-wave1b-response-review/AUDIT.md`)

### 1. Recovered Flagship WD Catalogue Rows (`Kepler+19` & `Gentile Fusillo+21`) + Unrounded Photometry Receipts
- **Fix implemented:**
  - Copied the recovered VizieR and photometry/field receipts (`kepler_cfa.tsv`, `gf_cfa.tsv`, `sdss_dr17_photo.csv`, `ps1_dr2_flagship.csv`, `ps1_dr2_m_dwarf.csv`, `ps1_dr2_k_dwarf.csv`, `catwise2020.csv`) into `data/wave1b/external_checks/` and bundled all 7 inside `reproducibility_bundle.zip` (now 65 members / 64 manifest-verified files).
  - Updated `scripts/wave1b_remediated_analysis.py` to parse `kepler_cfa.tsv` (`J/MNRAS/486/2169/table3`) and `gf_cfa.tsv` (`J/MNRAS/508/3877/maincat` & `sdssspec`) directly, recomputing fixed-orbit conditional dark companion masses:
    - **Kepler et al. (2019), Table 3** (exact same SDSS exposure: Plate 2593, MJD 54175, Fiber 120; `DA`, $T_{\rm eff,3D}=5{,}430\pm112\,$K, $\log g_{\rm 3D}=7.156\pm0.335$, $M_1=0.257\pm0.060\,M_\odot$): yields $M_{2,{\rm dark}} = 1.36\,M_\odot$ ($1.28\text{--}1.43\,M_\odot$ across $\pm 1\sigma$). §4.1 explicitly notes that Kleinman et al. (2013) and Kepler et al. (2019) fit the same exposure/photons and are alternative model interpretations rather than independent observations.
    - **Gentile Fusillo et al. (2021), `sdssspec`** (exact Gaia `3985781052856829440` & same SDSS spectrum; `DA`, EDR3 $\varpi=4.874\pm0.759\,$mas, pure-H photometric mass $0.201\pm0.097\,M_\odot$; `maincat` H-mass field blank): inserted into the DR4 mass function for historical sensitivity comparison, yields $1.29\,M_\odot$ ($1.15\text{--}1.41\,M_\odot$), while leaving the cause of the EDR3-to-DR4 parallax shift open.
  - Replaced the previous "unavailable rows" sentence in §4.1, updated Fig. 2(a) panel title and caption, updated `WAVE1B_DISCOVERY_DOSSIER.md` and `long_post.txt`, and verified the unrounded archive photometry sensitivity check inside `wave1b_remediated_analysis.py` and `replay.py` ($\Delta\chi^2 = +2.54$ unrounded vs. $+2.64$ rounded; $+0.26$ with Kleinman's catalogue $\log g$ Gaussian prior).

### 2. Exact Figure 3 & §3 Parallax-Profile $\Delta\chi^2 = 4$ Crossings
- **Fix implemented:**
  - Added exact `brentq` root-finding for $\Delta\chi^2(\varpi) = 4$ crossings plus `minimize_scalar` interior-extremum checks along the fixed-$M_1$ parallax profile in `scripts/wave1b_remediated_analysis.py` (`parallax_profile_dchi2_le_4_exact`), matching Astra's `profile_checks.json` exactly:
    - `SDSS J103912+173913`: crossings $[6.1219, 7.4065]\,$mas $\to$ mass span **`[1.29, 1.94]` $M_\odot$** (`[1.295, 1.941]`)
    - `DR4 3529448096281322368`: crossings $[0.9592, 1.4857]\,$mas $\to$ mass span **`[1.97, 4.16]` $M_\odot$** (`[1.966, 4.159]`)
    - `DR4 1339962382546739072`: crossings $[0.7225, 0.9325]\,$mas $\to$ mass span **`[1.78, 3.36]` $M_\odot$** (`[1.781, 3.359]`)
  - Updated `scripts/plot_wave1b_publication_figures.py` (marking dotted vertical lines at the exact $\Delta\chi^2=4$ crossings and printing `"Profile Δχ²≤4 span"`), §3 item 3, Fig. 3 caption, and `WAVE1B_DISCOVERY_DOSSIER.md`, explicitly distinguishing these fixed-$M_1$ profile spans from direct mass confidence intervals.

### 3. `replay.py --full` Numerical Assertions & Negative Controls
- **Fix implemented:**
  - Upgraded `replay.py` (in `scripts/compile_wave1b_release_kit.py`) so default mode asserts all 64 manifest hashes, orbits, scan-angle fits, alias margins, fixed-mass profiles, all 15 parallax-profile grid points, exact $\Delta\chi^2=4$ crossings, rounded + unrounded + Kleinman-prior joint SED fits, Kleinman/Kepler/Gentile Fusillo catalogue rows, selection counts, and HEASARC/Gaia/PS1 receipts; and `--full` mode additionally asserts every recomputed `bootstrap_300` field (`n_boot`, `m2_p05/p16/p50/p84/p95`, threshold fractions, `p_p16/p84`, `plx_p16/p84`, `lum_triple_at_p05`) and every `loto` field (`n_transits`, `m2_min/max`, `p_min/max`) against the shipped JSON within tight tolerances before regenerating Figures 1–3.
  - **Verification from clean temp extraction:**
    - `python replay.py` exited `0` (10 `[PASS]` assertions).
    - `python replay.py --full` exited `0` (11 `[PASS]` assertions), and all 3 regenerated PNGs matched the bundled figures **byte-for-byte**.
    - **Negative Control A** (corrupting shipped flagship `bootstrap_300.m2_p50` to `99.0` and updating `SHA256_MANIFEST.json`): exited **`1`** (`AssertionError: Bootstrap m2_p50 mismatch for 3985781052856829440: 1.597 vs 99.0`).
    - **Negative Control B** (corrupting shipped flagship `loto.m2_max` to `99.0` and updating `SHA256_MANIFEST.json`): exited **`1`** (`AssertionError: LOTO m2_max mismatch for 3985781052856829440: 1.662 vs 99.0`).

### 4. Standalone Public Wording, Bibliography Attribution & Page-3 Vertical Overflow
- **Fix implemented:**
  - **Tweet 4 (`tweet_4.txt`):** Now explicitly carries the single-primary / dark-companion assumption at the point of use and specifies **equal-mass** normal star pairs (`244` chars): *"Candidates 2 & 3 (2,685 & 3,957 ly): assuming 1 visible star & dark partner, inferred masses are 2.52 & 2.37 solar masses. Equal-mass normal star pairs are 29x-175x too bright, but 2.0-2.35 solar-mass neutron stars fit as well as black holes."* Aligned `long_post.txt` similarly.
  - **Bibliography (`paper.tex`):** Added a dedicated `\bibitem[Romani et al.(2025)]{romani2025}` entry (`Romani, R. W., Beleznay, M., Filippenko, A. V., Brink, T. G., & Zheng, W. 2025, arXiv:2512.05099`) for the updated $2.35\pm0.11\,M_\odot$ PSR J0952–0607 measurement, distinct from `Romani et al. (2022, ApJL, 934, L17)` ($2.35\pm0.17\,M_\odot$).
  - **LaTeX layout:** Added `\raggedbottom` and adjusted float widths (`main_figure.png` to `0.83\textwidth`, `fig2` to `0.88\textwidth`, `fig3` to `0.90\textwidth`). Two-pass `pdflatex` from the extracted ZIP exits `0` on both passes with **0 `Overfull \vbox`** and **0 `Overfull \hbox`** warnings; visual inspection of all 6 pages confirms §4 sits cleanly above the Page-3 footer with generous margin.

### 5. Shared Packager Regression (`scripts/publish_release_kit.py`)
- **Fix implemented:**
  - Replaced `if custom_replay_source is None:` at `scripts/publish_release_kit.py:720` with an explicit `include_standard_code: bool = True` parameter (defaulting to `True` in both `create_reproducibility_zip` and `compile_release` to preserve existing callers' defaults, with `arc not in used_arcnames` collision guard), and set `"include_standard_code": False` explicitly in `scripts/compile_wave1b_release_kit.py`.
  - **Verification:** Rebuilt the Queen Wilma / Wilma's Shadow ZIP in a disposable temp directory using its existing `bundle_files` and `build_joint_offline_replay_script()`: confirmed `code/astrometric_orbit_engine.py` is bundled (`engine_in_bundle: True`) and `verify_reproducibility_zip_replay` exits `0` (`Cold-start offline joint DR4+HGCA(+HARPS) replay PASSED for 2/2 companion(s)`).

---

## Round-1 Remediation Ledger (`review/2026-12-02-wave1b-publication-review/AUDIT.md`)

### Overarching Framing & Astrometric Systematics (§ "What the Gaia data measure")
- **Audit finding:** The Gaia epoch data support the three headline photocentre orbits, but also admit a massive white dwarf in `SDSS J103912+173913` and neutron-star-mass companions in both dwarf systems. All five remnant IDs must be assigned `SIDELINED_NEEDS_FOLLOWUP`, and the package reframed consistently as a catalogue-based candidate analysis. In addition, report fixed 3rd- and 5th-harmonic scan-angle tests, stop presenting the zero-jitter estimator ($\chi^2_\nu < 1$) as a $0.000\,$mas upper bound on systematics (noting shared transit offsets cancel from intra-transit scatter), and specify that alias margins apply strictly to the six selected circular minima and fixed harmonics tested.
- **Fix implemented:**
  - Reframed title, abstract, body, Table 1, Figures 1–3, `rnaas_draft.tex`, `social_hero_card.png`, `GITHUB_RELEASE_NOTES.md`, `meta_title.txt`, `meta_abstract.txt`, `tweet_1.txt`–`tweet_5.txt`, `long_post.txt`, and `WAVE1B_DISCOVERY_DOSSIER.md` strictly around the audit-supported wording: independent transit-binned refits recover three catalogued binaries (`717.2`, `678.7`, `780.6` d) with conditional dark companion masses `1.55`, `2.52`, and `2.37 M_sun` under single-primary and $f=0$ assumptions, with all five remnant IDs explicitly `SIDELINED_NEEDS_FOLLOWUP` and companion types open.
  - Added simultaneous 3rd- and 5th-harmonic scan-angle fits in `scripts/wave1b_remediated_analysis.py` (`M2+scan = 1.525, 2.566, 2.353 M_sun`; orbit-only beats single-star + scan-angle harmonics by $\Delta\mathrm{BIC} = +1{,}630, +336, +572$), reported in §3 and verified offline in `replay.py`.
  - Removed all "zero-jitter ($0.000\,$mas) proof" claims from text, figures, hero card, and social copy; §3 explicitly states that $\chi^2_\nu < 1$ forces an additive jitter estimator to return `0` by construction and that shared transit offsets cancel from intra-transit scatter, so this is not a $0.000\,$mas systematics bound.
  - Qualified the alias-test margins ($\Delta\chi^2 = +149\text{ to }+321$) in §3 and Fig. 3 caption as applying strictly to the six selected circular-periodogram minima ($>18\%$ away from $P$) and fixed harmonics tested.

---

### Blocker 1 — Massive White-Dwarf & Unresolved Luminous-Pair Alternatives for Flagship (`3985781052856829440`)
- **Audit finding:** A joint orbit + 11-band Montréal hydrogen-atmosphere DA fit (`Table_DA`, `Table_Mass_1.30`, zero extinction, Gaia $G_3$ proxy) shows that a $1.30\,M_\odot$, $4{,}000\,$K DA secondary ($f_G = 0.015$) with a $0.409\,M_\odot$ primary at common parallax ($\varpi = 7.247\,$mas) yields $\chi^2_{\rm orbit} = 62.75$ and $\chi^2_{\rm phot} = 16.85$ ($\chi^2_{\rm tot} = 79.59$) vs. $\chi^2_{\rm orbit} = 58.93$ and $\chi^2_{\rm phot} = 18.03$ ($\chi^2_{\rm tot} = 76.95$) for a free dark companion ($\Delta\chi^2 = +2.64$), refuting the §5 exclusion of single WDs and luminous pairs. Fixed-parallax photometry with two identical $0.639\,M_\odot$ visible DAs also improves $\chi^2$ from $18.20$ to $14.84$ (9 dof each).
- **Fix implemented:**
  - Implemented and independently reproduced both the joint orbit + 11-band Montréal DA fit (`Delta chi^2 = +2.64`, `f_G = 0.0150`, `m1 = 0.409 M_sun`, `plx = 7.247 mas`) and the fixed-parallax single-DA vs. twin-DA photometry test (`chi^2 = 18.20` vs. `14.84`, 9 dof each) directly in `scripts/wave1b_remediated_analysis.py`.
  - Removed all claims excluding a single massive WD or luminous inner WD pair, and removed all claims that a neutron star or recycling is proven.
  - Explicitly reported both surviving counterexamples in the Abstract, Table 1, §4.1, Fig. 2(c,d) (overplotting the viable $0.41 + 1.30\,M_\odot$ DA model across all 11 bands and marking $f_G = 0.015$ on the dilution panel), `social_hero_card.png`, `GITHUB_RELEASE_NOTES.md`, and social posts.
  - Bundled `Table_DA` and `Table_Mass_1.30` inside `reproducibility_bundle.zip` (`data/external_checks/`) and verified the $\Delta\chi^2 = +2.64$ and twin-DA results inside `replay.py`.

---

### Blocker 2 — Flagship WD Spectrum, Primary-Mass Uncertainty, Blackbody RMS, Cooling Tracks & Tauris–Savonije Formula
- **Audit finding:**
  1. Matched Kleinman et al. (2013) row (`sdssdr7wd.xml`, Plate 2593, MJD 54175, Fiber 120) gives human type `DA`, $\log g = 8.39 \pm 0.27$, mass $0.83 \pm 0.17\,M_\odot$ (uncertainty was omitted from main inference).
  2. SDSS automated pipeline classifies the exact same single-epoch spectrum (median S/N $= 7.6$) as `STAR/CV`; disclose classification conflict, single-epoch status, and lack of RV curve or pulsar detection.
  3. Blackbody in Fig. 2(c) has unweighted RMS $= 0.022\,$mag ($\chi^2 = 8.16$, SDSS $z$ residual $0.061\,$mag), not `0.01 mag` RMS.
  4. Cited Bédard / Montréal cooling tracks assume carbon/oxygen cores, so a unique helium-core mass is unsupported.
  5. Tauris & Savonije (1999) eqs. 20–21 at $P = 717.17\,$d give $0.441, 0.462, \text{ and } 0.482\,M_\odot$ (last two extrapolated past $\approx 0.45\,M_\odot$), not `0.41–0.44 M_sun`, and the relation presupposes accretion onto a neutron star so agreement cannot identify the companion.
- **Fix implemented:**
  - §4.1 and Fig. 2(a,b) now explicitly disclose both the Kleinman et al. (2013) HEASARC `sdssdr7wd` row (`DA`, $T_{\rm eff}=6{,}324\pm28\,$K, $\log g = 8.39 \pm 0.27$, $M_1 = 0.83 \pm 0.17\,M_\odot$, $g$-band S/N $= 6.87$) and the conflicting automated SDSS DR17 pipeline label (`STAR/CV`, median S/N $= 7.6$), noting the single epoch provides neither an RV curve nor a pulsar detection.
  - Reported full $M_1$-sensitivity of conditional $M_{2,{\rm dark}}$ ($f=0$): $1.47\,M_\odot$ ($M_1=0.35$, Montréal single-DA fit), $1.55\,M_\odot$ ($0.42$), $1.74\,M_\odot$ ($0.60$ CO-WD), $1.80\text{--}2.10\,M_\odot$ across Kleinman's $0.83\pm0.17\,M_\odot$ range ($1.95$ central), and $2.32\,M_\odot$ for a twin-$0.64\,M_\odot$ visible DA inner pair.
  - Corrected blackbody RMS to **`0.022 mag`** ($\chi^2 = 8.16$, SDSS $z$ residual $0.061\,$mag) in §4.1, Fig. 2(c), and `WAVE1B_DISCOVERY_DOSSIER.md`.
  - Explicitly stated that Montréal/Bédard tracks assume carbon/oxygen cores and dropped all claims of a uniquely determined helium-core WD.
  - Corrected Tauris & Savonije (1999) eqs. 20–21 values at $717.17\,$d to **$0.441, 0.462, \text{ and } 0.482\,M_\odot$** (noting the latter two extrapolate beyond $\approx 0.45\,M_\odot$) and explicitly noted that because the relation presupposes mass transfer onto a neutron star, agreement cannot identify the companion.

---

### Blocker 3 — Competitive Neutron-Star & Degenerate-Pair Alternatives for Both Proposed Black Holes (`3529448096281322368`, `1339962382546739072`)
- **Audit finding:** Fixed $2.00\,M_\odot$ fits cost only $\Delta\chi^2 = 0.74$ and $0.66$, and $2.35\,M_\odot$ costs $0.06$ and $<0.01$, while a real neutron star has been measured at $2.35 \pm 0.11\,M_\odot$. Bootstrap fractions (`72%`, `64%`) are resampled-fit counts under the draft's mass/light assumptions, not BH probabilities. Luminosity ratios tested equal-mass `MS+MS` pairs using earlier CCD-level masses, while fainter degenerate pairs survive. Outer-orbit RVs cannot distinguish one dark object from a tight inner degenerate pair at fixed total mass and negligible light. The M dwarf's tangential speed at the release distance ($823\,$pc) is $\approx 103\,$km\,s$^{-1}$ and does not measure a supernova kick.
- **Fix implemented:**
  - Reported exact fixed-mass $\Delta\chi^2$ values at $2.00\,M_\odot$ ($0.74$, $0.66$) and $2.35\,M_\odot$ ($0.06$, $<0.01$) in Abstract, Table 1, §4.2, and Fig. 3 (center), citing the $2.35 \pm 0.11\,M_\odot$ heavy-pulsar measurement (Romani et al. 2022; arXiv:2512.05099).
  - Relabeled bootstrap fractions everywhere (§3, Fig. 3) strictly as resampled-fit fractions under the adopted single-primary $M_1$ prior and $f=0$ assumption—never as black-hole probabilities.
  - Recomputed all equal-mass `MS+MS` luminosity ratios consistently from the **transit-binned** masses and distances (`1,229x`, `175x`, `29x`, and `1,463x` for the control; `28x` and `11x` at `p05` for the M/K dwarfs) and stated explicitly that they exclude ordinary equal-mass main-sequence pairs only, while fainter degenerate pairs (`WD+WD`, `NS+WD`, `NS+NS`) survive.
  - Explicitly stated in §4.2 that outer-orbit RVs ($K_1 \approx 24\text{--}30\,$km\,s$^{-1}$) will validate the orbits and mass functions but cannot by themselves distinguish a single dark compact object from a tight inner degenerate pair.
  - Corrected the M dwarf's tangential velocity to **`103 km/s`** ($d=823\,$pc, $\mu=26.40\,$mas\,yr$^{-1}$) across text, Fig. 1, and `long_post.txt` (`~230,000 mph`), explicitly stating it does not measure a supernova kick.

---

### Blocker 4 — Catalogue Provenance, Novelty Scope, Selection/Control Counts & DPAC Refutation Reasons
- **Audit finding:** All five proposed targets already have DR4 NSS orbital solutions (`P_NSS = 719.45, 677.74, 786.94 d`; published `m2 = 2.63, 2.11 M_sun` for the M/K dwarfs; `m2_lower = 1.645 M_sun` for the flagship). Day-1 blocklist (`135` papers, `1` ID, `1` failed arXiv API query) and SIMBAD cannot prove absence from machine-readable lists under aliases; VizieR checks for Kepler/Gentile Fusillo rows yielded no usable records and the DR3 parallax-change explanation is unverified. Exact counts: `677` harvest -> `69` BH overlaps (`18` L1, `2` L2, `49` L3 selection-stage overlaps); `21/26` L1 confirmed BHs across expanded + earlier lanes (`BH4, BH6, BH8, BH10, BH15` absent); `608` outside BH + `8` cached WD rows (`1` overlap) = `615` unique (no 9th WD row); `7` individual epoch XMLs (5 targets + control + sidelined K dwarf `1319279645410447744`). Official 71 DPAC refutations include `41` bad bootstrap and `3` scan-angle signals (not a majority from the 63-day alias). `WDJ060042` (`P = 935.1 d`, $1.37\pm0.17\,M_\odot$, arXiv:2611.36976v1) tests the orbit pipeline only, not classification near the Chandrasekhar boundary.
- **Fix implemented:**
  - Credited published DR4 NSS provenance explicitly in §1 and Table 1 (`P_NSS`, `m2`, `m2_lower`, `M1`) and framed the paper as an independent epoch-astrometry refit and candidate evaluation of selected catalogue binaries.
  - Disclosed the exact Day-1 check receipt (`135` papers, `1` source ID, `1` failed arXiv API query; bundled in ZIP), noted VizieR rows for Kepler/Gentile Fusillo were not independently re-verified, and removed the unverified DR3-parallax-bias / `P_WD=0.53` / `0.20 M_sun` ELM artifact claim.
  - Replaced all selection/control/refutation counts in §2, `GITHUB_RELEASE_NOTES.md`, and `WAVE1B_DISCOVERY_DOSSIER.md` with the exact disk-verified numbers (`677` harvest, `18 L1 / 2 L2 / 49 L3` selection-stage overlaps, `21/26` L1 across all lanes with `BH4/6/8/10/15` absent, `608` outside BH + `8` WD-lane with `1` overlap = `615` unique, `7` DataLink XMLs including `1319279645410447744`).
  - Replaced the erroneous 63-day alias attribution with the exact 71-row DPAC `refute_reason` breakdown (`41` bad bootstrap, `16` inconsistent with RV, `5` eclipsing, `3` too large scan angle signal, `3` no astrometric signal, `1` luminous companion, `1` implausibly large eccentricity, `1` refuted in literature).
  - Accurately described `WDJ060042-293041` (`P_DR3 = 935.1 d`, $1.37\pm0.17\,M_\odot$, arXiv:2611.36976v1) as an orbit-pipeline control only, alongside pre-launch BH3/single-star logs and `Gaia NS1` in the harvest.

---

### Blocker 5 — High-Energy/Radio Catalog Claims & Field Crowding
- **Audit finding:** `chanmaster` and `xmmmaster` are observation logs (not detected-source catalogs); 0 matches across 1-arcmin cones (including actual `csc` and `xmmssc` catalogs) supply neither sky coverage nor flux upper limits—remove "zero X-rays, zero radio" and proof of inactivity. Fresh Gaia $6''$ queries return only each target, while cached Pan-STARRS lists additional entries at $5.17''$, $3.68''$ ($r=21.47$), and $2.47''$ of unknown association; cutouts support only "no obvious bright optical contaminant at the target" with no contrast limit for unresolved companions.
- **Fix implemented:**
  - Removed "zero X-rays, zero radio", "dormant", and inactivity-proof claims everywhere across paper, figures, hero card, release notes, and tweets.
  - §5 reports 0 matches across all 9 queried HEASARC tables (`atnfpulsar`, `fermilpsc`, `rass2rxs`, `nvss`, `first`, `xmmssc`, `csc`, plus observation logs `xmmmaster`, `chanmaster`), explicitly distinguishing observation logs from source catalogs and stating that match counts establish neither uniform coverage nor flux upper limits.
  - §5 and Fig. 1 caption report both the fresh Gaia DR4 $6''$ single-source cone result (`gaia_neighbours.txt`) and the cached Pan-STARRS DR2 entries within $6''$ (`5.17"`, `3.68"` at $r=21.47$, and `2.47"` of unknown association), describing the Legacy Survey cutouts strictly as showing no obvious bright optical contaminant at the target position with no measured contrast limit for unresolved companions.
  - Bundled all 10 HEASARC XML receipts + `summary.json` and `gaia_neighbours.txt` inside `reproducibility_bundle.zip`.

---

### Blocker 6 — Offline Cold-Start Replay (`replay.py`) & Self-Contained Bundle
- **Audit finding:** `python replay.py` exited 0 with 0 bytes of output because `main()` was never called; `publish_release_kit.py` accepted rc=0 without checking output; importing `gaiasupdate` triggered `astroquery.gaia` network status checks that crashed under `RuntimeError`; `run_killtests.py` created a hard-coded project directory at import time; the ZIP lacked parent query tables, a reproducing atmosphere/SED fit, and original HEASARC query responses.
- **Fix implemented:**
  - Added `if __name__ == "__main__": main()` to `replay.py` and hardened `scripts/publish_release_kit.py:verify_reproducibility_zip_replay` to fail unless stdout is non-empty and contains `[PASS]` assertions.
  - Built standalone, path-relative `scripts/wave1b_remediated_analysis.py` that reads raw Gaia DR4 VOTables directly via `astropy.table.Table` (zero `gaiasupdate`/`astroquery` import, zero hard-coded `/home/seth/...` paths) and raises `OSError` in the offline socket guard (`socket.connect`, `create_connection`, `getaddrinfo`).
  - Expanded `reproducibility_bundle.zip` to 58 members (9.2 MB) bundling all 7 DataLink XMLs + `.meta.json` SHA-256 receipts, all parent query parquets (`dr4_official_bh_two_body_orbit.parquet`, `dr4_pv_rv_combined_orbits.parquet`, `wave1b_expanded_novel_dark_remnants.parquet`, `wave1b_wd_dark_companions.parquet`, `wave1b_merged_candidates.parquet`, `raw/exp_masses_*.parquet`), SDSS DR17 FITS spectrum, Montréal grids (`Table_DA`, `Table_Mass_1.30`), all 10 HEASARC XML receipts + `summary.json`, `gaia_neighbours.txt`, `day1_announced_source_ids.json`, LS-DR10 cutouts, Figures 1–3, standalone analysis & figure scripts, `paper.tex`, `paper.pdf`, `rnaas_draft.tex`, `requirements.txt`, `SHA256_MANIFEST.json`, and `replay.py`.
  - Verified from a clean temporary extraction that `python replay.py` exits 0 with 10 `[PASS]` assertions (checking 57 SHA-256 hashes, all 6 orbits, scan-angle harmonics, fixed-mass profiles, joint Montréal DA SED $\Delta\chi^2=+2.64$, blackbody RMS $0.022\,$mag, twin-DA $\chi^2$, SDSS FITS/Kleinman XML, exact selection/refutation counts, and all HEASARC/Gaia receipts), `python replay.py --full` also passes 300-draw bootstraps, LOTO sweeps, and regenerates Figures 1–3 offline, and `pdflatex paper.tex` compiles cleanly from the extracted ZIP.

---

### Publication Materials & Figure Fixes (§ "Publication materials and disposition")
- **Figure 1:** Updated suptitle, neutral candidate badges, M-dwarf `v_tan = 103 km/s`, removed `jit=0.00 mas`, explicitly labeled center panels as 1D AL transits with 5p baseline removed and right panels (`Model 2D Orbit` + `"Dots: fitted 2D model at transit epochs"`) as fitted model positions evaluated at transit epochs.
- **Figure 2:** Removed untested NS proof label; disclosed `Human: DA [0.83±0.17 M_sun]; Pipeline: CV` and single-epoch status in (a,b); corrected blackbody RMS to `0.022 mag` and overplotted the viable `0.41+1.30 M_sun (4000 K) DA` pair ($\Delta\chi^2=+2.64$) in (c); marked that viable $f_G=0.015$ solution and the $2.35\,M_\odot$ heavy-pulsar reference line in (d).
- **Figure 3:** Expanded to a 3×3 layout adding the fixed-$M_2$ profile $\Delta\chi^2(M_2)$ (with $M_1$ prior) explicitly showing $1.30/1.38\,M_\odot$ allowed for the flagship and $2.00/2.35\,M_\odot$ allowed for both M/K dwarfs; updated parallax-profile captions to accurately state that the flagship crosses below $1.38\,M_\odot$ inside $\Delta\chi^2 \le 4$ (`[1.33, 1.87] M_sun`) and that the M dwarf jumps onto a high-eccentricity ($e \to 0.90$) branch at the high-parallax edge ($\varpi > 1.5\,$mas, $\Delta\chi^2 > 4.5$).
- **Hero card, RNAAS draft, release notes, metadata, and social posts:** Aligned 100% with candidate framing; replaced `"11-band light curve"` with `"11-band SED"`; verified all 6 PDF pages and every PNG visually via `read_file`.
