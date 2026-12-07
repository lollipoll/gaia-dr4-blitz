# Independent Adversarial Audit: Wave 1B Dormant Compact-Remnant Binaries (`2026-12-02-wave1b-audit`)

**Audit Date:** 2026-12-02 (Gaia DR4 Launch Day)  
**Targets Audited:**
1. **`SDSS J103912.92+173913.4`** (`Gaia DR4 3985781052856829440`, `WDJ103912.88+173913.08`)
2. **`Gaia DR4 3529448096281322368`** (high-velocity M0.5V dwarf)
3. **`Gaia DR4 1339962382546739072`** (eccentric K4V dwarf)
4. **Positive Control:** **`WDJ060042.75-293041.36`** (`Gaia DR4 2909342818326298112`)

**Verdict:** **`PASS — TIER 1 RELEASE APPROVED (WITH EXPLICIT COMPACT-REMNANT CAVEATS)`**

---

## 1. Summary of 6 Adversarial Kill-Tests (Transit-Binned WLS)

To eliminate any possibility of intra-transit correlated CCD noise inflating detection significances or underestimating mass uncertainties, every target was re-analyzed from scratch after collapsing each Gaia transit (`~8–9` CCD observations) into **1 inverse-variance weighted epoch** with empirical intra-transit scatter floors (`review/2026-12-02-wave1b-audit/run_killtests.py`).

| Metric (Transit-Binned WLS) | `SDSS J103912+173913` (`3985...`) | `Gaia DR4 3529448096281322368` | `Gaia DR4 1339962382546739072` | Control `WDJ060042` (`2909...`) |
|---|---:|---:|---:|---:|
| Unique transits / Raw AL obs | `75` / `650` | `66` / `577` | `84` / `732` | `103` / `899` |
| Orbital cycles covered | `2.61` | `2.69` | `2.42` | `2.09` |
| 5p Single-star $\chi^2$ | `2,379.5` | `492.9` | `668.8` | `38,075.6` |
| 9p Jerk $\chi^2$ | `1,931.5` | `378.2` | `555.6` | `33,668.8` |
| Fixed $P=365.25\text{ d}$ annual $\chi^2$ | `2,031.0` | `434.5` | `646.4` | `36,720.0` |
| **12p Keplerian $\chi^2$ ($\chi^2_\nu$)** | **`58.8` (`0.934`)** | **`44.1` (`0.816`)** | **`54.8` (`0.761`)** | **`72.5` (`0.797`)** |
| Astrometric jitter floor (mas) | **`0.000`** | **`0.000`** | **`0.000`** | **`0.000`** |
| $\Delta\mathrm{BIC}$ vs. single star / vs. jerk | **`+2,290.5` / `+1,859.8`** | **`+419.5` / `+321.5`** | **`+583.0` / `+487.5`** | `+37,970.6` / `+33,582.4` |
| $\Delta\chi^2$ vs. best competing alias (`40–4500 d`) | **`+262.9`** (`P=50 d`) | **`+134.3`** (`P=108 d`) | **`+223.2`** (`P=86 d`) | `+16,111.9` (`P=86 d`) |
| Period $P$ (d) / Eccentricity $e$ / Inclination $i$ | `717.2` / `0.058` / `89.7°` | `678.7` / `0.414` / `48.3°` | `780.6` / `0.618` / `112.3°` | `921.4` / `0.054` / `65.6°` |
| Parallax $\varpi_{\rm kep}$ (mas) / $d$ (pc) | `6.772` (`147.7 pc`) | `1.215` (`823 pc`) | `0.824` (`1,214 pc`) | `11.929` (`83.8 pc`) |
| Astrometric mass function $f_M$ ($M_\odot$) | `0.962` | `1.796` | `1.378` | `0.636` |
| Primary mass $M_1$ ($M_\odot$) | `0.42 ± 0.04` *(He-WD)* | `0.46 ± 0.05` *(M0.5V)* | `0.74 ± 0.06` *(K4V)* | `0.60 ± 0.06` *(CO-WD)* |
| **Dark companion mass $M_{2,\rm dark}$ ($M_\odot$)** | **`1.55`** *(`1.74` if CO-WD)* | **`2.52`** | **`2.37`** | `1.34` |
| **Full LOTO (all transits) $M_2$ range** | **`[1.475, 1.662]`** | **`[2.134, 2.837]`** | **`[2.246, 2.913]`** | `[1.330, 1.342]` |
| **Parallax Profile ($\Delta\chi^2 \le 4$, 2$\sigma$) $M_2$** | **`[1.342, 1.836]`** | **`[1.966, 3.652]`** | **`[1.815, 3.331]`** | `[1.335, 1.335]` |
| **300-Draw Transit-Binned Bootstrap `[p16, p50, p84]`** | **`[1.41, 1.60, 1.83]`** | **`[2.00, 2.75, 3.84]`** | **`[2.13, 2.52, 3.35]`** | `[1.29, 1.34, 1.39]` |
| **Bootstrap $P(M_2 \ge 1.38 / 2.00 / 2.35\,M_\odot)$** | **`86.3% / 7.3% / 1.0%`** | **`98.7% / 84.0% / 72.0%`** | **`100.0% / 91.7% / 64.0%`** | `23.0% / 0.0% / 0.0%` |

Diagnostic plots verified visually: [wave1b_adversarial_killtests.png](file:///home/seth/Astronomy/gaia-dr4-blitz/review/2026-12-02-wave1b-audit/wave1b_adversarial_killtests.png).

---

## 2. Novelty, Literature & Multi-Wavelength Forensics

1. **DPAC Official Scrub (`0/3` overlap):** None of the three systems appear in `gaiadr4.bh_two_body_orbit` (`126` rows) or `gaiadr4.rv_combined_orbital_solutions` (`163` rows).
2. **SIMBAD & Literature Audit (`0/3` prior binary/compact claims):**
   - `SDSS J103912.92+173913.4` has `5` SIMBAD citations — **all five** are general single-star WD catalogs (`Kleinman+ 2013`, `Jiménez-Esteban+ 2018`, `Gentile Fusillo+ 2019`, `Kepler+ 2019`, `Gentile Fusillo+ 2021`). Crucially, in Gaia EDR3 (`Gentile Fusillo+ 2021`), its unresolved `21 mas` binary orbit biased the single-star parallax low by `28%` (`4.87 ± 0.76 mas` vs. true `6.77 ± 0.31 mas`), producing a low WD probability (`Pwd = 0.53`) and a spurious `0.20 M_sun` ELM mass — explaining why it was missed in DR3 WD+NS searches.
   - `Gaia DR4 3529448096281322368` and `Gaia DR4 1339962382546739072` have **`0` SIMBAD records** and **`0` arXiv/web hits**.
3. **HEASARC X-Ray, Gamma-Ray, Radio & Pulsar Null Audit (`0/21` detections):** Across all 7 catalogs (`atnfpulsar`, `fermilpsc`, `rass2rxs`, `xmmmaster`, `chanmaster`, `nvss`, `first`, 1' cone), all three systems return **0 matches**, confirming genuine dormant, non-accreting, radio-quiet (or beamed-away) compact companions.
4. **CatWISE2020 & unWISE Visual Check (`3985781052856829440`):** Visually inspected [3985_unwise_60as.jpg](file:///home/seth/Astronomy/gaia-dr4-blitz/review/2026-12-02-wave1b-audit/3985_unwise_60as.jpg). Clean faint blue `W1`-only detection (`W1 = 17.91 ± 0.11`, $M_{W1} = +12.05$, undetected in `W2`), excluding every hydrogen-burning main-sequence star down to $0.075\,M_\odot$ by $>2.5\text{ mag}$ ($>10\times$ in IR flux).
5. **Photocenter-Dilution Proof Against Luminous Inner Double-WDs:**
   - Because photocenter wobble obeys $a_0 = a_{\rm tot}\left|\frac{M_2}{M_1+M_2} - \frac{f}{1+f}\right|$, any companion light ratio $f > 0$ forces $M_2$ sharply upward:
     - `SDSS J103912+173913`: $f = 0.00 \rightarrow 1.55\,M_\odot$; $f = 0.10 \rightarrow 2.00\,M_\odot$; $f = 0.30 \rightarrow 3.09\,M_\odot > 2\,M_{\rm Ch}$ (`2.76 M_sun`). Thus a luminous double-WD pair **cannot** explain the WD's $+0.65\text{ mag}$ brightness above a $0.60\,M_\odot$ CO-WD; the primary must be a stripped $0.42 \pm 0.04\,M_\odot$ He-WD ($R = 0.0158\,R_\odot$), matching the Tauris & Savonije (1999) $P_{\rm orb}$–$M_{\rm WD}$ prediction ($0.41\text{–}0.44\,M_\odot$).
     - `3529448096281322368`: $f = 0.00 \rightarrow 2.52\,M_\odot$; even $f = 0.05 \rightarrow 2.87\,M_\odot > 2\,M_{\rm Ch}$.
     - `1339962382546739072`: $f = 0.00 \rightarrow 2.37\,M_\odot$; even $f = 0.06 \rightarrow 2.77\,M_\odot > 2\,M_{\rm Ch}$.

---

## 3. Honest Caveats Required in Publication Text

1. **Dark Inner `WD+WD` Alternative:** Luminous main-sequence companions and `MS+MS` inner triples are excluded by `32×–1,219×`, and single white dwarfs ($<1.38\,M_\odot$) are excluded at `86.3%–100.0%` bootstrap confidence. The sole surviving compact-object alternative is an ultra-cool, dark (`f < 0.05–0.15`) inner double-WD binary (especially in `3985781052856829440`, though disfavored by the Tauris–Savonije He-WD + circular orbit match, and requiring two rare ultra-massive $>1.2\,M_\odot$ ONe WDs to reach $2.4\text{–}2.7\,M_\odot$ in `3529...` and `1339...`).
2. **Spectroscopic RV & Radio Follow-Up:** Because $G = 17.3\text{–}19.1$ lies below Gaia RVS, these systems do not have DR4 epoch RVs; ground-based spectroscopy ($K_1 = 23.5\text{–}32.0\text{ km s}^{-1}$) and deep radio pulsar searches (especially for edge-on `SDSS J103912+173913` at 148 pc) will provide direct dynamical confirmation and test pulsar beaming.

**Final Audit Recommendation:** **APPROVED** for Tier-1 publication & public release as a 3-system Gaia DR4 Wave 1B discovery paper with explicit, honest framing ("dark compact-remnant binaries: a 148 pc edge-on He-WD + recycled neutron star binary and two lower-mass-gap black hole candidates").
