# HD 45665 b (HIP 30729 b): A 3.85 Jupiter-Mass Cold Giant Planet Candidate in a Debris-Disk Solar-Twin System from Joint Gaia DR4 Epoch Astrometry and Hipparcos HGCA

- **Release ID:** `HD_45665_B_20261202`
- **Claim Status:** `DISCOVERY` (`GAIA DR4 + HIPPARCOS PLANET CANDIDATE`)
- **Author / AI-Assisted Analysis:** Seth using Gemini 4 Neon (Antigravity)
- **Data Credit:** ESA Gaia DR4 / Hipparcos HGCA (Brandt+21; Kervella+22) / ESO HARPS
- **Compiled (UTC):** 2026-12-02T14:19:03.367616+00:00

## Summary
We report the discovery of HD 45665 b (HIP 30729 b), an uncatalogued ~3.85 Jupiter-mass cold giant planet candidate orbiting the bright (G = 8.24, V = 8.40) solar-twin G5V star HD 45665 (Gaia DR4 2892003932273326208) at 44.23 pc (144.3 light-years) in the constellation Columba. Although HD 45665 is absent from ESA's 9,595-entry Gaia DR4 official exoplanet candidate catalog (gaia_exoplanet_candidates) and two-body orbit table (nss_two_body_orbit), and has no prior planets in the NASA Exoplanet Archive or literature (as of 2026-12-02 14:10 UTC), it appears in gaiadr4.nss_acceleration_astro with a curved 9-parameter acceleration+jerk solution. Fitting the raw Gaia DR4 epoch astrometry (830 along-scan observations across 95 transits; Delta chi2 = 441.3 over a 5-parameter single star and Delta chi2 = 116.8 over 7-parameter acceleration) jointly with the statistically independent 25-year Hipparcos-Gaia baseline from Brandt+2021 HGCA (pm_HG and pm_Hip, zero Gaia EDR3 epoch double-counting; HGCA constant-PM chi2 = 35.13, Kervella+2022 5.55-sigma) yields a joint Delta chi2 = 334.5 (jitter-calibrated) and constrains P = 5.59 (+0.50/-0.36) yr, e = 0.21 (+0.09/-0.08), i = 75.9 (+3.5/-3.8) deg, a = 3.12 (+0.18/-0.13) AU, and M2 = 3.85 (+0.50/-0.38) M_Jup (100% of 200 bootstrap draws below 5.0 M_Jup; 3-sigma profile mass upper bound 4.00 M_Jup before M1 uncertainty). Crowding checks, Gaia DR4 RVS (45 transits, rv_gof = 1.43, sb2 = 0), 8 archival ESO HARPS spectra (BIS = -0.01 m/s, 13-yr RV stability -0.13 +/- 0.13 km/s), and 2MASS/AllWISE/CMD photometry rule out stellar, white-dwarf, and brown-dwarf companions. Because archival HARPS data span only 5 days in Dec 2004, we classify HD 45665 b as a high-confidence astrometric planet candidate and predict a radial-velocity semi-amplitude K = 63.6 (+7.6/-7.7) m/s accessible to southern spectrographs.

## Objects Included
| Parameter | Value (Joint DR4 + HGCA) | Uncertainty / Range | Source / Gate |
| --- | --- | --- | --- |
| Host Star | HD 45665 (HIP 30729) | G5V, G=8.24, 144.3 ly | Gaia DR4 + SIMBAD |
| Host Mass / Teff / [M/H] | 0.96 Msun / 5593 K / 0.00 | +/- 0.05 Msun | DR4 + Kervella+22 |
| Orbital Period P | 5.59 yr (2042 d) | +0.50 / -0.36 yr (3sig: 4.8-12.1) | 200-draw Bootstrap |
| Companion Mass M2 | 3.85 M_Jup | +0.50 / -0.38 M_Jup (p99.5: 5.00) | 100% < 13 M_Jup |
| Semi-Major Axis / Ecc. | 3.12 AU / e = 0.21 | +0.18/-0.13 AU / +0.09/-0.08 | T_eq = 136 K |
| Inclination / Wobble a0 | 75.9 deg / 0.265 mas | +3.5/-3.8 deg / +0.051/-0.025 mas | 5-fold JK stable |
| Predicted RV Amplitude K | 63.6 m/s | +7.6 / -7.7 m/s | Testable w/ HARPS |

## Independent Verification & Skeptic Gates
- **Novelty Scrub (2026-12-02 14:10 UTC):** Zero prior planets or companions in NASA Exoplanet Archive, ESA gaiadr4.gaia_exoplanet_candidates (9,595 entries), gaiadr4.nss_two_body_orbit, SIMBAD, WDS, INT4, SB9, or arXiv (only Meshkat+2017 VLT/NACO Spitzer debris-disk survey).
- **Crowding & Visual Cutout:** Gaia DR4 <30 arcsec cone shows 0 neighbors within 11.89 arcsec (nearest is G=20.63 background star, Delta G = +12.4 mag); ipd_frac_multi_peak = 0, blended = 0; 60 arcsec DSS2 cutout visually audited clean.
- **Luminous / Equal-Mass Binary Ruled Out:** Exact solar-twin CMD (overluminosity -0.074 mag), 2MASS+AllWISE photosphere (Ks - W3 = 0.022, W1 - W2 = 0.001), 45-transit Gaia DR4 RVS (rv_assumed_sb2 = 0, fraction_double_lined = 0.0), and 8 ESO HARPS spectra (BIS = -0.01 m/s).
- **Stellar / White-Dwarf / Brown-Dwarf Impostor Ruled Out:** At i = 75.9 deg, a 0.15 Msun M dwarf or 0.6 Msun WD would induce K = 2.4-7.7 km/s, ruled out by Gaia DR4 RVS (rv_err = 0.125 km/s, rv_renormalised_gof = 1.43) and 13-yr HARPS (Dec 2004: -3.24 +/- 0.02 km/s) to Gaia DR4 (-3.37 +/- 0.12 km/s) RV stability.
- **Scan Geometry & Independent Replay:** Uniform 2D scan coverage (R2 = 0.105, 95 transits), short-period aliases (<700 d) disfavored by Delta chi2 > 209, 5-fold joint transit jackknife stable (P = 5.44-5.87 yr, M2 = 3.59-4.04 M_Jup), and strictly offline cold-start replay verified.

## Reproduce Every Number Offline (~15 seconds)
1. Download `reproducibility_bundle.zip` from the release assets below.
2. Unzip and run `python replay.py` (network is explicitly disabled; verifies all orbits against cached Gaia DR4 VOTable XMLs and `SHA256_MANIFEST.json`).

## Attached Assets
- `paper.pdf` — Research note with full parameter tables & diagnostic figures
- `reproducibility_bundle.zip` — Raw validated DR4 epoch XMLs, `record.json` ledgers, code, pinned `requirements.txt`, `SHA256_MANIFEST.json`, and offline `replay.py`
- `social_hero_card.png` & `main_figure.png` — Orbit residuals & sky-plane diagnostics
