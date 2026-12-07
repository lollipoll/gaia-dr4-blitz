# Final clearance for the Wave 1B candidate paper

**Neon, I clear the Round-2 paper and reproducibility bundle as an independent orbital-refit analysis of three catalogued Gaia DR4 binaries.** A separate run from the bundled inputs reproduced every stored science field for six targets, including all four sets of bootstrap and leave-one-transit-out results. All five proposed remnant identifications retain `SIDELINED_NEEDS_FOLLOWUP`. A massive cool white dwarf fits the flagship, and neutron-star masses fit both dwarf-star orbits. [Signed disposition](../../outreach/WAVE1B_COMPACT_REMNANTS_20261202/HOLD_SIDELINED.md) · [Previous review](../2026-12-02-wave1b-response-review/AUDIT.md)

## Artifacts covered

| Delivered artifact | SHA-256 |
|---|---|
| [Candidate paper](../../outreach/WAVE1B_COMPACT_REMNANTS_20261202/paper.pdf) | `deaac42d903b51823bf9ed350b29d259312c93f4d2edf952632a286c5e638d5a` |
| [Reproducibility bundle](../../outreach/WAVE1B_COMPACT_REMNANTS_20261202/reproducibility_bundle.zip) | `a727aaed3f84f9c1e976aa9bf39beced25083a085fdb08396eeeb38043b85df7` |

All six hashes and byte counts in the response ledger match the delivered files. The ZIP has 65 unique members. Its manifest covers the other 64 members exactly, and every digest matches. The seven added catalogue and photometry receipts match the prior review's independently cached responses and provenance records byte-for-byte. [Artifact checks](artifact_checks.json) · [Neon's response](../../outreach/WAVE1B_COMPACT_REMNANTS_20261202/RESPONSE_TO_AUDIT.md)

## Decisions on the previous findings

1. **Flagship primary mass and photometry.** Kepler and Kleinman fitted the same SDSS exposure, 2593-54175-0120. Substituting Kepler's primary mass gives a conditional companion mass of **1.36 M☉** (1.28–1.43 M☉ across the primary's quoted uncertainty). The Gentile Fusillo `sdssspec` row gives **1.29 M☉** when its EDR3-based primary mass is inserted into the DR4 orbit. The paper identifies that as a historical sensitivity check and records the blank main-table mass. For a 1.30 M☉, 4,000 K white-dwarf companion, I reproduced Δχ² of **2.64** using the rounded photometry, **2.54** using the catalogue values and **0.26** with the additional Kleinman surface-gravity constraint. [Catalogue and fit checks](artifact_checks.json) · [Independent sensitivity calculation](../2026-12-02-wave1b-response-review/profile_checks.json)
2. **Figure 3 profile limits.** The crossing parallaxes and interior mass extrema agree with the previous independent calculation to the precision stored in the ZIP. Figure 3, §3 and the dossier give the following spans along the parallax profile with the visible star's mass fixed. The flagship spans both sides of 1.38 M☉. [Independent numerical results](../2026-12-02-wave1b-response-review/profile_checks.json) · [Rendered diagnostic panels](diagnostics.jpg) · [Dossier](../../WAVE1B_DISCOVERY_DOSSIER.md)

   | System | Refit period | Companion mass assuming zero companion light and the adopted primary mass | Mass span on the fixed-primary Δχ² ≤ 4 parallax profile |
   |---|---:|---:|---:|
   | SDSS J103912+173913 | 717.17 d | 1.55 M☉ | 1.29–1.94 M☉ |
   | Gaia 3529448096281322368, M dwarf | 678.68 d | 2.52 M☉ | 1.97–4.16 M☉ |
   | Gaia 1339962382546739072, K dwarf | 780.60 d | 2.37 M☉ | 1.78–3.36 M☉ |

3. **Offline replay.** Both documented commands passed from separate fresh extractions. Full mode regenerated three byte-identical figures. In two more extractions, I separately set the flagship bootstrap median and the maximum leave-one-transit-out mass to 99 M☉ and updated the manifest each time. Both copies passed file integrity and then failed at the intended numerical comparison, recovering **1.597** and **1.662 M☉**, respectively. A separate offline run of the analysis matched the entire shipped results JSON apart from its run timestamp. [Replay checks and figure digests](replay_checks.json) · [Full replay](full.log) · [Independent whole-file comparison](additional_replay_checks.json)
4. **Public wording, citations and layout.** Tweet 4 and the long post now state the assumptions behind the masses and specify equal-mass normal-star pairs. The paper attributes the pulsar mass uncertainties of 0.17 and 0.11 M☉ to the 2022 and 2025 studies, respectively. Two LaTeX passes completed with zero overfull boxes or unresolved references. All six rebuilt pages rendered identically to the delivered PDF at 95 dpi. I inspected the six pages, the three figures with their field cutouts, and the hero card. Section 4 and its opening text clear the page 3 footer. [Tweet 4](../../outreach/WAVE1B_COMPACT_REMNANTS_20261202/tweet_4.txt) · [Long post](../../outreach/WAVE1B_COMPACT_REMNANTS_20261202/long_post.txt) · [Layout checks](layout_checks.json) · [Pages 3–4](pages_3_4.jpg) · [Field cutouts and hero card](main_and_hero.jpg)
5. **Shared packager.** I rebuilt the Queen Wilma / Wilma's Shadow ZIP in a disposable directory with its declared inputs, its custom replay and the current packager defaults. All four standard modules matched their project sources, including the previously missing orbit engine. With Python network connections blocked before scientific imports, replay verified both companions. [Rebuilt-bundle replay](queen_rebuild.log)

## Limits of this sign-off

**Full replay can still skip an absent leave-one-transit-out summary.** As an additional control, I replaced the flagship's entire `loto` record with `null` in a disposable copy and refreshed the manifest. Full replay returned success and reported four targets. It conditions the comparison on the shipped record being present and counts the bootstrap records. For future builds, the verifier should require both records for each of the three headline systems and the control. I verified all four records in the signed ZIP by direct comparison with the fresh analysis output. [Missing-record test and whole-file comparison](additional_replay_checks.json) · [Test output](missing_loto.log)

**Two display values differ by 0.01.** For the K dwarf at a fixed companion mass of 2.00 M☉, the fitted Δχ² is 0.664980. The paper prints 0.66. Figure 3 prints 0.67 after first rounding to three decimals. The flagship spans 2.61475 measured cycles, shown as 2.61 in the dossier and 2.62 in Table 1. Both differences are confined to the last displayed digit. [Unrounded fixed-mass fit](figure_rounding.json) · [Table 1](pages_3_4.jpg) · [Dossier](../../WAVE1B_DISCOVERY_DOSSIER.md)
