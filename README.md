# When groups differ: A registered simulation of DIF tests for binary items under unequal groups, unequal discrimination and impact (P1)

A simulation registered on OSF (https://osf.io/35nvh/), with the code, results and report behind
every number.

[Qiu Wang](https://orcid.org/0000-0003-1635-8050) (Syracuse University) · Working draft, version 2 ·
December 2026 · DOI: to be assigned at the first Zenodo release

- **Report:** [`report/report.md`](report/report.md); deviations from the registered protocol and
  implementation records: [`report/supplement_deviations.md`](report/supplement_deviations.md)
- **Registered protocol:** [`papers/p1/protocol/p1_simulation_ADEMP.md`](papers/p1/protocol/p1_simulation_ADEMP.md)
  (identical to the registered version, lab-notebook commit `5716f64`)
- **Registration records:** [`docs/protocols/`](docs/protocols/); where every file came from:
  [`docs/provenance.md`](docs/provenance.md)

## Key findings

1. **Impact is what separates the methods.** Impact means that the two groups differ in mean
   ability. Without impact, all rated methods except the Rasch tree (more cautious) and the
   ungated anchortest (up to .073) kept their Type I error near .05. With an impact
   of half a standard deviation, three methods failed: MIMIC, baseline specification (no group
   effect on the factor, so it assumes equal mean ability), logistic regression and BROCA-DIF. Their
   Type I error rose to between .08 and .60, and they lost more than half of their power. These
   methods mistake a real difference in ability for DIF.
2. **Four methods held up in most conditions.** They are Mantel–Haenszel, M-SP, the 2PL IRT LRT and
   the CML LRT, each with a purified anchor. With Rasch items, and with 2PL items when the groups had
   equal ability, all four kept Type I error within the registered band of .035–.065. The one
   setting that troubled them, unequal slopes combined with impact, is described in finding 3. All
   four reached 75–86% of the power of a benchmark test that knows which items are free of DIF. None
   was consistently more powerful than the others.
3. **Unequal item slopes combined with impact create false DIF.** An item's slope is how sharply it
   separates low from high ability. When slopes differ and the groups also differ in ability, tests
   built on the Rasch model, which assumes equal slopes, see DIF that is not there. On the low-slope
   items (slope 0.7) at 400 + 100 with impact, the CML LRT reached .108. Mantel–Haenszel (.066) and
   M-SP (.068) stayed at the edge of the band, and the 2PL IRT LRT reached .077 (100 replications;
   MCSE about .016, so within Monte Carlo error of the band). Of the four methods, only the CML LRT
   clearly fails in this setting.
4. **The Rasch tree trades power for caution.** It tests items only after a global test finds a
   difference between the groups. That global test fires too often under unequal slopes with impact
   (up to .11), but the tree's item flags stay cautious. Over all ten items in the conditions without
   DIF, it flagged at most .022 of the items (single items up to .037, within Monte Carlo error),
   against about .05 for the four methods above. At 50 per group, with one-way DIF, it has 36–60% of
   Mantel–Haenszel's power (41–73% with mixed DIF). With DIF of 0.8 logits it matches the purified
   methods' power from about 150 per group. With Rasch items, its power is .65–.68 against .66–.72
   for Mantel–Haenszel at 150–160 per group, and .91–.93 against .90–.91 at 250.
5. **The smaller group sets the power.** Power depends on the harmonic mean of the
   two group sizes, n_eq = 2/(1/n_R + 1/n_F), which is pulled toward the smaller group. Groups of 250
   and 50 have the power of two groups of 83, and groups of 400 and 100 have the power of two groups
   of 160. An exact power calculation predicted the simulated power closely (.531 against .529 at
   250 + 50). Adding examinees to the larger group does little to raise power.

**Recommendation of each method by condition**

| Method | Rasch items, no impact | Rasch items, impact 0.5 SD | 2PL items, no impact | 2PL items, impact 0.5 SD |
|---|---|---|---|---|
| Mantel–Haenszel, purified | ✅ | ✅ | ✅ | ⚠️ |
| MIMIC with scale purification (M-SP) | ✅ | ✅ | ✅ | ⚠️ |
| 2PL IRT LRT, purified (mirt) | ✅ | ✅ | ✅ | ⚠️ |
| CML LRT, purified | ✅ | ✅ | ✅ | ⚠️ |
| CML LRT, robust anchor (k = 5) | ✅ | ⚠️ | ✅ | ⚠️ |
| Rasch tree + anchortest | ⚠️ | ⚠️ | ⚠️ | ⚠️ |
| anchortest without the tree's gate | ⚠️ | ⚠️ | ⚠️ | ⚠️ |
| Logistic regression, purified | ✅ | ❌ | ✅ | ❌ |
| BROCA-DIF (exploratory) | ✅ | ❌ | ✅ | ❌ |
| MIMIC, baseline specification | ✅ | ❌ | ✅ | ❌ |

✅ recommended: Type I error within .035–.065 (the registered band) over all ten items, not above
.065 on the items with the lowest or highest slopes, and power at least .70 of the benchmark's.
⚠️ partly: either the Type I error or the power falls short. ❌ not recommended: Type I error above
.065 and power under .70 of the benchmark's. The ratings are
exploratory, not a registered test. 2PL = two-parameter logistic; IRT = item response theory; CML =
conditional maximum likelihood; LRT = likelihood-ratio test. Method names are those of P0 (its
Table 7). For the numbers behind each cell, the rules and the registered hypotheses' verdicts, see
Table 3 and §3 of the [report](report/report.md).

## Layout

| Folder | Contents |
|---|---|
| `R/13_extension_predict.R` | exact predictions (corrected focal-group orientation; see below) |
| `R/13_extension_predict_registered.R` | the version that computed the registered predictions |
| `R/14_extension_run.R` | the run script (methods 1–13, checks X1–X3, pilot and full run) |
| `R/15_extension_summary.R` | rates, MCSEs, hypotheses and exhibits' input tables |
| `R/16`–`R/20` | method 11 (`mirt`) runs, the platform comparison, the corrected rerun, and check scripts |
| `R/power/` | `extension_methods.R`, `exact_power.R` (P1); `pilot_methods.R`, `study_methods.R` (frozen copies of P0 code) |
| `R/functions.R` | frozen copy of P0 code |
| `tests/test_extension.R` | unit tests (35) |
| `results/power_extension/` | combined replications, summaries, logs and sessionInfo outputs |
| `results/power_study/rates.csv` | P0's rates, used in Table 2 (output of P0; see below) |
| `papers/p1/protocol/` | the registered protocol |
| `papers/p1/R/`, `papers/p1/results/` | exhibit scripts and the tables and figures they write |
| `report/` | the report, its deviations supplement, and the number check |
| `docs/protocols/` | OSF note, OSF update text, pre-registration evidence |

Per-replication files (the `runs*` folders) are not included; the combined files in
`results/power_extension/` hold every replication's results.

## The registered and the corrected R/13

The registered predictions (`results/power_extension/predictions.csv`) were computed by the R/13
at tag `p1-registered-5716f64`, kept here as `R/13_extension_predict_registered.R`. That version
drew the focal group at N(+μ, 1) instead of the protocol's N(−μ, 1). The current
`R/13_extension_predict.R` is the correction (lab-notebook commit `dae28be`, 2026-11-22); it writes
`predictions_corrected.csv` and leaves the registered file unchanged. E2 is evaluated as registered,
and the corrected evaluation is reported as a deviation (`report/supplement_deviations.md`;
`docs/protocols/p1_osf_note_2026-11-22.md`). The registered run script is `R/14_extension_run.R` as
first committed at tag `p1-runscript-cc47a17`.

## How to reproduce

Run every script from the repository root.

- **Software.** Methods 1–10, 12 and 13, the summaries and the exhibits: R 4.3.3 with lavaan
  0.6-17, psychotree 0.16-0, psychotools 0.7-3 and ggplot2 3.4.4; Figures 1, 2 and 4 were re-rendered
  with new method names in R 4.5.1 with ggplot2 4.0.3. Method 11: R 4.5.1 with `mirt`
  1.48 (the corrected rerun used R 4.3.3 with `mirt` 1.48). Each run's `sessionInfo()` is stored
  beside its output.
- **Tests:** `Rscript tests/test_extension.R` (35 tests; rewrites
  `results/power_extension/unit_tests.csv`, whose only run-dependent value is a timing).
- **Summaries from the stored replications:** `Rscript R/15_extension_summary.R [out_dir]` writes
  `results/power_extension/summary/` (or `out_dir`).
- **Tables and figures:** `Rscript papers/p1/R/p1_tables_part1.R`,
  `Rscript papers/p1/R/p1_figures.R`, `Rscript papers/p1/R/p1_impact_bias.R`.
- **The full simulation:** `R/14_extension_run.R` (see its header for the run modes). Its check X3
  reads P0's `results/power_study/replications.rds`, which is not in this repository: it is in P0's
  Zenodo archive, https://doi.org/10.5281/zenodo.24447164.

## Related work

- **P0** (the earlier power study): Wang, Q. (2026). *A wider window, the same wall: Two decades of
  item-level DIF tests for binary items* [Computer software]. Zenodo.
  https://doi.org/10.5281/zenodo.24447164; preprint https://doi.org/10.31234/osf.io/57m9y.
  `results/power_study/rates.csv` is P0's output, copied unchanged.

## How to cite

Wang, Q. (2026). *When groups differ: A registered simulation of DIF tests for binary items under unequal groups, unequal discrimination and impact* [Computer software]. Zenodo.
DOI to be assigned at the first release. Registration: https://osf.io/35nvh/.

Citation metadata: [`CITATION.cff`](CITATION.cff).

## Licence

Code: MIT ([`LICENSE`](LICENSE)). Report, supplement, figures and documentation: CC BY 4.0
([`LICENSE-report`](LICENSE-report)).

The report is kept out of the Zenodo archive (`report/ export-ignore` in `.gitattributes`): it
goes to a preprint server first, and the archive will link to the preprint.
