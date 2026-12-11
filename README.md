# Power analysis for DIF detection with binary items (P1)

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

1. **Power is set by the harmonic-mean group size, and an exact power analysis predicts it.** In 60
   conditions × 300 replications, every pooled quantity was within 1.4 Monte Carlo standard errors
   of its exact value. At 250 + 50 examinees, the purified CML likelihood-ratio test, purified
   Mantel–Haenszel (MH) and MIMIC with scale purification (M-SP) reached power of .40–.42, about
   .27 lower than at 150 + 150 (E1).
2. **Unequal slopes with impact create artificial DIF in Rasch-based tests.** The CML test showed
   about ±0.14 logits of artificial DIF, with Type I error up to .084; MH about half as much
   (.047–.056); M-SP held the level (E2). The Rasch tree split without DIF in up to 11% of
   replications (E3).
3. **Matching on the rest score fails under impact.** Logistic regression and BROCA-DIF had Type I
   error up to .229 and biased every item by about −0.35 to −0.41 logits, a bias that does not
   shrink with n. MIMIC without the impact path reached .603.
4. **A 2PL IRT likelihood-ratio test offered no gain** over M-SP or MH.

## Layout

| Folder | Contents |
|---|---|
| `R/13_extension_predict.R` | exact predictions (corrected focal-group orientation; see below) |
| `R/13_extension_predict_registered.R` | the version that computed the registered predictions |
| `R/14_extension_run.R` | the run script (methods 1–13, checks X1–X3, pilot and full run) |
| `R/15_extension_summary.R` | rates, MCSEs, hypotheses and exhibits' input tables |
| `R/16`–`R/20` | method 11 (`mirt`) runs, its platform comparison and A′ rerun, summary diffs and S3 checks |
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
  0.6-17, psychotree 0.16-0, psychotools 0.7-3 and ggplot2 3.4.4. Method 11: R 4.5.1 with `mirt`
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

Wang, Q. (2026). *Power analysis for DIF detection with binary items* [Computer software]. Zenodo.
DOI to be assigned at the first release. Registration: https://osf.io/35nvh/.

Citation metadata: [`CITATION.cff`](CITATION.cff).

## Licence

Code: MIT ([`LICENSE`](LICENSE)). Report, supplement, figures and documentation: CC BY 4.0
([`LICENSE-report`](LICENSE-report)).

The report is kept out of the Zenodo archive (`report/ export-ignore` in `.gitattributes`): it
goes to a preprint server first, and the archive will link to the preprint.
