# When Groups Differ in Size and Ability: A Registered Simulation of 13 Methods for Detecting DIF in Short Binary Scales

[![R 4.3.3 and 4.5.1](https://img.shields.io/badge/R-4.3.3_%7C_4.5.1-276DC3?logo=r&logoColor=white)](#computational-requirements) [![Study design: ADEMP](https://img.shields.io/badge/study_design-ADEMP-5B3A8C)](papers/p1/protocol/p1_simulation_ADEMP.md) [![Preprint: PsyArXiv](https://img.shields.io/badge/preprint-PsyArXiv-B31B1B)](https://doi.org/10.31234/4dhew) [![Registered on OSF](https://img.shields.io/badge/OSF-registered-1F78B4)](https://osf.io/35nvh/) [![Code license: MIT](https://img.shields.io/badge/code-MIT-2E7D32)](LICENSE) [![Paper license: CC BY 4.0](https://img.shields.io/badge/paper-CC_BY_4.0-A0522D)](LICENSE-report)

[Qiu Wang](https://orcid.org/0000-0003-1635-8050), Syracuse University · Version 1.0.2 · December 2026 · Code DOI: [10.5281/zenodo.25743229](https://doi.org/10.5281/zenodo.25743229)

**[Read the paper](report/paper.pdf)** · **[Preprint on PsyArXiv](https://doi.org/10.31234/4dhew)** · **[Supplement](report/supplement.pdf)** · [Registration](https://osf.io/35nvh/)

An item shows *differential item functioning* (DIF) when people with the same ability, but from different groups, have different chances of endorsing it. This study compares 13 methods for finding DIF in scales of ten yes/no items, when one group is small and the groups may also differ in mean ability (*impact*).

- **What is here:** the paper, its supplement, the R code and the stored results behind every table and figure.
- **R code from the earlier study:** three files are unchanged copies from [dif-power-binary-items](https://github.com/wangqiu-syr/dif-power-binary-items) ([Wang, 2026b](https://doi.org/10.5281/zenodo.24447164)): [`R/functions.R`](R/functions.R), [`R/power/pilot_methods.R`](R/power/pilot_methods.R) and [`R/power/study_methods.R`](R/power/study_methods.R). The data generation and methods 1 to 10 build on them. The report of that study is [Wang (2026a)](https://doi.org/10.31234/osf.io/57m9y).
- **New R code in this study:** the data generation with unequal slopes and unequal groups, the DIF estimates for methods 1 to 10, the added methods 11 to 13 and the power calculations ([`R/power/`](R/power/)), the simulation ([`R/14_extension_run.R`](R/14_extension_run.R)), and the scripts for the tables and figures ([`R/paper/`](R/paper/)).

## Key findings

- **The smaller group limits the power.** With equal slopes and equal means, groups of 250 and 50 had the power of two groups of 83, and groups of 400 and 100 had the power of two groups of 160 (the harmonic means).
- **Not knowing which items are free of DIF costs power when DIF favors one group.** With equal slopes, equal means and DIF of 0.8 logits in three items, tests that remove flagged items from the anchor had 27% to 37% less power than a test with a known anchor at 50 per group, and 3% to 6% less at 250. When the DIF items favored different groups, the cost was close to zero.
- **Unequal slopes combined with impact create false DIF** in tests that assume equal slopes, even with a known anchor. Methods that estimate both the slopes and the difference in means showed little or none.
- **Three methods work only when the groups have equal means:** the baseline MIMIC model, logistic regression on the rest score and BROCA-DIF. With equal slopes, no DIF in any item and an impact of 0.5 standard deviations, they flagged 8% to 60% of the items.

## In practice

These steps are for a short binary scale and two groups. Section 4.5 of the [paper](report/paper.pdf) gives the full version and its limits.

1. **Plan** with the harmonic mean of the two group sizes, and add new respondents to the smaller group first.
2. **Treat this power as an upper limit** when DIF may favor one group, because it assumes a known anchor.
3. **Look for items without DIF** in outside evidence, such as item content or earlier studies, before searching for an anchor in the same data. This step was not tested in the study.
4. **Allow for unequal means and slopes.** When both may differ, use a method that estimates both, such as M-SP or the 2PL likelihood ratio test.
5. **Treat a flag as a reason to examine the item,** and not as proof of DIF.

## Results

![Type I error, false positives, relative power and AUC of the 13 methods](results/paper/figures/figure2.png)

*Figure 2 of the paper. Orange marks error rates above .05 and purple marks rates below it. Darker blue marks higher power relative to the known anchor and a better ranking of items (AUC). Each value is a mean over three group sizes.* The Type I error averages all ten items, which can hide an error in some of them: with unequal slopes and impact the CML LRT has .061 in this figure, but it flagged .108 of the low-slope items at 400 + 100 (Figure 5).

| Registered hypothesis | Status | Evidence |
|---|---|---|
| **1.** Unequal groups have the power of balanced groups of the harmonic-mean size | Supported | Known anchor, simulated against computed power: .529 against .531 (250 + 50), .794 against .803 (400 + 100) |
| **2.** With unequal slopes and impact, MH and the CML LRT find false DIF in items without DIF, and M-SP does not | Partly supported | The CML LRT meets every rule. MH misses the rule for the error rate |
| **3.** In the same setting, the Rasch tree splits too often | Supported | Split rates .090, .067 and .110, against computed rates of .092, .072 and .095 |

All other comparisons are exploratory. The signs in one rule of Hypothesis 2 were corrected after the simulation, because the script for the predictions had reversed the group difference (Section S4 of the supplement; [registration update](docs/protocols/p1_osf_update_2026-11-25.md)).

*Short names.* MH = Mantel–Haenszel test; CML LRT = conditional maximum likelihood ratio test; MIMIC = multiple indicators, multiple causes model; M-SP = MIMIC with scale purification; 2PL = two-parameter logistic model; BROCA = Bayesian receiver operating characteristic analysis; AUC = area under the ROC curve; θ = ability. The other names are explained in Table 5 of the paper.

## Study design

The simulation has 60 conditions with 300 replications each (100 for the 2PL likelihood ratio test). Forty conditions (Block A) repeat the design of [Wang (2026a)](https://doi.org/10.31234/osf.io/57m9y) and share nearly all its data sets, and 20 conditions with unequal groups or unequal slopes (Block B) are new. All data are simulated.

![What DIF is, what impact is, and four challenges in testing for DIF](results/paper/figures/figure1.png)

*Figure 1 of the paper. All values are computed from the model.*

## Reproduce

Run every command from the repository root. The tables and figures come from the stored results in about one minute:

```bash
Rscript R/paper/relative_power_mcse.R
Rscript R/paper/interpolated_power.R
Rscript R/paper/anchor_content.R
Rscript R/paper/auc.R
Rscript R/paper/figure1.R
Rscript R/paper/figures.R
Rscript R/paper/figureS1.R
Rscript R/paper/figureS3.R
Rscript R/paper/tables.R
Rscript R/paper/text_numbers.R
```

Summaries (2.5 minutes) and the 35 unit tests:

```bash
Rscript R/15_extension_summary.R
Rscript tests/test_extension.R
```

<details>
<summary><b>Show the commands for the full simulation</b></summary>

These commands overwrite the stored results, so work in a copy. Finished
replications are skipped when a run is started again. The numbers are cores and replications.

```bash
Rscript R/13_extension_predict.R              # values computed in advance, corrected version
Rscript R/14_extension_run.R run 4 300        # methods 1 to 10, 12 and 13
Rscript R/14_extension_run.R combine
Rscript R/14_extension_run.R run11 4 100      # method 11
Rscript R/14_extension_run.R combine11
Rscript R/16_method11.R restore               # stored second run of method 11, needed by the next check
Rscript R/18_method11_aprime.R run 4          # method 11, corrected estimates
Rscript R/18_method11_aprime.R guard run
Rscript R/18_method11_aprime.R combine
Rscript R/15_extension_summary.R              # summaries, then the scripts in R/paper/
```

The second run of method 11 cannot be repeated with the current code as it is. The note at the top of
`R/16_method11.R` gives the reason. Its results are stored.

</details>

## Computational requirements

<details>
<summary><b>Show software, seeds, run time and storage</b></summary>

### Software

| Part | Software |
|---|---|
| Methods 1 to 10, 12 and 13 | R 4.3.3 with lavaan 0.6-17, psychotree 0.16-0 and psychotools 0.7-3, on Linux ([record](results/power_extension/run_sessionInfo.txt)) |
| Method 11 (2PL IRT LRT), test results | R 4.5.1 with mirt 1.48, on Windows ([record](results/power_extension/runs_mirt_sessionInfo.txt)) |
| Method 11, estimates and second run | R 4.3.3 with mirt 1.48, on Linux ([record](results/power_extension/m11_aprime/sessionInfo_diff.txt)) |
| Summaries (`R/15_extension_summary.R`) | R 4.3.3, base R only ([record](results/power_extension/summary/summary_sessionInfo.txt)) |
| Tables and figures (`R/paper/`) | R 4.5.1 with ggplot2 4.0.3, patchwork 1.3.2 and ragg 1.5.2, and the font Arial |

```r
install.packages(c("lavaan", "psychotree", "psychotools", "mirt", "ggplot2", "patchwork", "ragg"))
```

### Controlled randomness

The scripts set their own seeds. Condition *c* is numbered 1 to 60 and replication *r* 1 to 300.

| Part | Script | Seeds |
|---|---|---|
| Data sets, Block A (*c* = 1–40) | `R/14_extension_run.R` | 20261122 + 1000*c* + *r* |
| Data sets, Block B (*c* = 41–60) | `R/14_extension_run.R` | 20261121 + 1000*c* + *r* |
| Ties in anchortest | `R/14_extension_run.R` | seed of the data set + 7 |
| Sampler of BROCA-DIF | `R/14_extension_run.R` | seed of the data set + 13 |
| Method 11, second run and corrected rerun | `R/16_method11.R`, `R/18_method11_aprime.R` | the same data sets, and no seed of their own |
| Bootstrap for size-adjusted power | `R/15_extension_summary.R` | 20261123 |
| Bootstrap check of the MCSE of relative power | `R/paper/relative_power_mcse.R` | 20261225 |

### Memory, run time and storage

| Step | Run time |
|---|---|
| Tables and figures from the stored results | about 1 minute |
| Summaries from the stored results | 2.5 minutes |
| Methods 1 to 10, 12 and 13 (300 replications) | 25.4 CPU hours, or about 6.3 hours on 4 cores |
| Method 11 (100 replications) | 11.2 hours on 11 cores |
| Method 11, second run (300 replications) | 101 CPU hours, or about 25.2 hours on 4 cores |
| Method 11, corrected rerun of the estimates (100 replications) | 10.8 hours on 4 cores |

Memory use was not recorded. The repository takes about 80 MB.

### What is not in this repository

- **One file per replication** (the `runs` folders). The combined files hold the same results.
- **`results/power_study/replications.rds`** of [Wang (2026a)](https://doi.org/10.31234/osf.io/57m9y). Only a check of the code (`x3` and
  `x3ext` in `R/14_extension_run.R`) reads it. It is in the archive of that study:
  https://doi.org/10.5281/zenodo.24447164.

</details>

## Tables and figures

<details>
<summary><b>Show each table and figure with its script</b></summary>

Scripts are in `R/paper/`, tables in `results/paper/` and figures in `results/paper/figures/` (as
.png and .pdf). Tables without a script describe the design or the methods.

| Exhibit | Content | Script | Output |
|---|---|---|---|
| Table 1 | Purposes, questions, aims and methods | none (text) | none |
| Table 2 | Rules for evaluating the hypotheses | none (text) | none |
| Table 3 | Design of the simulation | none (text) | none |
| Table 4 | Null hypotheses and estimand | none (text) | none |
| Table 5 | The 13 methods by purpose | none (text) | none |
| Table 6 | Outcomes of a test for one item | none (text) | none |
| Table 7 | Expected and simulated power with unequal groups | `tables.R` | `table7.csv` |
| Table 8 | Status of the hypotheses | `tables.R` | `table8.csv` |
| Table 9 | Summary by method | `tables.R` | `table9.csv` |
| Figure 1 | What DIF and impact are, and four challenges | `figure1.R` | `figure1` |
| Figure 2 | Error, power and ranking of the 13 methods | `figures.R` | `figure2` |
| Figure 3 | Power by harmonic-mean group size | `figures.R` | `figure3` |
| Figure 4 | Relative power and false positives | `figures.R` | `figure4` |
| Figure 5 | Type I error by item slope, and splits of the Rasch tree | `figures.R` | `figure5` |
| Figure 6 | Bias and coverage for items without DIF | `figures.R` | `figure6` |
| Table S1 | Deviations and additions, with their effects | none (text) | none |
| Table S2 | Mean DIF estimate by item | `tables.R` | `tableS2.csv` |
| Table S3 | Area under the ROC curve | `tables.R` | `tableS3.csv` |
| Table S4 | Relative power and false positives, DIF of 0.5 logits | `tables.R` | `tableS4.csv` |
| Table S5 | 2PL IRT LRT with 100 and with 300 replications | `tables.R` | `tableS5.csv` |
| Table S6 | Mean DIF estimate and Type I error by slope | `tables.R` | `tableS6.csv` |
| Figure S1 | BROCA-DIF minus logistic regression | `figureS1.R` | `figureS1` |
| Figure S2 | ROC curves of the 13 methods | `auc.R` | `figureS2` |
| Figure S3 | What a slope is, and how the methods treat it | `figureS3.R` | `figureS3` |

The values plotted in Figures 2 to 6 are in `figure_values.csv`, and those in Figure S3 are in
`figureS3_values.csv`.

</details>

## Repository layout

<details>
<summary><b>Show the files and folders</b></summary>

| Path | Contents |
|---|---|
| `report/` | The paper (`paper.pdf`) and the supplement (`supplement.pdf`), the text of both (`paper.md`, `supplement.md`), and the full record of deviations (`supplement_deviations.md`) |
| `R/13_extension_predict_registered.R`, `R/13_extension_predict.R` | Values computed in advance: the registered version and the corrected version |
| `R/14_extension_run.R` | The simulation |
| `R/15_extension_summary.R` | Error rates, power, bias, coverage and the rules of the hypotheses |
| `R/16_method11.R` to `R/18_method11_aprime.R` | Method 11: second run, comparison of the two runs, corrected estimates |
| `R/19_s2_summary_diff.R`, `R/20_s3_checks.R` | Checks of the summaries |
| `R/functions.R`, `R/power/` | Data generation, the methods and the power calculations. `functions.R`, `pilot_methods.R` and `study_methods.R` are unchanged copies from [Wang (2026b)](https://doi.org/10.5281/zenodo.24447164) |
| `R/paper/` | Scripts for the tables and figures |
| `results/power_extension/` | Stored results of the simulation, logs and session information. `summary/` has the rates and estimates with their MCSE |
| `results/power_study/rates.csv` | Rates of [Wang (2026a)](https://doi.org/10.31234/osf.io/57m9y) |
| `results/paper/` | Tables and figures of the paper |
| `papers/p1/protocol/` | The registered protocol |
| `docs/` | The records of the registration (`protocols/`) and the origin of each file (`provenance.md`) |
| `tests/` | Unit tests |

The registered predictions are in `results/power_extension/predictions.csv` and the corrected ones in `predictions_corrected.csv`. [`docs/provenance.md`](docs/provenance.md) says where each file comes from, and [`report/supplement_deviations.md`](report/supplement_deviations.md) is the full record of deviations.

</details>

## Related repository

The earlier study, with equal groups and equal slopes: [dif-power-binary-items](https://github.com/wangqiu-syr/dif-power-binary-items) (code: [Wang, 2026b](https://doi.org/10.5281/zenodo.24447164); report: [Wang, 2026a](https://doi.org/10.31234/osf.io/57m9y)).

## How to cite

The paper:

Wang, Q. (2026). *When groups differ in size and ability: A registered simulation of 13 methods for
detecting DIF in short binary scales* [Preprint]. PsyArXiv. https://doi.org/10.31234/4dhew

The code, the results and the supplement:

Wang, Q. (2026). *When groups differ in size and ability: A registered simulation of 13 methods for
detecting DIF in short binary scales* (Version 1.0.2) [Computer software].
Zenodo. https://doi.org/10.5281/zenodo.25743229

The Zenodo DOI stands for all versions and leads to the newest one. To cite version 1.0.0 only, use
https://doi.org/10.5281/zenodo.25743230. Citation metadata: [`CITATION.cff`](CITATION.cff).

## AI assistance

Code, analyses and drafts of this report were developed with Claude (Anthropic) as a coding and
writing assistant, under the author's direction. The author designed the study, checked the results
and is responsible for the content.

## License

Code: MIT ([`LICENSE`](LICENSE)). Paper, supplement, figures and documentation: CC BY 4.0 ([`LICENSE-report`](LICENSE-report)).

## References

Wang, Q. (2026a). *A wider window, the same wall: Two decades of item-level DIF tests for binary
items* [Preprint]. PsyArXiv. https://doi.org/10.31234/osf.io/57m9y

Wang, Q. (2026b). *A wider window, the same wall: Two decades of item-level DIF tests for binary
items* [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.24447164
