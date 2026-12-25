# Provenance

Every file in this repository was copied from the author's lab notebook (a private git repository,
`binary-dif-mimic-lrt-raschtree`) or written for this repository. No git history was carried over.

## Sources

| What | Lab-notebook source |
|---|---|
| Everything in the table below | branch `main` at commit `3e87634` (2026-12-08), copied unchanged; each file's blob hash matches `3e87634` |
| `R/13_extension_predict_registered.R` | `R/13_extension_predict.R` at tag `p1-registered-5716f64` (commit `5716f64`, 2026-11-21 23:35 UTC), unchanged |
| `report/report.md` | `papers/p1/report/report.md` (V2) at commit `47bd734` (2026-12-10), with the NSDUH 2023 application removed: see below |
| `report/supplement_deviations.md` | `papers/p1/report/supplement_deviations.md` at commit `47bd734`, with its NSDUH lines removed or redirected to P2.1: the header (title and path), the source-table note, six source rows no longer cited (Andersen, Asparouhov & Muthén, Benjamini & Hochberg, SAMHSA, Uebelacker et al., Zwick 2012) and the NSDUH sessionInfo in the software note |
| `docs/protocols/prereg_evidence.md` | the two P1 sections (lines 43–115) of `docs/protocols/prereg_evidence.md` at `3e87634`, under a new heading; the citation of the raw GitHub push log replaced by "Raw GitHub push-event export retained by the author; available on request" |
| `CITATION.cff` | `CITATION.cff` at `3e87634`, rewritten for P1 |
| `LICENSE-report` | the lab notebook's `papers/p0/LICENSE-report` (CC BY 4.0), with the file list changed for P1 |
| `README.md`, `docs/provenance.md`, `.gitignore`, `.gitattributes` (the GitHub-created file, extended), `.zenodo.json` (draft), `report/check/number_check.R`, `report/check/number_check.txt` | written for this repository |

## Tags and registration

| Record | Value |
|---|---|
| Tag `p1-registered-5716f64` | commit `5716f64`: the protocol and predictions as registered |
| Tag `p1-runscript-cc47a17` | commit `cc47a17` (2026-11-22 02:00 UTC): the first commit of the run script `R/14_extension_run.R` |
| Correction of R/13 | commit `dae28be` (2026-11-22 22:51 UTC): focal group at N(−μ, 1) |
| OSF registration | https://osf.io/35nvh/, registered 2026-11-21 |
| OSF note | `docs/protocols/p1_osf_note_2026-11-22.md`, 2026-11-22; SHA-256 `f3664b20ba49d284b178554214fc8b827231144cf0c2e1b2a88f58a6d43b93ba` (LF line endings; `.gitattributes` keeps them) |
| OSF update | made 2026-11-25, submitted 2026-11-30, approved by 2026-12-02 (`docs/protocols/p1_osf_update_2026-11-25.md`) |

The protocol file and `results/power_extension/predictions.csv` are identical to their versions at
`5716f64` (same git blobs).

## The report

`report/report.md` is V2 (`47bd734`) without its section 4 (the NSDUH 2023 application, which
belongs to P2.1). NSDUH was also taken out of the title, the header, the abstract, the keywords,
the introduction (its third question), the Discussion (three paragraphs, four limitations, and the NESARC sentence of a fifth),
the Conclusions (second paragraph), the data and code availability section and the reference list
(six entries cited only in that section). Discussion and Conclusions are renumbered 4 and 5. Tables
1–8 and Figures 1–4 keep their numbers. Figure links point to `papers/p1/results/`. No simulation
number was changed: `report/check/number_check.txt` lists the check and every edited line.

V2 was taken from a working branch of the lab notebook, commit `47bd734` only (three files, by
`git show`). Nothing else from that branch is in this repository.

## Changes after the first commit

2026-12-10, in this repository (not in the lab notebook):
- **Recommendation table and key findings.** `report/report.md` opens §3 with a new Table 3 (each
  method's rating by condition, with its note) and five key findings. The abstract is rewritten
  around the findings. The former Tables 3–8 are renumbered 4–9, here and in
  `report/supplement_deviations.md`. The README's key findings and recommendation table follow the
  report. `report/check/number_check.R` gained a Part 2 that recomputes every Table 3 cell and the
  findings' derived numbers from `results/power_extension/summary/rates.csv` and
  `rates_slope_2pl.csv`.
- **P0's method names.** Method labels in the report, the README and the figures follow P0's report,
  Table 7 (method 3: "MIMIC, baseline specification"), except that method 8 is "Rasch tree +
  anchortest", without P0's "(baseline)". In Table 3, anchortest without the tree's gate is rated partly
  for 2PL items without impact, as the table's rule requires (its lowest- or highest-slope items reach .078). `papers/p1/R/p1_figures.R` changed in its
  labels only, plus two layout fixes: Figure 4's legend has four rows, and Figure 2's x-axis limits
  are unnamed so that ggplot2 4 keeps the slope labels. Figures 1, 2 and 4 (PNG and PDF) were
  re-rendered in R 4.5.1 with ggplot2 4.0.3 and the original font (DejaVu Sans);
  `papers/p1/results/p1_figures_rerender_sessionInfo.txt` records the run. The blob hashes in the
  table below no longer hold for `p1_figures.R` and the six re-rendered figure files; Figure 3 and
  the other files in `papers/p1/results/` are unchanged.
- **Title and rating symbols.** The title is now "When groups differ: A registered simulation of DIF
  tests for binary items under unequal groups, unequal discrimination and impact" (README, report,
  `CITATION.cff`, `.zenodo.json`). The ratings in Table 3 and the README use ✅ recommended,
  ⚠️ partly and ❌ not recommended.

2026-12-11:
- **Findings, rule and terms.** Findings 1, 3 and 4 (README, abstract, report §3) state the tree's
  Type I error over all ten items (.022; single items up to .037, from `item_rates.csv`) and its
  power at 50 per group with mixed DIF and at 250 per group. "Extreme-slope items" now means only
  the six-item pool of hypothesis E2; Table 3's brackets are "the items with the lowest or highest
  slope", and the note says where each maximum lies. The rating rule checks those items for
  inflation only (not above .065); no rating changed. The Table 3 note states that method 11 ran 100
  replications. `report/check/number_check.R` recomputes the new numbers.

## P0 files

`R/functions.R`, `R/power/pilot_methods.R` and `R/power/study_methods.R` are frozen copies of P0
code, used by `R/14_extension_run.R` and the tests. `results/power_study/rates.csv` is P0's output
(lab-notebook commit `29dc42a`, 2026-11-19), used in Table 2. P0: https://doi.org/10.5281/zenodo.24447164.

## Not included

- The raw GitHub push-event export (2026-11-22), which backs the push times in
  `prereg_evidence.md`: it names the private lab-notebook repository. The author retains it; it is
  available on request.
- P0's `results/power_study/replications.rds`, read by check X3 in `R/14_extension_run.R`: it is
  in P0's archive, https://doi.org/10.5281/zenodo.24447164.

## Files copied from `3e87634`

| File | Last lab-notebook commit that changed it | Blob (git) |
|---|---|---|
| `docs/protocols/p1_osf_note_2026-11-22.md` | `c604308` (2026-11-22) | `4865c3ed6f` |
| `docs/protocols/p1_osf_update_2026-11-25.md` | `7c8e8bf` (2026-12-02) | `3110688a99` |
| `LICENSE` | `1340777` (2026-11-17) | `98ec43012d` |
| `papers/p1/protocol/p1_simulation_ADEMP.md` | `5716f64` (2026-11-21) | `4d9c0a81cc` |
| `papers/p1/R/p1_figures.R` | `ebb28cb` (2026-12-08) | `98724a8afa` |
| `papers/p1/R/p1_impact_bias.R` | `fce1459` (2026-11-24) | `727e30636e` |
| `papers/p1/R/p1_tables_part1.R` | `11c05a9` (2026-11-24) | `72d620657c` |
| `papers/p1/results/figure1_power_neq.pdf` | `ebb28cb` (2026-12-08) | `19b4533751` |
| `papers/p1/results/figure1_power_neq.png` | `ebb28cb` (2026-12-08) | `0bd746ca54` |
| `papers/p1/results/figure2_type1_slope.pdf` | `58c3ce1` (2026-12-08) | `ae2e6db6fc` |
| `papers/p1/results/figure2_type1_slope.png` | `58c3ce1` (2026-12-08) | `4328489380` |
| `papers/p1/results/figure3_broca_vs_lr.pdf` | `da81f1d` (2026-11-24) | `28d2bda85a` |
| `papers/p1/results/figure3_broca_vs_lr.png` | `6309220` (2026-11-24) | `20f05161cd` |
| `papers/p1/results/figure4_aim4_clean_bias.pdf` | `e4d9069` (2026-12-08) | `5846b9f050` |
| `papers/p1/results/figure4_aim4_clean_bias.png` | `e4d9069` (2026-12-08) | `60118d4231` |
| `papers/p1/results/impact_bias_by_anchor.csv` | `fce1459` (2026-11-24) | `b9451e26ed` |
| `papers/p1/results/impact_bias_mimic_check.csv` | `fce1459` (2026-11-24) | `6a50b04fe3` |
| `papers/p1/results/impact_bias_population.csv` | `fce1459` (2026-11-24) | `e2550cfe41` |
| `papers/p1/results/impact_bias_posterior_theta.csv` | `fce1459` (2026-11-24) | `37d2021345` |
| `papers/p1/results/impact_bias_purification_pilot.csv` | `fce1459` (2026-11-24) | `d2f5e313a1` |
| `papers/p1/results/impact_bias_sessionInfo.txt` | `fce1459` (2026-11-24) | `9851d78c7b` |
| `papers/p1/results/impact_bias_vs_sim.csv` | `fce1459` (2026-11-24) | `47c9feb1b3` |
| `papers/p1/results/p1_figures_sessionInfo.txt` | `17252b9` (2026-11-24) | `28f3da1edb` |
| `papers/p1/results/p1_tables_part1_sessionInfo.txt` | `d860363` (2026-11-24) | `7e0de6bc36` |
| `papers/p1/results/report_tables_part1.md` | `492be81` (2026-12-07) | `b576c6077c` |
| `R/13_extension_predict.R` | `dae28be` (2026-11-22) | `d34d4a2152` |
| `R/14_extension_run.R` | `570ee61` (2026-11-23) | `346830cd1e` |
| `R/15_extension_summary.R` | `e4d9069` (2026-12-08) | `92d850c629` |
| `R/16_method11.R` | `b1c7bd8` (2026-12-06) | `16bde14b46` |
| `R/17_m11_platform_compare.R` | `267029b` (2026-12-06) | `044e543e0c` |
| `R/18_method11_aprime.R` | `d44ee7d` (2026-12-06) | `eb6d9fc12d` |
| `R/19_s2_summary_diff.R` | `a702dfb` (2026-12-07) | `1da654f488` |
| `R/20_s3_checks.R` | `ebb28cb` (2026-12-08) | `59866d7ab5` |
| `R/functions.R` | `31c9fe6` (2026-11-17) | `a4934d8a4b` |
| `R/power/exact_power.R` | `e2ae5a1` (2026-11-19) | `dd84ba09d6` |
| `R/power/extension_methods.R` | `c59619b` (2026-11-23) | `8bb66bc2ca` |
| `R/power/pilot_methods.R` | `df085ca` (2026-11-19) | `e6cd9bd070` |
| `R/power/study_methods.R` | `93760a5` (2026-11-19) | `bb8ce30074` |
| `results/power_extension/cells.csv` | `cc47a17` (2026-11-22) | `72a517b861` |
| `results/power_extension/checksums.csv` | `cc47a17` (2026-11-22) | `54be3e5b33` |
| `results/power_extension/m11_aprime/2026-12-06_aprime_specification.md` | `d44ee7d` (2026-12-06) | `178fe4cbec` |
| `results/power_extension/m11_aprime/checkpoint/manifest.csv` | `a2d038e` (2026-12-07) | `4baa34dd31` |
| `results/power_extension/m11_aprime/checkpoint/part_001.rds` | `46df49d` (2026-12-06) | `c1b4f02f55` |
| `results/power_extension/m11_aprime/checkpoint/part_002.rds` | `25285b3` (2026-12-07) | `06d8f2551f` |
| `results/power_extension/m11_aprime/checkpoint/part_003.rds` | `30b69e5` (2026-12-07) | `4bb2bc60d6` |
| `results/power_extension/m11_aprime/checkpoint/part_004.rds` | `27fd02b` (2026-12-07) | `fcf5aff793` |
| `results/power_extension/m11_aprime/checkpoint/part_005.rds` | `0885df1` (2026-12-07) | `53241157b5` |
| `results/power_extension/m11_aprime/checkpoint/part_006.rds` | `5cd4b86` (2026-12-07) | `02866da767` |
| `results/power_extension/m11_aprime/checkpoint/part_007.rds` | `474fa96` (2026-12-07) | `9fb3aea2b1` |
| `results/power_extension/m11_aprime/checkpoint/part_008.rds` | `a2d038e` (2026-12-07) | `b80e6e36e8` |
| `results/power_extension/m11_aprime/diagnostics_by_cell.csv` | `9762298` (2026-12-07) | `ee7a1455f2` |
| `results/power_extension/m11_aprime/guard_pilot.txt` | `a7c4ef5` (2026-12-06) | `b1d19217eb` |
| `results/power_extension/m11_aprime/guard_run.txt` | `a2d038e` (2026-12-07) | `c47becb5fd` |
| `results/power_extension/m11_aprime/guard_test.txt` | `0d65f5e` (2026-12-06) | `a7e2f30d03` |
| `results/power_extension/m11_aprime/pilot_log.txt` | `a7c4ef5` (2026-12-06) | `afbbb3507c` |
| `results/power_extension/m11_aprime/replications_m11_aprime.rds` | `9762298` (2026-12-07) | `1a5c48084c` |
| `results/power_extension/m11_aprime/replications_m11_aprime_info.csv` | `9762298` (2026-12-07) | `ea15886cd5` |
| `results/power_extension/m11_aprime/run_log.txt` | `a2d038e` (2026-12-07) | `22ad75a4a7` |
| `results/power_extension/m11_aprime/s2_summary_diff.txt` | `492be81` (2026-12-07) | `4c5740b89f` |
| `results/power_extension/m11_aprime/sessionInfo_diff.txt` | `d44ee7d` (2026-12-06) | `fa5c00cd6d` |
| `results/power_extension/m11_aprime/test_log.txt` | `0d65f5e` (2026-12-06) | `4222f75000` |
| `results/power_extension/m11_aprime/unit_test.txt` | `d44ee7d` (2026-12-06) | `877d9a51a5` |
| `results/power_extension/m11_checkpoint/manifest.csv` | `7e98fa8` (2026-12-05) | `c55199dffc` |
| `results/power_extension/m11_checkpoint/part_001.rds` | `816e54d` (2026-12-04) | `538c5b06dc` |
| `results/power_extension/m11_checkpoint/part_002.rds` | `8fe50ae` (2026-12-04) | `b305185c7e` |
| `results/power_extension/m11_checkpoint/part_003.rds` | `3cb8710` (2026-12-04) | `30a9ae1699` |
| `results/power_extension/m11_checkpoint/part_004.rds` | `ba5c6cc` (2026-12-04) | `d2cc78d563` |
| `results/power_extension/m11_checkpoint/part_005.rds` | `1d134a0` (2026-12-05) | `f9af426e4c` |
| `results/power_extension/m11_checkpoint/part_006.rds` | `13635c0` (2026-12-05) | `a0fe75daed` |
| `results/power_extension/m11_checkpoint/part_007.rds` | `1b89b6d` (2026-12-05) | `f14d7323b2` |
| `results/power_extension/m11_checkpoint/part_008.rds` | `fe9d851` (2026-12-05) | `3b1fa45c37` |
| `results/power_extension/m11_checkpoint/part_009.rds` | `ec7aea6` (2026-12-05) | `3428fa1544` |
| `results/power_extension/m11_checkpoint/part_010.rds` | `4b8d979` (2026-12-05) | `81c6790eae` |
| `results/power_extension/m11_checkpoint/part_011.rds` | `815a728` (2026-12-05) | `e7cd0b4cde` |
| `results/power_extension/m11_checkpoint/part_012.rds` | `07b5fa2` (2026-12-05) | `dfc7a962b2` |
| `results/power_extension/m11_checkpoint/part_013.rds` | `9b95423` (2026-12-05) | `46cb59b7f3` |
| `results/power_extension/m11_checkpoint/part_014.rds` | `93e8471` (2026-12-05) | `6d8b6b7b50` |
| `results/power_extension/m11_checkpoint/part_015.rds` | `8a7339c` (2026-12-05) | `bab7d51feb` |
| `results/power_extension/m11_checkpoint/part_016.rds` | `0f7602d` (2026-12-05) | `e80f4b4f1f` |
| `results/power_extension/m11_checkpoint/part_017.rds` | `a6cdc4c` (2026-12-05) | `e6496aec91` |
| `results/power_extension/m11_checkpoint/part_018.rds` | `7e98fa8` (2026-12-05) | `1f013a85fe` |
| `results/power_extension/m11_pilot_completion.csv` | `816e54d` (2026-12-04) | `240b5148fe` |
| `results/power_extension/m11_pilot_log.txt` | `816e54d` (2026-12-04) | `0d56e77fda` |
| `results/power_extension/m11_pilot_report.txt` | `816e54d` (2026-12-04) | `bb473f458d` |
| `results/power_extension/m11_pilot_timing_by_cell.csv` | `816e54d` (2026-12-04) | `3d8eb7c2ff` |
| `results/power_extension/m11_platform_compare/by_cell.csv` | `267029b` (2026-12-06) | `16397481a3` |
| `results/power_extension/m11_platform_compare/compare.txt` | `267029b` (2026-12-06) | `2c055b70b1` |
| `results/power_extension/m11_platform_compare/s1_checks.txt` | `267029b` (2026-12-06) | `c9f734d7de` |
| `results/power_extension/m11_platform_compare/sessionInfo.txt` | `267029b` (2026-12-06) | `dc236829a3` |
| `results/power_extension/m11_run_checks.txt` | `142f797` (2026-12-05) | `ff2f364ae8` |
| `results/power_extension/m11_run_completion.csv` | `142f797` (2026-12-05) | `fabb1b7d10` |
| `results/power_extension/m11_run_log.txt` | `7e98fa8` (2026-12-05) | `2c86ca0bdb` |
| `results/power_extension/m11_run_report.txt` | `142f797` (2026-12-05) | `ce91246dca` |
| `results/power_extension/m11_run_timing_by_cell.csv` | `142f797` (2026-12-05) | `46d479304f` |
| `results/power_extension/m11_test_log.txt` | `e9ca82c` (2026-12-04) | `105ce3d77a` |
| `results/power_extension/mirt_check11.csv` | `e7cc436` (2026-11-22) | `1acbc5eaf1` |
| `results/power_extension/mirt_check11_log.txt` | `e7cc436` (2026-11-22) | `8bf7d8b375` |
| `results/power_extension/mirt_pilot_completion.csv` | `08d533c` (2026-11-23) | `8ebc325ac8` |
| `results/power_extension/mirt_pilot_log.txt` | `08d533c` (2026-11-23) | `1cab81c95f` |
| `results/power_extension/mirt_pilot_projection.csv` | `08d533c` (2026-11-23) | `946ef4924e` |
| `results/power_extension/mirt_pilot_timing_by_cell.csv` | `08d533c` (2026-11-23) | `e813b87c9f` |
| `results/power_extension/pilot_broca_rhat.csv` | `cc47a17` (2026-11-22) | `44d2be2928` |
| `results/power_extension/pilot_completion.csv` | `cc47a17` (2026-11-22) | `7ed91d595a` |
| `results/power_extension/pilot_log.txt` | `da64540` (2026-11-22) | `747e3cb3f6` |
| `results/power_extension/pilot_projection.csv` | `da64540` (2026-11-22) | `b5c55863fb` |
| `results/power_extension/pilot_runs_mirt_sessionInfo.txt` | `08d533c` (2026-11-23) | `4f77c3f12f` |
| `results/power_extension/pilot_sessionInfo.txt` | `cc47a17` (2026-11-22) | `184b702e06` |
| `results/power_extension/pilot_timing_by_cell.csv` | `da64540` (2026-11-22) | `e8230f753a` |
| `results/power_extension/predictions.csv` | `e900fa6` (2026-11-21) | `93b1ac7205` |
| `results/power_extension/predictions_corrected.csv` | `dae28be` (2026-11-22) | `95f5432d4f` |
| `results/power_extension/predictions_corrected_log.txt` | `dae28be` (2026-11-22) | `3c6d9983e8` |
| `results/power_extension/predictions_log.txt` | `e900fa6` (2026-11-21) | `0456de7f8c` |
| `results/power_extension/replications.rds` | `aded6fc` (2026-11-23) | `df7616ea01` |
| `results/power_extension/replications_broca.rds` | `bd8ae1e` (2026-11-22) | `39a7c51fc7` |
| `results/power_extension/replications_info.csv` | `bd8ae1e` (2026-11-22) | `915726b505` |
| `results/power_extension/replications_m11.rds` | `142f797` (2026-12-05) | `e04c83e0a4` |
| `results/power_extension/replications_m11_info.csv` | `142f797` (2026-12-05) | `5c73a2dc33` |
| `results/power_extension/replications_mirt.rds` | `aded6fc` (2026-11-23) | `da485a206f` |
| `results/power_extension/replications_mirt_info.csv` | `aded6fc` (2026-11-23) | `d37f3c24b8` |
| `results/power_extension/replications_mirt_log.txt` | `aded6fc` (2026-11-23) | `da4728e20d` |
| `results/power_extension/run_broca_rhat.csv` | `9a59108` (2026-11-22) | `c312675578` |
| `results/power_extension/run_completion.csv` | `9a59108` (2026-11-22) | `ed5d269830` |
| `results/power_extension/run_log.txt` | `9a59108` (2026-11-22) | `26e7f80c74` |
| `results/power_extension/run_projection.csv` | `9a59108` (2026-11-22) | `d6d8a7c9ee` |
| `results/power_extension/run_sessionInfo.txt` | `9a59108` (2026-11-22) | `184b702e06` |
| `results/power_extension/run_timing_by_cell.csv` | `9a59108` (2026-11-22) | `5d8a639697` |
| `results/power_extension/runs_mirt_sessionInfo.txt` | `aded6fc` (2026-11-23) | `bde237e1a1` |
| `results/power_extension/summary/aim4_items.csv` | `492be81` (2026-12-07) | `fd0c79256b` |
| `results/power_extension/summary/aim4_pooled.csv` | `492be81` (2026-12-07) | `6880c98766` |
| `results/power_extension/summary/aim4_readme63.csv` | `dfc1f31` (2026-11-22) | `eb2f66210d` |
| `results/power_extension/summary/aim4_robust_nF50.csv` | `492be81` (2026-12-07) | `fef63dbe0d` |
| `results/power_extension/summary/aim5_broca_vs_lr.csv` | `dfc1f31` (2026-11-22) | `6e09ef8c9e` |
| `results/power_extension/summary/broca_diagnostics.csv` | `dfc1f31` (2026-11-22) | `f39fb0b0ad` |
| `results/power_extension/summary/exact_vs_simulated.csv` | `b8e1524` (2026-11-23) | `06fb9ba40a` |
| `results/power_extension/summary/fit_failures.csv` | `aded6fc` (2026-11-23) | `9113148298` |
| `results/power_extension/summary/hypotheses.csv` | `dae28be` (2026-11-22) | `f6e299a3af` |
| `results/power_extension/summary/hypotheses_verdicts.csv` | `e4d9069` (2026-12-08) | `0e4209c476` |
| `results/power_extension/summary/item_rates.csv` | `aded6fc` (2026-11-23) | `93d55ddff5` |
| `results/power_extension/summary/mh_population.csv` | `a3ff3a2` (2026-11-24) | `64ccde1e0c` |
| `results/power_extension/summary/prediction_correction.csv` | `dae28be` (2026-11-22) | `237e0b37c9` |
| `results/power_extension/summary/rates.csv` | `492be81` (2026-12-07) | `422849ba2c` |
| `results/power_extension/summary/rates_slope_2pl.csv` | `aded6fc` (2026-11-23) | `84d22db94d` |
| `results/power_extension/summary/replication_diagnostics.csv` | `dfc1f31` (2026-11-22) | `58a06e224f` |
| `results/power_extension/summary/summary_log.txt` | `e4d9069` (2026-12-08) | `5c389b5d83` |
| `results/power_extension/summary/summary_report.md` | `e4d9069` (2026-12-08) | `fb0d959133` |
| `results/power_extension/summary/summary_sessionInfo.txt` | `a3ff3a2` (2026-11-24) | `7e0de6bc36` |
| `results/power_extension/summary/tree_split.csv` | `dfc1f31` (2026-11-22) | `ba7f059d18` |
| `results/power_extension/summary_s3/s3_checks.txt` | `ebb28cb` (2026-12-08) | `063efb7262` |
| `results/power_extension/summary_s3/s3_summary_diff.txt` | `e4d9069` (2026-12-08) | `abb3e4c691` |
| `results/power_extension/unit_tests.csv` | `2420b2e` (2026-11-22) | `8abd37c695` |
| `results/power_extension/x1_endorsement.csv` | `cc47a17` (2026-11-22) | `0fe131905f` |
| `results/power_extension/x1_log.txt` | `cc47a17` (2026-11-22) | `60fa78242e` |
| `results/power_extension/x1_slopes.csv` | `cc47a17` (2026-11-22) | `5c04e65f78` |
| `results/power_extension/x2_laptop_log.txt` | `e7cc436` (2026-11-22) | `ac3fda28c6` |
| `results/power_extension/x2_log.txt` | `cc47a17` (2026-11-22) | `7fe3a8df39` |
| `results/power_extension/x3_by_method.csv` | `cc47a17` (2026-11-22) | `3e9442d596` |
| `results/power_extension/x3_log.txt` | `da64540` (2026-11-22) | `cfc40818a7` |
| `results/power_extension/x3ext_log.txt` | `f38fd33` (2026-11-22) | `ffa3312316` |
| `results/power_extension/x3ext_pilot_log.txt` | `e99df40` (2026-11-22) | `542b8df6a7` |
| `results/power_study/rates.csv` | `29dc42a` (2026-11-19) | `b2004ecb50` |
| `tests/test_extension.R` | `da64540` (2026-11-22) | `a04356b3b0` |
