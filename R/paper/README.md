# Scripts behind the paper and the supplement

Run every script from the repository root with R 4.3 or later. They read the saved results in `results/power_extension/` and `results/power_study/` and simulate nothing. All together they take about one minute.

They need the packages ggplot2, patchwork and ragg, and the font Arial. The stored output was made in R 4.5.1. With another font or another version of ggplot2 the figures can look slightly different, but the numbers do not change.

| Order | Script | Makes | In the paper or supplement |
|---|---|---|---|
| 1 | `relative_power_mcse.R` | `relative_power_mcse.csv` | Relative power and its MCSE: Figures 2 and 4, Tables 9 and S4, Section 3.3 |
| 2 | `interpolated_power.R` | `interpolated_power.csv` | Rule 1b, Section 3.2 (with and without impact), Section S10 |
| 3 | `anchor_content.R` | `anchor_content.csv`, `anchor_content_false_positives.csv`, `anchor_content_shift.csv` | DIF items remaining in the anchor, Section 3.3 |
| 4 | `auc.R` | `auc.csv`, `figureS2` | AUC in Figure 2, Table S3, Figure S2, Sections S6 and S7 |
| 5 | `figure1.R` | `figure1` | Figure 1 |
| 6 | `figures.R` (after 1 and 4) | `figure2` to `figure6`, `figure_values.csv` | Figures 2 to 6 |
| 7 | `figureS1.R` | `figureS1` | Figure S1, Section S6 |
| 8 | `figureS3.R` | `figureS3`, `figureS3_values.csv` | Figure S3 |
| 9 | `tables.R` (after 1, 4 and 8) | `table7.csv` to `table9.csv`, `tableS2.csv` to `tableS6.csv` | Tables 7 to 9 and S2 to S6 |
| 10 | `text_numbers.R` (after 1) | `text_numbers.csv` | Numbers in the text that are in no table, figure or summary file |

`figure_style.R` holds the shared style of the figures and is read by the other scripts. Tables are written to `results/paper/` and figures (.png and .pdf) to `results/paper/figures/`.

Tables 1 to 6 and S1 describe the design and the methods and hold no simulated result. All other numbers in the text are in `results/power_extension/summary/`, which `R/15_extension_summary.R` makes: rates in `rates.csv` and `rates_slope_2pl.csv`, bias and coverage in `aim4_pooled.csv` and `aim4_items.csv`, split rates in `tree_split.csv`, and computed values in `exact_vs_simulated.csv` and `mh_population.csv`.

**Values of Wang (2026a).** `interpolated_power.R` and `tables.R` read the balanced power of the earlier study from `results/power_study/rates.csv`. The file is in this repository. It is a copy from the archive of that study, https://doi.org/10.5281/zenodo.24447164.
