# P1 Part I: registered summary (methods 1–13)

Generated 2026-12-08 04:55 UTC by `R/15_extension_summary.R` from `results/power_extension/` (cells: all; size-adjusted MCSE bootstrap B = 1000, seed 20261123).

**Block A is not independent of P0.** Block A replication r ≤ 297 regenerates P0's replication r + 3; it is never pooled with P0 here, and this script reads no P0 result. Method 11 (`mirt`) ran on the author's laptop with 100 replications per condition, as the pilot decided under protocol §7.

## Verdicts (protocol §6)

| hypothesis | predictions | verdict | rules_passed |
| --- | --- | --- | --- |
| E1 | registered | Supported | (a) TRUE; (b) TRUE; (c) TRUE; (d) TRUE |
| E2 | registered (protocol section 6) | Not supported | CML (a) TRUE; CML (b) FALSE; CML (c) TRUE; CML (d) TRUE; MH (a) FALSE; MH (b) FALSE; MH (c) TRUE; MH (d) TRUE; M-SP (e) TRUE |
| E2 corrected | corrected, a deviation (R/13 bug fix; predictions_corrected.csv) | Partly supported | CML (a) TRUE; CML (b) TRUE; CML (c) TRUE; CML (d) TRUE; MH (a) FALSE; MH (b) TRUE; MH (c) TRUE; MH (d) TRUE; M-SP (e) TRUE |
| E3 | registered | Supported | (a) TRUE; (b) TRUE |

## Decision rules

Observed values are point estimates; only E1(a) uses the MCSE. E2 "pooled" Type I = the six extreme-slope items (i2, i4, i8, i3, i6, i9); E2(b) and (c) are checked at each size, E2(d) at μ = 0.5; E1(d) and E2(e) pool all ten (clean) items. "E2 corrected" rows use the corrected predictions (see below).

| H | rule | method | cell | quantity | observed | MCSE | criterion | pass |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| E1 | a | cml_oracle | 46 | power, i1/i5/i10, 250+50 | .529 | .017 | [.496, .566] | yes |
| E1 | a | cml_oracle | 54 | power, i1/i5/i10, 400+100 | .794 | .014 | [.776, .830] | yes |
| E1 | b | cml_purified | 46 | power, 250+50 | .422 | .019 | [.352, .452] | yes |
| E1 | b | cml_purified | 54 | power, 400+100 | .673 | .018 | [.655, .755] | yes |
| E1 | c | cml_purified | 18-46 | power 150+150 minus 250+50 | .264 | .027 | ≥ .125 | yes |
| E1 | d | cml_purified | 45 | Type I (10 items), no DIF, 250+50 | .044 | .004 | [.035, .065] | yes |
| E1 | d | cml_purified | 53 | Type I (10 items), no DIF, 400+100 | .044 | .004 | [.035, .065] | yes |
| E1 | b | mh_purified | 46 | power, 250+50 | .398 | .019 | [.352, .452] | yes |
| E1 | b | mh_purified | 54 | power, 400+100 | .659 | .019 | [.643, .743] | yes |
| E1 | c | mh_purified | 18-46 | power 150+150 minus 250+50 | .274 | .027 | ≥ .125 | yes |
| E1 | d | mh_purified | 45 | Type I (10 items), no DIF, 250+50 | .044 | .004 | [.035, .065] | yes |
| E1 | d | mh_purified | 53 | Type I (10 items), no DIF, 400+100 | .045 | .004 | [.035, .065] | yes |
| E1 | b | mimic_msp | 46 | power, 250+50 | .410 | .019 | [.349, .449] | yes |
| E1 | b | mimic_msp | 54 | power, 400+100 | .660 | .019 | [.648, .748] | yes |
| E1 | c | mimic_msp | 18-46 | power 150+150 minus 250+50 | .269 | .027 | ≥ .125 | yes |
| E1 | d | mimic_msp | 45 | Type I (10 items), no DIF, 250+50 | .049 | .004 | [.035, .065] | yes |
| E1 | d | mimic_msp | 53 | Type I (10 items), no DIF, 400+100 | .047 | .004 | [.035, .065] | yes |
| E2 | a | cml_purified | 43 | Type I, 6 extreme-slope items, mu 0.5, 150+150 | .072 | .006 | [.046, .106] | yes |
| E2 | a | cml_purified | 43 | Type I, 6 extreme-slope items, mu 0.5, 150+150 (above .065) | .072 | .006 | > .065 | yes |
| E2 | a | cml_purified | 51 | Type I, 6 extreme-slope items, mu 0.5, 250+50 | .059 | .006 | [.034, .094] | yes |
| E2 | a | cml_purified | 59 | Type I, 6 extreme-slope items, mu 0.5, 400+100 | .084 | .007 | [.048, .108] | yes |
| E2 | a | cml_purified | 59 | Type I, 6 extreme-slope items, mu 0.5, 400+100 (above .065) | .084 | .007 | > .065 | yes |
| E2 | b | cml_purified | 43 | mean est, high-slope items, mu 0.5, 150+150 | -.139 | .009 | > .000 | **no** |
| E2 | b | cml_purified | 43 | mean est, low-slope items, mu 0.5, 150+150 | .140 | .009 | < .000 | **no** |
| E2 | b | cml_purified | 51 | mean est, high-slope items, mu 0.5, 250+50 | -.140 | .012 | > .000 | **no** |
| E2 | b | cml_purified | 51 | mean est, low-slope items, mu 0.5, 250+50 | .152 | .012 | < .000 | **no** |
| E2 | b | cml_purified | 59 | mean est, high-slope items, mu 0.5, 400+100 | -.132 | .010 | > .000 | **no** |
| E2 | b | cml_purified | 59 | mean est, low-slope items, mu 0.5, 400+100 | .155 | .009 | < .000 | **no** |
| E2 | c | cml_purified | 41 | Type I, 6 extreme-slope items, mu 0, 150+150 | .044 | .005 | [.035, .065] | yes |
| E2 | c | cml_purified | 49 | Type I, 6 extreme-slope items, mu 0, 250+50 | .050 | .005 | [.035, .065] | yes |
| E2 | c | cml_purified | 57 | Type I, 6 extreme-slope items, mu 0, 400+100 | .045 | .005 | [.035, .065] | yes |
| E2 | d | cml_purified | 59-51 | Type I (6 extreme), mu 0.5: 400+100 minus 250+50 | .025 | .009 | > .000 | yes |
| E2 | a | mh_purified | 43 | Type I, 6 extreme-slope items, mu 0.5, 150+150 | .052 | .005 | [.046, .106] | yes |
| E2 | a | mh_purified | 43 | Type I, 6 extreme-slope items, mu 0.5, 150+150 (above .065) | .052 | .005 | > .065 | **no** |
| E2 | a | mh_purified | 51 | Type I, 6 extreme-slope items, mu 0.5, 250+50 | .047 | .005 | [.034, .094] | yes |
| E2 | a | mh_purified | 59 | Type I, 6 extreme-slope items, mu 0.5, 400+100 | .056 | .006 | [.048, .108] | yes |
| E2 | a | mh_purified | 59 | Type I, 6 extreme-slope items, mu 0.5, 400+100 (above .065) | .056 | .006 | > .065 | **no** |
| E2 | b | mh_purified | 43 | mean est, high-slope items, mu 0.5, 150+150 | -.077 | .010 | > .000 | **no** |
| E2 | b | mh_purified | 43 | mean est, low-slope items, mu 0.5, 150+150 | .072 | .008 | < .000 | **no** |
| E2 | b | mh_purified | 51 | mean est, high-slope items, mu 0.5, 250+50 | -.074 | .013 | > .000 | **no** |
| E2 | b | mh_purified | 51 | mean est, low-slope items, mu 0.5, 250+50 | .083 | .011 | < .000 | **no** |
| E2 | b | mh_purified | 59 | mean est, high-slope items, mu 0.5, 400+100 | -.073 | .011 | > .000 | **no** |
| E2 | b | mh_purified | 59 | mean est, low-slope items, mu 0.5, 400+100 | .084 | .008 | < .000 | **no** |
| E2 | c | mh_purified | 41 | Type I, 6 extreme-slope items, mu 0, 150+150 | .039 | .005 | [.035, .065] | yes |
| E2 | c | mh_purified | 49 | Type I, 6 extreme-slope items, mu 0, 250+50 | .047 | .005 | [.035, .065] | yes |
| E2 | c | mh_purified | 57 | Type I, 6 extreme-slope items, mu 0, 400+100 | .044 | .005 | [.035, .065] | yes |
| E2 | d | mh_purified | 59-51 | Type I (6 extreme), mu 0.5: 400+100 minus 250+50 | .009 | .007 | > .000 | yes |
| E2 | e | mimic_msp | 41 | Type I (10 items), mu 0.0, 150+150 | .044 | .004 | [.035, .065] | yes |
| E2 | e | mimic_msp | 43 | Type I (10 items), mu 0.5, 150+150 | .050 | .004 | [.035, .065] | yes |
| E2 | e | mimic_msp | 49 | Type I (10 items), mu 0.0, 250+50 | .046 | .004 | [.035, .065] | yes |
| E2 | e | mimic_msp | 51 | Type I (10 items), mu 0.5, 250+50 | .048 | .004 | [.035, .065] | yes |
| E2 | e | mimic_msp | 57 | Type I (10 items), mu 0.0, 400+100 | .042 | .004 | [.035, .065] | yes |
| E2 | e | mimic_msp | 59 | Type I (10 items), mu 0.5, 400+100 | .054 | .004 | [.035, .065] | yes |
| E2 corrected | a | cml_purified | 43 | Type I, 6 extreme-slope items, mu 0.5, 150+150 | .072 | .006 | [.046, .106] | yes |
| E2 corrected | a | cml_purified | 43 | Type I, 6 extreme-slope items, mu 0.5, 150+150 (above .065) | .072 | .006 | > .065 | yes |
| E2 corrected | a | cml_purified | 51 | Type I, 6 extreme-slope items, mu 0.5, 250+50 | .059 | .006 | [.034, .094] | yes |
| E2 corrected | a | cml_purified | 59 | Type I, 6 extreme-slope items, mu 0.5, 400+100 | .084 | .007 | [.048, .108] | yes |
| E2 corrected | a | cml_purified | 59 | Type I, 6 extreme-slope items, mu 0.5, 400+100 (above .065) | .084 | .007 | > .065 | yes |
| E2 corrected | b | cml_purified | 43 | mean est, high-slope items, mu 0.5, 150+150 | -.139 | .009 | < .000 | yes |
| E2 corrected | b | cml_purified | 43 | mean est, low-slope items, mu 0.5, 150+150 | .140 | .009 | > .000 | yes |
| E2 corrected | b | cml_purified | 51 | mean est, high-slope items, mu 0.5, 250+50 | -.140 | .012 | < .000 | yes |
| E2 corrected | b | cml_purified | 51 | mean est, low-slope items, mu 0.5, 250+50 | .152 | .012 | > .000 | yes |
| E2 corrected | b | cml_purified | 59 | mean est, high-slope items, mu 0.5, 400+100 | -.132 | .010 | < .000 | yes |
| E2 corrected | b | cml_purified | 59 | mean est, low-slope items, mu 0.5, 400+100 | .155 | .009 | > .000 | yes |
| E2 corrected | c | cml_purified | 41 | Type I, 6 extreme-slope items, mu 0, 150+150 | .044 | .005 | [.035, .065] | yes |
| E2 corrected | c | cml_purified | 49 | Type I, 6 extreme-slope items, mu 0, 250+50 | .050 | .005 | [.035, .065] | yes |
| E2 corrected | c | cml_purified | 57 | Type I, 6 extreme-slope items, mu 0, 400+100 | .045 | .005 | [.035, .065] | yes |
| E2 corrected | d | cml_purified | 59-51 | Type I (6 extreme), mu 0.5: 400+100 minus 250+50 | .025 | .009 | > .000 | yes |
| E2 corrected | a | mh_purified | 43 | Type I, 6 extreme-slope items, mu 0.5, 150+150 | .052 | .005 | [.046, .106] | yes |
| E2 corrected | a | mh_purified | 43 | Type I, 6 extreme-slope items, mu 0.5, 150+150 (above .065) | .052 | .005 | > .065 | **no** |
| E2 corrected | a | mh_purified | 51 | Type I, 6 extreme-slope items, mu 0.5, 250+50 | .047 | .005 | [.034, .094] | yes |
| E2 corrected | a | mh_purified | 59 | Type I, 6 extreme-slope items, mu 0.5, 400+100 | .056 | .006 | [.048, .108] | yes |
| E2 corrected | a | mh_purified | 59 | Type I, 6 extreme-slope items, mu 0.5, 400+100 (above .065) | .056 | .006 | > .065 | **no** |
| E2 corrected | b | mh_purified | 43 | mean est, high-slope items, mu 0.5, 150+150 | -.077 | .010 | < .000 | yes |
| E2 corrected | b | mh_purified | 43 | mean est, low-slope items, mu 0.5, 150+150 | .072 | .008 | > .000 | yes |
| E2 corrected | b | mh_purified | 51 | mean est, high-slope items, mu 0.5, 250+50 | -.074 | .013 | < .000 | yes |
| E2 corrected | b | mh_purified | 51 | mean est, low-slope items, mu 0.5, 250+50 | .083 | .011 | > .000 | yes |
| E2 corrected | b | mh_purified | 59 | mean est, high-slope items, mu 0.5, 400+100 | -.073 | .011 | < .000 | yes |
| E2 corrected | b | mh_purified | 59 | mean est, low-slope items, mu 0.5, 400+100 | .084 | .008 | > .000 | yes |
| E2 corrected | c | mh_purified | 41 | Type I, 6 extreme-slope items, mu 0, 150+150 | .039 | .005 | [.035, .065] | yes |
| E2 corrected | c | mh_purified | 49 | Type I, 6 extreme-slope items, mu 0, 250+50 | .047 | .005 | [.035, .065] | yes |
| E2 corrected | c | mh_purified | 57 | Type I, 6 extreme-slope items, mu 0, 400+100 | .044 | .005 | [.035, .065] | yes |
| E2 corrected | d | mh_purified | 59-51 | Type I (6 extreme), mu 0.5: 400+100 minus 250+50 | .009 | .007 | > .000 | yes |
| E2 corrected | e | mimic_msp | 41 | Type I (10 items), mu 0.0, 150+150 | .044 | .004 | [.035, .065] | yes |
| E2 corrected | e | mimic_msp | 43 | Type I (10 items), mu 0.5, 150+150 | .050 | .004 | [.035, .065] | yes |
| E2 corrected | e | mimic_msp | 49 | Type I (10 items), mu 0.0, 250+50 | .046 | .004 | [.035, .065] | yes |
| E2 corrected | e | mimic_msp | 51 | Type I (10 items), mu 0.5, 250+50 | .048 | .004 | [.035, .065] | yes |
| E2 corrected | e | mimic_msp | 57 | Type I (10 items), mu 0.0, 400+100 | .042 | .004 | [.035, .065] | yes |
| E2 corrected | e | mimic_msp | 59 | Type I (10 items), mu 0.5, 400+100 | .054 | .004 | [.035, .065] | yes |
| E3 | a | tree_split | 43 | split rate, mu 0.5, 150+150 | .090 | .017 | [.062, .122] | yes |
| E3 | a | tree_split | 43 | split rate, mu 0.5, 150+150 (above .065) | .090 | .017 | > .065 | yes |
| E3 | a | tree_split | 51 | split rate, mu 0.5, 250+50 | .067 | .014 | [.042, .102] | yes |
| E3 | a | tree_split | 59 | split rate, mu 0.5, 400+100 | .110 | .018 | [.065, .125] | yes |
| E3 | a | tree_split | 59 | split rate, mu 0.5, 400+100 (above .065) | .110 | .018 | > .065 | yes |
| E3 | b | tree_split | 41 | split rate, mu 0, 150+150 | .047 | .012 | [.035, .065] | yes |
| E3 | b | tree_split | 49 | split rate, mu 0, 250+50 | .040 | .011 | [.035, .065] | yes |
| E3 | b | tree_split | 57 | split rate, mu 0, 400+100 | .037 | .011 | [.035, .065] | yes |

**Corrected predictions (R/13 bug fix).** The registered predictions (`predictions.csv`, the numbers in protocol §6) were computed by `R/13_extension_predict.R` with the focal group at θ ~ N(+μ, 1); the protocol and the simulator use N(−μ, 1). R/13 was corrected (focal group at −μ, checked against the generator's exact endorsement rates) and rerun: `predictions_corrected.csv`. Only E2 at μ = 0.5 changes: the artificial DIF changes sign (high-slope items harder for the focal group, low-slope items easier) and per-item values move to the mirror item. E2 is therefore shown twice: as registered ("E2") and, as a deviation, with the corrected predictions ("E2 corrected": rule (b)'s direction reversed; the (a) targets are unchanged). Both keep the registered rule (a), which applies the CML LRT's targets to MH as well. See `prediction_correction.csv`.

**MH population values (not registered; added after the run).** Rule (a) applies the CML LRT's exact Type I targets to the purified MH. MH's own population values for the six extreme-slope items at μ = 0.5 are .056, .053, .056 at 150 + 150, 250 + 50 and 400 + 100 (CML LRT: .076, .064, .078); its artificial DIF is about half the CML LRT's. These are the unpurified test's values (the purified test as run is about .0025–.003 lower), so MH was expected to stay below .065 at all three sizes, although it could have exceeded it by chance. See `mh_population.csv` and `mh_population()`.

## Aim 5: BROCA-DIF minus logistic regression (paired MCSE)

Cells where |difference| > 2 paired MCSE, by measure and block:

| measure | block | cells | difference |
| --- | --- | --- | --- |
| power | A | 32 |  6 |
| power_size_adjusted | A | 32 |  0 |
| type1 | A | 40 | 18 |
| power | B | 10 |  3 |
| power_size_adjusted | B | 10 |  0 |
| type1 | B | 20 |  8 |

## Checks

- Fit failures (NA statistic, or BROCA R-hat > 1.05): 0 of 2274000 item tests; anchortest's untested first anchor item: exactly 1 per replication (yes).
- BROCA: 138 of 180000 item fits disagree between the interval rule and p < .05, 138 of them at p = .05 exactly (posterior tail count of 100 of 4,000 draws); the interval rule is used.
- Corrected predictions: each corrected E2 value at μ = 0.5 equals the registered value of its mirror item (artificial DIF negated) within 0.0e+00 (Type I) and 0.0e+00 (artificial DIF); all other rows differ by at most 0.0e+00 (rounding to 4 decimals).
- Method 11: est, SE and the signed statistic come from the A' rerun (`m11_aprime/replications_m11_aprime.rds`, replications 1–100); its two-sided decisions equal the laptop rows' in all 60000 item tests, and the laptop p is kept. One-sided decisions changed in 6 item tests; SEs missing: 47 in the laptop rows, 0 in the A' rows.
- Robust n_F = 50 summaries (`aim4_robust_nF50.csv`; not registered, added in S2): over the dif, clean and bundle groups, mh_purified 2 missing estimates, 0 missing SEs, 0 boundary (|est| > 5); cml_robust5 0 missing estimates, 0 missing SEs, 1 boundary (|est| > 5); cml_robust3 0 missing estimates, 0 missing SEs, 6 boundary (|est| > 5); irt2pl_purified 0 missing estimates, 0 missing SEs, 8 boundary (|est| > 5).

## Files

`rates.csv`, `rates_slope_2pl.csv`, `item_rates.csv`, `tree_split.csv`, `hypotheses.csv`, `hypotheses_verdicts.csv`, `prediction_correction.csv`, `exact_vs_simulated.csv`, `aim4_items.csv`, `aim4_pooled.csv`, `aim4_robust_nF50.csv`, `aim4_readme63.csv`, `aim5_broca_vs_lr.csv`, `mh_population.csv`, `broca_diagnostics.csv`, `fit_failures.csv`, `replication_diagnostics.csv`, `summary_log.txt`, `summary_sessionInfo.txt`.
