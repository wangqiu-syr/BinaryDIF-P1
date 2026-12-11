# P1 simulation protocol (ADEMP-PreReg structure; draft for OSF registration)

Template: ADEMP-PreReg (Siepe et al., 2024, doi:10.1037/met0000695).

**Status: ready for registration. No data set of the new conditions has been generated.** The
exact predictions in Section 6 come from `R/13_extension_predict.R`, which computes population
values only; its output is `results/power_extension/predictions.csv`.

The author registers this file and the predictions (`predictions.csv`) on OSF, publicly, before
any simulation. The scripts that computed the predictions (`R/13_extension_predict.R`,
`R/power/exact_power.R`) are kept in the author's version-controlled repository, at the commit
given in the registration, and will be released with the P1 report.

## 0. General information
- **Title:** More methods, unequal groups and unequal discrimination: a registered simulation of
  DIF tests for binary items (P1, Part I).
- **Author:** Qiu Wang (Syracuse University).
- **What is already known to the author** (disclosed):
  - P0's 40-condition results (Rasch items, equal groups);
  - the exact-power code;
  - the NSDUH 2023 calibrated simulation, in which unequal slopes combined with impact created
    artificial relative DIF of up to about 0.13 logits.
  None of the 20 new conditions has been run.
- **Decisions made by the author (2026-11-21):**
  - slopes {0.7, 1.0, 1.4};
  - include a 2PL IRT likelihood-ratio test (`mirt`);
  - 300 replications per condition;
  - public registration;
  - an exploratory comparison of logistic regression with the probit (normal-ogive) BROCA
    (Wang et al., 2013), adapted here to DIF. BROCA has not been used for DIF before.

## 1. Aims
1. Compare two added methods with P0's methods in P0's 40 conditions and in 20 new ones:
   - a 2PL multiple-group IRT likelihood-ratio test;
   - logistic-regression DIF.
2. Test E1–E3 (Section 6) on unequal group sizes and unequal discrimination.
3. Check whether exact (population) power predicts simulated power.
4. Estimate the bias, RMSE and CI coverage of DIF estimates (README §6.3 of the source repo
   predicts the bias of anchored estimates).
5. Exploratory: compare the Bayesian probit (normal-ogive) BROCA approach (method 13) with
   logistic-regression DIF (method 12) on the same data, matching variable and purification.

## 2. Data-generating mechanism
- Ten binary items with b = (−1, −1, −1, 0, 0, 0, 0, 1, 1, 1). DIF items are i1, i5 and i10
  (uniform DIF on difficulty: b_jF = b_j − δ, easier for the focal group, "one-way").
  θ_R ~ N(0, 1), θ_F ~ N(−μ, 1).
- **Block A (P0's 40 conditions):**
  - n per group {50, 100, 150, 250} × δ {0.5, 0.8} × direction {one-way, mixed} × μ {0, 0.5},
    plus 8 no-DIF conditions;
  - Rasch items;
  - new seeds (`20261122 + 1000c + r`), so Block A is an independent replication of P0's
    40 conditions. P0's own data sets are regenerated only for the code check X3 (Section 7),
    which is not part of the analysis.
- **Block B (20 new conditions):**
  - group sizes (n_R + n_F) {150 + 150, 250 + 50, 400 + 100};
  - items {Rasch, 2PL};
  - μ {0, 0.5};
  - DIF {none, 0.8 one-way};
  - minus the 4 Rasch 150 + 150 conditions, which are in Block A.
  - Seeds `20261121 + 1000c + r`.
- **2PL slopes (logit metric):**
  - a = 1.0 on i1, i5, i10 (the DIF items) and i7;
  - a = 0.7 on i2, i4, i8;
  - a = 1.4 on i3, i6, i9.
  Slope is crossed with difficulty and not confounded with DIF. The DIF items' a = 1 keeps
  their DIF at 0.8 logits. The 0.7–1.4 range is about the spread of the NSDUH symptom loadings
  (.52–.73).
- **Replications:** 300 per condition (Section 5).

## 3. Estimands and other targets
- For each item, the null hypothesis δ_j = 0 (the test decision).
- δ_j, the DIF on the logit scale (estimation).
- For the Rasch tree, the null hypothesis of no parameter instability across groups (the split).

## 4. Methods
1. Benchmark: θ known.
2. Benchmark: CML LRT with the true clean anchor.
3. 2011-specification MIMIC.
4. MIMIC with scale purification (M-SP).
5. Mantel–Haenszel, purified, without continuity correction.
6. CML LRT, purified.
7. CML LRT with a robust anchor (k = 5, 3).
8. Rasch tree + anchortest.
9. anchortest without the gate.
10. Bundle test of i1 + i5 + i10.
11. **Added:** 2PL multiple-group IRT likelihood-ratio test with a purified anchor (`mirt`).
    `mirt` is not in this cloud environment's package source (apt), so this method runs on the
    author's laptop with the same seeds; Section 7 checks that the data sets are identical.
12. **Added:** logistic-regression DIF, the item regressed on the rest score and group
    (uniform DIF), purified; base R, runs in the cloud (Swaminathan & Rogers, 1990).
13. **Added (exploratory): BROCA-DIF**, the probit (normal-ogive) BROCA of Wang, Diemer &
    Maier (2013, Analysis 3, Equations 5–6), applied to DIF:
    - **Latent-variable form.** The response to item j is the coarsened form of a latent normal
      variable, L_ij = β0 + β1 s_i + β2 g_i + e_ij with e_ij ~ N(0, 1), and y_ij = 1 if
      L_ij ≥ 0. Equivalently, P(y_ij = 1) = Φ(β0 + β1 s_i + β2 g_i), where s_i is the
      standardized rest score (total minus item j), g_i the focal-group indicator, and β2 the
      uniform DIF on the probit scale.
    - **Priors** (as in BROCA): N(0, 10⁴) on β0, β1 and β2.
    - **Estimation:** Gibbs sampling with data augmentation of L (Albert & Chib, 1993), in base
      R. 2 chains of 2,500 iterations each, the first 500 discarded. A fit with R-hat > 1.05 for
      β2 counts as a fit failure.
    - **Flag rule:** the 95% equal-tailed posterior interval of β2 excludes 0 (the analogue of
      two-sided α = .05). The posterior mean of β2 × 1.702 is the DIF estimate on the logit
      scale.
    - **ROC part (descriptive, no flag):** within each group, the AUC of the model's linear
      predictor for the item response. The posterior mean of the focal − reference AUC
      difference is reported.
    - **Matching and purification** are exactly as for method 12. Method 13 is then the
      Bayesian normal-ogive counterpart of logistic regression's ML logit, so aim 5 compares
      the two estimation and decision approaches on identical inputs.
    - **Not used here:** the two-level BROCA (one grouping level).

Methods 1–10 are as specified in P0 (`docs/power_study.md` §3). Every method saves its
statistic, p-value, δ̂_j and SE(δ̂_j).

## 5. Performance measures and Monte Carlo precision
- **Type I error:** share of tests on clean items flagged at two-sided α = .05, pooled over
  replications. Also by slope group in the 2PL conditions: low (i2, i4, i8), mid (i7), high
  (i3, i6, i9).
- **Power:** share of tests on i1, i5, i10 flagged.
- **Size-adjusted power** (critical value from the no-DIF condition with the same group sizes,
  items and μ).
- **Rasch tree:** split rate.
- **δ̂:** bias, empirical SE, RMSE and 95% CI coverage.
- **Fit failures:** reported by method × condition. Rates exclude failures, and are also given
  with failures counted as non-flags.
- **MCSEs:** with the replication as the cluster (ratio estimator, as in P0). At 300
  replications the MCSE is about .013 for a single item at .05, about .007 pooled over three
  items, and at most .029 for power at .5. These are adequate for the margins in Section 6;
  hence 300 replications.

## 6. Hypotheses and decision rules

All predicted values below are exact (population) values from `R/13_extension_predict.R`:
- conditional-ML expected log-likelihoods under the true Rasch or 2PL pattern distribution;
- LR non-centralities, converted to power at two-sided α = .05;
- "+" means easier for the focal group.

Interpolated values come from P0's simulated balanced conditions (`results/power_study/rates.csv`,
one-way 0.8, μ = 0).

**E1 (unequal groups; Rasch items, μ = 0).** Power at (n_R, n_F) equals power in a balanced
design with n_eq = 2/(1/n_R + 1/n_F) per group.

*Exact predictions:*
- clean-anchor CML LRT, mean power over i1, i5, i10 at 0.8 logits: .531 at 250 + 50 (balanced
  83 + 83: .534); .803 at 400 + 100 (balanced 160 + 160: .806); .781 at 150 + 150;
- θ known: .576, .841 and .829.

*Decision rules:*
- (a) The clean-anchor benchmark is within ±2 MCSE of .531 (250 + 50) and of .803 (400 + 100).
- (b) Each of the purified CML LRT, purified MH and M-SP is within ±.05 of its balanced power
  interpolated from P0:
  - at 250 + 50: .402, .402 and .399 (n = 83.3);
  - at 400 + 100: .705, .693 and .698 (n = 160).
- (c) For each of the three, power at 150 + 150 exceeds power at 250 + 50 by at least .125, half
  the exact difference of .250.
- (d) In the Rasch, μ = 0, no-DIF conditions at 250 + 50 and 400 + 100, the three methods' Type I
  error is .05 ± .015.

*Supported* if (a)–(d) all hold. *Partly supported* if (b) and (c) hold but (a) or (d) do not.
Under one-way DIF the purified tests' Type I error is inflated by anchor contamination, as P0
showed; that is reported, not tested.

**E2 (unequal discrimination × impact; 2PL items, no DIF).** Rasch-based tests see artificial DIF
in the clean items whose slopes differ from the average, when the groups differ in ability.

*Exact predictions:*
- Artificial DIF at μ = 0.5:
  - high-slope items (i3, i6, i9; a = 1.4): +0.136 to +0.144 logits;
  - low-slope items (i2, i4, i8; a = 0.7): −0.130 to −0.132;
  - a = 1.0 items: below 0.005.
- Type I error of the CML LRT with all other items as the anchor, mean of the six
  extreme-slope items, at μ = 0.5: .076 at 150 + 150, .064 at 250 + 50 and .078 at 400 + 100.
- At μ = 0: exactly .050 (the two groups' pattern distributions are then identical).

*Decision rules* (for the purified CML LRT and the purified MH separately):
- (a) At μ = 0.5, the Type I error pooled over the six extreme-slope items is within ±.03 of the
  prediction at each size, and above .065 at 150 + 150 and at 400 + 100.
- (b) At μ = 0.5, the mean estimated DIF is positive for the high-slope items and negative for the
  low-slope items.
- (c) At μ = 0, the pooled Type I error is .05 ± .015.
- (d) The pooled Type I error at 400 + 100 exceeds that at 250 + 50.
- (e) M-SP's Type I error is .05 ± .015 in all six 2PL no-DIF conditions.

*Supported* if (a)–(e) hold for both tests. *Partly supported* if (a) and (b) hold for at least
one test.

**E3 (the Rasch tree under unequal discrimination; 2PL items, no DIF).**

*Exact predictions:*
- Rejection rate of the global CML LR test (df = 9) at μ = 0.5: .092 at 150 + 150, .072 at
  250 + 50 and .095 at 400 + 100.
- At μ = 0: .050.
- For reference, P0's tree split in .043–.063 of replications under Rasch data without DIF.

*Decision rules:*
- (a) At μ = 0.5, the split rate is above .065 at 150 + 150 and at 400 + 100, and within ±.03 of
  the prediction at all three sizes.
- (b) At μ = 0, it is .05 ± .015.

*Supported* if (a) and (b) hold.

**Exploratory: BROCA-DIF vs logistic regression (aim 5).** In every condition, report the two
methods' Type I error, power and size-adjusted power, with MCSEs. A difference larger than
2 MCSEs (of the difference, with replications paired) is described as a difference; smaller ones
are described as none. No hypothesis is tested.

**Exploratory (two-sided, no decision):**
- the added methods' Type I error and power in Blocks A and B;
- robust anchor, ungated anchortest, one-sided rule, bundle test, BH;
- δ̂ bias under unequal n and 2PL data;
- exact against simulated power in every condition (all predictions in `predictions.csv`).

## 7. Computational aspects and acceptance checks (pass/fail before any result is read)
- **X1 Data generation.** For 10⁶ simulees per group, endorsement rates match the analytic values
  within ±.002. A 2PL fit to 10⁵ simulees recovers the slopes within ±.05.
- **X2 Reproducibility.** Data set (c, r) has the same checksum on regeneration and on both
  machines (cloud R 4.3.3; laptop R 4.5.1; same default RNG).
- **X3 Code check** (not analysis data). With P0's seeds (`20261119 + 1000c + r`), methods 1–10
  reproduce P0's stored statistics (`results/power_study/replications.rds`, to its rounding) in
  20 replications per Block A condition.
- **X4 Completion.** Every method returns a result in ≥ 99% of replications per condition, or the
  failure is named and reported.
- **X5 Outputs.** Every rate carries an MCSE; `sessionInfo()` for both machines.

A run that fails X1–X4 is fixed and rerun before results are read; each fix is logged as a
deviation.

**Pilot.** 20 replications per condition, for checks and timing only; rates are not read.
`mirt` fits may be slow. If the pilot projects more than 48 h on the laptop, the 2PL IRT-LR runs
on 100 replications per condition (MCSE about .022 at .05). The same rule applies to BROCA-DIF
if it projects more than 24 h on 4 cloud cores. Either reduction is decided from timing alone,
before any rate is read, and is reported.

## 8. Software and files
- R 4.3.3 (cloud: lavaan, psychotree, psychotools from apt) and R 4.5.1 (laptop: `mirt`).
- Scripts:
  - `R/13_extension_predict.R`: exact predictions, run before registration. The script stays in
    the author's repository until the P1 report; its output (`predictions.csv`) is registered
    with this protocol.
  - `R/14_extension_run.R` and `R/15_extension_summary.R`: written after registration to
    implement this protocol. Their commit hashes are reported, and any departure from the
    protocol is a deviation (Section 9).
- Outputs in `results/power_extension/`.

## 9. Changes after registration
Changes or additions after registration will be filed as OSF amendments and labelled as such in
the P1 report.

## References
- Wang, Q., Diemer, M. A., & Maier, K. S. (2013). Applying Bayesian modeling and receiver
  operating characteristic methodologies for test utility analysis. *Educational and
  Psychological Measurement, 73*(2), 275–292. https://doi.org/10.1177/0013164412455027
- Albert, J. H., & Chib, S. (1993). Bayesian analysis of binary and polychotomous response data.
  *Journal of the American Statistical Association, 88*(422), 669–679.
- Siepe, B. S., Bartoš, F., Morris, T. P., Boulesteix, A.-L., Heck, D. W., & Pawel, S. (2024).
  Simulation studies for methodological research in psychology: A standardized template for
  planning, preregistration, and reporting. *Psychological Methods.*
  https://doi.org/10.1037/met0000695
- Swaminathan, H., & Rogers, H. J. (1990). Detecting differential item functioning using
  logistic regression procedures. *Journal of Educational Measurement, 27*(4), 361–370.
