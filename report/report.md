# When groups differ: A registered simulation of DIF tests for binary items under unequal groups, unequal discrimination and impact

[Qiu Wang](https://orcid.org/0000-0003-1635-8050) (Syracuse University) · Working draft, version 2 · December 2026 · DOI: to be assigned at the first Zenodo release

Text and figures: CC BY 4.0. Code: MIT. How to reproduce every number: the README.
Supplement: `supplement_deviations.md` (implementation records and deviations from the
registered protocol).

## Abstract

A simulation registered on OSF (60 conditions, 300 replications each) compared 13 methods for
detecting uniform differential item functioning (DIF) in ten binary items. (1) A group difference
in mean ability (impact) separated the methods. Without impact, all rated methods except the Rasch
tree (more cautious) and the ungated anchortest (up to .073) kept Type I error near .05. With
impact of 0.5 SD, MIMIC, baseline specification (no group effect on the factor, so it assumes equal
mean ability), logistic regression and BROCA-DIF had Type I error of .08–.60 and about 40% of the
benchmark's power (20% for the baseline MIMIC). (2) Four methods were safe with Rasch
items and with 2PL items without impact: Mantel–Haenszel, purified (MH); MIMIC with scale
purification (M-SP); the 2PL IRT LRT, purified (mirt); and the conditional-ML Rasch
likelihood-ratio test (CML LRT), purified. They reached 75–86% of the benchmark's power. (3)
Unequal slopes with impact created false DIF for the CML LRT: .108 on the low-slope items (slope
0.7) at 400 + 100. MH (.066), M-SP (.068) and the 2PL IRT LRT (.077; 100 replications) stayed
within Monte Carlo error of the band of .035–.065. (4) The Rasch tree flagged at most .022 of items
without DIF but had 36–60% of MH's power at 50 per group. (5) Power was set by the harmonic-mean
group size: 250 + 50 behaved like 83 + 83, and exact power predicted simulated power (.531 against
.529). A large reference group cannot make up for a small focal group.

*Keywords:* differential item functioning, power analysis, DIF methods, simulation study,
unequal discrimination, Mantel–Haenszel, logistic regression

## 1. Introduction

Differential item functioning (DIF) is present when respondents from two groups with the same level
of the measured trait have different probabilities of endorsing an item. Tests of DIF are a standard
check of measurement invariance. For binary items, item-level tests compare a reference group (R)
with a focal group (F) after matching respondents on the trait or on a score that estimates it.

Three properties of these tests limit what a DIF study can show. First, item-level tests have low
power when the groups are small or unequal in size, and a large reference group does not make up
for a small focal group. Second, matching can fail. When the groups differ in mean ability (impact),
a matching score that is not sufficient for ability leaves a group difference that looks like DIF
(DeMars, 2010). Unequal item discrimination has a similar effect on tests that assume equal slopes.
Third, an anchor of DIF-free items is needed to place the groups on one scale, and an anchor that
contains DIF items distorts every test (Kopf, Zeileis, & Strobl, 2015). Which methods hold their
nominal Type I error under these conditions, and how much power they keep, decides whether a DIF
study can be designed at all.

An earlier report (P0; Wang, 2026) addressed these questions for equal groups and equally
discriminating (Rasch) items. In a 10-item Rasch design with three items of uniform DIF, the power
of any valid item test is capped by the design: about .36 at 50 examinees per group against 0.8
logits. Power of .80 per item needs about 160–195 per group for 0.8 logits and about 380 for 0.5.
MIMIC, baseline specification (no group effect on the factor, so it assumes equal mean ability), is valid only when that assumption holds. The purified CML
likelihood-ratio test (LRT), purified Mantel–Haenszel and M-SP are interchangeable and hold the 5%
level.

This report extends that work in two directions.
1. Do P0's conclusions hold for more methods (a 2PL IRT likelihood-ratio test; logistic
   regression), for unequal group sizes, and for items that differ in discrimination?
2. Does an exact power analysis, computed before any data are generated, predict the power that
   the methods reach?

## 2. Simulation design

The simulation follows the ADEMP structure (aims, data-generating mechanism, estimands, methods,
performance measures; Morris, White, & Crowther, 2019; Siepe et al., 2024). The protocol and the
exact predictions were registered on OSF on 21 November 2026, before any data set was generated
(https://osf.io/35nvh/; protocol: `papers/p1/protocol/p1_simulation_ADEMP.md`).

### 2.1 Aims

1. Compare three added methods (a 2PL IRT LRT, logistic regression and BROCA-DIF) with P0's
   methods on the same data sets.
2. Test three hypotheses about unequal groups and unequal discrimination (E1–E3, §2.6).
3. Compare exact (population) power with simulated power.
4. Estimate the bias, root mean squared error (RMSE) and confidence-interval coverage of the DIF
   estimates.
5. Exploratory: compare BROCA-DIF with logistic regression on identical inputs.

### 2.2 Data-generating mechanism

**Item response model.** Respondent i in group g ∈ {R, F} answers item j = 1, …, 10 with

  P(y_ij = 1 | θ_i, g) = Λ(a_j (θ_i − b_jg)),  Λ(x) = 1/(1 + e^(−x)),   (1)

where θ_i is ability, a_j the item's slope (discrimination) and b_jg its difficulty in group g.
Rasch items have a_j = 1. The focal group's difficulty is b_jF = b_j − δ_j, where δ_j is the DIF of
item j in logits; δ_j > 0 means the item is easier for the focal group.

**Abilities and impact.** θ_R ~ N(0, 1) and θ_F ~ N(−μ, 1). The impact μ is the reference group's
mean minus the focal group's mean, in standard deviations of θ. μ is 0 or 0.5.

**Items.** Table 1 gives the item parameters. The difficulties are P0's. The slopes of 0.7 and 1.4
span roughly the range of the standardized loadings of the NSDUH depression symptoms (.52–.73).
Slope is crossed with difficulty, so the low- and high-slope groups each contain one item at each
difficulty. The three DIF items have a = 1, so that their DIF stays δ logits under both models.

**Table 1**

*Item Parameters of the Data-Generating Model*

| Item | i1 | i2 | i3 | i4 | i5 | i6 | i7 | i8 | i9 | i10 |
|---|---|---|---|---|---|---|---|---|---|---|
| Difficulty b_j | −1 | −1 | −1 | 0 | 0 | 0 | 0 | 1 | 1 | 1 |
| Slope a_j, 2PL items | 1.0 | 0.7 | 1.4 | 0.7 | 1.0 | 1.4 | 1.0 | 0.7 | 1.4 | 1.0 |
| DIF item | yes | | | | yes | | | | | yes |

*Note.* Source: the registered protocol, §2. Rasch items have a_j = 1 for every item. b_j is the
reference group's difficulty in logits. DIF items have b_jF = b_j − δ_j. The 2PL slopes define three
slope groups: low (a = 0.7: i2, i4, i8), middle (a = 1.0: i1, i5, i7, i10) and high (a = 1.4: i3,
i6, i9).

**Conditions.** The simulation has 60 conditions in two blocks.
- *Block A* (40 conditions, P0's design): equal groups of n = 50, 100, 150 or 250 per group ×
  DIF size δ ∈ {0.5, 0.8} × direction {one-way, mixed} × μ ∈ {0, 0.5}, which gives 32 conditions,
  plus 8 no-DIF conditions (4 sizes × 2 levels of μ). Rasch items. In one-way DIF, i1, i5 and i10
  are all easier for the focal group (δ_j = +δ). In mixed DIF, i1 and i10 are easier and i5 is
  harder (δ_5 = −δ).
- *Block B* (20 new conditions): group sizes n_R + n_F ∈ {150 + 150, 250 + 50, 400 + 100} × items
  {Rasch, 2PL} × μ ∈ {0, 0.5} × DIF {none, one-way δ = 0.8}, which gives 24 conditions, less the
  four Rasch 150 + 150 conditions that are already in Block A.

Of the 60 conditions, 42 have DIF (32 in Block A, 10 in Block B) and 18 have none. The unequal sizes
were selected because both have a focal group much smaller than the reference group; 250 + 50 and
400 + 100 have the effective sizes of balanced groups of 83.3 and 160 (Eq. 4).

**Replications and seeds.** Each condition has 300 replications (18,000 data sets). Replication r
of condition c uses the seed 20261122 + 1000c + r in Block A (c = 1–40) and 20261121 + 1000c + r in
Block B (c = 41–60). The two ranges do not overlap. Block A's seeds are P0's seeds shifted by three
replications, so 11,880 of Block A's 12,000 data sets are byte-identical to P0's. Block A is
therefore not an independent replication of P0. Its value is that the added methods are compared
with P0's methods on the same data sets, and its rates for P0's methods are never pooled with P0's.

### 2.3 Estimands

**Test decision.** For each item, the null hypothesis δ_j = 0, tested two-sided at α = .05.

**DIF size.** δ_j on the logit scale, estimated by each method's δ̂_j. The true value is δ for the
DIF items and 0 for the seven clean items.

**Population value of an estimate.** δ\*_j is the value to which a method's δ̂_j converges as n grows
(its pseudo-true value). For a clean item, δ\*_j ≠ 0 is **artificial DIF**: DIF that the method sees
although the item has none.

**Rasch-tree split.** For the Rasch tree, the null hypothesis that the Rasch item parameters are
equal in the two groups.

### 2.4 Methods

Each method is applied to every data set. Table 2 lists them. Four terms recur.
- **Total score and rest score.** The total score is T_i = Σ_k y_ik. The rest score for item j is
  R_ij = T_i − y_ij, the total without the studied item. Under the Rasch model T is a sufficient
  statistic for θ, so matching on T removes θ from the comparison; R is not sufficient.
- **Anchor.** The set of items assumed to be DIF-free, which places the two groups on one scale.
- **Purification.** An iterative anchor search. Each item is first tested with all other items as
  the anchor. Flagged items are removed from the anchor, every item is tested again against the
  unflagged items, and the cycle repeats until the set of flagged items no longer changes. Its
  purpose is to keep DIF items out of the anchor.
- **Rasch tree split.** The Rasch tree (Strobl, Kopf, & Zeileis, 2015) tests whether the Rasch
  item parameters are stable across the grouping variable with a score-based test. With one binary
  grouping variable, a split at α = .05 is a global test that all ten item parameters are equal in
  the two groups. Method 8 tests items (with anchortest) only after the tree splits; the tree acts
  as a screen, the "gate".

**Table 2**

*The 13 Methods*

| # | Method (label in tables) | Matching or anchor | DIF estimate δ̂_j |
|---|---|---|---|
| 1 | Benchmark: θ known | true θ as an offset in a logistic regression of the item on group | logits |
| 2 | CML LRT, true clean anchor (benchmark) | the seven true clean items | logits |
| 3 | MIMIC, baseline specification | none: all ten direct effects free, no regression of the factor on group | latent probit units |
| 4 | MIMIC with scale purification (M-SP) | factor regressed on group; purified anchor (at most four passes) | latent probit units |
| 5 | Mantel–Haenszel, purified | total score T; purified; no continuity correction | logits (log of the common odds ratio) |
| 6 | CML LRT, purified | purified anchor; studied item split into reference and focal versions | logits |
| 7 | CML LRT, robust anchor (k = 5; k = 3) | the k = 5 or 3 items whose group difference is closest to the median difference | logits |
| 8 | Rasch tree + anchortest | items tested only if the tree splits; anchortest's forward anchor | logits |
| 9 | anchortest without the tree's gate | anchortest's forward anchor, Wald tests | logits |
| 10 | Bundle test | one common shift on i1, i5 and i10; the other seven items as the anchor | logits |
| 11 | 2PL IRT LRT, purified (mirt) | multiple-group 2PL; purified anchor; 100 replications | logits |
| 12 | Logistic regression, purified | rest score R; purified | logits |
| 13 | BROCA-DIF (exploratory) | rest score R; purified, as method 12 | logits (probit × 1.702) |

*Note.* Source: protocol §4. Methods 1–10 are as specified in P0 (`docs/power_study.md` §3); P0's
reconstruction of the 2011 difLRT is not included. CML = conditional maximum
likelihood; LRT = likelihood-ratio test. Method 10 is reported only in the result files
(`rates.csv`). MIMIC estimates are on the model's latent scale, so only their clean items enter the
bias summaries.

**How method 3 differs from the usual MIMIC-DIF model.** The standard MIMIC model for uniform DIF
regresses the factor on the grouping variable, so the groups may differ in their mean on the factor.
It then tests an item by adding that item's direct effect of group: DIF is the group effect on the
item, given the factor (Woods, Oltmanns, & Turkheimer, 2009; see also Finch, 2005; Woods, 2009). A
model with this impact path and a direct effect of group on every item is not identified, so at
least one item must be assumed DIF-free (Woods et al., 2009). M-SP (method 4; Wang, Shih, & Yang,
2009) keeps the impact path and selects the DIF-free items by purification. Method 3, "MIMIC,
baseline specification", instead frees all ten direct effects and omits the factor-on-group path. This
identifies the model by assuming that the groups have equal means. It is the specification of the
2011 study that P0 re-examined, and it is kept here only as a negative comparator.

**The added methods.**
- *Method 11, the 2PL IRT LRT* (`mirt`; Chalmers, 2012), fits a multiple-group 2PL model and tests
  the studied item's difficulty against a purified anchor. Its estimate is d_F − d_R, the difference
  of the item's intercepts, with its Wald SE. It has 100 replications per condition: a timing pilot
  projected 58.5 h for 300 replications, above the protocol's limit of 48 h, so the protocol's
  reduction to 100 applied (MCSE about .022 at .05).
- *Method 12, logistic regression* (Swaminathan & Rogers, 1990), regresses the item on the rest
  score and group; the group coefficient is δ̂_j.
- *Method 13, BROCA-DIF*, applies the probit (normal-ogive) BROCA model of Wang, Diemer and Maier
  (2013) to DIF: P(y_ij = 1) = Φ(β0 + β1 s_i + β2 g_i), where s_i is the standardized rest score,
  g_i the focal-group indicator and β2 the DIF on the probit scale. Priors are N(0, 10⁴); the
  posterior is sampled by Gibbs sampling with data augmentation (Albert & Chib, 1993), two chains of
  2,500 iterations with the first 500 discarded. An item is flagged when the 95% posterior interval
  of β2 excludes 0, and δ̂_j = 1.702 × the posterior mean of β2. Its matching and purification are
  those of method 12, so aim 5 compares the two estimation approaches on identical inputs.

### 2.5 Performance measures

All tests are two-sided at α = .05. R is the number of replications of a condition.

**Type I error and power.** A rate pools item tests over replications. With f_r the number of flags
and t_r the number of valid tests in replication r,

  p̂ = Σ_r f_r / Σ_r t_r,  MCSE(p̂) = √( Var_r(f_r − p̂ t_r) / R ) / t̄,   (2)

the ratio estimator with the replication as the cluster (t̄ is the mean of t_r). Type I error is p̂
over the clean items; power is p̂ over the DIF items i1, i5 and i10. In the 2PL conditions Type I
error is also reported by slope group. A fit that returns no statistic counts as a failure; rates
exclude failures and are also given with failures counted as non-flags (`fit_failures.csv`).

**Size-adjusted power.** The power a method would have if its Type I error were exactly .05. The
critical p-value p_c is the 5th percentile of the method's p-values for the clean items in the
no-DIF condition with the same group sizes, items and μ. Size-adjusted power is the proportion of
DIF-item tests with p < p_c. Its MCSE is the standard deviation over 1,000 bootstrap resamples of
the replications of both conditions. It compares methods whose Type I errors differ.

**Split rate.** The proportion of replications in which the Rasch tree splits on group (Eq. 2 with
t_r = 1).

**DIF estimates.** For item j with true value δ_j and estimates δ̂_jr (r = 1, …, R),

  bias = (1/R) Σ_r δ̂_jr − δ_j,  RMSE = √( (1/R) Σ_r (δ̂_jr − δ_j)² ),
  coverage = (1/R) Σ_r 1{ |δ̂_jr − δ_j| ≤ 1.96 SE_jr },   (3)

with MCSEs SD(δ̂_j)/√R for the bias and √(ĉ(1 − ĉ)/R) for a coverage ĉ. For BROCA-DIF, coverage uses
the 95% posterior interval. For the DIF items, bias is directional: (δ̂_jr − δ_j) × sign(δ_j), so a
negative value means the DIF is understated. Pooled values use Eq. 2 with the replication as the
cluster.

**Why 300 replications.** At 300 replications the MCSE is about .013 for one item's Type I error at
.05, about .007 pooled over three items, and at most .029 for power at .5. These are smaller than
the margins of the hypotheses in §2.6.

### 2.6 Exact power and the hypotheses

**Exact power.** For an item test against a clean anchor, the large-sample power at two-sided α is

  power = Φ(z − 1.96) + Φ(−z − 1.96),  z = δ_j / √Var(δ̂_j),   (4a)

  Var(δ̂_j) = 1/(n_R I_R) + 1/(n_F I_F),   (4b)

where I_g is the item's information per respondent, averaged over group g's ability distribution.
P0 computed these exactly, over all 2¹⁰ response patterns integrated over θ
(`R/power/exact_power.R`). `R/13_extension_predict.R` extends the calculation to the
conditional-ML tests and to 2PL data, and gives each method's population Type I error and δ\*_j.

**Effective group size.** When I_R = I_F = I, Eq. 4b is 2/(I n_eq), with the harmonic-mean group
size

  n_eq = 2 / (1/n_R + 1/n_F).   (5)

Unequal groups therefore enter power only through n_eq. For example, 250 + 50 behaves like
83 + 83, and 400 + 100 like 160 + 160. A large reference group cannot make up for a small focal
group.

**Hypotheses** (full decision rules in protocol §6).
- *E1, unequal groups* (Rasch items, μ = 0). Power at (n_R, n_F) equals power in a balanced design
  with n_eq per group. Exact power of the clean-anchor benchmark: .531 at 250 + 50 and .803 at
  400 + 100.
- *E2, unequal discrimination × impact* (2PL items, no DIF). Rasch-based tests see artificial DIF
  in the clean items whose slopes differ from the average, when the groups differ in ability.
  Exact values at μ = 0.5: artificial DIF of about ±0.13–0.14 logits for slopes of 0.7 and 1.4, and
  a Type I error of the CML LRT with all other items as the anchor of .076, .064 and .078 at the
  three sizes (`results/power_extension/predictions.csv`). M-SP is predicted to hold the level.
- *E3, the Rasch tree* (2PL items, no DIF). The tree splits without DIF as often as the global CML
  LR test (df = 9) rejects: .092, .072 and .095 at μ = 0.5, and .050 at μ = 0.

The registered E2 predictions placed the focal group at N(+μ, 1) instead of N(−μ, 1). The corrected
values differ only in the sign of E2's artificial DIF: the high-slope items are harder for the focal
group (δ\* < 0) and the low-slope items easier (δ\* > 0). Table 6 gives the corrected values, and
Table 8 reports E2 with both.

## 3. Simulation results

**Table 3**

*Recommendation of Each Method by Condition: Type I Error (Range Over Conditions) and Power Relative to the Benchmark*

| # | Method | Rasch items, no impact | Rasch items, impact 0.5 SD | 2PL items, no impact | 2PL items, impact 0.5 SD | Overall |
|---|---|---|---|---|---|---|
| 5 | Mantel–Haenszel, purified | ✅ .044–.055; .75 | ✅ .047–.054; .76 | ✅ .041–.047; .80 | ⚠️ .049–.052 [.066]; .79 | **Recommended**; at the band's edge on the low-slope items when slopes differ under impact |
| 4 | MIMIC with scale purification (M-SP) | ✅ .047–.059; .78 | ✅ .053–.057; .76 | ✅ .042–.046; .83 | ⚠️ .048–.054 [.068]; .83 | **Recommended**; at the band's edge as for MH |
| 11 | 2PL IRT LRT, purified (mirt) | ✅ .037–.060; .75 | ✅ .040–.058; .76 | ✅ .037–.046; .79 | ⚠️ .044–.068 [.077]; .86 | **Recommended**; slightly liberal when slopes differ under impact |
| 6 | CML LRT, purified | ✅ .044–.054; .79 | ✅ .048–.057; .78 | ✅ .043–.049; .82 | ⚠️ .054–.068 [.108]; .81 | **Recommended**, but not when slopes differ under impact |
| 7 | CML LRT, robust anchor (k = 5) | ✅ .037–.051; .73 | ⚠️ .034–.044; .73 | ✅ .036–.044; .79 | ⚠️ .046–.057 [.087]; .77 | Partly |
| 8 | Rasch tree + anchortest | ⚠️ .005–.015; .61 | ⚠️ .009–.013; .60 | ⚠️ .008–.009; .76 | ⚠️ .014–.022 [.031]; .78 | Partly: conservative; with DIF of 0.8 logits, power equal to the purified methods' from n_eq ≥ 150 |
| 9 | anchortest without the tree's gate | ⚠️ .056–.073; .86 | ⚠️ .062–.072; .85 | ⚠️ .057–.059; .87 | ⚠️ .067–.084 [.132]; .87 | Partly: liberal |
| 12 | Logistic regression, purified | ✅ .046–.058; .95 | ❌ .081–.229; .39 | ✅ .043–.051; 1.00 | ❌ .095–.161 [.209]; .43 | Only without impact (rest-score matching) |
| 13 | BROCA-DIF (exploratory) | ✅ .049–.061; .97 | ❌ .086–.238; .40 | ✅ .044–.052; 1.01 | ❌ .101–.168 [.224]; .43 | Only without impact (rest-score matching) |
| 3 | MIMIC, baseline specification | ✅ .046–.056; .98 | ❌ .167–.603; .21 | ✅ .042–.049; .99 | ❌ .231–.441 [.594]; .20 | **Not recommended** (impact is rarely known to be zero) |

*Note.* Each cell gives the Type I error (range over the no-DIF conditions, all 10 items) and the
power relative to the benchmark (mean over the one-way-DIF conditions of the method's power ÷
the power of the CML LRT, true clean anchor (benchmark), method 2). In brackets, for 2PL
items with impact: the highest Type I error of the items with the lowest slope (0.7) or the
highest slope (1.4), over the three group sizes. For methods 4–9 and 11 this maximum is on the
low-slope items at 400 + 100; for methods 12 and 13 it is on the high-slope items at 400 + 100, and
for method 3 on the high-slope items at 150 + 150.
Ratings use the registered tolerance band of .035–.065 (protocol §6, rules E1(d), E2(c) and
E2(e)):
- **✅ recommended:** Type I error within .035–.065 over all ten items, not above .065 on the items
  with the lowest or highest slopes, and power at least .70 of the benchmark's.
- **⚠️ partly:** one problem. Either the Type I error is outside .035–.065 over all ten items
  (above: liberal; below: conservative) or above .065 on the items with the lowest or highest
  slopes, or the power is under .70 of the benchmark's.
- **❌ not recommended:** Type I error above .065 together with power under .70 of the
  benchmark's.

Method 11 (2PL IRT LRT) ran 100 replications per condition; all other methods ran 300. The Monte
Carlo standard error (MCSE) of a single Type I rate over all 10 items is about .004 (about .007 for
method 11). On the low-slope items at 400 + 100 with impact it is about .009 for Mantel–Haenszel and
M-SP and .016 for method 11. So .066, .068 and .077 are within one MCSE of the band's edge.

Further notes:
- The Rasch tree's relative power rises with sample size and with the size of the DIF. For DIF of
  0.5 logits it is .22–.28 at 50 per group, .36–.41 at 100, .43–.50 at 150 and .60–.69 at 250. For
  DIF of 0.8 logits it is .36–.39 at 50 per group, .58–.67 at 250 + 50 (n_eq 83), .66–.69 at 100,
  .81–.87 at n_eq 150–160 and .97 at 250.
- Unequal group sizes (250 + 50, 400 + 100) give the same ratings. Their power follows n_eq
  (finding 5).
- Benchmarks (methods 1 and 2) and the bundle test (10) are not rated.
- **These ratings are exploratory and are not a registered test.** The registered hypotheses
  (E1–E3), their decision rules and verdicts are in §2.6 and Table 8.
- # = method number (Table 2). 2PL = two-parameter logistic; IRT = item response theory; CML =
  conditional maximum likelihood; LRT = likelihood-ratio test; MIMIC = multiple indicators, multiple
  causes; BROCA-DIF, a Bayesian probit model (Wang, Diemer & Maier, 2013).

**Finding 1: A difference in mean ability between groups (impact) is what separates the
methods.**
- Without impact, all rated methods except the Rasch tree (more cautious) and the ungated
  anchortest (up to .073) keep their Type I error near .05.
- With an impact of 0.5 SD, three methods do not: MIMIC, baseline specification; logistic regression,
  purified; and BROCA-DIF (exploratory). Their Type I error
  rises to .08–.60, and their power falls to about 40% of the benchmark's (about 20% for the baseline
  MIMIC).
- Logistic regression and BROCA-DIF compare groups at the same observed rest score, which under
  impact understates the gap in true ability. The baseline MIMIC has no group effect on the factor,
  so it assumes equal mean ability.

**Finding 2: Four methods are safe with Rasch items and with 2PL items without impact:**
- Mantel–Haenszel, purified;
- MIMIC with scale purification (M-SP);
- 2PL IRT LRT, purified (mirt);
- CML LRT, purified.

In these conditions, averaged over the 10 items, they keep Type I error within the registered band
of .035–.065. When slopes differ under impact, Mantel–Haenszel (.066) and M-SP (.068) stay at the
edge of the band on the low-slope items at 400 + 100, the 2PL IRT LRT slightly above it (.077), and
the CML LRT well above it (.108) (finding 3). They reach 75–86% of the benchmark's power. None
consistently beats the others. The 2PL IRT LRT brings no gain even when the items follow the 2PL
model.

**Finding 3: Unequal item slopes combined with impact create false DIF for Rasch-based tests.**
- On the low-slope items (slope 0.7) at 400 + 100 with impact, the purified CML LRT reaches .108.
- Mantel–Haenszel (.066) and M-SP (.068) stay at the edge of the band, within Monte Carlo error of
  it (MCSE about .009). The 2PL IRT LRT reaches .077 (100 replications; MCSE about .016, so within
  Monte Carlo error of the band).
- On the six extreme-slope items pooled (slopes 0.7 and 1.4; the registered E2 quantity), the CML
  LRT reaches .084 and Mantel–Haenszel .056 at 400 + 100.
- When slopes may differ and groups differ in ability, use Mantel–Haenszel, M-SP or the 2PL IRT
  LRT.

**Finding 4: The Rasch tree is the most cautious method.** It tests items only after its global
test splits, and under unequal slopes with impact that global test splits too often (up to .11).
Its item flags stay cautious: over all ten items in the conditions without DIF, it flags at most
.022 of the items (single items up to .037, within Monte Carlo error), against about .05 for the
four methods above. At 50 per group, with one-way DIF, it has 36–60% of Mantel–Haenszel's power
(41–73% with mixed DIF). With DIF of 0.8 logits it matches the purified methods' power from about
150 per group. With Rasch items, its power is .65–.68 against .66–.72 for Mantel–Haenszel at
150–160 per group, and .91–.93 against .90–.91 at 250.

**Finding 5: Power is set by the harmonic-mean group size, n_eq = 2/(1/n_R + 1/n_F).**
- Unequal groups behave like equal groups of size n_eq: 250 + 50 behaves like 83 + 83, and
  400 + 100 like 160 + 160.
- The exact power formula predicts the simulated power of the clean-anchor test: for example .531
  against .529 observed at 250 + 50.
- A large reference group cannot make up for a small focal group.

The detailed results in §3.1–§3.5 are organized by finding (Siepe et al., 2024): group sizes and
power, unequal discrimination, matching on the rest score, the 2PL IRT test and the DIF estimates.
Table 8 gives the verdicts on the hypotheses: E1 and E3 were supported. E2 was not supported with
the registered predictions and was partly supported with the corrected ones.

### 3.1 Power is set by n_eq, and unequal groups behave like their harmonic mean

**The exact power analysis predicts simulated power (aim 3; Table 6).** Every pooled quantity in
Table 6 is within 1.4 MCSE of its exact value.

**Unequal groups (E1; Figure 1, Table 5).** The clean-anchor benchmark reached .529 at 250 + 50 and
.794 at 400 + 100, against exact values of .531 and .803. The purified CML LRT, purified MH and
M-SP reached .422, .398 and .410 at 250 + 50 and .673, .659 and .660 at 400 + 100. Each is within
.05 of its balanced power at the same n_eq. Moving from 250 + 50 to 150 + 150 raised their power by
.265–.274. Their Type I error without DIF was .044–.049. A large reference group does not make up
for a small focal group: an unbalanced design should be sized with n_eq, not with the total n.

### 3.2 Unequal slopes with impact inflate the Rasch-based tests, but not M-SP or the 2PL test

**The CML LRT and MH (E2; Figure 2).** The comparison with balanced groups leads to the case in
which the items differ. Pooled over the six items with slopes of 0.7 or 1.4, the purified CML LRT's
Type I error at μ = 0.5 was .072, .059 and .084 at the three sizes (exact .076, .064 and .078). Its
mean DIF estimate was −0.132 to −0.140 logits for the high-slope items and +0.140 to +0.155 for the
low-slope items, the signs of the corrected predictions. The purified MH stayed close to the nominal
level (.047–.056). Its mean DIF estimates had the same signs but about half the size (±0.07–0.08).
MH's own population values predict this: its artificial DIF is −0.074 to −0.079 logits for the
high-slope items and +0.057 to +0.059 for the low-slope items, and its Type I error for the six
extreme-slope items is .056, .053 and .056 at the three sizes (`mh_population.csv`), against .052,
.047 and .056 simulated.

**M-SP and the 2PL IRT test (Table 5).** M-SP held the level in all six 2PL conditions without DIF
(.042–.054). The 2PL IRT LRT, which models the slopes, had a Type I error of .044 and .050 in two of
the three 2PL conditions with impact and .068 in the third (400 + 100; 100 replications), the same
as the purified CML LRT there.

**The Rasch tree (E3; Table 5).** Without DIF, the tree split in .090, .067 and .110 of
replications at μ = 0.5 (exact .092, .072 and .095) and in .037–.047 at μ = 0. A split under unequal
slopes and impact is not evidence of DIF.

**Item-level detail (`exact_vs_simulated.csv`).** Over all 180 exact-against-simulated comparisons,
14 differ by more than 2 MCSE and 5 by more than 2.58. These are item-level or slope-group values,
correlated within a condition, and they are not all chance. For the CML LRT with all other items as
the anchor, the low-slope items' Type I error was above its exact value in 6 of 6 conditions (2PL, no
DIF: three sizes, two levels of impact), and the high-slope items' was below it in 6 of 6
(`s3_checks.txt`). The two deviations offset each other in the pooled value. The largest is at
400 + 100 with μ = 0.5, where the low-slope items' Type I error was .111 against an exact .077
(z = 3.2). The pooled value there was .088 against .078.

### 3.3 Rest-score matching fails under impact but is near the benchmark without it

**Without impact (Tables 4 and 7).** Logistic regression held the level when the groups had equal
means (.043–.058), and its power was close to the benchmark's. Its high power is genuine: in the same
one-way conditions its clean-item Type I error (.051–.066) was no higher than the purified CML LRT's
(.057–.085) or MH's (.055–.083) (`results/power_extension/summary_s3/s3_checks.txt`, item 5). It
and BROCA-DIF also give the clean items less bias than the purified CML LRT and MH (about −.10 at
50 per group and −.03 at 150).

**Under impact (Tables 4, 5 and 7; Figures 1, 2 and 4).** With impact of 0.5 SD, logistic regression
did not hold the level: .081–.229 in Block A and .093–.161 in Block B, with Rasch or 2PL items alike.
Its power for one-way DIF fell to .23–.37, from .50–.82 without impact (Table 5). Logistic
regression and BROCA-DIF biased every item by about −0.35 to −0.41 logits, and the bias did not
shrink with n. Their coverage fell from .87–.89 at 50 per group to .50 at 250. This bias explains
their inflated Type I error and their lost power when one-way DIF favours the lower-scoring focal
group. The baseline MIMIC biased the clean items under impact, as P0 found. Its bias was
constant at about −.26 latent units across n, and its coverage fell from .83 at 50 per group to .37
at 250 (Figure 4), the same pattern as logistic regression's.

**BROCA-DIF against logistic regression (aim 5, exploratory; Figures 2 and 3).** BROCA-DIF behaved
like logistic regression, including its inflated Type I error under impact (.101–.165 pooled over
the extreme-slope items, Figure 2). Its Type I error was higher in 26 of the 60 conditions (by
.003–.009), and its power was higher in 9 of 42 (by .007–.019). Its size-adjusted power did not
differ in any condition.

**Why impact biases these three methods by a constant amount.** The population values computed
after the run explain the pattern (`papers/p1/R/p1_impact_bias.R`; `impact_bias_*.csv` in
`papers/p1/results/`). Each estimator converges to δ\*_j, which is not zero when the groups differ in
mean ability, even though no item has DIF. δ\*_j depends on μ, the items and the matching score, but
not on n. The bias is therefore δ\*_j + O(1/n), not O(1/n), while the SE shrinks as s/√n for a
constant s. Coverage is then approximately

  coverage ≈ Φ(1.96 − |δ\*_j|√n/s) − Φ(−1.96 − |δ\*_j|√n/s),   (6)

which tends to 0 as n grows. Population values come from the 2¹⁰ response patterns of each group.
- *Logistic regression and BROCA-DIF: matching on the rest score.* Under the Rasch model, the item and
  the rest score R are independent given θ, so P(y_j = 1 | R = r, g) = E[Λ(θ − b_j) | R = r, g]. The
  posterior of θ given R = r combines P(R = r | θ) with the group's own ability distribution, so it
  regresses toward the group mean. A focal and a reference respondent with the same rest score do
  not have the same expected θ. With μ = 0.5 and the nine-item rest score, the focal respondent's
  E(θ | R) is .17–.24 lower (`impact_bias_posterior_theta.csv`). The group coefficient absorbs this
  difference: δ\* = −.17 logits for every clean item when there is no DIF, and −.18 for BROCA-DIF on
  the logit scale. The total score T, which includes the studied item, does not have this problem.
  It is sufficient for θ, so P(y_j = 1 | T = t, θ) = ε_j γ_{t−1}^{(j)} / γ_t does not involve θ, where
  ε_j = exp(−b_j), γ_t is the elementary symmetric function of order t of the ε's, and γ^{(j)} omits
  item j. The item is then independent of group given T. With T as the matching score, δ\* is −.002,
  which is why MH, matched on T, is consistent here (Holland & Thayer, 1988; Zwick, 1990). Excluding
  the studied item from the matching score turns a sufficient statistic into an unreliable
  covariate, and the regression to the group mean follows (DeMars, 2010).
- *Purification makes it worse.* δ\* grows as the matching score gets shorter: −.22 with six other
  clean items, −.29 with three and −.36 with one (`impact_bias_by_anchor.csv`). Under impact,
  purification flags clean items, because their δ\* is not zero, and drops them from the anchor.
  Flagging becomes more frequent as n grows, so the anchor shrinks: from 9.3 items on average at 50
  per group to 7.8 at 250 in a pilot of 200 replications (`impact_bias_purification_pilot.csv`).
  This is why the simulated bias without DIF (−.22 at 50 per group, −.25 at 250) exceeds the
  one-pass value of −.17 and creeps up with n. The pilot reproduces the simulation (−.222 and
  −.244). With one-way DIF of 0.8 on i1, i5 and i10, the DIF items in the matching score raise the
  focal group's score. This adds to the bias: δ\* is −.33 with the full rest score and −.21 with the
  clean anchor, against a simulated −.35 to −.41.
- *MIMIC, baseline specification (method 3).* The model is y\*_j = λ_j f + β_j x + ε_j with all ten
  β_j free and f uncorrelated with x, which assumes the groups have the same mean on f. The data have
  y\*_j ≈ λ_j θ_w − μ λ_j x, with θ_w the within-group ability. The model fits these data exactly,
  with f = θ_w and β_j = −μ λ_j: it assigns the impact to every item, in proportion to its loading.
  The model is saturated in the regressions of the items on x, so β̂_j is the probit difference of
  the two groups' endorsement rates, Φ⁻¹(p̂_jF) − Φ⁻¹(p̂_jR), with nothing matched (P0, §4.2, showed
  that its z is in effect the two-proportion test). For a Rasch item this is about
  −μ/√(1.702² + 1) = −.253; the exact value is −.252 to −.259 (−.256 on average), against a
  simulated −.249 to −.264. A `lavaan` fit to 100,000 respondents per group gives −.248 to −.264
  (`impact_bias_mimic_check.csv`). With this δ\* and the simulated SEs, Eq. 6 gives coverage of .84
  at 50 per group and .41–.42 at 250, against .83 and .37–.40 simulated. M-SP adds the regression of
  f on x and frees only the flagged items, so its bias shrinks with n.

Matching on the rest score, and the baseline MIMIC, therefore carry a bias that does not
depend on n. Under impact these methods cannot be compared with the others at face value.

### 3.4 The 2PL IRT test offers no gain over M-SP or MH

The 2PL IRT LRT (`mirt`, 100 replications) had a Type I error of .037–.068 without DIF. The highest,
.068, was in the 2PL 400 + 100 condition with impact, the condition in which the purified CML LRT
also had .068. Its power was close to that of the purified CML LRT, M-SP and MH: .23 / .48 / .64 /
.86 at 50–250 per group, against .24 / .48 / .68 / .90 for M-SP and .21 / .50 / .67 / .90 for MH
(Table 4). Its DIF estimates behave like theirs (§3.5).

### 3.5 DIF estimates (aim 4; Table 7, Figure 4)

All performance measures of the protocol are reported here, not only those that favour a method
(Siepe et al., 2024, recommendation 6).
- The two benchmarks are unbiased (|bias| ≤ .018), and their 95% intervals cover .943–.954.
- The purified CML LRT and MH understate the DIF items' shift (−.038 to −.056 at 150 + 150). They
  also give the clean items a negative bias, the contamination P0 described. That bias falls from
  about −.20 at 50 per group to −.02 at 250 (Figure 4), and their coverage stays at .916–.946. The
  2PL IRT LRT (`mirt`) behaves like them: DIF items −.057 to −.098, coverage .913–.930.
- The robust anchors have more bias (−.10 to −.14) but coverage of .92–.95. anchortest's coverage
  is lower (.867–.902).
- M-SP's clean-item bias shrinks with n, from −.10 to −.02, and its coverage is .91–.94.
- Logistic regression, BROCA-DIF and the baseline MIMIC are biased under impact by a constant
  amount (§3.3).
- With 50 focal examinees a few fits are degenerate (|estimate| > 5: 8 for `mirt`, 7 for the
  robust-anchor CML tests (6 with 3 anchor items, 1 with 5); MH 2 missing). Their medians and median
  absolute deviations (MADs) are in `aim4_robust_nF50.csv`.

**Table 4**

*Type I Error and Power of P0's and the Added Methods in P0's 40 Conditions (Block A: Rasch Items, Equal Groups)*

| Method | Type I, no DIF, μ = 0 (n = 50–250) | Type I, no DIF, μ = 0.5 (n = 50–250) | Power, one-way 0.8, μ = 0: n = 50 / 100 / 150 / 250 |
|---|---|---|---|
| Benchmark: θ known | .048–.056 | .048–.054 | .38 / .71 / .83 / .96 |
| CML LRT, true clean anchor (benchmark) | .052–.059 | .049–.055 | .34 / .64 / .80 / .94 |
| MIMIC, baseline specification | .046–.056 | .167–.603 | .32 / .62 / .78 / .93 |
| MIMIC with scale purification (M-SP) | .050–.059 | .053–.057 | .24 / .48 / .68 / .90 |
| Mantel–Haenszel, purified | .044–.055 | .047–.053 | .21 / .50 / .67 / .90 |
| CML LRT, purified | .046–.054 | .048–.051 | .24 / .49 / .69 / .90 |
| CML LRT, robust anchor (k = 5) | .041–.051 | .034–.044 | .21 / .45 / .64 / .88 |
| CML LRT, robust anchor (k = 3) | .028–.037 | .027–.033 | .18 / .38 / .55 / .81 |
| Rasch tree + anchortest | .010–.015 | .009–.013 | .12 / .44 / .66 / .91 |
| anchortest without the tree's gate | .064–.073 | .062–.066 | .27 / .52 / .71 / .92 |
| 2PL IRT LRT, purified (mirt)† | .044–.060 | .040–.058 | .23 / .48 / .64 / .86 |
| Logistic regression, purified | .050–.058 | .081–.229 | .30 / .61 / .79 / .94 |
| BROCA-DIF (exploratory) | .052–.061 | .086–.238 | .32 / .62 / .79 / .94 |

*Note.* Purpose: compare every method on P0's design. Rates are over the 10 items (Type I error,
no-DIF conditions) and over the three DIF items i1, i5 and i10 (power). μ = impact: the focal
group's θ ~ N(−μ, 1), the reference group's N(0, 1). Each range runs over the four group sizes (50,
100, 150 and 250 per group). The power column is for DIF of 0.8 logits in one direction at μ = 0.
There are 300 replications per condition. The MCSE is at most .005 for a Type I error near .05 (up
to .012 where it is inflated) and at most .023 for power. P0's methods (the first ten rows) were run
on data sets 297 of 300 of which are P0's (§2.2). Methods are defined in Table 2.
† 100 replications per condition (MCSE up to .035 for power).

**Table 5**

*Type I Error, Power and Rasch-Tree Splits by Group Sizes, Item Model and Impact*

| Groups | Items | μ | CML | MH | M-SP | mirt† | LR | Tree split | Benchmark power |
|---|---|---|---|---|---|---|---|---|---|
| **Panel A: no DIF (Type I error, all 10 items)** |  |  |  |  |  |  |  |  |  |
| 150 + 150 | Rasch | 0 | .053 | .055 | .059 | .060 | .057 | .063 | – |
| 150 + 150 | Rasch | 0.5 | .051 | .048 | .053 | .047 | .140 | .047 | – |
| 150 + 150 | 2PL | 0 | .044 | .041 | .044 | .041 | .044 | .047 | – |
| 150 + 150 | 2PL | 0.5 | .060 | .052 | .050 | .044 | .149 | .090 | – |
| 250 + 50 | Rasch | 0 | .044 | .044 | .049 | .037 | .046 | .033 | – |
| 250 + 50 | Rasch | 0.5 | .053 | .053 | .057 | .050 | .093 | .043 | – |
| 250 + 50 | 2PL | 0 | .049 | .047 | .046 | .046 | .051 | .040 | – |
| 250 + 50 | 2PL | 0.5 | .054 | .049 | .048 | .050 | .095 | .067 | – |
| 400 + 100 | Rasch | 0 | .044 | .045 | .047 | .038 | .047 | .040 | – |
| 400 + 100 | Rasch | 0.5 | .057 | .054 | .055 | .056 | .143 | .063 | – |
| 400 + 100 | 2PL | 0 | .043 | .043 | .042 | .037 | .043 | .037 | – |
| 400 + 100 | 2PL | 0.5 | .068 | .050 | .054 | .068 | .161 | .110 | – |
| **Panel B: one-way DIF of 0.8 logits on i1, i5, i10 (power)** |  |  |  |  |  |  |  |  |  |
| 150 + 150 | Rasch | 0 | .687 | .672 | .679 | .643 | .791 | .883 | .800 |
| 150 + 150 | Rasch | 0.5 | .720 | .686 | .668 | .630 | .367 | .857 | .804 |
| 150 + 150 | 2PL | 0 | .676 | .673 | .674 | .657 | .798 | .880 | .786 |
| 150 + 150 | 2PL | 0.5 | .667 | .661 | .673 | .677 | .359 | .917 | .796 |
| 250 + 50 | Rasch | 0 | .422 | .398 | .410 | .400 | .509 | .560 | .529 |
| 250 + 50 | Rasch | 0.5 | .410 | .412 | .410 | .427 | .232 | .537 | .541 |
| 250 + 50 | 2PL | 0 | .371 | .348 | .390 | .360 | .496 | .523 | .518 |
| 250 + 50 | 2PL | 0.5 | .426 | .406 | .432 | .457 | .238 | .597 | .552 |
| 400 + 100 | Rasch | 0 | .673 | .659 | .660 | .630 | .789 | .870 | .794 |
| 400 + 100 | Rasch | 0.5 | .719 | .717 | .697 | .753 | .368 | .900 | .806 |
| 400 + 100 | 2PL | 0 | .708 | .704 | .708 | .677 | .821 | .897 | .807 |
| 400 + 100 | 2PL | 0.5 | .667 | .657 | .696 | .713 | .324 | .913 | .802 |

*Note.* Purpose: show the effect of unequal groups, unequal slopes and impact. The 150 + 150 Rasch
rows are Block A conditions; all other rows are Block B. 2PL items have slopes of 1.0 (i1, i5, i7,
i10), 0.7 (i2, i4, i8) and 1.4 (i3, i6, i9). μ = impact in SD units (the focal group is lower).
Panel A: Type I error pooled over all 10 items. Panel B: power pooled over i1, i5 and i10 (DIF of
0.8 logits, easier for the focal group). Tree split = proportion of replications in which the Rasch
tree split on group (any DIF, not item-specific). Benchmark power = CML LRT with the true clean
anchor. All tests two-sided at α = .05; 300 replications per condition (MCSE .004–.009 for Type I
error, at most .021 for power and .029 for splits). CML, MH = purified CML LRT and Mantel–Haenszel;
M-SP = MIMIC with scale purification; LR = purified logistic regression.
† 2PL IRT LRT (`mirt`), purified; 100 replications per condition.

**Table 6**

*Exact Against Simulated Values for the Hypotheses' Predictions*

| Quantity | Groups | μ | Exact | Simulated (MCSE)‡ | z‡ |
|---|---|---|---|---|---|
| E1: power, CML LRT with clean anchor (i1, i5, i10) | 150 + 150 | 0 | .781 | .800 (.014) | 1.4 |
| E1: power, CML LRT with clean anchor (i1, i5, i10) | 250 + 50 | 0 | .531 | .529 (.017) | −0.1 |
| E1: power, CML LRT with clean anchor (i1, i5, i10) | 400 + 100 | 0 | .803 | .794 (.014) | −0.6 |
| E1: power, θ known (i1, i5, i10) | 150 + 150 | 0 | .829 | .833 (.012) | 0.3 |
| E1: power, θ known (i1, i5, i10) | 250 + 50 | 0 | .576 | .573 (.016) | −0.2 |
| E1: power, θ known (i1, i5, i10) | 400 + 100 | 0 | .841 | .840 (.012) | −0.1 |
| E2: Type I, CML LRT with all other items as anchor (six items with a = 0.7 or 1.4) | 150 + 150 | 0 | .050 | .052 (.005) | 0.3 |
| E2: Type I, CML LRT with all other items as anchor (six items with a = 0.7 or 1.4) | 250 + 50 | 0 | .050 | .052 (.005) | 0.4 |
| E2: Type I, CML LRT with all other items as anchor (six items with a = 0.7 or 1.4) | 400 + 100 | 0 | .050 | .049 (.005) | −0.1 |
| E2: Type I, CML LRT with all other items as anchor (six items with a = 0.7 or 1.4) | 150 + 150 | 0.5 | .076 | .080 (.007) | 0.6 |
| E2: Type I, CML LRT with all other items as anchor (six items with a = 0.7 or 1.4) | 250 + 50 | 0.5 | .064 | .063 (.006) | −0.2 |
| E2: Type I, CML LRT with all other items as anchor (six items with a = 0.7 or 1.4) | 400 + 100 | 0.5 | .078 | .088 (.007) | 1.4 |
| E2: artificial DIF, CML estimate, logits (a = 1.4: i3, i6, i9) | 150 + 150 | 0.5 | −0.140 | −0.147 (.018) | −2.3 to 1.2 |
| E2: artificial DIF, CML estimate, logits (a = 1.4: i3, i6, i9) | 250 + 50 | 0.5 | −0.140 | −0.155 (.025) | −0.8 to −0.6 |
| E2: artificial DIF, CML estimate, logits (a = 1.4: i3, i6, i9) | 400 + 100 | 0.5 | −0.140 | −0.150 (.019) | −1.6 to 1.3 |
| E2: artificial DIF, CML estimate, logits (a = 0.7: i2, i4, i8) | 150 + 150 | 0.5 | +0.131 | +0.141 (.018) | −0.9 to 2.7 |
| E2: artificial DIF, CML estimate, logits (a = 0.7: i2, i4, i8) | 250 + 50 | 0.5 | +0.131 | +0.145 (.025) | −0.1 to 1.8 |
| E2: artificial DIF, CML estimate, logits (a = 0.7: i2, i4, i8) | 400 + 100 | 0.5 | +0.131 | +0.149 (.018) | 0.5 to 1.4 |
| E3: global CML LR test (df = 9), 2PL items | 150 + 150 | 0 | .050 | .047 (.012) | −0.3 |
| E3: global CML LR test (df = 9), 2PL items | 250 + 50 | 0 | .050 | .040 (.011) | −0.9 |
| E3: global CML LR test (df = 9), 2PL items | 400 + 100 | 0 | .050 | .037 (.011) | −1.2 |
| E3: global CML LR test (df = 9), 2PL items | 150 + 150 | 0.5 | .092 | .090 (.017) | −0.1 |
| E3: global CML LR test (df = 9), 2PL items | 250 + 50 | 0.5 | .072 | .067 (.014) | −0.3 |
| E3: global CML LR test (df = 9), 2PL items | 400 + 100 | 0.5 | .095 | .110 (.018) | 0.8 |

*Note.* Purpose: test whether the exact analysis predicts simulated values. Exact = the
large-sample value from `R/13_extension_predict.R` (corrected version; it differs from the
registered predictions only in the sign of the E2 artificial DIF). z = (simulated − exact)/MCSE.
E1 rows: Rasch items, one-way DIF of 0.8 logits, power pooled over i1, i5 and i10. E2 and E3 rows:
2PL items, no DIF. Artificial DIF > 0 means easier for the focal group.
‡ For the artificial-DIF rows, the simulated value is the mean over the three items, the MCSE is the
largest of the three items' MCSEs, and z is the range of the items' z values.

**Table 7**

*Bias, RMSE and Coverage of the DIF Estimates at 150 + 150 (Rasch Items, One-Way DIF of 0.8 Logits)*

| Method | DIF items: bias | RMSE | Coverage | Clean items: bias | RMSE | Coverage |
|---|---|---|---|---|---|---|
| **Panel A: no impact (μ = 0)** |  |  |  |  |  |  |
| Benchmark: θ known | .010 | .280 | .950 | −.007 | .272 | .943 |
| CML LRT, true clean anchor (benchmark) | .018 | .301 | .951 | .001 | .298 | .945 |
| MIMIC, baseline specification | – | – | – | −.005 | .153 | .950 |
| MIMIC with scale purification (M-SP) | – | – | – | −.051 | .165 | .912 |
| Mantel–Haenszel, purified | −.050 | .344 | .926 | −.100 | .330 | .919 |
| CML LRT, purified | −.056 | .334 | .926 | −.095 | .321 | .917 |
| CML LRT, robust anchor (k = 5) | −.097 | .329 | .936 | −.111 | .317 | .932 |
| CML LRT, robust anchor (k = 3) | −.126 | .343 | .944 | −.139 | .322 | .945 |
| anchortest without the tree's gate | −.065 | .345 | .882 | −.104 | .318 | .898 |
| 2PL IRT LRT, purified (mirt)† | −.098 | .336 | .930 | −.117 | .334 | .920 |
| Logistic regression, purified | −.063 | .286 | .929 | −.029 | .266 | .944 |
| BROCA-DIF (exploratory) | −.045 | .286 | .930 | −.030 | .275 | .939 |
| **Panel B: impact (μ = 0.5 SD)** |  |  |  |  |  |  |
| Benchmark: θ known | −.005 | .265 | .949 | −.016 | .267 | .954 |
| CML LRT, true clean anchor (benchmark) | .011 | .290 | .954 | −.002 | .293 | .950 |
| MIMIC, baseline specification | – | – | – | −.264 | .303 | .571 |
| MIMIC with scale purification (M-SP) | – | – | – | −.048 | .162 | .923 |
| Mantel–Haenszel, purified | −.038 | .346 | .922 | −.079 | .317 | .931 |
| CML LRT, purified | −.040 | .325 | .922 | −.072 | .308 | .931 |
| CML LRT, robust anchor (k = 5) | −.097 | .321 | .924 | −.106 | .311 | .935 |
| CML LRT, robust anchor (k = 3) | −.127 | .335 | .929 | −.137 | .316 | .949 |
| anchortest without the tree's gate | −.063 | .337 | .867 | −.095 | .314 | .902 |
| 2PL IRT LRT, purified (mirt)† | −.057 | .378 | .913 | −.080 | .317 | .936 |
| Logistic regression, purified | −.386 | .477 | .661 | −.362 | .453 | .720 |
| BROCA-DIF (exploratory) | −.374 | .471 | .682 | −.372 | .466 | .714 |

*Note.* Purpose: compare the methods' estimates of δ_j (Eq. 3). Block A conditions. Estimates are
in logits, + = easier for the focal group. DIF items: i1, i5, i10 (true δ = 0.8); bias is
directional, (estimate − 0.8) × sign(0.8), so negative means the DIF is understated. Clean items:
the other seven (true δ = 0). Coverage = proportion of 95% intervals (estimate ± 1.96 SE;
BROCA-DIF: posterior interval) that contain the true value. MIMIC estimates on its own latent scale,
so only its clean items are summarized. The Rasch tree has no estimate of its own. 300 replications
(MCSE at most .015 for bias and .018 for coverage); † 100 replications, with method 11's estimates
and SEs from the corrected rerun (deviation (e), Table 9). Every condition is in `aim4_pooled.csv`;
Figure 4 shows the clean items by group size.

**Table 8**

*Verdicts on the Hypotheses (`hypotheses_verdicts.csv`)*

| Hypothesis | Predictions | Verdict | Rules (purified CML LRT; purified MH; M-SP) |
|---|---|---|---|
| E1, unequal groups | Registered | Supported | (a)–(d) all hold |
| E2, unequal discrimination × impact | Registered | **Not supported** | CML: (b) fails; MH: (a) and (b) fail; M-SP (e) holds |
| E2, unequal discrimination × impact | Corrected (deviation (a)) | Partly supported | CML: all hold; MH: (a) fails; M-SP (e) holds |
| E3, the Rasch tree | Registered | Supported | (a) and (b) hold |

*Note.* Purpose: state each hypothesis's verdict once. Rules (a)–(e) are those of protocol §6. The
corrected E2 row uses the corrected predictions (§2.6). Rule (a) is as registered in both E2 rows,
including its use of the CML LRT's targets for MH (deviation (b)). With the registered predictions,
rule (b) fails because the registered signs of the artificial DIF are reversed.

**Figure 1**

*Power Against the Harmonic-Mean Group Size, by Method*

![Figure 1](../papers/p1/results/figure1_power_neq.png)

*Note.* Purpose: show that unequal groups have the power of balanced groups of size n_eq (Eq. 5).
Rasch items, one-way DIF of 0.8 logits on i1, i5 and i10 (easier for the focal group). Power is the
mean over the three DIF items. Each panel shows two series: no impact (μ = 0; blue, solid) and
impact of 0.5 SD (μ = 0.5, the focal group lower; orange, dashed). Filled points, joined, are equal
groups (50, 100, 150 and 250 per group). Open points, not joined, are unequal groups, plotted at
n_eq = 2/(1/n_R + 1/n_F): 250 + 50 at n_eq 83.3 and 400 + 100 at n_eq 160. Bars are ±2 MCSE (300
replications; 100 for `mirt`). The dotted curve is the exact power of the CML LRT with the true clean
anchor at μ = 0 (`R/power/exact_power.R` and `R/13_extension_predict.R`); it is the μ = 0 reference
only. Under impact, logistic regression and BROCA-DIF (exploratory) lose most of their power
(.16–.47), because matching on the rest score biases every item against the lower-scoring focal group
(§3.3); their Type I error is then inflated (Figure 2). The Rasch tree panel shows the tree gate
followed by anchortest (method 8): its power is limited by the gate, which must split first. In this
figure only, colour codes impact; in Figures 2 and 4 it codes the method.

**Figure 2**

*Type I Error by Item Slope, Group Sizes and Impact (2PL Items, No DIF)*

![Figure 2](../papers/p1/results/figure2_type1_slope.png)

*Note.* Purpose: show which methods are inflated by unequal slopes with impact (E2). Each point is
the Type I error pooled over the items with that slope: 0.7 (i2, i4, i8), 1.0 (i1, i5, i7, i10) and
1.4 (i3, i6, i9). The right-hand column of each panel pools the six items with slopes of 0.7 or 1.4,
the quantity E2 tests. Bars are ±2 MCSE (300 replications; 100 for `mirt`). The y-axis stops at .14.
Rates above it (logistic regression .144–.209 and BROCA-DIF .148–.224, all under impact) are not
drawn as points: an arrow in the method's colour at the top edge marks each, labelled with the rate,
and the connecting line breaks there. Error bars that cross .14 are clipped at the edge. The grey
band is .05 ± .015, rule E2(c)'s range at μ = 0. The black bar in the pooled column at μ = 0.5 is E2
rule (a)'s target: the exact Type I error of the CML LRT with all other items as the anchor (.076,
.064 and .078); rule (a) applies it, ± .03, to the purified CML LRT and the purified MH. The Rasch
tree (method 8, purple +) flags items only after the tree splits, so its Type I error is low.
BROCA-DIF (method 13, exploratory; green ×) tracks logistic regression in every condition: both
match on the rest score, and both are inflated under impact. MIMIC, baseline specification (method 3),
is left out: under impact its Type I error by slope group is .143–.594, above the axis
(`rates_slope_2pl.csv`). μ = impact in SD units (the focal group is lower).

**Figure 3**

*BROCA-DIF Minus Logistic Regression, by Condition (Aim 5, Exploratory)*

![Figure 3](../papers/p1/results/figure3_broca_vs_lr.png)

*Note.* Purpose: compare BROCA-DIF with logistic regression on identical inputs. Each point is one
condition: 60 for Type I error, and the 42 conditions with DIF for power and size-adjusted power.
The y-axis is BROCA-DIF's rate minus logistic regression's rate, paired by data set; bars are ±2 MCSE
of the paired difference. The x-axis is logistic regression's rate. Colour shows which method has
the higher rate: red = BROCA-DIF, blue = logistic regression, grey = equal. Filled points differ by
more than 2 paired MCSE (a difference); open points are ties. Both methods match on the purified
rest score (Table 2, methods 12 and 13).

**Figure 4**

*Bias and Coverage of the Clean Items' DIF Estimates Against Group Size (Aim 4)*

![Figure 4](../papers/p1/results/figure4_aim4_clean_bias.png)

*Note.* Purpose: show which biases shrink with n and which do not. Block A: Rasch items, equal
groups, one-way DIF of 0.8 logits on i1, i5 and i10. Values are pooled over the seven clean items
(true DIF 0). Coverage is that of the estimate ± 1.96 SE; for BROCA-DIF it is the 95% posterior
interval. Bars are ±2 MCSE (300 replications; 100 for `mirt`, whose estimates and SEs come from the
corrected rerun; deviation (e), Table 9). Reference lines are at 0 and .95. The two MIMIC methods
(dashed lines) estimate on the model's latent scale, so their bias is in latent units rather than
logits: compare its sign and trend, not its size. Their coverage compares directly. Points are dodged
horizontally for legibility.

### 3.6 Deviations from the registered protocol

The full run used the registered run script (`R/14_extension_run.R`) and seeds. Table 9 lists the
deviations from the registered protocol; the full record, with the commit or file behind each, is
in the deviations supplement (`papers/p1/report/supplement_deviations.md`, §2). None changed a data set or a
two-sided test decision of the primary run, and the registered results are reported alongside every
corrected one. The prediction error (a) was disclosed in an update to the OSF registration (made
25 November 2026, approved by 2 December 2026; `docs/protocols/p1_osf_update_2026-11-25.md`).

**Table 9**

*Deviations From the Registered Protocol*

| Deviation | When found | Why | Effect on results |
|---|---|---|---|
| (a) The prediction script (R/13) put the focal group at N(+μ, 1), not N(−μ, 1) | 22 November, after the full run, while the summary script was piloted | Coding error | None on data or rates. E2's predicted artificial DIF changes sign; E2 is evaluated with both predictions (Table 8) |
| (b) E2 rule (a) applies the CML LRT's targets to MH | 24 November, when MH's own population values were computed | MH's expected Type I error (.053–.056) is below rule (a)'s .065 | None on data or rates. MH's failure of rule (a) is reported as registered; the rule was not changed |
| (c) Block A reuses 11,880 of P0's 12,000 data sets | 22 November, before the full run; the registered seeds were kept | The registered seeds are P0's shifted by three replications | None on data or rates. Block A is a check of the code, not an independent replication; never pooled with P0 |
| (d) Method 11 (`mirt`): 100 replications; a second, 300-replication run | 23 November (timing pilot); second run 4–5 December, after rates were read | Protocol §7's 48-hour rule; the second run is a sensitivity analysis | None on rates: all 60,000 two-sided decisions in replications 1–100 agree. The 100-replication run is primary |
| (e) Method 11's estimate and SE: (d_F − d_R)/a breaks down when a is near 0 | 6 December, independent review | Coding error | None on two-sided decisions or rates (six one-sided decisions changed). Method 11's estimates come from a corrected rerun; robust n_F = 50 summaries added for all methods |
| (f) Method 11's non-converged fits and negative likelihood ratios | Independent review, 6 December | Kept as run, as the protocol's treatment of failures as non-flags | Decisions kept as run; review estimated that non-converged fits add about .001 to method 11's Type I error |
| (g) E2 rules (c) and (d): which items rule (c) pools, and at which μ rule (d) applies | 22 November, when the summary script was written | The protocol does not say | None on data or rates; neither choice changes a verdict |

*Note.* Dates are in 2026. Commits and files behind each row: deviations supplement, §2.

## 4. Discussion

The simulation shows that the power of item-level DIF tests is a property of the design that can be
computed in advance. The exact power analysis, computed before any data were generated, predicted
the simulated power: every pooled quantity in Table 6 was within 1.4 MCSE of its exact value. Three
conditions common in practice qualify P0's conclusions.
- *Unequal groups (E1, supported).* The purified CML LRT, purified MH and M-SP behaved like
  balanced groups of the same effective size. At 250 + 50 their power was .398–.422, and moving to
  150 + 150 raised it by .265–.274. An unbalanced design should be sized with n_eq, not with the
  total n.
- *Unequal discrimination with impact (E2; Table 8).* The purified CML LRT showed artificial DIF of
  −0.132 to −0.140 logits for the high-slope items and +0.140 to +0.155 for the low-slope items, with
  Type I error of .072, .059 and .084 at μ = 0.5. MH's artificial DIF was about half as large, as its
  own population values predict, so its Type I error stayed near nominal (.047–.056). M-SP held the
  level (.042–.054).
- *The Rasch tree (E3, supported).* Without DIF it split in .090, .067 and .110 of replications at
  μ = 0.5, against .037–.047 at μ = 0. A split under unequal slopes and impact is not evidence of DIF.
- *Matching on the rest score fails under impact.* With a 0.5 SD difference in group means,
  logistic regression and BROCA-DIF had Type I error up to .229 and .238 and biased every item by
  about −0.35 to −0.41 logits. The baseline MIMIC had Type I error up to .603 and a bias of
  about −.26 latent units. In all three the bias is constant in n, so coverage falls as n grows (to
  .50 and .37 at 250 per group). Given the rest score, expected ability regresses toward the group
  mean, while the total score, sufficient under the Rasch model, leaves no group effect (δ\* = −.002
  for MH). Purification shortens the anchor and makes the bias worse. Without impact, logistic
  regression's high power is genuine (its clean-item Type I error is no higher than the purified
  methods'). None of these three methods suits groups that may differ in mean ability.
- *The 2PL IRT LRT* (`mirt`, 100 replications) performed like the purified CML LRT and offered no
  gain over M-SP or MH.

**Limitations.**
- Uniform DIF only.
- Simulation: method 11 (`mirt`) ran 100 replications per condition, not 300. Block A regenerates
  11,880 of P0's 12,000 data sets, so its rates for P0's methods are a check of the code, not new
  evidence. E2's corrected predictions, MH's population values and the rest-score explanation were
  computed after the run.

## 5. Conclusions

The power of item-level DIF tests for binary items follows from the design. Unequal groups cost
power as their effective size predicts (E1). Unequal slopes combined with impact create artificial
DIF in Rasch-based tests, about ±0.14 logits in the CML LRT and half that in MH, while M-SP holds
the level (E2; Table 8), and the Rasch tree splits without DIF in up to 11% of replications (E3).
Methods that match on the rest score (logistic regression, BROCA-DIF) and the baseline
MIMIC have a constant bias under impact, so their coverage falls as n grows.

## Data and code availability

**Simulation.** The registered protocol is `papers/p1/protocol/p1_simulation_ADEMP.md` at commit
`5716f64` (tag `p1-registered-5716f64`); the registered run script is `R/14_extension_run.R` at
`cc47a17` (tag `p1-runscript-cc47a17`). Outputs are in `results/power_extension/`; the commits behind
every result are listed in the deviations supplement, §1. Tables are generated by
`papers/p1/R/p1_tables_part1.R` and figures by `papers/p1/R/p1_figures.R`.

**Software.** Methods 1–10, 12 and 13 ran in R 4.3.3 (R Core Team, 2024) with lavaan 0.6-17
(Rosseel, 2012), psychotree 0.16-0 and psychotools 0.7-3 (Strobl et al., 2015; Kopf et al., 2015).
Method 11 ran in R 4.5.1 (R Core Team, 2025) with mirt 1.48 (Chalmers, 2012) on the author's laptop
(Windows 11); its corrected rerun used R 4.3.3 with mirt 1.48. Figures use ggplot2 3.4.4 (Wickham,
2016); Figures 1, 2 and 4 were re-rendered with the method names of this version in R 4.5.1 with
ggplot2 4.0.3. Full `sessionInfo()` outputs are in `results/power_extension/` and `papers/p1/results/`.

## AI assistance

Code, analyses and drafts of this report were developed with Claude (Anthropic) as a coding and
writing assistant, under the author's direction. The author designed the study, checked the
results and is responsible for the content.

## References

Albert, J. H., & Chib, S. (1993). Bayesian analysis of binary and polychotomous response data. *Journal of the American Statistical Association, 88*(422), 669–679.

Chalmers, R. P. (2012). mirt: A multidimensional item response theory package for the R environment. *Journal of Statistical Software, 48*(6), 1–29. https://doi.org/10.18637/jss.v048.i06

DeMars, C. E. (2010). Type I error inflation for detecting DIF in the presence of impact. *Educational and Psychological Measurement, 70*(6), 961–972. https://doi.org/10.1177/0013164410366691

Finch, H. (2005). The MIMIC model as a method for detecting DIF: Comparison with Mantel–Haenszel, SIBTEST, and the IRT likelihood ratio. *Applied Psychological Measurement, 29*(4), 278–295. https://doi.org/10.1177/0146621605275728

Holland, P. W., & Thayer, D. T. (1988). Differential item performance and the Mantel-Haenszel procedure. In H. Wainer & H. I. Braun (Eds.), *Test validity* (pp. 129–145). Erlbaum.

Kopf, J., Zeileis, A., & Strobl, C. (2015). Anchor selection strategies for DIF analysis: Review, assessment, and new approaches. *Educational and Psychological Measurement, 75*(1), 22–56. https://doi.org/10.1177/0013164414529792

Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation studies to evaluate statistical methods. *Statistics in Medicine, 38*(11), 2074–2102. https://doi.org/10.1002/sim.8086

R Core Team. (2024). *R: A language and environment for statistical computing* (Version 4.3.3) [Computer software]. R Foundation for Statistical Computing. https://www.R-project.org/

R Core Team. (2025). *R: A language and environment for statistical computing* (Version 4.5.1) [Computer software]. R Foundation for Statistical Computing. https://www.R-project.org/

Rosseel, Y. (2012). lavaan: An R package for structural equation modeling. *Journal of Statistical Software, 48*(2), 1–36. https://doi.org/10.18637/jss.v048.i02

Siepe, B. S., Bartoš, F., Morris, T. P., Boulesteix, A.-L., Heck, D. W., & Pawel, S. (2024). Simulation studies for methodological research in psychology: A standardized template for planning, preregistration, and reporting. *Psychological Methods.* https://doi.org/10.1037/met0000695

Strobl, C., Kopf, J., & Zeileis, A. (2015). Rasch trees: A new method for detecting differential item functioning in the Rasch model. *Psychometrika, 80*(2), 289–316. https://doi.org/10.1007/s11336-013-9388-3

Swaminathan, H., & Rogers, H. J. (1990). Detecting differential item functioning using logistic regression procedures. *Journal of Educational Measurement, 27*(4), 361–370.

Wang, Q. (2026). *A wider window, the same wall: Two decades of item-level DIF tests for binary items* [Report]. (DOI to follow.) [Cited as P0.]

Wang, Q., Diemer, M. A., & Maier, K. S. (2013). Applying Bayesian modeling and receiver operating characteristic methodologies for test utility analysis. *Educational and Psychological Measurement, 73*(2), 275–292. https://doi.org/10.1177/0013164412455027

Wang, W.-C., Shih, C.-L., & Yang, C.-C. (2009). The MIMIC method with scale purification for detecting differential item functioning. *Educational and Psychological Measurement, 69*(5), 713–731. https://doi.org/10.1177/0013164409332228

Wickham, H. (2016). *ggplot2: Elegant graphics for data analysis* (2nd ed.). Springer.

Woods, C. M. (2009). Evaluation of MIMIC-model methods for DIF testing with comparison to two-group analysis. *Multivariate Behavioral Research, 44*(1), 1–27. https://doi.org/10.1080/00273170802620121

Woods, C. M., Oltmanns, T. F., & Turkheimer, E. (2009). Illustration of MIMIC-model DIF testing with the Schedule for Nonadaptive and Adaptive Personality. *Journal of Psychopathology and Behavioral Assessment, 31*(4), 320–330. https://doi.org/10.1007/s10862-008-9118-9

Zwick, R. (1990). When do item response function and Mantel-Haenszel definitions of differential item functioning coincide? *Journal of Educational Statistics, 15*(3), 185–197. https://doi.org/10.2307/1165031
