# When Groups Differ in Size and Ability: A Registered Simulation of 13 Methods for Detecting DIF in Short Binary Scales

Qiu Wang (ORCID iD: https://orcid.org/0000-0003-1635-8050), Syracuse University · December 29, 2026

Registration: https://osf.io/35nvh/. Supplement, code and results: https://doi.org/10.5281/zenodo.25743229. Text and figures: CC BY 4.0.

## Abstract

Tests of differential item functioning (DIF) in short scales often face a small focal group, a group difference in mean ability (impact), and no item known to be free of DIF. This registered simulation compared 13 methods in 60 conditions, 20 of them new, with ten binary items and 50 to 400 respondents per group. With equal slopes and means, the two unequal designs had, within the registered margins, the power of balanced groups of the harmonic-mean size, for a known and a purified anchor (flagged items removed and tests repeated). When DIF favoured one group, methods that searched for an anchor lost power and flagged more items without DIF. With 250 and 50 respondents, equal slopes, and DIF of 0.8 logits in three items, purified tests had 73% to 80% of the power of a known-anchor test. Impact combined with unequal slopes produced false DIF in tests that assume equal slopes, even with a known anchor. For the conditional likelihood ratio test, the size of this false DIF was close to the value computed in advance. Under impact, logistic regression on a score without the studied item, its Bayesian probit counterpart, and a latent-variable (MIMIC) model that assumes equal means had Type I error of .08 to .60, which rose with group size. With equal means, they maintained the nominal level. Without DIF, the Mantel–Haenszel test and a purified MIMIC model remained close to that level, although Mantel–Haenszel estimates showed false DIF under impact with unequal slopes. When DIF favours one group, power computed for a known anchor is an upper limit.

*Keywords:* differential item functioning, anchor items, impact, power analysis, small samples

## 1. Introduction

Fair comparison of two groups on a scale requires that respondents with the same level of the measured trait have the same probability of endorsing an item. An item that violates this requirement shows differential item functioning (DIF; Dorans & Holland, 1992; Zwick, 1990; Figure 1A). Tests of DIF compare a reference group with a focal group after matching respondents on the trait or on an observed score (Holland & Thayer, 1986). In small studies, three conditions can threaten this comparison simultaneously: the focal group is small, the groups differ in mean ability, and no item is known in advance to be free of DIF. The studies reviewed below examined these conditions in long scales, large samples or groups of equal size.

A small focal group limits the power to detect DIF (Figure 1C). Power can be computed before data collection for tests of the Rasch model (Rasch, 1961) under conditional maximum likelihood (Draxler & Alexandrowicz, 2015), for tests of more general item response models under marginal maximum likelihood (Zimmer, Draxler, & Debelak, 2023), and for the Mantel–Haenszel test in long scales (Li, 2015). At a fixed total sample size, power falls as the groups become less equal, both in the formula of Li (2015) and in simulations with a matching set of 40 items (Paek & Guo, 2011). These studies assume a long scale or an anchor free of DIF. The effect of the anchor on power (Zimmer et al., 2023) and the behaviour of unequal groups after purification of the matching set (Paek & Guo, 2011) were identified as topics for further research.

A difference in ability between the groups threatens the matching. A difference in performance between two groups is called impact (Dorans & Holland, 1992, p. 4), and this paper uses the term for the underlying difference in mean ability (DeMars, 2010; Figure 1B). Impact describes persons and DIF describes items. Impact nevertheless appears as DIF when groups are matched on an unreliable observed score, a particular risk in short scales (DeMars, 2010). The Rasch model protects against this confusion. The slope of an item describes how strongly the probability of endorsing it changes with ability. With equal slopes, the total score carries all the information about ability (Birnbaum, 1968), and a test that matches on the total score, including the studied item, is valid under impact (Holland & Thayer, 1986; Zwick, 1990). A score that excludes the studied item does not provide this protection, even when all slopes are equal (DeMars, 2010; Holland & Thayer, 1986; Zwick, 1990; Figure 1F).

Unequal slopes remove the protection. The score that carries all the information about ability is then a sum weighted by the slopes (Andersen, 1977; Birnbaum, 1968), and matching on the unweighted total score leaves a group difference in items without DIF. This error, called *false DIF* in this paper (Figure 1E), has been documented for groups of equal size. With a mean difference of one standard deviation, the Mantel–Haenszel test flagged items without DIF, particularly easy items with high slopes (Roussos & Stout, 1996). Rasch-based estimates favoured the group with the lower mean on low-slope items and the group with the higher mean on high-slope items (DeMars & Jurich, 2015). Tree methods detect DIF by splitting the sample (Strobl, Kopf, & Zeileis, 2015; Vaughn & Wang, 2010). The Rasch tree, a global test of equal item parameters, maintained its error rate under impact for items that follow the Rasch model (Strobl et al., 2015). Its behaviour under impact with unequal slopes has received less study.

An unknown anchor affects both power and error. The anchor is the set of items that places the two groups on a common scale. Anchor items with DIF shift the estimates of all other items, and items without DIF are flagged as a result (Kopf, Zeileis, & Strobl, 2015a; Figure 1D). The shift cancels when DIF items favour different groups to the same degree and accumulates when they favour the same group (Wang & Yeh, 2003). Purification, the usual remedy, removes flagged items from the anchor and repeats the tests (Candell & Drasgow, 1988; Dorans & Holland, 1992; Holland & Thayer, 1986). Its success depends on power to detect the DIF items, which small groups lack. Comparisons of anchor selection strategies have used 40 items and 250 to 1,500 respondents per group (Kopf et al., 2015a), and the cost of the search in shorter scales and smaller groups remains to be established.

For ten-item scales with equal slopes and small groups of equal size, Wang (2026a) found that this cost depends on the net direction of DIF. When DIF favoured one group, purified tests had less power than a test with a DIF-free anchor and flagged more items without DIF. With mixed directions, these losses were small or absent. The same study argued that tests of single items are needed in addition to tests of the whole scale. In the metaphor of the forest and the trees, a test-level analysis evaluates the forest, that is, whether DIF shifts the comparison of the groups. It does not identify the trees, the individual biased items, because their effects can cancel at the level of the test (Halpin, 2026) while the items remain biased.

Four gaps follow from this literature. First, the power of unequal groups has not been established for a short scale that must supply its own anchor. Second, the cost of finding an anchor in a short scale is known only for equal groups and equal slopes. Third, false DIF from impact with unequal slopes has been shown for groups of equal size, and its computation in advance has received less study. Fourth, the consequences of matching on an observed score after purification have not been compared with those of matching on latent ability in the studies reviewed.

The present study addresses the four gaps in one registered simulation that applies 13 methods to the same data sets in 60 conditions. It builds on Wang (2026a) and uses the same simulation code (Wang, 2026b). Twenty conditions, those with unequal groups or unequal slopes, are new for all methods. The other 40 repeat the earlier design and add three methods. Each gap leads to one question, and each question corresponds to one panel of Figure 1 (Panels C to F).

1. **Unequal groups (Panel C).** Does a DIF test with unequal groups have the power of a test with balanced groups of the harmonic-mean size, with a known and with a purified anchor?
2. **Unknown anchor (Panel D).** To what extent does an anchor selected from the data reduce power and increase the false flagging of items without DIF?
3. **Unequal slopes with impact (Panel E).** What is the size of the false DIF of tests that assume equal slopes, does it agree with values computed before data collection, and do methods that estimate both the slopes and the difference in means avoid it?
4. **Matching (Panel F).** Which methods of matching respondents maintain a Type I error rate close to .05 when the groups differ in mean ability?

The simulation is reported by the ADEMP structure: aims, data-generating mechanism, estimands, methods and performance measures (Morris, White, & Crowther, 2019; Siepe et al., 2024).

**Figure 1**

*What DIF Is, What Impact Is, and Four Challenges in Testing for DIF in Short Scales With Small Groups*

![Figure 1](../results/paper/figures/figure1.png)

*Note.* Positive values mean that the item is easier for the focal group. All scales have ten items with the difficulties of Table 3. All values are computed from the model. (A) An item with difficulty 0 in the reference group and uniform DIF of 0.8 logits. (B) Ability has a standard deviation of 1 in both groups, and the mean of the focal group is 0.5 lower. Panels E and F use this difference. (C) Power of the conditional maximum likelihood ratio test with a known anchor, averaged over three Rasch items with DIF of 0.8 logits, with equal group means. The lines are for focal groups of 50, 100 and 150. Points mark three designs of this study, labelled *n*_R + *n*_F (reference + focal). (D) Items 1, 5 and 10 have DIF of 0.8 logits. The groups are placed on one scale by equal mean difficulty over all ten items. (E) Large-sample DIF estimate from the Rasch model for each of ten items without DIF, tested against the other nine, when the slopes differ (150 + 150). Labels give the mean for each slope. (F) Difference between the focal and reference groups in the log odds of endorsing item 4 when respondents are matched on a score. The items follow the Rasch model without DIF. The total score runs from 0 to 10. The rest score leaves item 4 out and runs from 0 to 9, so the same number on the axis is not the same score for the two lines. Crosses mark total scores of 0 and 10, where the responses of the two groups to item 4 cannot differ.

## 2. Method

### 2.1 Aims, questions and hypotheses

The protocol, the hypotheses and the computed values were registered on the Open Science Framework before the simulation was run (https://osf.io/35nvh/). The study has five aims: to compare the methods in all conditions (Aim 1), to test three hypotheses on unequal groups and unequal slopes (Aim 2), to compare computed power with simulated power (Aim 3), to describe the accuracy of the DIF estimates (Aim 4), and to compare a Bayesian probit model with logistic regression (Aim 5, exploratory).

Table 1 links these aims to the four questions of the Introduction and to two overall purposes, the comparison of all 13 methods and the accuracy of their estimates. The hypotheses concern questions 1 and 3 and name five of the 13 methods. The tests of Hypotheses 1 to 3 by their registered rules are confirmatory, and Table 2 gives the rules. All other analyses are exploratory: they were not tied to a registered hypothesis, and they describe patterns that future studies can test.

**Table 1**

*Purposes, Questions, Aims and Methods of the Study*

| Purpose or question | Registered aim | Hypothesis | Methods compared | Main measures | Results |
|---|---|---|---|---|---|
| **Overall purpose:** Compare the 13 methods on the same data | 1 | – | All 13 | Type I error, false-positive rate, relative power, AUC | 3.1 |
| **Question 1.** Unequal groups | 2, 3 | 1 | Unequal with balanced groups, for the known anchor (2) and the purified tests (4, 5, 6) | Power, Type I error | 3.2 |
| **Question 2.** Unknown anchor | 1 | – | Known anchor (2) with methods that select an anchor (4 to 9, 11) | Relative power, false-positive rate | 3.3 |
| **Question 3.** Unequal slopes with impact | 2, 3 | 2, 3 | Registered: purified tests (4, 5, 6) and the Rasch tree (8). Exploratory: all methods that test single items | Type I error and mean DIF estimate by slope, split rate | 3.4 |
| **Question 4.** Matching | 1, 5 | – | Methods whose matching needs equal means (3, 12, 13) with their counterparts (4, 5, 11) | Type I error, bias, coverage | 3.5 |
| **Overall purpose:** Describe the accuracy of all estimates | 4 | – | All that estimate DIF for an item | Bias, coverage | 3.6 |

*Note.* Numbers in parentheses are those of Table 5. Methods 1 and 10 serve the comparison of all methods. AUC = area under the receiver operating characteristic curve (Section 2.5), which was not registered.

**Question 1: Unequal groups.** Let δ_j be the DIF of item *j* in logits. For a test with a known anchor, the large-sample power at a two-sided level of .05 is approximately

  power = Φ(z_j − 1.96) + Φ(−z_j − 1.96),  z_j = δ_j / √Var(δ̂_j),   (1)

  Var(δ̂_j) = 1/(n_R I_R) + 1/(n_F I_F),   (2)

where δ̂_j is the estimate of δ_j, Φ is the standard normal distribution function, n_R and n_F are the sizes of the reference and focal groups, and I_R and I_F are the information that one respondent of each group gives about the item, averaged over the ability distribution of that group and after allowing for the estimation of the other items. When both groups give the same information, Equation 2 depends on the group sizes only through their harmonic mean,

  n_eq = 2 / (1/n_R + 1/n_F).   (3)

Groups of 250 and 50 have n_eq = 83.3, and groups of 400 and 100 have n_eq = 160. As n_R grows without limit, n_eq approaches 2n_F, and the smaller group sets a ceiling on power. Equations 1 to 3 are approximations that explain the prediction. The computed values in this paper are derived from the noncentrality of the likelihood ratio test, given by the expected conditional log-likelihood of the model with and without DIF (Draxler & Alexandrowicz, 2015). For Questions 1 and 3, the noncentrality gives power, Type I error and the split rate, and the same likelihood gives the size of false DIF.

*Hypothesis 1:* With Rasch items and equal group means, power with unequal groups equals power with balanced groups of size n_eq. The computed power of the test with a known anchor is .531 at 250 + 50 (reference + focal) and .803 at 400 + 100.

**Question 2: Unknown anchor.** Equations 1 and 2 assume a known anchor. When the anchor must be selected from the data, DIF items that remain in it conceal part of the DIF and shift the other items. In equal groups, false positives increased when DIF favoured one group (Wang, 2026a), and the protocol expected the same pattern. This question has no registered hypothesis.

**Question 3: Unequal slopes with impact.** Under impact, the Rasch model assigns a biased difficulty to items whose slopes are far from the average, and a test detects a group difference in an item without DIF. The source of this error is that, when items differ in slope, respondents with high and with low scores yield different estimates of Rasch difficulty (Andersen, 1973), and so do groups that differ in mean ability. For slopes of 0.7 and 1.4 and an impact of 0.5 standard deviations, the computed size of this false DIF is 0.13 to 0.14 logits. Low-slope items appear easier, and high-slope items harder, for the group with the lower mean (DeMars & Jurich, 2015). The same error is expected for the Mantel–Haenszel test, which matches on the unweighted total score, and not for a MIMIC model with scale purification, which estimates a loading for each item and the difference in means.

*Hypothesis 2:* With unequal slopes, impact and no DIF, the purified Mantel–Haenszel test and the purified conditional likelihood ratio test find false DIF in the items with slopes of 0.7 and 1.4, and a MIMIC model with scale purification does not.

*Hypothesis 3:* Under the same conditions the Rasch tree splits, although no item has DIF. The computed split rates are .092, .072 and .095 at 150 + 150 (reference + focal), 250 + 50 and 400 + 100.

The signs in rule 2b (Table 2) follow from the registered design, in which the focal group has the lower mean. The registered version of this rule had them reversed because of an error in the script for the predictions, which was corrected after the simulation was run (Section S4).

**Question 4: Matching.** The methods replace ability by a score, estimate it, or remove it from the likelihood. Some of these approaches are valid only when the groups have equal means. This question has no registered hypothesis.

**Table 2**

*Rules for Evaluating the Hypotheses*

| Rule | Condition | Requirement |
|---|---|---|
| 1a | Unequal groups, DIF of 0.8 logits | Power with the known anchor is within 2 MCSE of .531 (250 + 50) and .803 (400 + 100) |
| 1b | Same | Power of the CML LRT, MH and M-SP is within .05 of balanced power at the same n_eq: .402, .402 and .399 (n_eq = 83.3) and .705, .693 and .698 (n_eq = 160) |
| 1c | 150 + 150 against 250 + 50 | Power of each of the three tests is higher by at least .125 at 150 + 150 |
| 1d | Unequal groups, no DIF | Type I error of each of the three tests is .035 to .065 |
| 2a | Impact, no DIF | Type I error on the six items with slopes of 0.7 and 1.4 is within .03 of .076, .064 and .078 at the three sizes, and above .065 at 150 + 150 and 400 + 100 |
| 2b | Same | The mean estimates of the high-slope and low-slope items have the predicted signs |
| 2c | Equal means, no DIF | Type I error is .035 to .065 |
| 2d | Impact, no DIF | Type I error is higher at 400 + 100 than at 250 + 50 |
| 2e | All six 2PL conditions without DIF | Type I error of M-SP is .035 to .065 |
| 3a | Impact, no DIF | The split rate is within .03 of the computed value at each size, and above .065 at 150 + 150 and 400 + 100 |
| 3b | Equal means, no DIF | The split rate is .035 to .065 |

*Note.* The margin of rule 1a is 2 MCSE of the simulated power. Rule 2b is shown with the corrected signs (Section 2.1). All other margins and bands are fixed values from the protocol, and Section S10 gives the probability that a rule fails by chance. Rules 2a to 2d apply separately to the purified CML LRT and the purified MH test, with values computed for the CML LRT in rule 2a. Rules 2c and 2d pool the same six items as rule 2a. A hypothesis is supported when all its rules hold. Hypothesis 1 is partly supported when 1b and 1c hold and 1a or 1d does not. Hypothesis 2 is partly supported when 2a and 2b hold for at least one of the two tests. Balanced power in rule 1b was interpolated from Wang (2026a; Section S10). MCSE = Monte Carlo standard error, CML LRT = conditional maximum likelihood ratio test, MH = Mantel–Haenszel test, M-SP = MIMIC model with scale purification, 2PL = two-parameter logistic. Table 5 describes the methods.

### 2.2 Data-generating mechanism

**Response model.** The response *y*_ij of respondent *i* in group *g* to item *j* is 1 if the respondent endorses the item (in an ability test, answers it correctly) and 0 otherwise, with

  P(y_ij = 1 | θ_i, g) = 1 / (1 + exp[−a_j(θ_i − b_jg)]),   (4)

where θ_i is ability, a_j is the slope of the item and b_jg is its difficulty in group *g*. This is the 2PL model (Birnbaum, 1968). Rasch items have a_j = 1, which gives the Rasch model (Rasch, 1961). The difficulty in the focal group is b_jF = b_jR − δ_j, so a positive δ_j makes the item easier for the focal group.

**Abilities and impact.** Ability is normal with variance 1 in both groups. The mean is 0 in the reference group and −μ in the focal group, with an impact μ of 0 or 0.5 standard deviations. With equal means and no DIF, the two groups follow the same model with the same distribution of ability, and unequal slopes alone produce no group difference. An impact of 0.5 has been used in earlier simulations of DIF (Roussos & Stout, 1996; Strobl et al., 2015; Wang & Yeh, 2003) and was judged realistic by Roussos and Stout (1996).

**Items.** Each scale has ten items. In conditions with DIF, items 1, 5 and 10 have DIF, and the other seven have none (Table 3, Panel A). Among the items without DIF, the slopes of 0.7 and 1.4 occur once at each difficulty, which prevents confounding of slope and difficulty. The spread of the slopes is similar to that in an earlier study of impact and the Rasch model, which used slopes of 0.6, 1.0 and 1.4 (DeMars & Jurich, 2015, p. 614). The three DIF items have a slope of 1 in all conditions, and δ_j has the same meaning in the Rasch and the 2PL conditions.

**DIF.** The size of DIF, δ, is 0.5 or 0.8 logits for all three DIF items. In one-way DIF, items 1, 5 and 10 are easier for the focal group. In mixed DIF, items 1 and 10 are easier and item 5 is harder. With δ = 0.8, the DIF averaged over all ten items is 0.24 logits in the one-way condition and 0.08 in the mixed condition, where the directions balance only in part. With δ = 0.5, the averages are 0.15 and 0.05.

**Conditions.** Panel B of Table 3 lists the 60 conditions. Block A repeats the design of Wang (2026a), which drew on the simulation of Vaughn and Wang (2010). Block B adds the unequal groups and the unequal slopes. The sizes 150 + 150 and 250 + 50 have the same total, and their comparison isolates the cost of imbalance.

**Table 3**

*Design of the Simulation*

**Panel A.** Item parameters

| Item | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| Difficulty, reference group | −1 | −1 | −1 | 0 | 0 | 0 | 0 | 1 | 1 | 1 |
| Slope, 2PL items | 1.0 | 0.7 | 1.4 | 0.7 | 1.0 | 1.4 | 1.0 | 0.7 | 1.4 | 1.0 |
| DIF item | yes | | | | yes | | | | | yes |

**Panel B.** Conditions

| Block | Group sizes, n_R + n_F | Items | Impact μ | DIF | Conditions |
|---|---|---|---|---|---|
| A | 50 + 50, 100 + 100, 150 + 150, 250 + 250 | Rasch | 0, 0.5 | One-way or mixed, 0.5 or 0.8 logits | 32 |
| A | Same | Rasch | 0, 0.5 | None | 8 |
| B | 250 + 50, 400 + 100 | Rasch | 0, 0.5 | None, or one-way 0.8 logits | 8 |
| B | 150 + 150, 250 + 50, 400 + 100 | 2PL | 0, 0.5 | None, or one-way 0.8 logits | 12 |

*Note.* Values are those of the registered protocol. Rasch items have a slope of 1.

**Replications.** Each condition has 300 replications, which gives 18,000 data sets. The Monte Carlo standard error (MCSE) of a rate for a single item is .013 at a rate of .05 and at most .029. Rates pooled over several items have a smaller MCSE.

**Shared data sets: Reproducibility and extension.** Block A uses the archived simulation code of Wang (2026b). It was registered as an independent replication with new seeds, but these seeds regenerate 11,880 of the 12,000 data sets of the earlier study. The overlap was found before the full run and is stated in an update to the registration. For methods 1 to 10, Block A is a check of reproducibility and gives no new evidence: the statistics of all shared data sets were identical in the two studies. For methods 11 to 13, it extends the comparison to the same data sets. The hypotheses rest on Block B, whose conditions are new, except for the balanced values in rules 1b and 1c, which come from the earlier study.

### 2.3 Estimand and null hypotheses

A comparison of methods requires a clear target for each of them. The target of a test is a null hypothesis, and the target of an estimate is an estimand (Morris et al., 2019). This study has three null hypotheses and one estimand (Table 4). In simulated data, the truth of each null hypothesis and the value of the estimand are known in every condition.

**Three null hypotheses.** The null hypotheses differ in the number of items that they concern. *The item null hypothesis* states that one item has no DIF, and its rejection identifies that item. *The bundle null hypothesis* states that items 1, 5 and 10 have no common shift, and its rejection shows that the three items together favour one group. *The scale null hypothesis* states that no item has DIF, and its rejection indicates that at least one item differs between the groups.

**One estimand.** The estimand is the DIF of an item, δ_j = b_jR − b_jF, in logits. The item null hypothesis sets this quantity to zero, and item tests and estimates are judged against the same truth.

**Table 4**

*Null Hypotheses and Estimand of the Study*

| Target | Statement | True value in the simulation | Methods | Performance measures |
|---|---|---|---|---|
| Item null hypothesis | H₀: δ_j = 0 | True for the seven items without DIF and, in conditions without DIF, for all ten. False for items 1, 5 and 10 in conditions with DIF | 1 to 9 and 11 to 13 | Type I error, false-positive rate, power, relative power, AUC |
| Bundle null hypothesis | H₀: δ_B = 0, where δ_B is one shift shared by items 1, 5 and 10 | True in conditions without DIF, false in conditions with DIF. With mixed DIF the three items do not share one shift | 10 | Type I error, power, AUC |
| Scale null hypothesis | H₀: δ_1 = … = δ_10 = 0 | True in conditions without DIF, false in conditions with DIF | Global test of method 8 | Split rate |
| Estimand | δ_j = b_jR − b_jF | 0, ±0.5 or ±0.8 logits | All that estimate DIF for an item | Bias, root mean squared error, coverage |

*Note.* Positive δ_j means that the item is easier for the focal group. BROCA-DIF is converted from the probit scale to logits by the factor 1.702. The MIMIC models use their own latent scale, so only the sign of their bias and their coverage for items without DIF are compared. AUC = area under the receiver operating characteristic curve.

**Divergence from the target.** A method can perform as designed and still diverge from its target. Under impact with unequal slopes, the best-fitting Rasch difficulties of the two groups differ although no item has DIF, and the Rasch tree no longer tests the scale null hypothesis. Estimates diverge from their target when they converge to a value other than δ_j as the groups grow. All methods are judged against δ_j and not against the quantity to which their estimates converge.

### 2.4 Methods

An item-level DIF test must address two problems. The first is matching: respondents of equal ability must be compared, and ability is not observed (questions 3 and 4). The second is the anchor: a set of items must place the two groups on a common scale, and the items free of DIF are not known (question 2). Table 5 lists the 13 methods in five groups, defined by their purpose in the design. The numbers of the methods are those of the protocol. Section S1 of the supplement gives the formula, the decision rule and the origin of each method.

**Table 5**

*The 13 Methods by Purpose*

| No. | Method | How ability is matched | Anchor | Question |
|---|---|---|---|---|
| | ***Benchmarks: known quantities*** | | | |
| 1 | θ known | True ability | Not needed | Overview, 3 |
| 2 | CML LRT, known anchor | Conditional likelihood | The items without DIF | 1–3 |
| | ***Purified anchor*** | | | |
| 4 | MIMIC with scale purification (M-SP) | Latent factor, means estimated | Purified | 1–4 |
| 5 | Mantel–Haenszel test (MH) | Total score of the anchor and the studied item | Purified | 1–4 |
| 6 | CML LRT | Conditional likelihood | Purified | 1–4 |
| 11 | 2PL IRT LRT | Latent ability, means and slopes estimated | Purified | 2–4 |
| | ***Other anchor search*** | | | |
| 7 | CML LRT, robust anchor | Conditional likelihood | The five items closest to the median group difference | 2 |
| 9 | Anchortest alone | Rasch model | Forward selection | 2 |
| 8 | Rasch tree + anchortest | Rasch model | Forward selection, only after a split | 2, 3 |
| | ***Matching needs equal means*** | | | |
| 3 | MIMIC, baseline specification | Latent factor, equal means assumed | None | 4 |
| 12 | Logistic regression | Rest score of the anchor | Purified | 4 |
| 13 | BROCA-DIF | Rest score of the anchor | Final anchor of method 12 | 4 |
| | ***Joint test*** | | | |
| 10 | Bundle test of items 1, 5 and 10 | Conditional likelihood | The seven items without DIF | Overview |

*Note.* All tests are two-sided at .05. The questions are those of Table 1, and Overview is its first row. CML = conditional maximum likelihood, LRT = likelihood ratio test, MIMIC = multiple indicators, multiple causes, IRT = item response theory, 2PL = two-parameter logistic, BROCA = Bayesian receiver operating characteristic analysis (Wang, Diemer, & Maier, 2013), AUC = area under the receiver operating characteristic curve, MCSE = Monte Carlo standard error. These abbreviations are also used in all later figures and tables. Anchortest is the item test of the R package psychotools. Row 1b of Figure 2 is method 1 with the true slopes.

**Two scores for matching: The total score and the rest score.** The total score is the sum of the responses to a set of items, and the rest score excludes the studied item. Under the Rasch model, respondents with the same total score can be compared, since this score carries all the information about ability (Birnbaum, 1968). The rest score measures ability with error. Under impact, respondents with the same rest score differ in expected ability, and the studied item appears harder for the group with the lower mean although it has no DIF (Figure 1F; Zwick, 1990). MH uses the total score, and logistic regression and BROCA-DIF use the rest score.

**Purification: Definition, reason and steps.** Purification is the removal of items that appear to have DIF from the anchor or from the matching score (Candell & Drasgow, 1988; Holland & Thayer, 1986). The simplest anchor, all other items, contains the DIF items and shifts the scale when they favour the same group (Figure 1D). The purified methods in Table 5 share four steps (Section S1):

1. Test each item with all other items as the anchor.
2. Remove the flagged items (*p* < .05) from the anchor.
3. Test every item with the remaining anchor, including the removed items, which can return to the anchor.
4. Repeat steps 2 and 3 until the set of flagged items is the same as in an earlier round (adapted from Candell & Drasgow, 1988) or no item is flagged, for at most ten rounds after the first test (for M-SP, four rounds including the first test).

The last cycle provides the results. Purification removes only the DIF items that it detects, and it can erroneously remove items without DIF. Question 2 addresses the quality of the anchor that remains.

**Benchmarks: Two tests with known quantities (methods 1 and 2).** The benchmarks use facts that are known only in a simulation. Method 1 is a logistic regression of the item on group, with the true ability entered with a slope of 1. In the 2PL conditions it was also run with the true slopes. Method 2 is a conditional maximum likelihood ratio test (CML LRT; after Andersen, 1973), in which conditioning on the total score removes ability. Its anchor is the items without DIF, as in the constant-anchor method of Wang and Yeh (2003): seven items in conditions with DIF, and all other items in conditions without DIF. This *known-anchor test* is the standard for relative power. Both benchmarks assume equal slopes.

**Purified anchor: One anchor procedure and four matching approaches (methods 4, 5, 6 and 11).** These four tests share the purification steps and differ in the treatment of ability. Their comparison shows whether the treatment of ability affects the results after purification.

- *M-SP (method 4).* A multiple indicators, multiple causes (MIMIC) model regresses the latent factor on group and tests the direct effect of group on an item (Finch, 2005). In scale purification, the direct effects of flagged items are estimated, which removes these items from the anchor (Wang, Shih, & Yang, 2009). The model includes the difference in means and a loading for each item.
- *MH (method 5).* The Mantel–Haenszel test compares the odds of endorsing the item in the two groups at each value of the total score (Mantel & Haenszel, 1959). The score is the sum of the anchor items and the studied item, which remains in its own score even after its removal from the anchor (Holland & Thayer, 1986). The test is used without a continuity correction.
- *CML LRT (method 6)* is the test of method 2 with a purified anchor.
- *2PL IRT LRT (method 11).* This likelihood ratio test fits the 2PL model of Equation 4 to both groups and tests the difficulty of the studied item (Thissen, Steinberg, & Wainer, 1993). It estimates the slopes and the difference in means. Its long running time limited the main analysis to 100 replications per condition. A second run with 300 replications serves as a sensitivity analysis (Table S5).

**Other anchor search: Three alternatives to purification (methods 7, 9 and 8).** Method 7 uses a *robust anchor*, the five items closest to the median group difference. It follows the DIF-free-then-DIF strategy, in which the items most likely to be free of DIF are selected first and then serve as the anchor (Wang, Shih, & Sun, 2012). The distance from the median comes from robust linking, in which items with DIF are treated as outliers (Halpin, 2024; Robitzsch, 2021). Wang (2026a) introduced this combination. Method 9, called *anchortest* after the function in psychotools, builds the anchor forward (Kopf, Zeileis, & Strobl, 2015b) in the order given by the mean test statistic threshold (Kopf et al., 2015a). Method 8 is the Rasch tree (Strobl et al., 2015). It tests whether all item parameters are the same in both groups and applies the item tests of method 9 only after a split.

**Matching needs equal means: Three methods and their counterparts (methods 3, 12 and 13).** These methods compare respondents of equal ability only when the groups have the same mean. Each is paired with a counterpart that relaxes this requirement.

- *MIMIC, baseline specification (method 3)* omits the regression of the factor on group and frees all ten direct effects. Its counterpart is M-SP.
- *Logistic regression (method 12)* replaces ability with the standardized rest score of the anchor items and fits each item separately (Swaminathan & Rogers, 1990). The coefficient of group is the uniform DIF. Its counterparts are MH, which keeps the studied item in the score, and the 2PL IRT LRT, which uses latent ability.
- *BROCA-DIF (method 13)* is a Bayesian probit model (Wang, Diemer, & Maier, 2013) with the same predictors as method 12 and the final anchor of that method. It differs from logistic regression in the link function and in the estimation (Aim 5). An item is flagged when the 95% posterior interval of the group effect excludes 0.

**Joint test of three items (method 10).** Small amounts of DIF in the same direction add up over items, and a test of a bundle of items can have more power than tests of single items (Douglas, Roussos, & Stout, 1996). Method 10 is a Wald test of one common shift for items 1, 5 and 10, computed from their conditional maximum likelihood estimates with the seven other items as the anchor (Wang, 2026a). It represents studies in which theory names a set of items in advance.

### 2.5 Performance measures

Performance measures express the targets of Section 2.3 as numbers (Morris et al., 2019). Table 1 links them to the questions, and Table 2 links them to the hypotheses. For recommendations to practice, they are listed in the order of Type I error, false-positive rate, power, bias and coverage, since power is meaningful only for a method that maintains its nominal level (Li, 2015).

**Outcomes for one item.** Each item has DIF or not, and each test flags it or not. Error rates and power are rates of the four resulting outcomes (Table 6).

**Table 6**

*Outcomes of a Test for One Item*

| | Flagged | Not flagged |
|---|---|---|
| **Item has DIF** | Correct detection. Its rate is **power** (sensitivity) | Missed DIF. Its rate is 1 − power |
| **Item has no DIF** | False positive. Its rate is **Type I error** or the **false-positive rate** | Correct. Its rate is specificity |

**Type I error, false-positive rate and power.** A rate is the number of flags divided by the number of valid tests, pooled over replications. *Type I error* is the share of flagged tests over all ten items when no item of the scale has DIF. The *false-positive rate* is the share of flagged tests over the seven items without DIF when items 1, 5 and 10 have it. *Power* is the share of flagged tests over items 1, 5 and 10 when they have DIF. The items of one replication are dependent, and the number of valid tests can differ between replications. The MCSE is therefore the standard error of a ratio estimator with the replication as the cluster (Equation 5; Cochran, 1977; Rao & Scott, 1992),

  MCSE(p̂) = √[Var_r(f_r − p̂ m_r) / n_rep] / m̄,   (5)

where p̂ is the pooled rate, f_r and m_r are the numbers of flags and valid tests in replication *r*, m̄ is the mean of m_r, and n_rep is the number of replications. With one valid test per replication, it is nearly equal to the usual binomial MCSE, √[p̂(1 − p̂) / n_rep] (Morris et al., 2019). Section S2 gives the derivation. In the 2PL conditions, Type I error is also given by slope. The result for a slope of 1 comes from item 7, the only item with that slope that never has DIF.

**Relative power.** The cost of not knowing the anchor is expressed as the power of a method divided by the power of the known-anchor test in the same condition. Both tests use the same data sets, and the MCSE applies the delta method to the paired replications. Values slightly above 1 can arise from sampling error and from purified anchors of up to nine items, against seven in the known anchor.

**Area under the curve.** The area under the receiver operating characteristic curve (AUC) is the probability that a randomly drawn test of an item with DIF gives stronger evidence than one of an item without DIF (Hanley & McNeil, 1982; Wang, Diemer, & Maier, 2013). A value of .5 means that a method does not separate the two kinds of items. The AUC describes this separation at all levels of the test and does not describe the control of Type I error. It is an exploratory measure that was not registered (Figure S2).

**Split rate.** The split rate is the proportion of replications in which the global test of the Rasch tree is significant and the sample splits. In conditions without DIF, it is the Type I error rate of the global test for the scale null hypothesis. In conditions with DIF, it is the power of that test. A split does not identify the items, so the split rate is not comparable with the power of an item test.

**Bias and coverage.** Bias is the mean of δ̂_j − δ_j, and coverage is the proportion of 95% intervals that contain δ_j. For DIF items, a negative bias means that DIF is underestimated. The supplement gives the formulas of these measures, of the root mean squared error and of the size-adjusted power. The values of the root mean squared error are in the repository.

**Precision.** Values in parentheses after a result are MCSEs. Two results differ when their difference is larger than 2 MCSE, except where Table 2 sets a different margin. No fit failed in any condition (Section S10).

**Untested items.** Anchortest fixes the scale with its first anchor item, which receives no test. This item is excluded from the rates of method 9, and from those of method 8 after a split. It is usually an item without DIF, and the exclusion raises the rates of both methods compared with counting the item as not flagged (Section S3).

### 2.6 Coding and execution

Methods 1 to 10, 12 and 13 were run in R 4.3.3 (R Core Team, 2024) with lavaan 0.6-17 (Rosseel, 2012), psychotree 0.16-0 and psychotools 0.7-3 (Strobl et al., 2015; Kopf et al., 2015b). Method 11 was run in R 4.5.1 (R Core Team, 2025) with mirt 1.48 (Chalmers, 2012), and its estimates were computed in R 4.3.3. Deviations from the protocol are listed in the supplement, and none of them changed a data set or a two-sided test result. Code, summaries and session information are in the repository. Its folder `results/power_extension/summary` holds the results of all 60 conditions with their MCSE: error rates and power in `rates.csv`, and bias, root mean squared error and coverage in `aim4_pooled.csv`, for all methods except the Rasch tree.

## 3. Results

Results refer to one-way DIF of 0.8 logits unless a different direction or size is named. Rates of methods 8 and 9 exclude one untested item (Section 2.5).

### 3.1 The 13 methods on the same data

Figure 2 presents error, power and AUC for all methods. This overview is exploratory, and it shows three patterns.

**Figure 2**

*Error, Power and Ranking of the 13 Methods*

![Figure 2](../results/paper/figures/figure2.png)

*Note.* Each value is the mean of three group sizes, *n*_R + *n*_F (reference + focal): 150 + 150, 250 + 50 and 400 + 100. Row 1b is method 1 with the true slopes. When the slopes are equal it is the same test as method 1, so those columns show a dash. DIF is 0.8 logits in three items and favours the focal group. Type I error, false positives, relative power and AUC are defined in Section 2.5. Orange marks error rates above .05 and purple marks rates below it, on a ratio scale. The colour shows the distance from .05 and not whether it is larger than 2 MCSE. Darker blue marks higher relative power and AUC. The largest MCSE is .007 for Type I error and false positives, .023 for relative power and .012 for AUC. Impact is in standard deviations (SD). \*The 2PL IRT LRT has 100 replications and the other methods have 300. Its relative power uses the first 100 replications of method 2. Methods 8 and 9 leave their first anchor item untested, and it is not counted. †The bundle test gives one result for three items together, so it has no false-positive rate, and its power is not comparable with that of a test of one item. Its AUC compares data sets and not items. Abbreviations are explained in the note to Table 5.

First, impact separated the methods. With equal group means, Type I error was .041 to .052 for all methods except the two that use anchortest. Under impact, it rose to between .125 and .367 for the three methods whose matching needs equal means. Their relative power fell from about 1 to between .20 and .45, and their AUC fell to .56 or lower. For the baseline MIMIC model it was below .5, which means that items without DIF gave stronger evidence of DIF than items with DIF (Section S7).

Second, no method that searched for an anchor attained the average power of the known-anchor test over the three sizes. The seven search methods were similar in relative power (.75 to .87) and in AUC (.82 to .87, against .91 to .92 for the known anchor). They differed more in false positives, with rates of .061 to .122.

Third, impact with unequal slopes raised the error of most tests that assume equal slopes, and a known anchor did not prevent it. Type I error was .066 for the known-anchor test. The benchmark with true ability had .061 with a slope of 1 and .048 with the true slopes. Among the search methods, the purified CML LRT had .061 and anchortest alone .076. The remaining search methods had .050 to .054, except the Rasch tree.

The Rasch tree and the bundle test differ from the other methods in what they test. The Rasch tree tests items only after a split, and its item-level Type I error was .008 to .018. With DIF, its false-positive rate was .080 to .104. The bundle test, which is given the three items in advance, had Type I error of .047 to .050 and an AUC of .99. With one-way DIF of 0.8 logits, equal slopes and equal means, it detected the common shift in .700 of the data sets at 50 per group and in .870 at 250 + 50. With mixed directions of DIF, the three signals partly cancelled, and its power at 100 + 100 without impact was .117, against .950 with one-way DIF.

### 3.2 Question 1: Unequal groups

Hypothesis 1 is supported: all four of its rules hold. Power with unequal groups equalled the power of balanced groups of the harmonic-mean size within the registered margins (Table 7). With the known anchor, simulated power was .529 at 250 + 50 and .794 at 400 + 100, against computed values of .531 and .803 (rule 1a). The three purified tests were within .020 of the expected values at 250 + 50 and within .038 at 400 + 100, against a margin of .05 (rule 1b). Their Type I error in the unequal groups was .044 to .049 (rule 1d).

**Table 7**

*Expected and Simulated Power With Unequal Groups*

| Test | 250 + 50, expected | 250 + 50, simulated | 400 + 100, expected | 400 + 100, simulated | 150 + 150, simulated |
|---|---|---|---|---|---|
| Known anchor (2) | .531 | .529 (.017) | .803 | .794 (.014) | .800 (.014)^a^ |
| CML LRT (6) | .402 | .422 (.019) | .705 | .673 (.018) | .687 (.019) |
| MH (5) | .402 | .398 (.019) | .693 | .659 (.019) | .672 (.019) |
| M-SP (4) | .399 | .410 (.019) | .698 | .660 (.019) | .679 (.019) |

*Note.* DIF is one-way and 0.8 logits, with equal slopes and equal group means. Sizes are *n*_R + *n*_F (reference + focal). For the known anchor, the expected value was computed before the simulation. For the purified tests, it is the power of balanced groups with the same harmonic mean (83.3 and 160), interpolated from Wang (2026a). MCSEs are in parentheses. Abbreviations are explained in the note to Table 5.

^a^ The computed value is .781.

Imbalance was costly at a fixed total. Three hundred respondents yielded power of .67 to .69 for the three purified tests with a 150 + 150 allocation and of .40 to .42 with a 250 + 50 allocation (rule 1c).

All 12 item-level methods followed the same pattern (Figure 3, exploratory). The difference between power with unequal groups and the value interpolated from balanced groups was smaller than 2 MCSE for every method at both sizes. At 400 + 100, the 12 differences, which share the same data sets, were all negative and ranged from −.006 to −.041 (Section S10).

**Figure 3**

*Power by Harmonic-Mean Group Size*

![Figure 3](../results/paper/figures/figure3.png)

*Note.* Power with one-way DIF of 0.8 logits in three items, equal slopes and equal group means, for all 12 methods that test single items. Bars are ±2 MCSE, and some are shorter than the symbols. Lines join the equal groups of 50, 100, 150 and 250. Diamonds are the unequal groups, *n*_R + *n*_F (reference + focal): 250 + 50 and 400 + 100. The grey curve is the same in every panel. It is the power computed for the known-anchor test with equal groups, and it is within .004 of the power computed for the two unequal designs. *n*_eq = harmonic mean of the two group sizes (83.3 and 160 for the unequal groups). \*100 replications, where the other methods have 300. Abbreviations are explained in the note to Table 5.

The rule also held under impact with equal slopes (exploratory). For the known-anchor test and the three purified tests, the differences from the interpolated power of balanced groups were −.021 to +.026, all within 2 MCSE. The only exception among the 12 item-level methods was the 2PL IRT LRT at 400 + 100 (+.094, 2.2 MCSE), which has 100 replications.

Computed power also predicted simulated power item by item (Aim 3, registered without a criterion). For items 1, 5 and 10 at 150 + 150, 250 + 50 and 400 + 100, with the known-anchor test and the test with known ability, none of the 18 differences was larger than 2 MCSE, and the largest was .040.

### 3.3 Question 2: Unknown anchor

With equal slopes and equal means, and DIF of 0.8 logits in favour of one group, purified tests had 27% to 37% less power than the known-anchor test at 50 per group and 3% to 6% less at 250, with false-positive rates of up to .107. With DIF of 0.5 logits, the loss of power remained large at 250 per group. With mixed directions, both costs were close to zero (Figure 4).

**Figure 4**

*Relative Power and False Positives of Methods That Search for an Anchor*

![Figure 4](../results/paper/figures/figure4.png)

*Note.* (A) Power divided by the power of the known-anchor test (method 2) in the same condition. The horizontal line marks method 2, which is 1 by definition. Values above 1 are possible (Section 2.5). (B) False-positive rate over the seven items without DIF. The horizontal line is the nominal level of .05. The grey band (.035 to .065) is the range that the registered rules use for Type I error without DIF, and it is for reference only. Three items have DIF of 0.8 logits, all slopes are equal, and the group means are equal. Bars are ±2 MCSE, and some are shorter than the symbols. Symbols are shifted slightly sideways. Diamonds are the unequal groups, *n*_R + *n*_F (reference + focal): 250 + 50 and 400 + 100. Mixed DIF was simulated with equal groups only. Methods 8 and 9 leave their first anchor item untested, and it is not counted. *n*_eq = harmonic mean of the two group sizes. \*100 replications, where the other methods have 300. Relative power uses the first 100 replications of method 2. Abbreviations are explained in the note to Table 5.

**Power.** In the conditions of Figure 4A with one-way DIF, the four purified tests had 63% to 73% of the known-anchor power at 50 per group, 73% to 80% at 250 + 50, 83% to 86% at 150 per group and 94% to 97% at 250. In the 16 conditions with mixed DIF, the CML LRT, MH and M-SP had 91% to 108% of the known-anchor power, and one of these 48 values was more than 2 MCSE above 100%. The results for equal groups repeat those of Wang (2026a) for methods 4 to 9. In the unequal groups with equal means and equal slopes, these three tests had 75% to 80% of the known-anchor power at 250 + 50 and 83% to 85% at 400 + 100. With unequal slopes, they had 67% to 75% and 87% to 88%.

**False positives.** In the same conditions with one-way DIF (Figure 4B), the known-anchor test flagged items without DIF at a rate of .049 to .057 and the four purified tests at .055 to .107. For the CML LRT, MH and M-SP the rate was .061 to .080 at 50 per group, .083 to .088 at 150 and .055 to .060 at 250. The decrease from 150 to 250 exceeded 2 MCSE for all three tests, and the increase from 50 to 150 did so only for MH. In the 16 conditions with mixed DIF, the four purified tests had rates of .040 to .071.

**Smaller DIF.** With one-way DIF of 0.5 logits, the cost of an unknown anchor persisted in larger groups. At 250 per group, the power of the CML LRT, MH and M-SP was 16% to 21% below that of the known-anchor test with equal means and 28% to 31% below it under impact. Their false-positive rate was .074 to .087, no lower than in smaller groups (Table S4). The cost falls when the groups are large enough to detect the DIF items, and 250 per group was not enough for DIF of 0.5 logits.

**DIF items remaining in the anchor.** Both costs were related to the DIF items that purification missed in the analyses of MH and the CML LRT. On average, 2.3 of the three DIF items remained in the anchor at 50 per group, and 0.3 at 250. When all three remained, the false-positive rate was .14 (.02) at 100 per group and .21 to .22 (.03) at 150. When none remained, it was .04 to .06. Up to 150 per group, 82% to 90% of the false flags favoured the reference group, the direction in which the DIF items shift the scale.

**Alternatives to purification.** None of the three alternatives outperformed purification in both power and false positives.

- *Robust anchor (method 7).* It had slightly fewer false positives than the purified tests on average (.060 to .080) and slightly less power (63% to 94% of the known anchor).
- *Anchortest alone (method 9).* Among the items that it tested, it had the most power at 50 per group (78% of the known anchor) and the most false positives (.084 to .117). Part of this advantage is attributable to the untested item. When that item is counted as not flagged, power at 50 per group is 72% of the known anchor, within the range of the purified tests (63% to 73%; Section S3).
- *Rasch tree with anchortest (method 8).* With one-way DIF, the tree split in 28% of the data sets at 50 per group, and its power was 36% of that of the known anchor. At 250 per group it split in 99%, and its results equalled those of anchortest. The global test lowered error in scales without DIF and reduced power in small groups.

### 3.4 Question 3: Unequal slopes with impact

Under impact, unequal slopes produced false DIF of about 0.14 logits in the conditional likelihood ratio test. Its size was close to the value computed in advance.

An impact of 0.5 standard deviations lowers the log odds of endorsement, on average, by 0.35 for a slope of 0.7, by 0.50 for a slope of 1 and by 0.70 for a slope of 1.4. A test that assumes one common slope expects the same decrease in every item. The smaller decrease in low-slope items therefore appears as DIF in favour of the group with the lower mean, and the larger decrease in high-slope items appears as DIF against it. These differences show the direction of the false DIF and not its exact size. Section S11 describes how each method treats the slope.

**Hypothesis 2.** Neither impact alone nor unequal slopes alone inflated the error of the purified tests. Their combination did so for the CML LRT, at 150 + 150 and 400 + 100. On the six items with slopes of 0.7 and 1.4, the purified CML LRT had Type I error of .072 (.006), .059 (.006) and .084 (.007) at 150 + 150, 250 + 50 and 400 + 100, against computed values of .076, .064 and .078 (Figure 5A shows the rates by slope). This agreement holds for the six items together. At 400 + 100, the rate was higher than computed for low slopes and lower for high slopes. Without impact, the rate was .044 to .050. MH had .047 to .056 under impact, and M-SP had .042 to .054 over all ten items in the six conditions with unequal slopes.

The purified CML LRT estimated +0.14 to +0.16 logits for the low-slope items and −0.13 to −0.14 for the high-slope items. The computed values, +0.13 and −0.14, refer to the known-anchor test, whose estimates were +0.14 to +0.15 and −0.15 to −0.16. Low-slope items appeared easier, and high-slope items harder, for the group with the lower mean, in agreement with DeMars and Jurich (2015). MH showed the same signs at about half the size (+0.07 to +0.08 and −0.07 to −0.08).

Hypothesis 2 is partly supported. The CML LRT meets every rule, and MH fails rule 2a with a Type I error below .065. Values computed for MH after the run, .053 to .056, are also below this limit.

**Hypothesis 3.** Hypothesis 3 is supported. Under impact with unequal slopes and no DIF, the Rasch tree split in .090 (.017), .067 (.014) and .110 (.018) of the replications (Figure 5B), against computed rates of .092, .072 and .095. With unequal slopes and equal means it split in .037 to .047, and with equal slopes and impact in .043 to .063.

**All methods.** Most tests that assume equal slopes flagged the low-slope items above the nominal rate under impact, particularly at 400 + 100 (Figure 5A). The rate was .111 (.010) for the known-anchor test, .108 (.011) for the purified CML LRT, .087 (.010) for the robust anchor and .132 (.012) for anchortest alone. The test with known ability and a slope of 1 had .112 (.010): neither a DIF-free anchor nor the true ability removes this error. MH had .066 (.009), less than 2 MCSE above .05. The Rasch tree with anchortest, which tests items only after a split, had .031 (.007). In the tests built on the Rasch model, the rates for high-slope items were lower, partly because the standard error is too large for these items (Section S11). Methods 3, 12 and 13 had higher rates, because their matching needs equal means (Section 3.5).

Methods that represent both the slopes and the difference in means showed little or no false DIF (Table S6, Figure S3). For the low-slope and high-slope items, the mean estimates of the 2PL IRT LRT were 0.00 to 0.04 logits (MCSE up to 0.02), and those of M-SP were within 0.02 of 0 on its own latent scale. Their rates for the low-slope items at 400 + 100 were .077 (.016) and .068. The benchmark with the true slopes also had .068 on the same data sets, which suggests that part of this excess is sampling error. MH and M-SP had nearly the same rate at this size and differed in their estimates: over the three sizes, 19 of 30 items were more than 2 MCSE from 0 for MH, and 2 of 30 for M-SP.

**Figure 5**

*Type I Error by Item Slope, and Splits of the Rasch Tree, Without DIF*

![Figure 5](../results/paper/figures/figure5.png)

*Note.* (A) Type I error by item slope for all 12 methods that test single items. (B) Split rate of the Rasch tree in the same conditions. The panels of methods 3, 12 and 13 have a longer axis, to .80. Group sizes are *n*_R + *n*_F (reference + focal). Bars are ±2 MCSE and are cut at zero, and some are shorter than the symbols. Slopes of 0.7 and 1.4 average three items each, and the slope of 1.0 is item 7 only. The three items that have DIF in other conditions are left out. The horizontal line is the nominal level of .05, and the grey band (.035 to .065) is the range that the registered rules use. In (A) symbols are shifted slightly sideways. Impact is in standard deviations (SD). \*100 replications, where the other methods have 300. Abbreviations are explained in the note to Table 5.

**When other items have DIF.** Impact with unequal slopes added to the false positives of Section 3.3. With one-way DIF and unequal slopes, impact raised the false-positive rate of the purified CML LRT by .021 to .036, to .113 (.009) at 400 + 100, and that of the known-anchor test by .019 to .022. The rates of M-SP and the 2PL IRT LRT did not rise by more than 2 MCSE, and that of MH did so only at 150 + 150.

### 3.5 Question 4: Matching

**Error rates.** Three methods had inflated Type I error under impact, whereas their counterparts maintained control (Figure 2). With equal slopes, no DIF and an impact of 0.5, Type I error over the six group sizes was

- .167 to .603 for the baseline MIMIC model, against .053 to .057 for M-SP, which estimates the difference in means,
- .081 to .229 for logistic regression, against .047 to .054 for MH, which keeps the studied item in the matching score,
- .086 to .238 for BROCA-DIF, against .040 to .058 for the 2PL IRT LRT, which replaces the score by latent ability.

The purified CML LRT, which removes ability by conditioning, had .048 to .057 in the same conditions. For the three methods with inflated error, the rate rose with the size of balanced groups and was highest at 250 per group. Without impact, it was .042 to .061 in every condition without DIF.

**Figure 6**

*Bias and Coverage for Items Without DIF, With and Without Impact*

![Figure 6](../results/paper/figures/figure6.png)

*Note.* (A) Bias of the DIF estimate. (B) Coverage of the 95% interval. The three methods whose matching needs equal means are shown with their counterparts and the known-anchor test. The upper row of each panel has no DIF and averages all ten items. The lower row has one-way DIF of 0.8 logits in three items and averages the other seven. All slopes are equal, and the groups are equal. Bars are ±2 MCSE, and many are shorter than the symbols. The horizontal lines mark a bias of 0 and a coverage of .95. Symbols are shifted slightly sideways. Impact is in standard deviations (SD). \*100 replications, where the other methods have 300. †The MIMIC models estimate DIF on their own latent scale and not in logits, so the size of their bias cannot be compared with that of the other methods. Their coverage can. Abbreviations are explained in the note to Table 5.

**Bias under impact.** The high error rates reflect biased estimates (Figure 6). In balanced groups with impact and no DIF, the mean estimate of logistic regression was −0.22 (0.009) logits at 50 per group and −0.25 (0.006) at 250, where the true value is 0. BROCA-DIF had nearly the same values, and the baseline MIMIC model stayed at −0.26 on its latent scale. Larger samples gave shorter intervals around the same biased value, and coverage fell from .92 to .77 for logistic regression and from .83 to .40 for the baseline MIMIC model. DIF in other items increased the bias of logistic regression. With one-way DIF, its bias for items without DIF was −0.35 to −0.40 logits, and its coverage fell to .50 at 250 per group.

The mean estimate of MH was within 0.005 of 0. Because errors of opposite sign cancel in an average, Table S2 gives the estimates by item. With equal slopes and impact, 5 of 60 estimates of MH were more than 2 MCSE from 0, where about 3 are expected by chance. For logistic regression all 60 were, and all were negative. With unequal slopes the errors of MH had opposite signs for low and high slopes and cancelled in the average (Section 3.4).

**Power under biased matching.** Under impact, the bias of the three methods has the same direction for every item: the item appears harder for the group with the lower mean. The bias is therefore subtracted from DIF that favours this group and added to DIF against it. At 150 per group, the power of logistic regression for items that favoured the focal group was .367 (.019), against .804 (.015) for the known-anchor test. In the mixed condition of the same size, its power for the item that favoured the reference group was .967 (.010), against .797 (.023). In items without DIF the bias acts alone and produces false positives. Power under impact therefore depends on the direction of DIF and does not measure how well these methods detect it.

**Equal means.** With equal means, the same three methods had 88% to 102% of the known-anchor power in all conditions with one-way DIF of 0.8 logits, and a false-positive rate of .043 to .067. On average, both results were superior to those of the purified tests (Figure 2). The bias for items without DIF was within 0.01 of 0 for the baseline MIMIC model (Figure 6A), which needs no anchor when the means are equal. For logistic regression and BROCA-DIF it was −0.10 (0.01) logits at 50 per group, about half that of MH (−0.21). This advantage depends on equal means, which data from one scale cannot establish (Section 4.4).

**BROCA-DIF and logistic regression (Aim 5).** The two methods yielded nearly identical results. BROCA-DIF had slightly higher rates for items without DIF (by at most .009) and slightly higher power (by at most .019). Size-adjusted power did not differ (Section S6, Figure S1).

### 3.6 Accuracy of the estimates

The known-anchor test gave estimates close to the truth when the slopes were equal. For the DIF items its bias was −0.01 to 0.04 logits, and its intervals covered .943 to .963.

With one-way DIF, methods that search for an anchor underestimated DIF, particularly in small groups. With DIF of 0.8 logits, equal slopes and equal means, the bias of the CML LRT and MH for the DIF items was −0.13 (0.02) logits at 50 per group and −0.01 (0.01) at 250. Items without DIF had a bias in the same direction, −0.20 to −0.21 (0.01) at 50 per group and −0.02 (0.004) at 250. This is the pattern expected from DIF items that remain in the anchor and shift the scale (Section 3.3).

Three other methods showed distinct errors. The intervals of anchortest were too narrow and covered .855 to .923 for the DIF items with equal slopes. The bias of the robust anchor shrank more slowly and was −0.06 (0.01) logits at 250 per group with equal means. For the 2PL IRT LRT at 50 per group with equal means, one of 300 estimates (three items in 100 replications) was extreme (91 logits). Its bias was 0.13 (0.31) with this estimate and −0.17 (0.04) without it.

Logistic regression and BROCA-DIF underestimated DIF by 0.04 to 0.11 logits with equal means and by 0.33 to 0.44 logits, about half of the true value, under impact. The MIMIC models estimate DIF on a latent scale, and only their coverage for items without DIF is comparable. For M-SP it was .912 to .943 with one-way DIF (Figure 6B).

### 3.7 Status of the hypotheses and summary by method

Hypotheses 1 and 3 are supported, and Hypothesis 2 is partly supported (Table 8).

**Table 8**

*Status of the Hypotheses*

| Hypothesis | Status | Rules | Evidence |
|---|---|---|---|
| 1. Unequal groups | Supported | 1a to 1d hold | Section 3.2, Table 7, Figure 3 |
| 2. Unequal slopes with impact | Partly supported | CML LRT meets 2a to 2d. MH fails 2a. 2e holds | Section 3.4, Figure 5A |
| 3. Rasch tree | Supported | 3a and 3b hold | Section 3.4, Figure 5B |

*Note.* The rules and the definition of each status are in Table 2. Abbreviations are explained in the note to Table 5.

Table 9 compares the methods across the conditions of this study, as a basis for the recommendations in Section 4.5. Every method that selects its anchor from the data lost power or had raised error rates in some conditions. M-SP and MH had Type I error closest to .05, with .041 to .059 in all 18 conditions without DIF. M-SP and the robust anchor had the lowest maximum false-positive rates, .088 and .091, among the search methods with 300 replications. In its second run with 300 replications, the 2PL IRT LRT had rates close to those of M-SP: .040 to .057 without DIF and .061 to .090 as false positives (Table S5).

**Table 9**

*Summary by Method*

| Method | Type I error, equal means | Type I error, impact | False positives, equal means | False positives, impact | Relative power, equal means | Relative power, impact | Main result |
|---|---|---|---|---|---|---|---|
| ***Benchmark*** | | | | | | | |
| 2. Known anchor | .045–.059 | .049–.073 | .047–.058 | .047–.077 | 1 | 1 | False DIF with unequal slopes and impact |
| ***Purified anchor*** | | | | | | | |
| 4. M-SP | .042–.059 | .048–.057 | .060–.088 | .057–.085 | .71–.96 | .66–.94 | Type I error near .05. Little or no false DIF |
| 5. MH | .041–.055 | .047–.054 | .055–.083 | .059–.098 | .63–.97 | .65–.95 | Type I error near .05. Some false DIF, half as large as for the CML LRT |
| 6. CML LRT | .043–.054 | .048–.068 | .057–.085 | .060–.113 | .69–.96 | .74–.96 | False DIF with unequal slopes and impact |
| 11. 2PL IRT LRT\* | .037–.060 | .040–.068 | .067–.107 | .060–.080 | .72–.94 | .76–.96 | Little or no false DIF. Close to M-SP in a second run with 300 replications. One extreme estimate at 50 per group |
| ***Other anchor search*** | | | | | | | |
| 7. Robust anchor | .036–.051 | .034–.057 | .060–.080 | .054–.091 | .63–.94 | .65–.94 | Fewer false positives on average, less power |
| 9. Anchortest alone† | .056–.073 | .062–.084 | .084–.117 | .072–.133 | .78–.98 | .81–.98 | Rates above .05 without DIF. Intervals too narrow |
| 8. Rasch tree + anchortest† | .005–.015 | .009–.022 | .042–.095 | .042–.125 | .36–.97 | .39–.97 | Low power in small groups. Splits without DIF under unequal slopes and impact |
| ***Matching needs equal means*** | | | | | | | |
| 3. MIMIC, baseline | .042–.056 | .167–.603 | .043–.061 | .173–.632 | .94–1.00 | .18–.28 | Near nominal with equal means, inflated under impact |
| 12. Logistic regression | .043–.058 | .081–.229 | .050–.066 | .119–.500 | .88–1.02 | .40–.49 | Near nominal with equal means, inflated under impact |
| 13. BROCA-DIF | .044–.061 | .086–.238 | .050–.067 | .127–.501 | .92–1.02 | .40–.49 | As logistic regression |
| ***Joint test*** | | | | | | | |
| 10. Bundle test | .027–.060 | .033–.077 | – | – | – | – | High power when named items favour one group, low power when directions differ |

*Note.* Each entry is the lowest and highest value over nine conditions: six with equal slopes and three with unequal slopes. Of the 36 conditions in the table, 20 are new, five in each entry, and the other 16 repeat the design of Wang (2026a). DIF is one-way and 0.8 logits. Type I error is over all ten items, so it can hide higher rates for items with low or high slopes (Figure 5). The lowest and highest of nine values vary more than a single value. The MCSE of an error rate with equal means is at most .009, for the method with \* at most .014, and for the bundle test at most .014. \*100 replications, where the other methods have 300. Relative power uses the first 100 replications of method 2. †The first anchor item is untested and not counted (Section 2.5). Abbreviations are explained in the note to Table 5.

## 4. Discussion

This study examined four threats to DIF tests in a ten-item scale that supplies its own anchor: unequal groups, an unknown anchor, unequal slopes with impact, and the choice of the matching variable. With equal slopes, equal means and a known anchor, the power of unequal groups can be computed before data collection. The size of false DIF can be computed when the slopes and the impact are known. The cost of an unknown anchor depends on the direction and the size of DIF, and the errors of matching depend on the equality of the group means.

### 4.1 Unequal groups

The harmonic mean of the group sizes (Equation 3) follows from Equation 2 and agrees with the power formula of Li (2015) for the MH test, in which power falls as groups become less equal. It also accounts for a result of Paek and Guo (2011). With a focal group fixed at 100, power increased only marginally when the reference group exceeded 2,000, as expected from a harmonic mean that cannot exceed twice the smaller group.

In two unequal designs, the rule also held within the registered margins when a short scale supplied its own purified anchor, a case not examined by Paek and Guo (2011) and Zimmer et al. (2023). With equal slopes and equal means, the results are consistent with separate effects of imbalance and the search for an anchor. Imbalance set the effective sample size, and the loss of power from the search was similar to that in balanced groups of that size. At 400 + 100, all differences were negative but within 2 MCSE, and a small additional loss cannot be excluded.

The agreement of computed and simulated power also bears on the finite-sample accuracy of large-sample theory, which Draxler and Alexandrowicz (2015) identified for more detailed study. For the CML LRT with a known anchor, the theory held with a focal group as small as 50.

### 4.2 The cost of finding an anchor

The net direction of DIF, that is, the average DIF over the scale, determined the cost of an unknown anchor. This result agrees with Wang and Yeh (2003), who showed that the error of a test with all other items as the anchor depends on the average DIF over the scale and not on the number of DIF items. DIF in opposite directions cancels in this average, and DIF in one direction shifts the scale. Wang, Shih, and Yang (2009) reported that M-SP began to lose control of its error rate when the average exceeded about 0.10. In the present study, all one-way conditions were above this value and all mixed conditions below it (Section 2.2), and the costs differed in the same direction, although the earlier scales were longer and the groups larger.

The size of DIF determined how fast this cost declined. With DIF of 0.8 logits, the false positives of the purified tests were highest at 100 to 150 respondents per group and fell at 250. Among the CML LRT, MH and M-SP, the increase from 50 per group exceeded simulation error only for MH. With DIF of 0.5 logits, false positives did not fall at 250. Kopf et al. (2015b) found a similar pattern for some methods in longer scales and larger groups, and attributed it in part to two opposing processes: as groups grow, fewer DIF items remain in the anchor, and the shift that they produce is detected more often. The DIF items that remained in the anchor in this study (Section 3.3) are consistent with this explanation. With DIF of 0.5 logits at 250 per group, the loss of power was larger under impact, for a reason that remains to be examined.

With one-way DIF of 0.8 logits, the search methods had similar power, except for the Rasch tree in small groups, and all remained well below the known-anchor test at 50 per group. This agrees with Kopf et al. (2015a), who found that a perfect anchor remained superior in small to medium samples when DIF favoured one group. This pattern suggests that small samples limit all seven methods. Other procedures were not examined.

Selecting an anchor from the same data also affects inference. The subsequent tests treat the selected anchor as given, and their *p* values and confidence intervals are not guaranteed to be valid (Chen, Li, Ouyang, & Xu, 2023). The short intervals of anchortest (Section 3.6) are consistent with this argument.

### 4.3 Unequal slopes with impact

In the CML LRT, false DIF had approximately the size computed in advance and the direction reported by DeMars and Jurich (2015) for the Rasch model and by Zwick (1990) for MH in a small example. Its size was similar in equal and unequal groups. The error rate was lowest at 250 + 50, where the standard error is largest.

The comparison of methods locates the source of this error in the assumption of equal slopes. The error appeared in most tests that assumed equal slopes, including those with a purified anchor, with a known anchor, and with the true ability of every respondent. It disappeared with the true slopes and was absent or small in the two methods that estimate both the slopes and the difference in means. DIF in the anchor was not required for it.

MH maintained an error rate close to .05 but still showed false DIF, about half as large as that of the CML LRT. False DIF of a fixed size does not shrink as groups grow, whereas the standard error does. The error rate of MH is therefore expected to increase in larger studies, as Roussos and Stout (1996) found with extreme items, larger groups and an impact of one standard deviation.

The Rasch tree maintained its error rate under impact for items that follow the Rasch model, as in Strobl et al. (2015), and split at rates close to the computed values under impact with unequal slopes. Such a split indicates that the Rasch model does not fit both groups equally, and it does not in itself constitute evidence of DIF. Strobl et al. (2015) named an extension of the tree to the 2PL model as future work. Henninger, Debelak, and Strobl (2023) proposed a stopping rule based on negligible DIF in every item. In their simulations, it had almost no effect at 500 respondents, which is the largest total in the present study.

### 4.4 Matching

When slopes were equal, both matching on an observed score and matching on latent ability could maintain the error rate under impact, and both could fail. Rates stayed close to .05 for methods that estimate the difference in means, condition on the total score, or keep the studied item in the matching score.

Holland and Thayer (1986) recommended a purified matching score that includes the studied item. They derived this recommendation from the Rasch model and noted that its generality remained to be examined. The present results support it when slopes are equal: under impact, the estimates of MH gave no evidence of systematic false DIF. With unequal slopes, including the studied item was no longer sufficient.

The two methods that exclude the studied item had higher error rates than MH in every condition with impact. The errors of logistic regression and BROCA-DIF favoured the group with the higher mean, the direction derived by Zwick (1990) for a score without the studied item. The mismatch of such a score grows as its reliability falls (DeMars, 2010), which makes short scales particularly vulnerable. Scale length was not varied in the present study. DIF in other items that favoured the group with the lower mean raised the scores of that group, and the bias was larger with one-way DIF. BROCA-DIF shared the matching score and the bias of logistic regression: Bayesian estimation does not correct a score that fails to match the groups.

The baseline MIMIC model omits the difference in means, and its direct effects on the items absorb this difference. M-SP includes the difference and maintained its error rate. For the three methods with inflated error, power does not measure how well they detect DIF (Section 3.5; Li, 2015).

With equal means, the same three methods were among the best performing. This advantage has limited value in observational studies, because group means can be compared only on a common scale, a common scale requires items free of DIF, and such items could themselves serve as the anchor. Random assignment of respondents to groups, for example to two versions of a scale, makes the means equal in expectation and these methods suitable.

### 4.5 Implications for practice

For a short binary scale and two groups, the following steps are based on the results and, where stated, on earlier studies or general statistical argument.

1. **Plan with the harmonic mean.** Compute power for balanced groups of the harmonic-mean size, and add new respondents to the smaller group first. The rule was tested in two unequal designs, with equal slopes and equal means (Section 3.2).
2. **Treat this power as an upper limit when DIF may favour one group.** It assumes a known anchor. Purified tests then have less power, and smaller DIF extends this loss to larger groups (Section 3.3).
3. **Identify items without DIF from external evidence,** such as item content or earlier studies, before selecting an anchor from the same data. A small number can suffice: in Wang and Yeh (2003), a single DIF-free item controlled error in large groups, and additional items increased power. This step was not tested in the present study.
4. **Allow for unequal means.** Use a method that estimates the difference in means, such as M-SP, or, when slopes are equal, one that matches or conditions on a total score that includes the studied item, such as MH or the CML LRT. Logistic regression on the rest score and a MIMIC model without the group difference require a design that makes the means equal, such as random assignment. A non-significant difference in sum scores does not meet this requirement, because a small study can miss a difference in means and DIF itself changes the sum scores.
5. **Consider unequal slopes.** When slopes and means both differ, use a method that estimates both the slopes and the difference in means, such as M-SP or a likelihood ratio test of the 2PL model. In general, slope estimates are imprecise in small groups, and similar estimates do not establish equal slopes. Unequal slopes were not studied with 50 or 100 respondents in both groups. A split of the Rasch tree does not establish DIF.
6. **Treat a flag as a reason to examine the item.** Every method in this study flagged some items without DIF, and in most conditions with one-way DIF the purified tests did so at rates above the nominal level (Section 3.3). In small groups, estimates based on a selected anchor also understate one-way DIF (Section 3.6).
7. **Test items together when theory names them in advance.** When a set of items is expected to favour the same group and DIF-free items are available as the anchor, a bundle test can detect a common shift that tests of single items often miss (Douglas et al., 1996). At 250 + 50, it detected the shift in .870 of the data sets, and the known-anchor test detected a single DIF item in .529 of its tests (Sections 3.1 and 3.2). The two values answer different questions, because the bundle test is told which items to test. The test does not identify the item with DIF and has low power when directions differ. It was studied only for items with a slope of 1. The set must be specified from theory and not from flags in the same data.

### 4.6 Limitations

The study covers uniform DIF in scales of ten binary items. Three of the ten items had DIF, with a slope of 1 and the same size within a condition, and the cost of finding an anchor is expected to change with this share. The data followed a logistic model with one trait and no local dependence, an assumption that short scales with similar wording can violate. Ability was normal with equal variance. The focal group had the lower mean, was never the larger group, and was favoured by one-way DIF. Impact had one size, and larger differences are expected to produce larger errors (DeMars, 2010). Mixed DIF was simulated with equal slopes and equal groups. The rule of the harmonic mean was tested with two unequal designs, one size of DIF and equal slopes, and its registered test had equal means. Unequal slopes had one pattern and were not studied with 50 or 100 respondents in both groups. Error rates refer to single tests, without a correction for testing ten items.

Logistic regression was run only with the rest score, and its form with the total score was not studied. The items had no guessing. With guessing and a large impact, logistic regression and the 2PL model also show false DIF (DeMars, 2010), and the recommendation to estimate the slopes does not extend to multiple-choice tests without further study.

The main results of the 2PL IRT LRT rest on 100 replications per condition. The comparison of anchortest with other methods depends in part on the counting of its untested item (Section S3). The results describe the settings used in this study, including one set of purification rules.

The registered hypotheses name five of the 13 methods, and all other comparisons are exploratory. Six analyses were added after the results were known: the corrected signs in rule 2b, the values computed for MH, the DIF items remaining in the anchor, the estimates by item, the AUC, and the second counting of the untested item. The second run of the 2PL IRT LRT also followed the first results. Forty of the 60 conditions share nearly all their data sets with Wang (2026a) and extend that study without replicating it. Within these limits, the study describes the power of unequal groups, the cost of an unknown anchor, and the errors that follow from unequal slopes and from unequal means in a ten-item scale.

### 4.7 Future study

Future study should test how many items with external evidence of no DIF a small study needs, and whether the harmonic mean predicts power under unequal slopes and, in further designs, under impact. It should also cover anchors matched on slope, non-uniform DIF, scales of other lengths, and items with more than two categories. Classification trees grown for each item, with the total score and the group as predictors (Vaughn & Wang, 2010), offer an item-level alternative to the Rasch tree. Future study should test whether they control false positives under impact, since they also rely on an observed score.

Two directions address the errors found in this study. The first avoids the selection of an anchor. Chen et al. (2023) estimated DIF in a MIMIC model without an anchor. Robust scaling also requires no anchor (Halpin, 2024). Future study should test both methods in ten-item scales with several DIF items and very small focal groups. The second replaces the observed score in BROCA-DIF by latent ability, with an anchor or with a prior that expects DIF in few items.

## 5. Conclusion

With equal slopes and equal means, the harmonic mean described the power of the two unequal designs in a ten-item scale. When DIF favours one group, a test that selects its anchor from the data has less power than a test with a known anchor and, in most conditions, flags more items without DIF. The loss of power is large in small groups and, for DIF of 0.5 logits, remains large at 250 per group. In the pattern of slopes and the size of impact studied, the false DIF of the CML LRT was close to the value computed from both, and false DIF was small for methods that estimate both the slopes and the difference in means. Methods that require equal means yield biased results when the means differ, and larger samples do not remove the bias. With one-way DIF of 0.8 logits, none of the seven procedures for selecting an anchor recovered the power of a known anchor in small groups. The power of the known-anchor test shows what items without DIF can add. Whether external evidence can identify such items was not tested.

## Data and code availability

The registered protocol is at https://osf.io/35nvh/. Code, saved summaries, session information and the record of deviations from the protocol are at https://github.com/wangqiu-syr/BinaryDIF-P1. The supplement (Sections S1 to S11) is a separate file in the same repository. The code, the results and the supplement are archived at https://doi.org/10.5281/zenodo.25743229.

## AI assistance

Code, analyses and drafts of this report were developed with Claude (Anthropic) as a coding and writing assistant, under the author's direction. The author designed the study, checked the results and is responsible for the content.

## References

Andersen, E. B. (1973). A goodness of fit test for the Rasch model. *Psychometrika, 38*(1), 123–140. https://doi.org/10.1007/BF02291180

Andersen, E. B. (1977). Sufficient statistics and latent trait models. *Psychometrika, 42*(1), 69–81. https://doi.org/10.1007/BF02293746

Birnbaum, A. (1968). Some latent trait models and their use in inferring an examinee's ability. In F. M. Lord & M. R. Novick, *Statistical theories of mental test scores* (pp. 397–479). Addison-Wesley.

Candell, G. L., & Drasgow, F. (1988). An iterative procedure for linking metrics and assessing item bias in item response theory. *Applied Psychological Measurement, 12*(3), 253–260. https://doi.org/10.1177/014662168801200304

Chalmers, R. P. (2012). mirt: A multidimensional item response theory package for the R environment. *Journal of Statistical Software, 48*(6), 1–29. https://doi.org/10.18637/jss.v048.i06

Chen, Y., Li, C., Ouyang, J., & Xu, G. (2023). DIF statistical inference without knowing anchoring items. *Psychometrika, 88*(4), 1097–1122. https://doi.org/10.1007/s11336-023-09930-9

Cochran, W. G. (1977). *Sampling techniques* (3rd ed.). Wiley.

DeMars, C. E. (2010). Type I error inflation for detecting DIF in the presence of impact. *Educational and Psychological Measurement, 70*(6), 961–972. https://doi.org/10.1177/0013164410366691

DeMars, C. E., & Jurich, D. P. (2015). The interaction of ability differences and guessing when modeling differential item functioning with the Rasch model: Conventional and tailored calibration. *Educational and Psychological Measurement, 75*(4), 610–633. https://doi.org/10.1177/0013164414554082

Dorans, N. J., & Holland, P. W. (1992). *DIF detection and description: Mantel-Haenszel and standardization* (Research Report RR-92-10). Educational Testing Service. https://doi.org/10.1002/j.2333-8504.1992.tb01440.x

Douglas, J. A., Roussos, L. A., & Stout, W. (1996). Item-bundle DIF hypothesis testing: Identifying suspect bundles and assessing their differential functioning. *Journal of Educational Measurement, 33*(4), 465–484. https://doi.org/10.1111/j.1745-3984.1996.tb00502.x

Draxler, C., & Alexandrowicz, R. W. (2015). Sample size determination within the scope of conditional maximum likelihood estimation with special focus on testing the Rasch model. *Psychometrika, 80*(4), 897–919. https://doi.org/10.1007/s11336-015-9472-y

Finch, H. (2005). The MIMIC model as a method for detecting DIF: Comparison with Mantel–Haenszel, SIBTEST, and the IRT likelihood ratio. *Applied Psychological Measurement, 29*(4), 278–295. https://doi.org/10.1177/0146621605275728

Halpin, P. F. (2024). Differential item functioning via robust scaling. *Psychometrika, 89*(3), 796–821. https://doi.org/10.1007/s11336-024-09957-6

Halpin, P. F. (2026). Differential test functioning via robust scaling. *Journal of Educational and Behavioral Statistics.* Advance online publication. https://doi.org/10.3102/10769986261511005

Hanley, J. A., & McNeil, B. J. (1982). The meaning and use of the area under a receiver operating characteristic (ROC) curve. *Radiology, 143*(1), 29–36. https://doi.org/10.1148/radiology.143.1.7063747

Henninger, M., Debelak, R., & Strobl, C. (2023). A new stopping criterion for Rasch trees based on the Mantel–Haenszel effect size measure for differential item functioning. *Educational and Psychological Measurement, 83*(1), 181–212. https://doi.org/10.1177/00131644221077135

Holland, P. W., & Thayer, D. T. (1986). *Differential item functioning and the Mantel-Haenszel procedure* (Research Report RR-86-31). Educational Testing Service. https://doi.org/10.1002/j.2330-8516.1986.tb00186.x

Kopf, J., Zeileis, A., & Strobl, C. (2015a). Anchor selection strategies for DIF analysis: Review, assessment, and new approaches. *Educational and Psychological Measurement, 75*(1), 22–56. https://doi.org/10.1177/0013164414529792

Kopf, J., Zeileis, A., & Strobl, C. (2015b). A framework for anchor methods and an iterative forward approach for DIF detection. *Applied Psychological Measurement, 39*(2), 83–103. https://doi.org/10.1177/0146621614544195

Li, Z. (2015). A power formula for the Mantel–Haenszel test for differential item functioning. *Applied Psychological Measurement, 39*(5), 373–388. https://doi.org/10.1177/0146621614568805

Mantel, N., & Haenszel, W. (1959). Statistical aspects of the analysis of data from retrospective studies of disease. *Journal of the National Cancer Institute, 22*(4), 719–748.

Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation studies to evaluate statistical methods. *Statistics in Medicine, 38*(11), 2074–2102. https://doi.org/10.1002/sim.8086

Paek, I., & Guo, H. (2011). Accuracy of DIF estimates and power in unbalanced designs using the Mantel–Haenszel DIF detection procedure. *Applied Psychological Measurement, 35*(7), 518–535. https://doi.org/10.1177/0146621611420559

R Core Team. (2024). *R: A language and environment for statistical computing* (Version 4.3.3) [Computer software]. R Foundation for Statistical Computing. https://www.R-project.org/

R Core Team. (2025). *R: A language and environment for statistical computing* (Version 4.5.1) [Computer software]. R Foundation for Statistical Computing. https://www.R-project.org/

Rao, J. N. K., & Scott, A. J. (1992). A simple method for the analysis of clustered binary data. *Biometrics, 48*(2), 577–585. https://doi.org/10.2307/2532311

Rasch, G. (1961). On general laws and the meaning of measurement in psychology. In J. Neyman (Ed.), *Proceedings of the Fourth Berkeley Symposium on Mathematical Statistics and Probability* (Vol. 4, pp. 321–333). University of California Press.

Robitzsch, A. (2021). Robust and nonrobust linking of two groups for the Rasch model with balanced and unbalanced random DIF: A comparative simulation study and the simultaneous assessment of standard errors and linking errors with resampling techniques. *Symmetry, 13*(11), 2198. https://doi.org/10.3390/sym13112198

Rosseel, Y. (2012). lavaan: An R package for structural equation modeling. *Journal of Statistical Software, 48*(2), 1–36. https://doi.org/10.18637/jss.v048.i02

Roussos, L. A., & Stout, W. F. (1996). Simulation studies of the effects of small sample size and studied item parameters on SIBTEST and Mantel–Haenszel Type I error performance. *Journal of Educational Measurement, 33*(2), 215–230. https://doi.org/10.1111/j.1745-3984.1996.tb00490.x

Siepe, B. S., Bartoš, F., Morris, T. P., Boulesteix, A.-L., Heck, D. W., & Pawel, S. (2024). Simulation studies for methodological research in psychology: A standardized template for planning, preregistration, and reporting. *Psychological Methods.* https://doi.org/10.1037/met0000695

Strobl, C., Kopf, J., & Zeileis, A. (2015). Rasch trees: A new method for detecting differential item functioning in the Rasch model. *Psychometrika, 80*(2), 289–316. https://doi.org/10.1007/s11336-013-9388-3

Swaminathan, H., & Rogers, H. J. (1990). Detecting differential item functioning using logistic regression procedures. *Journal of Educational Measurement, 27*(4), 361–370.

Thissen, D., Steinberg, L., & Wainer, H. (1993). Detection of differential item functioning using the parameters of item response models. In P. W. Holland & H. Wainer (Eds.), *Differential item functioning* (pp. 67–113). Erlbaum.

Vaughn, B. K., & Wang, Q. (2010). DIF trees: Using classification trees to detect differential item functioning. *Educational and Psychological Measurement, 70*(6), 941–952. https://doi.org/10.1177/0013164410379326

Wang, Q. (2026a). *A wider window, the same wall: Two decades of item-level DIF tests for binary items* [Preprint]. PsyArXiv. https://doi.org/10.31234/osf.io/57m9y

Wang, Q. (2026b). *A wider window, the same wall: Two decades of item-level DIF tests for binary items* [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.24447164

Wang, Q., Diemer, M. A., & Maier, K. S. (2013). Applying Bayesian modeling and receiver operating characteristic methodologies for test utility analysis. *Educational and Psychological Measurement, 73*(2), 275–292. https://doi.org/10.1177/0013164412455027

Wang, W.-C., Shih, C.-L., & Sun, G.-W. (2012). The DIF-free-then-DIF strategy for the assessment of differential item functioning. *Educational and Psychological Measurement, 72*(4), 687–708. https://doi.org/10.1177/0013164411426157

Wang, W.-C., Shih, C.-L., & Yang, C.-C. (2009). The MIMIC method with scale purification for detecting differential item functioning. *Educational and Psychological Measurement, 69*(5), 713–731. https://doi.org/10.1177/0013164409332228

Wang, W.-C., & Yeh, Y.-L. (2003). Effects of anchor item methods on differential item functioning detection with the likelihood ratio test. *Applied Psychological Measurement, 27*(6), 479–498. https://doi.org/10.1177/0146621603259902

Zimmer, F., Draxler, C., & Debelak, R. (2023). Power analysis for the Wald, LR, score, and gradient tests in a marginal maximum likelihood framework: Applications in IRT. *Psychometrika, 88*(4), 1249–1298. https://doi.org/10.1007/s11336-022-09883-5

Zwick, R. (1990). When do item response function and Mantel-Haenszel definitions of differential item functioning coincide? *Journal of Educational Statistics, 15*(3), 185–197. https://doi.org/10.2307/1165031
