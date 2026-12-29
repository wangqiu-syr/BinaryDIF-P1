# Supplement to "When Groups Differ in Size and Ability: A Registered Simulation of 13 Methods for Detecting DIF in Short Binary Scales"

Section, table and equation numbers without an S are those of the paper. Method numbers are those of Table 5.

## S1. The 13 methods: Formulas, roles and origins

This section gives one entry for each method: its role, its formula, its decision rule and its origin. The order is that of Table 5. The method numbers are those of the registered protocol, and the abbreviations are those of Table 5. Section S1.2 defines the shared symbols. A symbol that is defined in the entry of a method has that meaning only in that entry.

**How to read "Origin".** Each entry has one of four labels.

| Label | Meaning |
|---|---|
| **Published** | The method is used as its source describes it, apart from the settings named in the entry |
| **Adapted** | A published method with a change. The entry names the change |
| **New combination** | Published parts combined by the author in Wang (2026a). The entry names the source of each part |
| **Benchmark** | Uses facts that are known only in a simulation. It is not a method for practice |

### S1.1. Overview

| No. | Method | Role in the study | Origin |
|---|---|---|---|
| 1 | θ known | Performance when ability is observed | Benchmark |
| 2 | CML LRT, known anchor | The standard for relative power | Benchmark. Published parts |
| 4 | M-SP | Purified test, latent ability | Published: Wang, Shih, and Yang (2009) |
| 5 | MH | Purified test, total score | Published: Mantel and Haenszel (1959), Holland and Thayer (1986) |
| 6 | CML LRT, purified | Purified test, conditional likelihood | Adapted: published parts combined |
| 11 | 2PL IRT LRT | Purified test that estimates the slopes | Published: Thissen, Steinberg, and Wainer (1993) |
| 7 | CML LRT, robust anchor | Anchor chosen by the median | **New combination** (Wang, 2026a) of published parts: Wang, Shih, and Sun (2012), Robitzsch (2021), Halpin (2024) |
| 9 | Anchortest alone | Anchor built forward | Published: Kopf, Zeileis, and Strobl (2015a, 2015b) |
| 8 | Rasch tree + anchortest | Global test first, then item tests | Published parts: Strobl, Kopf, and Zeileis (2015) and method 9 |
| 3 | MIMIC, baseline | Shows the effect of omitting a difference in means | Adapted: MIMIC model without the group difference |
| 12 | Logistic regression | Matches on a score without the studied item | Adapted: Swaminathan and Rogers (1990) |
| 13 | BROCA-DIF | Bayesian counterpart of method 12 | Adapted: Wang, Diemer, and Maier (2013) |
| 10 | Bundle test | Joint test of three items | **New combination** (Wang, 2026a), after Douglas, Roussos, and Stout (1996) |

### S1.2. Shared notation and steps

**Responses and groups.** $y_{ij}$ is 1 if respondent $i$ endorses item $j$ and 0 otherwise. $G_i$ is 1 in the focal group (F) and 0 in the reference group (R). $\theta_i$ is ability.

**The model behind the data** is the two-parameter logistic (2PL) model (Birnbaum, 1968):

$$P(y_{ij}=1\mid\theta_i,g)=\frac{1}{1+\exp[-a_j(\theta_i-b_{jg})]}.$$

$a_j$ is the slope and $b_{jg}$ the difficulty in group $g$. With all $a_j=1$ it is the Rasch model (Rasch, 1961).

**What is tested.** The DIF of item $j$ is $\delta_j=b_{jR}-b_{jF}$. A positive value means that the item is easier for the focal group. The null hypothesis is $\delta_j=0$. Every test is two-sided at .05.

**Anchor.** $A$ is the set of anchor items, the items that place the two groups on one scale. The studied item $j$ is never its own anchor.

**Scores.** The total score is $T_i=\sum_k y_{ik}$. The rest score leaves out the studied item: $S_{ij}=T_i-y_{ij}$. With an anchor, $T_i$ is the sum of the anchor items and the studied item, and $S_{ij}$ is the sum of the anchor items.

#### S1.2.1 The conditional likelihood ratio test (methods 2, 6 and 7)

Under the Rasch model, the total score carries all the information about ability (Andersen, 1977; Birnbaum, 1968). Rasch (1961) showed that the item parameters can therefore be estimated without the abilities. Conditioning on the total score removes $\theta_i$ from the likelihood:

$$L_c(b)=\prod_i\frac{\exp(-\sum_j y_{ij}\,b_j)}{\gamma_{T_i}(b)}.$$

$\gamma_t(b)$ is the sum of $\exp(-\sum_j y_j b_j)$ over all response patterns with total score $t$. Two models are fitted to the anchor items and the studied item:

- $M_0$: item $j$ has one difficulty, $b_{jR}=b_{jF}$.
- $M_1$: item $j$ has one difficulty in each group.

The anchor items have one difficulty in both models. The test and the estimate are

$$LR_j=2\,[\log L_c(M_1)-\log L_c(M_0)]\sim\chi^2_1,\qquad \hat\delta_j=\hat b_{jR}-\hat b_{jF}.$$

*Origin.* Andersen (1973) gives this conditional likelihood and a likelihood ratio test based on it. His test asks whether the Rasch model fits: it compares the difficulties estimated in groups with different total scores with those estimated in the whole sample. The present study uses the test for one item and for two known groups. Comparing a compact and an augmented model to test one item is the logic of Thissen et al. (1993). The three methods differ only in the anchor.

#### S1.2.2 Purification (methods 4, 5, 6, 11 and 12)

1. Test each item with all other items as the anchor.
2. Let $H$ be the set of flagged items, those with $p<.05$. The new anchor is all items that are not in $H$.
3. Test every item again with this anchor, also the items in $H$.
4. Repeat steps 2 and 3 until $H$ has occurred before or no item is flagged, for at most ten rounds after the first test (for method 4, four rounds including the first test). Methods 6, 11 and 12 also stop when fewer than two items would remain in the anchor, and method 4 stops when nine or more items are flagged. The results of the last completed test are then kept.

*Origin.* The iterative form is adapted from Candell and Drasgow (1988), who repeated the steps until the same items were flagged twice in a row. The present study stops when any earlier set occurs again, which also ends a cycle between two sets. They used it to link the scales of two groups. Holland and Thayer (1986) recommended removing flagged items from the matching score.

### S1.3. Benchmarks

#### Method 1. θ known

**Role.** It shows the performance of a test when ability is observed.

$$\operatorname{logit}P(y_{ij}=1)=\beta_{0j}+\delta_j G_i+\theta_i$$

$\theta_i$ is the true ability and enters with a fixed slope of 1. No anchor is needed.

**Decision.** Wald test, $z_j=\hat\delta_j/SE(\hat\delta_j)$.

**Variant (row 1b in Figure 2 of the paper).** The term $\theta_i$ is replaced by $a_j\theta_i$, with the true slope. The coefficient of $G_i$ is then $a_j\delta_j$. This equals $\delta_j$ for the three DIF items, because their slope is 1.

**Origin: Benchmark.** Ordinary logistic regression with a known term. It is not taken from the DIF literature.

#### Method 2. CML LRT with a known anchor

**Role.** It is the standard for the cost of not knowing the anchor. Relative power is the power of a method divided by the power of this test.

**Formula.** The test of Section S1.2.1. The anchor is made of the items that truly have no DIF:

- in conditions with DIF, the seven items without DIF (the other six when one of these seven is studied),
- in conditions without DIF, all nine other items.

**Origin: Benchmark with published parts.** The test is that of Section S1.2.1. Keeping a fixed set of items as the anchor is the constant-anchor method (Wang & Yeh, 2003).

### S1.4. Purified anchor

#### Method 4. MIMIC with scale purification (M-SP)

**Role.** It treats ability as a latent factor and estimates the difference in means.

$$y^*_{ij}=\lambda_j\theta_i+\beta_jG_i+\varepsilon_{ij},\qquad \theta_i=\gamma G_i+\zeta_i,\qquad y_{ij}=1\ \text{if}\ y^*_{ij}>\tau_j$$

$y^*_{ij}$ is the continuous response behind the observed one, $\lambda_j$ the loading and $\tau_j$ the threshold. $\gamma$ is the difference in means (impact). $\beta_j$ is the direct effect of group on the item, which is the DIF. The variance of $\zeta_i$ is 1.

**Anchor.** Items whose $\beta_j$ is fixed at 0. An item that is not flagged is tested in a model that frees its own $\beta_j$ and those of all flagged items. The flagged items are tested in one model that frees all their $\beta_j$.

**Decision.** Wald test, $z_j=\hat\beta_j/SE(\hat\beta_j)$, with robust weighted least squares for ordered data. The estimate is on the scale of $y^*$ and not in logits.

**Origin: Published.** The equations and the purification are those of Wang, Shih, and Yang (2009). Finch (2005, Equation 5) used the same model and compared it with other DIF tests. Fitted with lavaan (Rosseel, 2012) and limited to four rounds. If a later round flags no item, the search continues until a set recurs or the limit is reached.

#### Method 5. Mantel–Haenszel test (MH)

**Role.** It matches on an observed score that includes the studied item.

Respondents are grouped by the score $t$ of the anchor items and the studied item. At each $t$ the data form a 2 × 2 table:

| | $y_{ij}=1$ | $y_{ij}=0$ | Total |
|---|---|---|---|
| Reference | $A_t$ | $B_t$ | $n_{Rt}$ |
| Focal | $C_t$ | $D_t$ | $n_{Ft}$ |
| Total | $m_{1t}$ | $m_{0t}$ | $N_t$ |

$$\chi^2_{MH}=\frac{\left[\sum_t A_t-\sum_t E(A_t)\right]^2}{\sum_t \operatorname{Var}(A_t)},\qquad E(A_t)=\frac{n_{Rt}m_{1t}}{N_t},\qquad \operatorname{Var}(A_t)=\frac{n_{Rt}\,n_{Ft}\,m_{1t}\,m_{0t}}{N_t^2(N_t-1)}$$

$$\hat\alpha=\frac{\sum_t A_tD_t/N_t}{\sum_t B_tC_t/N_t},\qquad \hat\delta_j=-\log\hat\alpha$$

**Decision.** $\chi^2_{MH}$ is compared with $\chi^2_1$.

**Origin: Published.** The statistic and the common odds ratio $\hat\alpha$ are from Mantel and Haenszel (1959). Holland and Thayer (1986) applied them to DIF and advised purifying the score and keeping the studied item in it.

**Settings that differ.** The original test subtracts ½ from the absolute difference in the numerator (continuity correction). The present study omits it, as registered. Purification is repeated, and not done once.

**Standard error.** The standard error of $\log\hat\alpha$ is that of Robins, Breslow, and Greenland (1986). With $P_t=(A_t+D_t)/N_t$, $Q_t=(B_t+C_t)/N_t$, $R_t=A_tD_t/N_t$ and $S_t=B_tC_t/N_t$, and with $R$ and $S$ their sums over $t$,

$$SE^2(\log\hat\alpha)=\frac{\sum_t P_tR_t}{2R^2}+\frac{\sum_t(P_tS_t+Q_tR_t)}{2RS}+\frac{\sum_t Q_tS_t}{2S^2}.$$

It is valid with a few large score groups and with many small ones.

#### Method 6. CML LRT with a purified anchor

**Role.** It is method 2 without knowledge of the anchor. The difference between the two is the cost of the search.

**Formula.** The test of Section S1.2.1, with the anchor from Section S1.2.2.

**Origin: Adapted.** Both parts are published. Their combination was programmed for this line of work.

#### Method 11. 2PL IRT likelihood ratio test

**Role.** It estimates the slopes and the difference in means, so it needs neither equal slopes nor equal means.

$$\operatorname{logit}P(y_{ij}=1\mid\theta_i,g)=a_{jg}\theta_i+d_{jg},\qquad \theta_i\sim N(0,1)\ \text{in R},\qquad \theta_i\sim N(\mu_F,\sigma_F^2)\ \text{in F}$$

$d_{jg}=-a_{jg}b_{jg}$ is the intercept. Ability is integrated out of the likelihood (marginal maximum likelihood). The anchor items have equal $a$ and $d$ in both groups. Flagged items have their own $a$ and $d$ in each group. For the studied item, the slope is equal in both groups and two models are compared:

- $M_0$: $d_{jR}=d_{jF}$.
- $M_1$: $d_{jR}$ and $d_{jF}$ are free.

$$LR_j=2\,[\log L(M_1)-\log L(M_0)]\sim\chi^2_1,\qquad \text{estimate}=\hat d_{jF}-\hat d_{jR}$$

The estimate has the true value $a_j\delta_j$. This equals $\delta_j$ for all items in the study, because the DIF items have a slope of 1 and the other items have $\delta_j=0$.

**Origin: Published.** The test is the general IRT likelihood ratio test of Thissen, Steinberg, and Wainer (1993). The present study tests only the difficulty, which is uniform DIF. Fitted with mirt (Chalmers, 2012).

### S1.5. Other anchor search

#### Method 7. CML LRT with a robust anchor

**Role.** It examines whether an anchor chosen by the median can replace purification.

**Formula.**

1. Fit the Rasch model in each group separately, with the difficulties centred at 0 in each group.
2. Compute the group difference of each item, $d_j=\hat b_{jR}-\hat b_{jF}$.
3. Compute its distance from the median, $e_j=|d_j-\operatorname{median}(d_1,\dots,d_{10})|$.
4. For studied item $j$, the anchor is the five other items with the smallest $e$.
5. Test item $j$ with this anchor by the test of Section S1.2.1.

**Why the median.** Without DIF, all $d_j$ estimate the same value. An item with DIF is moved away from it. The median is moved much less than the mean when fewer than half of the items have DIF. It is still moved somewhat when DIF favours one group, because the DIF items then all lie on one side.

**Origin: New combination of published parts.** The combination was first reported in the earlier study (Wang, 2026a, Table 7 and Section 5.3). That report calls it "a simple median-based anchor inspired by the robust-scaling idea of Halpin (2024); it is not Halpin's estimator, which was not run." No source was found that uses this distance to choose the anchor for a DIF test.

**Published ideas behind it.**

| Part of method 7 | Published idea | Source |
|---|---|---|
| Steps 1 to 4: keep the items closest to the median difference | The closest published rule. To link two groups under the Rasch model, a fixed share of the items with the smallest $\lvert d_j-\operatorname{median}(d)\rvert$ is kept, and the group difference is the mean of their $d_j$ (asymmetrically trimmed mean) | Robitzsch (2021, Equation 12) |
| Steps 2 and 3: the median as the reference point | Items with DIF are outliers in the scaling of two groups. An estimator that starts from the median stays bounded when fewer than half of the items have DIF | Halpin (2024, Section 3) |
| Steps 2 and 3 | The group difference in ability is the value that gives the smallest sum of absolute DIF effects (minimal $L_1$ norm). With equal slopes this value is the median of the item differences. The condition then holds when more than half of the items are free of DIF. All items are used, and no anchor is selected | Chen, Li, Ouyang, and Xu (2023, Equations 5 and 14) |
| Steps 4 and 5: first choose items that are likely to be free of DIF, then use them as the anchor | The DIF-free-then-DIF strategy. A fixed number of items is selected. The authors rank the items by their likelihood ratio statistics and not by the median, and they select four | Wang, Shih, and Sun (2012) |
| Step 5: the test | Conditional likelihood ratio test | Section S1.2.1 |

**What is new in method 7.** The rule of Robitzsch gives one group difference for the whole test. Method 7 uses the selected items as the anchor of an item test. It selects them again for each studied item, which is left out, and it tests all ten items.

**The number of items.** Wang, Shih, and Sun (2012, p. 690) report from earlier studies that four anchor items without DIF are generally enough for high power. Method 7 uses five.

A test with a related use of the median is described by DeMars (2021): each item's log odds ratio is compared with the median of all items.

**Limits.** Method 7 is not the estimator of Halpin, Robitzsch, or Chen et al., and its results do not test their methods. The number of anchor items was set by the author. A longer anchor gives more power but is more likely to include a DIF item. Versions with five and three items were both run in the earlier study, and neither was tuned on the results.

**What the earlier study found.** The median itself was pulled about 0.10 logits toward the DIF items (250 per group, 0.5 logits of DIF in one direction). Each DIF item entered the anchor of a DIF-free item in 25% to 30% of the data sets (Wang, 2026a, Section 5.3).

#### Method 9. Anchortest alone

**Role.** It builds the anchor from one item upwards, where purification starts with all items and removes some.

**Step 1, order of the items.** Each item $j$ is tested with each other item $l$ as the only anchor, which gives the statistics $t_j(l)$. Let $\bar t_j=\left|\frac{1}{k-1}\sum_{l\neq j}t_j(l)\right|$ be the absolute value of their mean for item $j$. With $k$ items, the threshold $q$ is the $\lceil 0.5\,k\rceil$-th smallest of $\bar t_1,\dots,\bar t_k$. Items are ordered by the number of their tests that exceed it, the smallest number first:

$$c_j=\sum_{l\neq j} I\left(|t_j(l)|>q\right)$$

**Step 2, forward selection.** The first item in this order is the first anchor. Items are added in this order as long as the anchor is shorter than the number of items that are not flagged with the current anchor.

**Step 3, item test.** Wald test with the final anchor, from conditional maximum likelihood estimates:

$$t_j=\frac{\hat b_{jR}-\hat b_{jF}}{\sqrt{\widehat{\operatorname{Var}}(\hat b_{jR})+\widehat{\operatorname{Var}}(\hat b_{jF})}}$$

The first anchor item fixes the scale and is not tested.

**Origin: Published.** Steps 2 and 3 are from Kopf, Zeileis, and Strobl (2015b), and step 1 is the mean test statistic threshold of Kopf et al. (2015a, Equation 10). Run with `anchortest` in the R package psychotools.

#### Method 8. Rasch tree with anchortest

**Role.** It examines whether a global test before the item tests lowers the error rate. The item tests are those of method 9, so the two methods differ only in the global test.

**Step 1, global test.** One Rasch model is fitted to all respondents. Let $s_i$ be the contribution of respondent $i$ to the first derivatives of the conditional log-likelihood. It has nine elements, one for each free difficulty. For two groups the statistic is

$$S=\sum_{g\in\{R,F\}}\frac{n}{n_g}\,u_g^{\top}V^{-1}u_g,\qquad u_g=\sum_{i\in g}s_i,\qquad V=\sum_i s_is_i^{\top}.$$

If the Rasch model holds and all difficulties are the same in both groups, $S\sim\chi^2_9$ in large samples for ten items. The sample splits when $p<.05$.

**Step 2, item tests.** If the sample splits, the results of method 9 are used. If not, no item is flagged.

**Origin: Published parts.** Step 1 is the Rasch tree of Strobl, Kopf, and Zeileis (2015, Equation 4, for a categorical covariate). Run with the R package psychotree. A Rasch tree does not name items, so step 2 adds the test of Kopf et al. (2015a, 2015b).

### S1.6. Matching needs equal means

#### Method 3. MIMIC, baseline specification

**Role.** It shows the effect of omitting a difference in ability from the model.

$$y^*_{ij}=\lambda_j\theta_i+\beta_jG_i+\varepsilon_{ij},\qquad \theta_i\sim N(0,1)\ \text{in both groups}$$

This is the model of method 4 with $\gamma=0$. All ten $\beta_j$ are estimated in one model, and no item is an anchor. If the means differ, the ten $\beta_j$ absorb the difference.

**Decision.** Wald test, $z_j=\hat\beta_j/SE(\hat\beta_j)$.

In effect, each $z_j$ compares the two groups' proportions of endorsement on item $j$ (Wang, 2026a, Section 4.2).

**Origin: Adapted.** The MIMIC model for DIF is published (Finch, 2005; Wang et al., 2009), and both of these sources include $\gamma$. Finch describes it as the part of the model that accounts for the group difference in ability. The form without $\gamma$ is the baseline specification of the earlier study, which was first run with Mplus and later repeated with lavaan (Wang, 2026a, Table 1). It is included as a comparison and not as a recommended method.

#### Method 12. Logistic regression

**Role.** It matches on an observed score that leaves out the studied item.

$$\operatorname{logit}P(y_{ij}=1)=\beta_{0j}+\beta_{1j}Z_{ij}+\beta_{2j}G_i$$

$Z_{ij}$ is the rest score of the anchor items, standardized over both groups together, and $\beta_{2j}$ is the uniform DIF in logits.

**Decision.** Likelihood ratio test of $\beta_{2j}=0$, with $\chi^2_1$. The anchor comes from Section S1.2.2.

**Origin: Adapted.** Logistic regression for DIF was proposed by Swaminathan and Rogers (1990). Their model is

$$\operatorname{logit}P(y_{ij}=1)=\tau_0+\tau_1X_i+\tau_2G_i+\tau_3X_iG_i,$$

where $X_i$ is the observed ability, usually the total score. They test $\tau_2=\tau_3=0$ together, with $\chi^2_2$. Three things differ in the present study:

- The term $\tau_3$ is left out, because only uniform DIF is studied. The test then has one degree of freedom. The authors note that the second degree of freedom is unnecessary when all DIF is uniform.
- The score leaves out the studied item.
- The score is purified.

The authors also show that the model behind the Mantel–Haenszel test (method 5) is this model without $\tau_3$ and with each score as its own category.

#### Method 13. BROCA-DIF

**Role.** It is a Bayesian counterpart of method 12 on the same data and with the same matching score.

$$\Phi^{-1}[P(y_{ij}=1)]=\beta_{0j}+\beta_{1j}Z_{ij}+\beta_{2j}G_i,\qquad \beta_{0j},\beta_{1j},\beta_{2j}\sim N(0,10^4)$$

$\Phi$ is the standard normal distribution function. The model can also be written with a normal variable $L_{ij}$ behind the response:

$$L_{ij}=\beta_{0j}+\beta_{1j}Z_{ij}+\beta_{2j}G_i+e_{ij},\qquad e_{ij}\sim N(0,1),\qquad y_{ij}=1\ \text{if}\ L_{ij}\ge 0$$

**Decision.** The item is flagged when the 95% posterior interval of $\beta_{2j}$ excludes 0. The estimate in logits is 1.702 times the posterior mean of $\beta_{2j}$.

**Anchor.** Method 13 has no search of its own. It uses the final anchor of method 12, so both methods have the same $Z_{ij}$.

**Origin: Adapted.** Wang, Diemer, and Maier (2013) introduced the Bayesian receiver operating characteristic analysis (BROCA). One of its three models is an ordinal probit model that compares two groups on one variable. BROCA-DIF was made for this study. It uses two response categories, adds the matching score, and sets its own priors. The sampler is that of Albert and Chib (1993), who introduced the variable $L_{ij}$ for this purpose, with two chains of 2,500 iterations and the first 500 discarded. The logistic and the normal curve are close when the scale is multiplied by about 1.7 (Birnbaum, 1968).

### S1.7. Joint test

#### Method 10. Bundle test of items 1, 5 and 10

**Role.** It shows what can be gained when theory names a set of items in advance.

**Formula.** One Rasch model is fitted by conditional maximum likelihood. Items 1, 5 and 10 have one difficulty in each group, and the other seven items are the anchor. Let $\hat\delta=(\hat\delta_1,\hat\delta_5,\hat\delta_{10})^{\top}$ be the three estimated differences, $V$ their covariance matrix, and $\mathbf 1=(1,1,1)^{\top}$. The common shift and its test are

$$\hat\delta_B=\frac{\mathbf 1^{\top}V^{-1}\hat\delta}{\mathbf 1^{\top}V^{-1}\mathbf 1},\qquad z_B=\frac{\mathbf 1^{\top}V^{-1}\hat\delta}{\sqrt{\mathbf 1^{\top}V^{-1}\mathbf 1}}.$$

$\hat\delta_B$ is a weighted mean of the three differences, in which more precise estimates count more.

**Decision.** Wald test, with $z_B$ compared with the standard normal distribution. The null hypothesis is $\delta_B=0$.

**Origin: New combination.** The idea is published. Douglas, Roussos, and Stout (1996) test bundles of items, because small DIF in the same direction adds up. They use a different statistic, SIBTEST. The Wald test above is standard generalized least squares applied to conditional estimates. It was first reported in the earlier study (Wang, 2026a, Table 10).

**When it is useful.** The items must be named in advance and their DIF must run in the same direction. DIF in opposite directions cancels in $\hat\delta_B$.

### S1.8. How the methods differ, in one table

| No. | What stands for ability | Difference in means allowed | Slopes allowed to differ between items | Anchor |
|---|---|---|---|---|
| 1 | True θ | Yes | No (row 1b: yes, true slopes) | None needed |
| 2 | Removed by conditioning | Yes | No | Known |
| 4 | Latent factor | Yes, estimated | Yes, estimated | Purified |
| 5 | Total score | Yes, if slopes are equal | No | Purified |
| 6 | Removed by conditioning | Yes | No | Purified |
| 11 | Latent ability | Yes, estimated | Yes, estimated | Purified |
| 7 | Removed by conditioning | Yes | No | Five items near the median |
| 9 | Removed by conditioning | Yes | No | Built forward |
| 8 | Removed by conditioning | Yes | No | Built forward, after a split |
| 3 | Latent factor | **No** | Yes, estimated | None |
| 12 | Rest score | **No** | Yes, one for each item | Purified |
| 13 | Rest score | **No** | Yes, one for each item | That of method 12 |
| 10 | Removed by conditioning | Yes | No | Known |

*Note.* "Allowed" means that the test is built to be valid in that case. It does not mean that the error rate is exactly .05 in small samples or when DIF items stay in the anchor. Section S11 explains the column on slopes for each method.

## S2. Formulas for the estimates, the MCSE and size-adjusted power

For item *j* with true value δ_j and estimates δ̂_jr in replications *r* = 1, …, n_rep, with standard errors SE_jr,

  bias = (1/n_rep) Σ_r δ̂_jr − δ_j,   (S1)

  RMSE = √[(1/n_rep) Σ_r (δ̂_jr − δ_j)²],   (S2)

  coverage = the proportion of replications with |δ̂_jr − δ_j| ≤ 1.96 SE_jr.   (S3)

RMSE is the root mean squared error. For BROCA-DIF, coverage uses the 95% posterior interval. For DIF items, bias is multiplied by the sign of δ_j. The MCSE of bias and coverage pooled over items uses Equation 5 of the paper, with the replication as the cluster and with sums of errors or of covering intervals in place of f_r. For RMSE, Equation 5 gives the MCSE of the mean squared error, which is then divided by 2 RMSE.

**Monte Carlo standard error of a rate.** A pooled rate is a ratio of two means, p̂ = f̄ / m̄, where f_r and m_r are the numbers of flags and valid tests in replication *r*. The items of one replication are dependent, so the replication and not the item is the independent unit. For a large number of replications, the delta method gives

  p̂ − p ≈ (1/μ_m) (1/n_rep) Σ_r (f_r − p m_r),   (S4)

where μ_m is the expected value of m_r. The variance of this mean, with p replaced by p̂ and μ_m by m̄, is

  MCSE²(p̂) = [1 / (n_rep m̄²)] Σ_r (f_r − p̂ m_r)² / (n_rep − 1).   (S5)

Equation S5 is the square of Equation 5. It is the variance of a ratio estimator in cluster sampling (Cochran, 1977, Equations 2.46 and 3.34) and of a proportion from clustered binary data (Rao & Scott, 1992, Equation 2). With one valid test per replication it equals the binomial value p̂(1 − p̂) / n_rep of Morris et al. (2019), multiplied by n_rep / (n_rep − 1).

**MCSE of relative power.** Relative power is Q̂ = p̂ / p̂₀, where the subscript 0 marks the known-anchor test in the same replications. With the variance taken over the replications (divisor n_rep − 1), the delta method gives

  MCSE(Q̂) = √[Var_r(e_r) / n_rep], with e_r = (1/p̂₀) [(f_r − p̂ m_r) / m̄ − Q̂ (f_0r − p̂₀ m_0r) / m̄₀].   (S6)

Size-adjusted power is the power that a method would have if its Type I error were exactly .05. The critical *p* value is the 5th percentile of the method's *p* values for the items without DIF in the condition without DIF that has the same group sizes, items and impact. Its MCSE is the standard deviation over 1,000 bootstrap resamples of the replications of both conditions.

## S3. Untested items

Anchortest does not test its first anchor item, which fixes the scale. The item is left out of the rates of method 9, and of method 8 when the tree splits. When the tree does not split, all ten items count as tested and not flagged. The protocol did not state this rule. The untested item is usually one without DIF, and leaving it out gives higher rates than counting it as not flagged.

The main results of method 9 change as follows when the untested item is counted as not flagged. With one-way DIF of 0.8 logits, power at 50 per group is 72% of that of the known anchor and not 78%, against 63% to 73% for the purified tests. The mean false-positive rate in the first column of Figure 2 of the paper falls from .100 to .087, against .078 to .087 for the purified tests. Relative power in that column is then .84, against .78 to .83. Type I error with equal means falls from .056–.073 to .050–.066. This follows from the counting alone and does not show that the test keeps its level.

## S4. Deviations from the registered protocol

None of the deviations in Table S1 changed a data set or a two-sided test decision. The full record of points a to g, with the files behind them, is in the repository. The protocol also lists a one-sided rule and the Benjamini–Hochberg correction among the exploratory analyses. The paper does not use them, and their results are in the repository (`rates.csv`).

**Table S1**

*Deviations and Additions, With Their Effects*

| | Deviation or addition | Effect |
|---|---|---|
| a | The script for the registered predictions gave the focal group the higher mean. The protocol and the simulation gave it the lower mean. The error was found after the run | The signs in rule 2b were reversed. The hypothesis itself names no direction, and the corrected signs follow from the registered design and not from the results. The computed error rates, split rates and sizes of false DIF, averaged over the items of a slope, are unchanged. With the registered signs, Hypothesis 2 is not supported: rule 2b fails for both tests, and rule 2a fails for MH. With the corrected signs it is partly supported |
| b | Rule 2a applied the values computed for the conditional likelihood ratio test to the Mantel–Haenszel test. Values for the latter were computed after the run | The rule is reported as registered. The Mantel–Haenszel test was not expected to meet it |
| c | The registered seeds regenerate 11,880 of the 12,000 data sets of Wang (2026a) in Block A | Block A is not an independent replication. It serves to compare all 13 methods on the same data |
| d | Method 11 was run with 100 replications per condition, with a running time above the limit set in the protocol. A second run with 300 replications was made later, after the first rates had been read | The rates in the paper are those of the first run. In the 100 replications that the runs share, all 60,000 test decisions agree. Table S5 compares the two runs |
| e | The first code for the estimates of method 11 divided by the slope of the item and was wrong for slopes near 0 | The estimates and standard errors come from a corrected rerun of the 100 replications. No two-sided test decision changed |
| f | Some fits of method 11 stopped without converging (132 of 149,690 fits), and a likelihood ratio below 0 was set to 0 (43 of 60,000 tests) | They were kept as run |
| g | The protocol did not say which items rule 2c pools, or at which impact rule 2d applies | Rule 2c pools the six items with slopes of 0.7 and 1.4, and rule 2d is applied under impact. Neither choice changes the status of the hypothesis |
| h | Six analyses were added after the results were known: the corrected signs in rule 2b (point a), the values computed for the Mantel–Haenszel test (point b), the study of the DIF items remaining in the anchor, the estimates by item, the area under the curve, and the second way of counting the untested item | All are labelled as exploratory or as added |

## S5. Estimates by item

An average over the ten items can hide errors with opposite signs. Table S2 shows this for the largest design with unequal slopes and impact. No item has DIF, and every true value is 0.

**Table S2**

*Mean DIF Estimate (MCSE) by Item, Unequal Slopes With Impact, No DIF, 400 + 100*

| Item | Slope | Difficulty | CML LRT | MH | M-SP† | 2PL IRT LRT\* |
|---|---|---|---|---|---|---|
| 2 | 0.7 | −1 | 0.15 (0.02) | 0.08 (0.02) | 0.01 (0.01) | 0.03 (0.03) |
| 4 | 0.7 | 0 | 0.16 (0.02) | 0.08 (0.02) | 0.01 (0.01) | −0.02 (0.03) |
| 8 | 0.7 | 1 | 0.16 (0.02) | 0.09 (0.02) | 0.02 (0.01) | 0.04 (0.03) |
| 1 | 1.0 | −1 | 0.01 (0.02) | 0.02 (0.02) | 0.00 (0.01) | 0.02 (0.03) |
| 5 | 1.0 | 0 | −0.02 (0.02) | −0.02 (0.02) | −0.01 (0.01) | −0.04 (0.03) |
| 7 | 1.0 | 0 | 0.01 (0.01) | 0.01 (0.02) | 0.00 (0.01) | 0.01 (0.03) |
| 10 | 1.0 | 1 | −0.04 (0.02) | −0.04 (0.02) | −0.02 (0.01) | 0.02 (0.03) |
| 3 | 1.4 | −1 | −0.14 (0.02) | −0.08 (0.02) | −0.01 (0.01) | 0.00 (0.04) |
| 6 | 1.4 | 0 | −0.10 (0.01) | −0.05 (0.02) | 0.01 (0.01) | 0.03 (0.03) |
| 9 | 1.4 | 1 | −0.16 (0.02) | −0.09 (0.02) | −0.01 (0.01) | 0.03 (0.04) |

*Note.* Positive values mean that the item looks easier for the focal group, which has the lower mean. The size 400 + 100 is reference + focal. The first three methods use a purified anchor and have 300 replications. \*100 replications. †M-SP estimates DIF on its own latent scale and not in logits, so the size of its values cannot be compared with that of the others. MCSE = Monte Carlo standard error, CML LRT = conditional maximum likelihood ratio test, MH = Mantel–Haenszel test, M-SP = MIMIC model with scale purification, IRT = item response theory, 2PL = two-parameter logistic.

## S6. BROCA-DIF and logistic regression

**Figure S1**

*BROCA-DIF Minus Logistic Regression in All 60 Conditions*

![Figure S1](../results/paper/figures/figureS1.png)

*Note.* (A) Rasch items, with equal slopes. (B) 2PL items, with unequal slopes. Each symbol is one condition: its height is the rate of BROCA-DIF minus the rate of logistic regression, and its horizontal position is the rate of logistic regression. From left to right, the panels have 48, 36 and 36 symbols in (A) and 12, 6 and 6 in (B). Bars are ±2 MCSE of the paired difference. Colour and fill are independent: colour shows whether the difference is more than 2 MCSE above 0, and fill shows impact. An open dark red symbol is therefore a condition with impact in which BROCA-DIF had the higher rate. The first column is over the items without DIF. It is Type I error in the 18 conditions without DIF and the false-positive rate in the 42 conditions in which three other items have DIF. The two power columns have these 42 conditions. Size-adjusted power uses, for each method, a critical value taken from the matching condition without DIF.

Figure S1 shows that all differences are small: at most .009 in size for Type I error and false positives, .019 for power and .014 for size-adjusted power. BROCA-DIF was higher by more than 2 MCSE in 26 of 60 conditions in the first column, in 9 of 42 for power and in none for size-adjusted power. Logistic regression was never higher by more than 2 MCSE. In the first column, 10 of the 26 conditions had no impact. The differences in these conditions were at most .005, at logistic regression rates of .046 to .062. The other 16 had impact. The differences were at most .009, and logistic regression already had rates of .081 to .414. The comparison is exploratory. MCSE = Monte Carlo standard error, 2PL = two-parameter logistic.

The protocol also asked for the AUC of the BROCA-DIF model for the responses to an item within each group. This is not the AUC of Figure 2 of the paper, which compares items with and without DIF. The within-group AUC was .65 to .69 in every condition, and the difference between the focal and the reference group was within .009 of 0. The model thus described the responses equally well in both groups, also when the item had DIF.

## S7. ROC curves of the 13 methods

**Figure S2**

*ROC Curves of the 13 Methods, With and Without Impact*

![Figure S2](../results/paper/figures/figureS2.png)

*Note.* Groups of 250 + 50 (reference + focal), equal slopes, and one-way DIF of 0.8 logits that makes three items easier for the focal group. Under impact the focal group has the lower mean. Each curve shows the share of DIF items flagged against the share of items without DIF flagged in the same data sets, as the level of the test varies. The numbers are the area under the curve (AUC) without and with impact, with an MCSE of at most .021. Points mark the level of .05. The diagonal is an AUC of .5. For the Rasch tree, an item is flagged at a given level when both the tree and the item test are significant at that level. BROCA-DIF is ranked by the posterior mean of the group effect divided by its posterior standard deviation. Methods 8 and 9 leave one item untested in some or all data sets, and it is not counted. \*The 2PL IRT LRT has 100 replications and the other methods have 300. †The bundle test asks one question about items 1, 5 and 10 together, so its curve compares data sets with and without DIF, not items. The test specifies in advance which three items may have DIF and which seven do not, and it adds three signals. This information explains its high AUC. This does not show that it is better at finding DIF items. ROC = receiver operating characteristic, MCSE = Monte Carlo standard error, CML LRT = conditional maximum likelihood ratio test, M-SP = MIMIC model with scale purification, IRT = item response theory, 2PL = two-parameter logistic.

**Table S3**

*Area Under the ROC Curve (MCSE), DIF of 0.8 Logits*

| Method | Equal slopes, one-way, 250 + 50: no impact | Same: impact | Unequal slopes, one-way, 250 + 50: no impact | Same: impact | Equal slopes, mixed, 100 + 100: no impact | Same: impact |
|---|---|---|---|---|---|---|
| 1. θ known | .881 (.007) | .887 (.007) | .893 (.007) | .877 (.007) | .907 (.006) | .908 (.006) |
| 2. Known anchor | .865 (.008) | .864 (.008) | .866 (.008) | .846 (.009) | .886 (.007) | .887 (.007) |
| 4. M-SP | .779 (.012) | .780 (.011) | .776 (.011) | .784 (.012) | .873 (.007) | .867 (.008) |
| 5. MH | .782 (.012) | .787 (.011) | .754 (.013) | .761 (.013) | .870 (.008) | .866 (.008) |
| 6. CML LRT | .787 (.012) | .791 (.011) | .768 (.013) | .761 (.013) | .881 (.007) | .875 (.008) |
| 11. 2PL IRT LRT\* | .777 (.021) | .770 (.020) | .763 (.020) | .790 (.018) | .869 (.013) | .872 (.012) |
| 7. Robust anchor | .768 (.013) | .774 (.012) | .764 (.013) | .760 (.012) | .871 (.007) | .876 (.007) |
| 9. Anchortest alone | .772 (.013) | .778 (.012) | .760 (.013) | .762 (.013) | .861 (.008) | .859 (.008) |
| 8. Rasch tree + anchortest | .749 (.012) | .746 (.012) | .738 (.013) | .741 (.013) | .848 (.008) | .836 (.009) |
| 3. MIMIC, baseline | .863 (.008) | .399 (.014) | .863 (.008) | .372 (.014) | .881 (.007) | .547 (.011) |
| 12. Logistic regression | .847 (.009) | .574 (.013) | .850 (.008) | .535 (.015) | .892 (.007) | .707 (.011) |
| 13. BROCA-DIF | .847 (.009) | .575 (.013) | .850 (.008) | .535 (.015) | .892 (.007) | .706 (.011) |
| 10. Bundle test† | .976 (.005) | .964 (.007) | .979 (.005) | .978 (.005) | .592 (.023) | .665 (.022) |

*Note.* Abbreviations are those of Table 5. Sizes are reference + focal. Mixed DIF was simulated with equal groups and equal slopes only. \*100 replications. †Compares data sets and not items.

With one-way DIF, methods 4 to 9 and 11 had a smaller AUC than the known-anchor test, by more than 2 MCSE in all 26 conditions. The cost of finding the anchor is a loss of the ability to tell the items apart. A less strict level would raise power only by flagging more items without DIF. With mixed DIF, the four purified tests (methods 4, 5, 6 and 11) were within .032 of the known-anchor test. Of these 64 differences, 30 were more than 2 MCSE below it and 5 were more than 2 MCSE above it.

With 250 + 50 respondents, impact lowered the AUC of logistic regression and BROCA-DIF from .85 to .57 with equal slopes (Figure S2), and to .54 and .53 with unequal slopes (Table S3). It lowered the AUC of the baseline MIMIC model from .86 to .40 with equal slopes and to .37 with unequal slopes. A value below .5 means that the items without DIF gave stronger evidence of DIF than the items that had it. This follows from the direction of DIF in this study. The bias of these methods under impact cancels DIF that favours the group with the lower mean and exaggerates DIF in the other direction. For the baseline MIMIC model with 250 respondents per group and one-way DIF, the mean estimate on the latent scale was about 0.16 for the DIF items and −0.26 for the items without DIF. With mixed DIF at the same size, item 5, whose DIF is against the focal group, had an AUC of .994 (.001) against the items without DIF. Items 1 and 10, whose DIF favours the focal group, had .243 (.017) and .270 (.017). BROCA-DIF and logistic regression had the same AUC in every condition, within .003.

## S8. One-way DIF of 0.5 logits

The paper reports one-way DIF of 0.8 logits in detail. Table S4 gives the results for 0.5 logits. All slopes are equal and the groups are equal.

**Table S4**

*Relative Power and False-Positive Rate (MCSE), One-Way DIF of 0.5 Logits*

**Panel A.** Relative power, with the power of the known-anchor test in the first row

| Method | No impact: 50 | 100 | 150 | 250 | Impact: 50 | 100 | 150 | 250 |
|---|---|---|---|---|---|---|---|---|
| 2. Known anchor, power | .144 (.012) | .333 (.016) | .433 (.017) | .620 (.017) | .160 (.014) | .279 (.015) | .419 (.018) | .618 (.017) |
| 4. M-SP | .74 (.05) | .71 (.04) | .68 (.03) | .84 (.02) | .78 (.06) | .66 (.04) | .66 (.03) | .69 (.03) |
| 5. MH | .60 (.05) | .65 (.04) | .67 (.03) | .79 (.02) | .67 (.06) | .68 (.04) | .64 (.03) | .70 (.03) |
| 6. CML LRT | .76 (.05) | .69 (.03) | .69 (.03) | .81 (.02) | .64 (.05) | .71 (.03) | .72 (.03) | .72 (.03) |
| 11. 2PL IRT LRT\* | .76 (.10) | .67 (.06) | .68 (.05) | .84 (.04) | .67 (.10) | .59 (.07) | .69 (.05) | .69 (.04) |
| 7. Robust anchor | .72 (.05) | .64 (.03) | .64 (.03) | .73 (.02) | .67 (.05) | .64 (.03) | .60 (.03) | .69 (.02) |
| 9. Anchortest alone† | .94 (.06) | .82 (.04) | .79 (.03) | .88 (.02) | .84 (.06) | .79 (.04) | .81 (.03) | .79 (.03) |
| 8. Rasch tree + anchortest† | .22 (.04) | .41 (.04) | .50 (.03) | .69 (.03) | .28 (.05) | .36 (.04) | .43 (.04) | .60 (.03) |

**Panel B.** False-positive rate of the seven items without DIF

| Method | No impact: 50 | 100 | 150 | 250 | Impact: 50 | 100 | 150 | 250 |
|---|---|---|---|---|---|---|---|---|
| 2. Known anchor | .050 (.005) | .057 (.005) | .051 (.005) | .052 (.005) | .053 (.005) | .055 (.005) | .053 (.005) | .052 (.005) |
| 4. M-SP | .058 (.005) | .073 (.006) | .069 (.006) | .074 (.006) | .061 (.005) | .070 (.006) | .071 (.006) | .084 (.007) |
| 5. MH | .051 (.005) | .070 (.006) | .061 (.006) | .077 (.007) | .055 (.005) | .070 (.006) | .077 (.007) | .082 (.007) |
| 6. CML LRT | .056 (.005) | .076 (.006) | .063 (.006) | .082 (.007) | .069 (.006) | .070 (.006) | .067 (.006) | .087 (.008) |
| 11. 2PL IRT LRT\* | .043 (.009) | .079 (.011) | .059 (.010) | .073 (.011) | .049 (.010) | .073 (.010) | .060 (.010) | .083 (.012) |
| 7. Robust anchor | .056 (.005) | .068 (.006) | .051 (.005) | .072 (.007) | .054 (.006) | .065 (.006) | .060 (.006) | .077 (.007) |
| 9. Anchortest alone† | .075 (.006) | .100 (.007) | .090 (.007) | .108 (.008) | .080 (.007) | .089 (.007) | .095 (.008) | .118 (.009) |
| 8. Rasch tree + anchortest† | .022 (.004) | .049 (.006) | .058 (.006) | .077 (.007) | .024 (.004) | .036 (.006) | .050 (.006) | .087 (.008) |

*Note.* Columns are respondents per group. Relative power is the power of a method divided by that of the known-anchor test. \*100 replications, with relative power from the first 100 replications of the known-anchor test. The other methods have 300. †The first anchor item is untested and not counted. MCSE = Monte Carlo standard error. Other abbreviations are those of Table 5.

## S9. Second run of the 2PL IRT LRT

Method 11 was run a second time with 300 replications per condition, after the rates of the first run had been read. The first 100 replications are the same data sets in both runs, and all their test decisions agree. The second run is a sensitivity analysis and not an independent one. Of the 102 rates in the 60 conditions, none differed between the runs by more than 2 MCSE of the first run. Table S5 shows the conditions without DIF and with one-way DIF of 0.8 logits.

**Table S5**

*2PL IRT LRT With 100 and With 300 Replications: Rates (MCSE)*

| Slopes | Groups | Impact | Type I error, 100 | Type I error, 300 | False positives, 100 | False positives, 300 | Power, 100 | Power, 300 |
|---|---|---|---|---|---|---|---|---|
| Equal | 50 + 50 | 0 | .054 (.007) | .057 (.004) | .077 (.010) | .080 (.007) | .233 (.027) | .239 (.016) |
| Equal | 50 + 50 | 0.5 | .056 (.008) | .056 (.004) | .060 (.009) | .070 (.006) | .230 (.027) | .261 (.017) |
| Equal | 100 + 100 | 0 | .044 (.006) | .045 (.004) | .107 (.012) | .090 (.007) | .480 (.035) | .468 (.021) |
| Equal | 100 + 100 | 0.5 | .058 (.008) | .052 (.004) | .080 (.012) | .080 (.007) | .493 (.036) | .469 (.020) |
| Equal | 150 + 150 | 0 | .060 (.008) | .056 (.004) | .089 (.013) | .086 (.007) | .643 (.032) | .673 (.019) |
| Equal | 150 + 150 | 0.5 | .047 (.006) | .051 (.004) | .066 (.012) | .067 (.006) | .630 (.034) | .684 (.019) |
| Equal | 250 + 250 | 0 | .057 (.008) | .053 (.004) | .067 (.011) | .065 (.006) | .863 (.022) | .889 (.013) |
| Equal | 250 + 250 | 0.5 | .040 (.006) | .052 (.004) | .064 (.010) | .061 (.006) | .927 (.015) | .913 (.010) |
| Equal | 250 + 50 | 0 | .037 (.006) | .046 (.004) | .076 (.011) | .080 (.007) | .400 (.032) | .399 (.019) |
| Equal | 250 + 50 | 0.5 | .050 (.007) | .057 (.004) | .077 (.012) | .068 (.006) | .427 (.033) | .409 (.019) |
| Equal | 400 + 100 | 0 | .038 (.006) | .045 (.004) | .096 (.013) | .081 (.007) | .630 (.037) | .657 (.020) |
| Equal | 400 + 100 | 0.5 | .056 (.008) | .052 (.004) | .061 (.009) | .073 (.006) | .753 (.031) | .716 (.018) |
| Unequal | 150 + 150 | 0 | .041 (.007) | .040 (.004) | .097 (.013) | .077 (.007) | .657 (.033) | .671 (.019) |
| Unequal | 150 + 150 | 0.5 | .044 (.007) | .050 (.004) | .074 (.011) | .074 (.006) | .677 (.034) | .691 (.018) |
| Unequal | 250 + 50 | 0 | .046 (.006) | .044 (.004) | .071 (.009) | .076 (.007) | .360 (.032) | .370 (.019) |
| Unequal | 250 + 50 | 0.5 | .050 (.006) | .043 (.003) | .071 (.010) | .079 (.007) | .457 (.034) | .436 (.019) |
| Unequal | 400 + 100 | 0 | .037 (.006) | .042 (.004) | .080 (.014) | .078 (.007) | .677 (.034) | .713 (.018) |
| Unequal | 400 + 100 | 0.5 | .068 (.007) | .054 (.004) | .061 (.011) | .062 (.006) | .713 (.030) | .710 (.018) |

*Note.* Groups are reference + focal, and impact is in standard deviations. Type I error is from conditions without DIF. False positives and power are from conditions with one-way DIF of 0.8 logits. MCSE = Monte Carlo standard error, 2PL = two-parameter logistic, IRT = item response theory, LRT = likelihood ratio test.

## S10. Further details of the method and of Question 1

**Rules of Table 2.** The registered labels are E1 (rules 1a to 1d), E2 (2a to 2e) and E3 (3a and 3b). Twice the MCSE is at most .009 for rules 1d and 2e, .011 for rule 2c and .013 for rule 2a, and up to .04 for the power in rule 1b, before the error of the balanced values is counted. Some rules can fail by chance although the prediction is exactly true. This happens in about 9% of studies for rule 1a. For rule 3b, which rests on one test per data set, it happens in about 23% at a given size and in about 55% at one or more of the three sizes. Balanced power in rule 1b was interpolated linearly in group size between the simulated powers of Wang (2026a) at 50 and 100 per group (*n*_eq = 83.3) and at 150 and 250 per group (*n*_eq = 160).

**Data sets.** Data sets generated on the two computers that were used were identical.

**Failed fits.** A fit that returns no statistic counts as a failure and is left out of the rate. For BROCA-DIF this includes a potential scale reduction factor above 1.05 (Gelman & Rubin, 1992). No fit failed.

**Unequal groups at 400 + 100.** All 12 differences between simulated power and the value interpolated from balanced groups were negative. The value for comparison rests mainly on the condition with 150 per group, where power happened to be high: .800 for the known-anchor test, against a computed value of .781. Against its own computed value at 400 + 100, the known-anchor test was lower by less than 1 MCSE. Interpolation on a straight line does not explain the negative sign, because it makes the expected values too low, by about .009. With this added, the largest difference is about −.050, for M-SP and the Rasch tree alike. The difference of M-SP is the larger in MCSE, and it is still just under 2 MCSE.

## S11. Item slopes and the 13 methods

### S11.1. What a slope is

The slope $a_j$ of the 2PL model (Section S1.2) is the increase in the log odds of endorsing item $j$ for an increase of one unit in ability (Figure S3A). A high slope separates respondents of different ability sharply. In a factor model the slope appears as the loading, $\lambda_j=(a_j/1.702)/\sqrt{1+(a_j/1.702)^2}$ when ability and $y^*_{ij}$ have a variance of 1 within each group. Slopes of 0.7, 1.0 and 1.4 correspond to loadings of .38, .51 and .64.

In this study slopes differ between items and never between groups. Unequal slopes are therefore not DIF. They are a property of the items that a method can represent correctly or not.

### S11.2. Why slopes matter

**Bias, when the means differ.** With an impact of $\mu$ and no DIF, the mean log odds of the focal group are lower by $a_j\mu$. For $\mu=0.5$ this is 0.35, 0.50 and 0.70 for the three slopes. A test that assumes one common slope expects the same decrease in every item. A low-slope item then appears easier, and a high-slope item harder, for the group with the lower mean (Figure S3B). This is the false DIF of Question 3. The differences from the common decrease show its direction and not its exact size. With $\mu=0$ the decrease is 0 for every slope, and this bias is absent.

**An incorrect standard error, also when the means are equal.** For a low-slope item, the assumed common slope is too high. The model then expects less variation in the responses than the data contain, and its standard error is too small for the actual variation of the estimates. For a high-slope item the reverse holds. In the three conditions with unequal slopes, equal means and no DIF, the standard deviation of the estimates of the known-anchor test was 1.03 times the mean standard error for low-slope items and 0.95 times for high-slope items (the mean of the ratios by item). Type I error was .061 (.005) and .041 (.004). Under impact the bias raised both rates, to .091 (.006) and .063 (.005).

### S11.3. How the methods treat the slope

Table S6 and Figure S3C arrange the methods in three groups by two properties: whether the slopes are represented, and whether the means may differ.

**I. Slopes represented, means may differ (row 1b, methods 4 and 11).** Row 1b uses the true slopes. M-SP estimates a loading for each item, and the 2PL IRT LRT a slope. Both also estimate the difference in means, so the model expects the correct decrease for each item. The estimates were close to 0 for every slope.

**II. One common slope assumed (methods 1, 2 and 5 to 10).** In methods 1, 2, 5, 6, 7 and 9, the estimates were positive for low and negative for high slopes, and the errors cancel in an average over the items because the slopes are balanced around 1. The source differs slightly between the methods:

- *Method 1* enters the true ability with a slope of 1. It has no anchor, so its false DIF under impact comes from the incorrect slope and not from the anchor.
- *Methods 2, 6, 7, 8 and 9* rest on the Rasch model. Conditioning on the total score removes ability only when the slopes are equal. A known anchor consists of items without DIF, but the error remains when the slope of the studied item differs from the typical slope of the anchor.
- *Method 5, MH,* compares respondents with the same total score. With equal slopes, these respondents have the same probability of endorsing an item without DIF, whatever their group. With unequal slopes and different means this no longer holds. The false DIF was about half as large as that of the CML LRT.
- *Method 10* was applied only to items with a slope of 1, close to the mean slope of 1.03. Its results do not show how it performs with low or high slopes.

**III. Slopes estimated, difference in means not represented (methods 3, 12 and 13).** These methods show that estimating the slopes is not sufficient. The baseline MIMIC model contains no difference in means, and the direct effect absorbs the whole decrease, $\beta_j\approx-\lambda_j\mu$. This gives −0.19, −0.25 and −0.32 for the three slopes, and the mean estimates were −0.19, −0.26 and −0.32. In logistic regression and BROCA-DIF, the rest score is an imperfect measure of ability. At the same rest score, the group with the lower mean has the lower expected ability, and this difference acts on the item through its slope. The errors were therefore negative for all items and approximately proportional to $a_j$.

The study used one pattern of slopes, balanced over difficulty, and all items with DIF had a slope of 1. Other patterns, and slopes that differ between groups, were not studied.

**Table S6**

*Mean DIF Estimate and Type I Error (MCSE) by Slope, Unequal Slopes With Impact, No DIF, 400 + 100*

| No. | Method | Estimate, slope 0.7 | Estimate, slope 1.0 | Estimate, slope 1.4 | Type I error, slope 0.7 | Type I error, slope 1.0 | Type I error, slope 1.4 |
|---|---|---|---|---|---|---|---|
| | **I. Slopes represented, means may differ** | | | | | | |
| 1b | θ known, true slopes | 0.01 (0.009) | −0.02 (0.008) | −0.01 (0.010) | .068 (.009) | .037 (.011) | .048 (.007) |
| 4 | M-SP† | 0.01 (0.005) | −0.01 (0.004) | 0.00 (0.005) | .068 (.009) | .043 (.012) | .052 (.007) |
| 11 | 2PL IRT LRT\* | 0.02 (0.016) | 0.01 (0.015) | 0.02 (0.021) | .077 (.016) | .060 (.024) | .063 (.013) |
| | **II. One common slope assumed** | | | | | | |
| 1 | θ known, slope of 1 | 0.13 (0.010) | −0.02 (0.008) | −0.13 (0.009) | .112 (.010) | .037 (.011) | .056 (.008) |
| 2 | CML LRT, known anchor | 0.15 (0.009) | −0.02 (0.007) | −0.15 (0.010) | .111 (.010) | .043 (.012) | .064 (.008) |
| 6 | CML LRT, purified | 0.16 (0.009) | −0.01 (0.008) | −0.13 (0.010) | .108 (.011) | .040 (.011) | .060 (.009) |
| 7 | CML LRT, robust anchor | 0.14 (0.009) | −0.01 (0.008) | −0.13 (0.010) | .087 (.010) | .040 (.011) | .050 (.008) |
| 5 | MH | 0.08 (0.008) | −0.01 (0.008) | −0.07 (0.011) | .066 (.009) | .040 (.011) | .046 (.007) |
| 9 | Anchortest alone | 0.16 (0.010) | 0.00 (0.008) | −0.13 (0.011) | .132 (.012) | .049 (.013) | .076 (.010) |
| 8 | Rasch tree + anchortest | – | – | – | .031 (.007) | .007 (.005) | .028 (.006) |
| | **III. Slopes estimated, difference in means not represented** | | | | | | |
| 3 | MIMIC, baseline† | −0.19 (0.006) | −0.26 (0.005) | −0.32 (0.006) | .258 (.016) | .450 (.029) | .576 (.019) |
| 12 | Logistic regression | −0.16 (0.009) | −0.25 (0.008) | −0.33 (0.012) | .106 (.011) | .153 (.021) | .209 (.016) |
| 13 | BROCA-DIF | −0.16 (0.009) | −0.26 (0.009) | −0.33 (0.012) | .106 (.011) | .157 (.021) | .224 (.016) |

*Note.* The true value is 0 for every item. Positive estimates mean that the item appears easier for the focal group, which has the lower mean. Estimates average three items with a slope of 0.7, four with 1.0 and three with 1.4. Type I error for a slope of 1.0 is that of item 7 only, the only item with this slope that never has DIF. Method 10 has no result for a single item. Method 8 has no estimates of its own. The first anchor item of methods 8 and 9 is untested and not counted. \*100 replications, where the other methods have 300. †The MIMIC models estimate DIF on their own latent scale and not in logits. MCSE = Monte Carlo standard error. Other abbreviations are those of Table 5.

**Figure S3**

*What a Slope Is, Why It Matters, and How the Methods Treat It*

![Figure S3](../results/paper/figures/figureS3.png)

*Note.* (A) Probability of endorsing an item with a difficulty of 0, for the three slopes of the study. The vertical lines mark the mean ability of the reference group (0) and of the focal group (−0.5). (B) Decrease in the mean log odds of the focal group under an impact of 0.5 standard deviations (SD), without DIF. The dashed line is the decrease for a slope of 1, which a test with equal slopes expects in every item. "Easier" and "harder" refer to the focal group. (C) Mean DIF estimate by slope for groups of 400 + 100 (reference + focal), with unequal slopes, impact and no DIF. The true value is 0. Positive values mean that the item appears easier for the focal group. Bars are ±2 MCSE, and some are shorter than the symbols. Symbols are shifted sideways. Values are those of Table S6. Methods 8 and 10 are not shown. \*100 replications, where the other methods have 300. †Open diamonds mark the MIMIC models, which estimate DIF on their own latent scale and not in logits, so the size of their values cannot be compared with that of the others. MCSE = Monte Carlo standard error. Other abbreviations are those of Table 5.

## References

This list holds the works that are cited only in the supplement. All other works are in the reference list of the paper.

Albert, J. H., & Chib, S. (1993). Bayesian analysis of binary and polychotomous response data. *Journal of the American Statistical Association, 88*(422), 669–679. https://doi.org/10.1080/01621459.1993.10476321

DeMars, C. E. (2021). A note on the odds ratio DIF index. *Applied Psychological Measurement, 45*(1), 71–73. https://doi.org/10.1177/0146621620947185

Gelman, A., & Rubin, D. B. (1992). Inference from iterative simulation using multiple sequences. *Statistical Science, 7*(4), 457–472. https://doi.org/10.1214/ss/1177011136

Robins, J., Breslow, N., & Greenland, S. (1986). Estimators of the Mantel-Haenszel variance consistent in both sparse data and large-strata limiting models. *Biometrics, 42*(2), 311–323. https://doi.org/10.2307/2531052
