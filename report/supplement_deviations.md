# Implementation records and deviations from the registered protocol

This file belongs to *When Groups Differ in Size and Ability: A Registered Simulation of 13 Methods
for Detecting DIF in Short Binary Scales* ([`paper.pdf`](paper.pdf)). Table S1 of the supplement
([`supplement.pdf`](supplement.pdf), Section S4) summarizes the deviations, and this file gives the full
record: the code behind the results (Section 1) and the deviations (Section 2).

How the names here match those of the paper:
- E1, E2 and E3 are Hypotheses 1, 2 and 3. E2 rule (b) is rule 2b, and so on.
- P0 is Wang (2026a), with the code in Wang (2026b). P2.1 is a separate study.
- Entries (a) to (g) in Section 2 are points a to g of Table S1. Entry (i) is point h.
- "Clean" items are items without DIF. The six extreme-slope items are those with slopes of 0.7 and 1.4.

## 1. Implementation records

**Code behind the results.** These commits of the repository's scripts produced the results
(each checked against `git log`):
- `cc47a17`: the run script (`R/14_extension_run.R`), the methods (`R/power/extension_methods.R`)
  and the pilot;
- `da64540`: MIMIC sample statistics computed once per data set (bit-identical results);
- `e99df40`: runner modes (atomic writes, combine modes);
- `dfc1f31`: the summary script (`R/15_extension_summary.R`);
- `dae28be`: the R/13 fix (focal group at θ ~ N(−μ, 1), as in the protocol and the simulator). The
  predictions were recomputed, and E2 is evaluated both as registered and with the corrected
  predictions;
- `570ee61`: R/14 modes to run method 11 (`mirt`) separately, on the author's laptop;
- `c59619b`: a method 11 speed-up, in which each compact model is fitted once per data set (identical
  results);
- `ca548eb`: the R/15 label and text for method 11 after its full run;
- `b8e1524`: R/15 sorts one table the same way on every machine (row order only);
- `a3ff3a2`: R/15 computes MH's own population values for E2 (`mh_population()`, `mh_population.csv`).
  Added after the run and not registered; a full rerun reproduces every other output file byte for byte.
- `d44ee7d` and `R/18_method11_aprime.R`: the corrected rerun of method 11's estimates (deviation
  (e); called "A′" in commit messages and file names); R/15 then took method 11's estimates from it
  and added the robust n_F = 50 summaries (merged in `ea338a8`).
- `R/20_s3_checks.R`: the counts quoted in §2 (`results/power_extension/summary_s3/`).

**Method 11 (`mirt`).** Method 11 ran on the author's laptop (Windows 11, R 4.5.1, mirt 1.48). On
that machine, the reproducibility check (protocol §7, X2) regenerated the data and matched 18,000 of
18,000 checksums. The pilot
projected 58.5 h for 300 replications per condition. The run therefore used 100 replications per
condition (protocol §7), decided from timing alone before any rate was read. Commit `c59619b` came
after that decision. With it, 300 replications would have projected about 35 h (the full run's own timings, by the pilot's formula; an early estimate from 10 data sets gave 26 h), but 100 were kept as
decided. The speed-up is an implementation change, not a deviation.

**Data sets shared with P0.** Block A's registered seeds (`20261122 + 1000c + r`) are P0's
(`20261119 + 1000c + r`) shifted by three replications. Replication r ≤ 297 of each Block A
condition therefore regenerates P0's replication r + 3: 11,880 of Block A's 12,000 data sets are
byte-identical to P0's (`results/power_extension/x2_log.txt`). The seeds were kept as registered.
Block A is not an independent replication of P0. Its value is that the added methods are compared with
P0's methods on the same data sets. Its rates for P0's methods match P0's to within .005, a check
of the code rather than new evidence, and they are never pooled with P0's.

**Seed ranges.** Replication r (1–300) of condition c uses 20261122 + 1000c + r in Block A
(c = 1–40), which spans 20262123 to 20301422, and 20261121 + 1000c + r in Block B (c = 41–60), which
spans 20302122 to 20321421. The ranges do not overlap, and within a block two (c, r) pairs share a
seed only if 1000(c − c′) = r′ − r, which is impossible for |r′ − r| ≤ 299.

## 2. Deviations from the registered protocol, in full

The registered protocol is `papers/p1/protocol/p1_simulation_ADEMP.md` at commit `5716f64` (tag
`p1-registered-5716f64`), and the registered run script is `R/14_extension_run.R` at `cc47a17` (tag
`p1-runscript-cc47a17`). Each deviation below cites the commit that made it or the file that
records it.

**(a) The focal group's orientation in the prediction script, and the OSF update.** The registered
predictions (`predictions.csv`, the values in protocol §6) were computed by
`R/13_extension_predict.R` with the focal group at θ ~ N(+μ, 1). Protocol §2 and the simulator use
N(−μ, 1). The error was found on 22 November, after the full run, while the summary script was
piloted. It was fixed in `dae28be` (R/13 itself is registered at `5716f64`), and the predictions
were recomputed (`predictions_corrected.csv`). Only E2 at μ = 0.5 changes: the false DIF
changes sign, so that the high-slope items are harder for the focal group and the low-slope items
easier. No data set, rate or estimate changed. E2 is evaluated twice. As registered, it is not
supported, because rule (b) fails for both tests. With the corrected signs in rule (b), a
deviation, it is partly supported (Table 8 of the paper). The hypothesis itself names no direction.
The registered verdict is not replaced. A dated note
(`docs/protocols/p1_osf_note_2026-11-22.md`) was committed on 22 November, while the registration
was pending, and its content was added to the registration as an OSF update (made 25 November,
approved by 2 December; `docs/protocols/p1_osf_update_2026-11-25.md` and
`docs/protocols/prereg_evidence.md`). Both verdicts are in Section S4 of the supplement.

**(b) E2 rule (a) applies the CML LRT's targets to MH.** Rule (a) requires the purified MH's Type I
error for the six extreme-slope items to lie within ±.03 of the CML LRT's predictions and above
.065 at 150 + 150 and 400 + 100. MH's own population values, computed after the run and not
registered (`mh_population.csv`, `a3ff3a2`), are .056, .053 and .056 at the three sizes. They are for
the unpurified test; the purified test as run is about .0025–.003 lower. MH was therefore expected
to stay below .065, although it could have exceeded it by chance (a probability of about .04 at
150 + 150 and .02 at 400 + 100). MH's failure of rule (a) is reported as registered. The rule was
not changed.

**(c) Block A reuses P0's data sets.** Block A's registered seeds (`20261122 + 1000c + r`) are P0's
(`20261119 + 1000c + r`) shifted by three replications, so 11,880 of Block A's 12,000 data sets are
byte-identical to P0's (`results/power_extension/x2_log.txt`). Protocol §2 called Block A an
independent replication of P0; it is not. The seeds were kept as registered (the author's decision
of 22 November, before the full run), and the note of 22 November and the OSF update (deviation (a))
correct §2's description. No hypothesis depends on Block A being independent of P0. Its rates for
P0's methods 1–10 are a check of the code, and they are never pooled with P0's.

**(d) Method 11 (`mirt`): machine, number of replications and a second run.**
- *Primary run (laptop, 100 replications).* The protocol named the author's laptop for method 11.
  There (Windows 11, R 4.5.1, `mirt` 1.48), check X2 matched 18,000 of 18,000 checksums, and the
  pilot projected 58.5 h for 300 replications per condition. Under protocol §7's 48-hour rule, the
  run therefore used 100 replications per condition, decided from timing alone. The run finished
  on 23 November (`aded6fc`), and its rates were reported in the results on 24 November. These are the
  primary rates.
- *Second run (cloud, 300 replications), a sensitivity analysis for rates only.* On 4 December,
  after method 11's rates had been read, method 11 was run again in a cloud container (Ubuntu
  24.04, R 4.3.3, `mirt` 1.48, 4 cores). Its timing pilot projected 24.9 h (`816e54d`), so it used
  300 replications per condition; it finished on 5 December (`142f797`). Session notes that called
  this run "before any rate was read" are wrong. It is reported as a sensitivity analysis for rates
  only. It cannot have selected results: in replications 1–100 all 60,000 two-sided test decisions
  agree with the laptop's (`results/power_extension/m11_platform_compare/compare.txt`). Its
  replications 101–300 keep the old estimate formula (deviation (e)), so no estimate from them is
  reported.

**(e) Method 11's estimate and standard error: a coding error found by review.** The code reported
the DIF estimate as (d_F − d_R)/a, with the SE |estimate|/√LR. Independent review (6 December)
found that this breaks down when the studied item's estimated slope a is near zero: in replications
1–100 of each run, 35 rows had |estimate| > 5. The corrected estimate is d_F − d_R, with its Wald SE
from the final purification pass. Its true value is unchanged, because the DIF items have a = 1 and
the clean items have δ = 0. Replications 1–100 of all 60 conditions were rerun with full
purification (`R/18_method11_aprime.R`). A guard compared every rerun replication with the
earlier run: statistics, p-values and flags were identical in 6,000 of 6,000 replications, and the
60,000 two-sided decisions match the laptop's (`results/power_extension/m11_aprime/guard_run.txt`).
Method 11's aim 4 results (Section 3.6 of the paper, `aim4_pooled.csv`) and its one-sided statistics
come from this rerun alone. Six one-sided decisions changed; no two-sided decision changed.
- *Platform.* The rerun ran in the cloud (the author's decision, 6 December), and its guard was
  against the cloud run's replications 1–100. Method 11's corrected estimates therefore come from
  cloud fits. These differ from the laptop's in near-degenerate rows (estimates differ in 5,833 of
  60,000 rows at the stored rounding, statistics in 955). Test decisions are identical across
  platforms, so the rates are unaffected.
- *SE method, changed before the study-seed run.* The draft specification (`ce48636`) computed the
  SE by evaluating the information matrix at the final fit's estimates. A unit test on non-study
  seeds showed that this moved the estimates (by up to 0.019), so the committed specification
  (`d44ee7d`, 6 December) refits the final model with `SE = TRUE` and checks that its estimates are
  identical to the original fit's. Nothing ran on study seeds before `d44ee7d`.
- *Robust summaries at n_F = 50 (added after the run).* With 50 focal examinees a few fits of
  several methods are degenerate. The median bias, the MAD and the counts of boundary estimates
  (|estimate| > 5, a threshold chosen after the run) or missing estimates are reported for all
  methods in `aim4_robust_nF50.csv`, alongside the registered bias, empirical SE, RMSE and
  coverage, not instead of them.

**(f) Method 11's non-converged fits and negative likelihood ratios.**
- *Non-convergence.* The protocol counts fit failures (no statistic) as non-flags. A `mirt` fit
  that stops at its EM cycle limit without converging still returns a statistic, and it was used:
  such replications count as valid. The diagnostics count distinct non-converged fits, not
  item-test pairs; an earlier count of 956 counted a cached compact model once per item. In the
  corrected rerun 132 of 149,690 distinct fits did not converge (51 in cell 52;
  `results/power_extension/m11_aprime/diagnostics_by_cell.csv`). Review estimated that they add
  about .001 to method 11's Type I error.
- *Negative likelihood ratios.* Where the augmented model's log-likelihood fell below
  the compact model's, the code set LR = max(0, raw LR), so the statistic is 0 and p = 1. These
  decisions are kept as run, which matches the protocol's treatment of failures as non-flags;
  counting them as failures would change decisions and denominators after the fact. Two counts
  appear in the records, with different denominators. The review's 122 rows are item tests with
  the LR cut to 0 in all 300 replications of the cloud run (180,000 item tests); its label "below
  −0.01" does not match the code, which cuts every negative value to 0. The corrected rerun's 43 are item
  tests with raw LR < 0 in replications 1–100 (60,000 item tests), the same 43 as the cloud run's
  replications 1–100 (the laptop rows have 47). One of the 43 has a raw LR below −0.01. All counts are in
  `results/power_extension/summary_s3/s3_checks.txt` (`R/20_s3_checks.R`).

**(g) E2 rules (c) and (d): implementation choices.** The protocol does not say which items rule
(c) pools or at which μ rule (d) applies. The summary script (`dfc1f31`) pools the six extreme-slope
items in rule (c), as in rule (a), and checks it at each size. It evaluates rule (d) at μ = 0.5,
where false DIF exists; at μ = 0 every item's population Type I error is .050. Neither
choice changes a verdict (`s3_checks.txt`). Pooled over all ten items, rule (c) also holds for both
tests. At μ = 0, rule (d) would fail for both (CML .045 against .050; MH .044 against .047). That
leaves both E2 verdicts as they are: neither test meets every rule in either evaluation, and
"partly supported" rests on rules (a) and (b).

**(h) The registered process.** No study data were analyzed before the registration of
21 November. The full run used the registered script and seeds. Problems found after the run were
disclosed in the OSF update (deviation (a)) and in this section, and the registered results are
reported alongside every corrected one.

**(i) Analyses added after the results were known.** Six analyses were not registered and were made
after the results had been seen. They use the saved results only: no data set was simulated for them,
and no registered rate, test decision or verdict changed. They are exploratory.
1. *The corrected signs in rule (b) of E2:* deviation (a).
2. *MH's own population values:* deviation (b).
3. *DIF items that stay in the anchor (methods 5 and 6).* The final anchor was not saved. It was
   inferred from `replications.rds` as the items that were not flagged at the end. This is not exact
   in every replication, for example when the last pass flags no item after an earlier pass had
   flagged some. False-positive rates were then compared by the number of DIF items left.
4. *Estimates item by item.* The pooled estimates average over items, so errors with opposite signs
   can cancel. The estimates of single items are in `aim4_items.csv`.
5. *Area under the ROC curve (AUC), all 13 methods.* It compares the evidence for items with and
   without DIF in the 42 conditions with DIF, from `replications.rds`, `replications_broca.rds` and
   `replications_info.csv`. For method 10 it compares data sets with and without DIF. It is not the
   registered AUC of method 13, which describes the item responses within each group
   (`broca_diagnostics.csv`).
6. *A second way of counting the untested item (method 9).* Anchortest leaves its first anchor item
   untested, and the protocol did not say how to count it. `rates.csv` leaves it out. The added
   analysis counts it as not flagged.
