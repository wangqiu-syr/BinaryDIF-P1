# A′ rerun of method 11: specification (2026-12-06)

Written and committed before any run on study seeds. Sources: `from_code/2026-12-06_p1-review-consensus.md`
section 7 and decisions 2, 7, 8 in section 6; `results/power_extension/m11_platform_compare/s1_checks.txt`
item 4; `from_code/handoff.md` on `main` (ef9cecf), task "P1 S2". Branch `claude/p1-s2-aprime`, started
from `main` at ef9cecf (the merge of PR #6; S1's PR was merged before it). Script `R/18_method11_aprime.R`;
outputs in this folder.

## 1. Code base
- `main`'s method 11 code: `R/power/extension_methods.R`, `irt2pl_lr_one()` and `irt2pl_purified_est()`
  (the code behind `aded6fc`, cache `c59619b`). It is **not edited**. `R/18_method11_aprime.R` repeats its
  model syntax, its `mirt::multipleGroup()` call (2PL, reference N(0, 1), focal mean and variance free,
  `CONSTRAINB` on slopes and anchor intercepts), its per-data-set cache of compact fits m0 and its
  purification loop (α = .05, at most 10 iterations, stop on a repeated flag set or fewer than 2 anchor
  items) line for line, and adds outputs only. Generator, cells, seeds (`seed_base + 1000 cell + rep`) and
  the MD5 check against `checksums.csv` are `main`'s, as in `R/16_method11.R`.
- The cloud run (the guard's reference) ran commit 142f797's version of the same functions. It differs
  from `main`'s only in caching m0 per pass instead of per data set and in counting non-converged fits;
  the fits are deterministic, so the guard expects identical statistics. If not, the guard fails and the
  run stops (section 6).

## 2. Estimate, SE and statistic (decision 1, A′)
- **Estimate:** est = d_F − d_R, the studied item's focal minus reference intercept in the final pass's
  augmented fit m1 (slope equal across groups, intercept free), on the 2PL intercept scale
  (P = logistic(a θ + d), θ_R ~ N(0, 1)); + = easier for the focal group. Its population value is
  a_j × true_shift (`true_d`, stored); for Rasch cells a_j = 1. No threshold or screen.
- **Wald SE:** from m1's information matrix: m1's model is refitted with `SE = TRUE` (`mirt`'s default
  `SE.type`, Oakes), only for the final pass's ten m1 fits, after the purification loop, so the guarded
  path is untouched. The EM is deterministic, so the refit's estimates must be `identical()` to m1's
  (checked every time). SE = sqrt(V_RR + V_FF − 2 V_RF) for the two intercepts (`vcov` columns
  `d.<parnum>`). (Evaluating m1's model at `pars = mod2values(m1)` with `TOL = NaN` was tried in the unit
  test on non-study seeds and rejected: it moved the estimates by up to 0.019.) **A failed information matrix counts as a failed
  estimate:** an error, a missing or non-finite entry, a non-positive variance, or estimates not identical
  to m1's gives se = NA with the reason stored (`se_fail`, warnings in `se_warn`); counts are reported per
  cell. The estimate itself is kept.
- **Statistic:** stat = sign(d_F − d_R) × sqrt(LR); p = 2 Φ(−|stat|) is unchanged from the run. One-sided
  rates come from this statistic (consensus section 7).
- The old estimate (d_F − d_R)/a_R, its LR-based SE and the old-signed statistic are stored as `est_old`,
  `se_old`, `stat_old` (they feed the guard).

## 3. What is stored per replication
`runs/cellCC_RRRR.rds` (untracked; packed into the tracked `checkpoint/part_NNN.rds`):
- `res`: per item stat, p, est, se, true_shift, true_d, stat_old, est_old, se_old.
- `passes_log`: for each purification pass, the anchor, the flag set that pass produced, every item's
  raw LR, old and new statistic and estimate, the focal mean and variance and the m0/m1 convergence, and
  m1's slopes and intercepts for all 10 items in both groups (one 10 × 4 matrix per studied item).
- `final`: per item the raw LR, the focal mean and variance, m0/m1 convergence, `se_fail`, `se_warn`, fit
  errors; `info$final_anchor`, `info$flag_sets`, `info$passes`.
- `fits`: every **distinct** fitted model (key: slope-equal set | intercept-equal set) and whether its EM
  converged. **Non-convergence is counted as distinct non-converged fits**, not item-test pairs.
- `guard`: the per-replication guard result (section 5).

## 4. Raw LR below 0 (decision 8)
LR = max(0, raw LR) for the test, as run (a negative raw LR gives stat 0, p = 1). The raw LR is stored
and reported as a diagnostic (count per cell).

## 5. Guard (decision 7, cloud)
- **Exact guard, every replication, at full precision.** Reference: the cloud run's own replications
  1–100, rebuilt unrounded by `Rscript R/16_method11.R restore` into `results/power_extension/m11_runs/`
  (s1_checks item 4: these hold unrounded doubles). For every (cell, rep), the rerun's vectors of
  old-signed statistics sign(est_old) × sqrt(LR) and p over the 10 items must be `identical()` to the
  stored `stat` and `p`, and the number of purification passes must equal `irt2pl_passes`. A mismatch
  writes `STOP`, no further job starts, and it is reported to the lead session and the author; it is
  not fixed silently. (Whether the old est and se are also identical is reported as a diagnostic only.)
- **Decision check:** every two-sided decision (p < .05; a missing p is no flag) of the rerun must match
  the primary laptop row's (`replications.rds`, method `irt2pl_purified`): 60,000 of 60,000. The laptop
  p is stored to 4 significant digits; no stored laptop or cloud p in reps 1–100 lies in
  [0.04995, 0.05005), so comparing the rerun's unrounded p with the stored laptop p cannot flip a decision
  through rounding.
- **Pilot first:** `test` (2 data sets: cells 46 and 59, rep 1), then `pilot` (rep 1 of each of the
  60 cells), each followed by `guard`. The full run starts only if both pass.

## 6. Environment drift
The exact guard depends on the whole numerical stack. The session matches the cloud run's `sessionInfo()`
(`results/power_extension/m11_run_log.txt`): R 4.3.3, reference BLAS/LAPACK 3.12.0, `mirt` 1.48 and the
listed package versions; the diff is in `sessionInfo_diff.txt`: all 60 package versions identical, same
R, BLAS and LAPACK. **If the pilot guard fails only through
environment drift** (a version or BLAS difference that cannot be removed): stop and ask the author. A
tolerance would be a rule chosen after seeing the mismatch, so none is used unless the author approves it
and it is written into this file before any further run.

## 7. Run
Replications 1–100 of all 60 cells (6,000 data sets), each checking its MD5 against `checksums.csv`.
Chunks under the 2-hour command limit (`run 4 <minutes>`); after each chunk `checkpoint`, commit and push.
Outputs only in this folder; `replications.rds`, `replications_m11.rds` and their info files are not
touched. Aim 4 for method 11 uses this rerun only (decision 2); it is not started in this session unless
the run has finished and been checked.

## 8. Unit test (G2, non-study seeds)
`unit`: seeds 7770001–7770004 (study seeds are ≥ 20,262,122; P0's start at 20,261,119), cell 59's design
(2PL, 400 + 100) with δ = 1.5, one-way and mixed, impact 0 and 0.5. Checks the sign of est and stat
against true_d on DIF items, |est − true_d| < 3 SE on DIF items (and on ≥ 90% of non-DIF items), SE
present. Run before this file was committed: **PASS** (`unit_test.txt`).
