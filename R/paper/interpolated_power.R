## Power of unequal groups against balanced groups of the harmonic-mean size (Section 3.2, Section S10).
## Run from the repository root:  Rscript R/paper/interpolated_power.R
## Writes results/paper/interpolated_power.csv. Interpolation is linear in the group size.
## Part 1: the balanced power of rule 1b, from Wang (2026a): results/power_study/rates.csv.
## Part 2: unequal minus balanced power for the 12 item-level methods, with and without impact, from this study.
n_eq <- function(a, b) 2 / (1 / a + 1 / b)
lin <- function(n, v, s, at) { j <- findInterval(at, n); w <- (at - n[j]) / (n[j + 1] - n[j])
  c((1 - w) * v[j] + w * v[j + 1], sqrt(((1 - w) * s[j])^2 + (w * s[j + 1])^2)) }

## ---- Part 1 ----------------------------------------------------------------------------------------
r <- read.csv("results/power_study/rates.csv"); r <- r[r$direction == "one-way" & r$dif == 0.8 & r$impact == 0, ]
registered <- list(cml_purified = c(.402, .705), mh_purified = c(.402, .693), mimic_msp = c(.399, .698))
cat("Rule 1b: interpolated balanced power, and the registered value\n")
for (m in names(registered)) { d <- r[r$method == m, ]; d <- d[order(d$n), ]
  v <- approx(d$n, d$power, c(n_eq(250, 50), n_eq(400, 100)))$y; stopifnot(abs(v - registered[[m]]) < 5.1e-4)
  cat(sprintf("%-13s n_eq 83.3: %.4f (%.3f)   n_eq 160: %.4f (%.3f)\n", m, v[1], registered[[m]][1], v[2], registered[[m]][2])) }

## ---- Part 2 ----------------------------------------------------------------------------------------
p <- read.csv("results/power_extension/summary/rates.csv"); p <- p[p$items == "Rasch" & p$direction == "one-way" & p$dif == 0.8, ]
M <- c("oracle_theta", "cml_oracle", "mimic_msp", "mh_purified", "cml_purified", "irt2pl_purified", "cml_robust5", "anchortest", "tree_gated", "mimic2011", "lr_purified", "broca")
no <- c(1, 2, 4, 5, 6, 11, 7, 9, 8, 3, 12, 13)
o <- do.call(rbind, lapply(c(0, .5), function(im) do.call(rbind, lapply(M, function(m) { q <- p[p$method == m & p$impact == im, ]
  b <- q[q$n_R == q$n_F, ]; b <- b[order(b$n_R), ]; u <- q[q$n_R != q$n_F, ]; stopifnot(nrow(b) == 4, nrow(u) == 2)
  e <- t(sapply(n_eq(u$n_R, u$n_F), function(a) lin(b$n_R, b$power, b$power_mcse, a)))
  data.frame(no = no[M == m], method = m, impact = im, n_R = u$n_R, n_F = u$n_F, n_eq = n_eq(u$n_R, u$n_F), power_unequal = u$power, power_balanced = e[, 1],
             difference = u$power - e[, 1], mcse = sqrt(u$power_mcse^2 + e[, 2]^2)) }))))
o$in_mcse <- o$difference / o$mcse
w <- o; i <- c("n_eq", "power_unequal", "power_balanced", "difference", "mcse", "in_mcse"); w[i] <- round(w[i], 4)
write.csv(w, "results/paper/interpolated_power.csv", row.names = FALSE)
for (im in c(0, .5)) { q <- o[o$impact == im, ]; four <- q$no %in% c(2, 4, 5, 6)
  cat("\nImpact", im, ": all 12 methods, differences beyond 2 MCSE:", sum(abs(q$in_mcse) > 2), "of", nrow(q),
      "\n  known anchor and three purified tests:", round(range(q$difference[four]), 3), ", largest in MCSE", round(max(abs(q$in_mcse[four])), 2),
      "\n  400 + 100, all 12:", round(range(q$difference[q$n_R == 400]), 3), "\n")
  if (any(abs(q$in_mcse) > 2)) print(q[abs(q$in_mcse) > 2, c("method", "n_R", "n_F", "difference", "in_mcse")], row.names = FALSE, digits = 3) }

## ---- Error of a straight line at n_eq = 160, from the computed power of the known-anchor test --------
e <- read.csv("results/power_extension/summary/exact_vs_simulated.csv")
e <- e[e$hypothesis == "E1" & e$method == "cml_oracle" & e$impact == 0 & e$n_R == 150 & e$n_F == 150 & e$item %in% c("i1", "i5", "i10"), ]; stopifnot(nrow(e) == 3)
pw <- function(z) pchisq(qchisq(.95, 1), 1, z, lower.tail = FALSE)
ncp <- vapply(e$exact_corrected, function(v) uniroot(function(z) pw(z) - v, c(.01, 40), tol = 1e-9)$root, 0) / 150
comp <- vapply(c(150, 160, 250), function(n) mean(pw(ncp * n)), 0); short <- comp[2] - (.9 * comp[1] + .1 * comp[3])
q <- o[o$impact == 0 & o$n_R == 400, ]; q$with <- q$difference - short; q$with_in_mcse <- q$with / q$mcse
cat("\nComputed power at 150, 160 and 250:", round(comp, 4), "\nA straight line is too low at 160 by", round(short, 4),
    "\nThe two largest differences at 400 + 100 with this added:\n"); print(q[order(q$with)[1:2], c("method", "with", "with_in_mcse")], row.names = FALSE, digits = 3)
