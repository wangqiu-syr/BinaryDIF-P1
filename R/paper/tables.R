## Tables 7, 8 and 9 of the paper and Tables S2 to S6 of the supplement.
## Run from the repository root, after relative_power_mcse.R, interpolated_power.R, auc.R and figureS3.R:
##   Rscript R/paper/tables.R
## Writes results/paper/table7.csv, table8.csv, table9.csv and tableS2.csv to tableS6.csv. The values are not rounded further
## than in their sources, except where a rate is computed here.
S <- "results/power_extension/summary"; P <- "results/paper"
rates <- read.csv(file.path(S, "rates.csv")); rel <- read.csv(file.path(P, "relative_power_mcse.csv")); rel <- rel[rel$level == "condition", ]
put <- function(d, f) { write.csv(d, file.path(P, f), row.names = FALSE, na = ""); cat("\n", f, "\n", sep = ""); print(d, row.names = FALSE) }
no_of <- c(cml_oracle = 2, mimic_msp = 4, mh_purified = 5, cml_purified = 6, irt2pl_purified = 11, cml_robust5 = 7, anchortest = 9, tree_gated = 8, mimic2011 = 3, lr_purified = 12, broca = 13, bundle = 10)
size <- function(d) paste(d$n_R, "+", d$n_F)

## ---- Table 7 ---------------------------------------------------------------------------------------
M <- c("cml_oracle", "cml_purified", "mh_purified", "mimic_msp")
q <- rates[rates$items == "Rasch" & rates$impact == 0 & rates$direction == "one-way" & rates$dif == .8, ]
g <- function(m, nR, nF, v) q[[v]][q$method == m & q$n_R == nR & q$n_F == nF]
e <- read.csv(file.path(S, "exact_vs_simulated.csv")); e <- e[e$hypothesis == "E1" & e$method == "cml_oracle" & e$impact == 0 & e$item %in% c("i1", "i5", "i10"), ]
ec <- function(nR) mean(e$exact_registered[e$n_R == nR])
r0 <- read.csv("results/power_study/rates.csv"); r0 <- r0[r0$direction == "one-way" & r0$dif == .8 & r0$impact == 0, ]
bal <- function(m, n) { d <- r0[r0$method == m, ]; approx(d$n, d$power, n)$y }
put(do.call(rbind, lapply(M, function(m) data.frame(no = no_of[[m]], method = m,
  expected_250_50 = round(if (m == "cml_oracle") ec(250) else bal(m, 250 / 3), 4), simulated_250_50 = g(m, 250, 50, "power"), mcse_250_50 = g(m, 250, 50, "power_mcse"),
  expected_400_100 = round(if (m == "cml_oracle") ec(400) else bal(m, 160), 4), simulated_400_100 = g(m, 400, 100, "power"), mcse_400_100 = g(m, 400, 100, "power_mcse"),
  computed_150_150 = if (m == "cml_oracle") round(ec(150), 4) else NA, simulated_150_150 = g(m, 150, 150, "power"), mcse_150_150 = g(m, 150, 150, "power_mcse")))), "table7.csv")

## ---- Table 8 ---------------------------------------------------------------------------------------
put(read.csv(file.path(S, "hypotheses_verdicts.csv")), "table8.csv")

## ---- Table 9: lowest and highest value over nine conditions ------------------------------------------
rng <- function(v) if (length(v)) c(min(v), max(v)) else c(NA, NA)
nine <- function(d, im, dir) d[d$impact == im & d$direction == dir & (dir == "none" | d$dif == .8), ]
t9 <- do.call(rbind, lapply(names(no_of), function(m) { a <- rates[rates$method == m, ]; b <- if (m == "cml_oracle") NULL else rel[rel$method == m, ]
  f <- function(im) { z <- nine(a, im, "none"); stopifnot(nrow(z) == 9); rng(z$type1) }
  h <- function(im) if (m == "bundle") c(NA, NA) else { z <- nine(a, im, "one-way"); stopifnot(nrow(z) == 9); rng(z$type1) }
  k <- function(im) if (m == "cml_oracle") c(1, 1) else if (m == "bundle") c(NA, NA) else rng(nine(b, im, "one-way")$relative_power)
  v <- c(f(0), f(.5), h(0), h(.5), k(0), k(.5)); names(v) <- paste0(rep(c("type1", "false_positive", "relative_power"), each = 4), rep(c("_equal_means", "_impact"), each = 2), c("_min", "_max"))
  data.frame(no = no_of[[m]], method = m, t(v)) })); put(t9, "table9.csv")

## ---- Table S2: estimates by item, 400 + 100, unequal slopes, impact, no DIF ----------------------------
a <- read.csv(file.path(S, "aim4_items.csv")); a <- a[a$n_R == 400 & a$items == "2PL" & a$impact == .5 & a$direction == "none", ]
M2 <- c("cml_purified", "mh_purified", "mimic_msp", "irt2pl_purified"); it <- paste0("i", c(2, 4, 8, 1, 5, 7, 10, 3, 6, 9))
slope <- c(1, .7, 1.4, .7, 1, 1.4, 1, .7, 1.4, 1); b0 <- c(-1, -1, -1, 0, 0, 0, 0, 1, 1, 1); j <- as.integer(sub("i", "", it))
s2 <- data.frame(item = j, slope = slope[j], difficulty = b0[j])
for (m in M2) { z <- a[a$method == m, ]; z <- z[match(it, z$item), ]; s2[[m]] <- z$mean_est; s2[[paste0(m, "_mcse")]] <- z$bias_mcse }
put(s2, "tableS2.csv")

## ---- Table S3: AUC ----------------------------------------------------------------------------------
u <- read.csv(file.path(P, "auc.csv")); u <- u[u$dif == .8 & ((u$direction == "one-way" & u$n_R == 250 & u$n_F == 50) | (u$direction == "mixed" & u$n_R == 100)), ]
u$column <- paste(ifelse(u$items == "Rasch", "equal slopes", "unequal slopes"), u$direction, size(u), "impact", u$impact)
put(u[order(u$column, u$no), c("no", "method", "column", "auc", "auc_mcse")], "tableS3.csv")

## ---- Table S4: one-way DIF of 0.5 logits --------------------------------------------------------------
M4 <- names(no_of)[1:8]; z <- rates[rates$items == "Rasch" & rates$direction == "one-way" & rates$dif == .5 & rates$method %in% M4, ]
y <- rel[match(paste(z$cell, z$method), paste(rel$cell, rel$method)), ]
s4 <- data.frame(no = no_of[z$method], method = z$method, impact = z$impact, per_group = z$n_R, power = z$power, power_mcse = z$power_mcse,
  relative_power = y$relative_power, relative_power_mcse = y$mcse_delta, false_positive = z$type1, false_positive_mcse = z$type1_mcse)
put(s4[order(match(s4$method, M4), s4$impact, s4$per_group), ], "tableS4.csv")

## ---- Table S5: method 11 with 100 and with 300 replications -------------------------------------------
cells <- unique(rates[, c("cell", "n_R", "n_F", "items", "direction", "impact", "dif")])
run <- function(f) { d <- readRDS(file.path("results/power_extension", f)); d$dif_item <- as.character(d$item) %in% c("i1", "i5", "i10"); d$flag <- d$p < .05; d }
r100 <- run("replications_mirt.rds"); r300 <- run("replications_m11.rds")
rate <- function(d, R) { stopifnot(!anyNA(d$flag)); f <- tapply(d$flag, factor(d$rep, seq_len(R)), sum); m <- tapply(d$flag, factor(d$rep, seq_len(R)), length)
  p <- sum(f) / sum(m); c(p, sqrt(var(as.numeric(f - p * m)) / R) / mean(m)) }
all11 <- do.call(rbind, lapply(cells$cell, function(k) { h <- cells[cells$cell == k, ]
  do.call(rbind, lapply(if (h$direction == "none") "type1" else c("false_positive", "power"), function(v) {
    s <- function(d) { d <- d[d$cell == k, ]; if (v == "type1") d else d[d$dif_item == (v == "power"), ] }
    x <- rate(s(r100), 100); w <- rate(s(r300), 300); data.frame(h, measure = v, run100 = x[1], run100_mcse = x[2], run300 = w[1], run300_mcse = w[2]) })) }))
key <- function(d) paste(d$cell, d$rep, d$item); mm <- match(key(r100), key(r300))
cat("\nSection S9. Shared decisions that differ:", sum(r100$flag != r300$flag[mm]), "of", nrow(r100), "; rates:", nrow(all11), "; beyond 2 MCSE of the first run:",
    sum(abs(all11$run300 - all11$run100) > 2 * all11$run100_mcse), "\n")
s5 <- all11[all11$direction == "none" | (all11$direction == "one-way" & all11$dif == .8), ]
s5[c("run100", "run100_mcse", "run300", "run300_mcse")] <- round(s5[c("run100", "run100_mcse", "run300", "run300_mcse")], 5)
put(s5[order(s5$items != "Rasch", s5$n_R != s5$n_F, s5$n_R, s5$impact, match(s5$measure, c("type1", "false_positive", "power"))), -1], "tableS5.csv")

## ---- Table S6: estimates and Type I error by slope, 400 + 100 -------------------------------------------
f <- read.csv(file.path(P, "figureS3_values.csv")); t1 <- read.csv(file.path(S, "rates_slope_2pl.csv"))
t1 <- t1[t1$n_R == 400 & t1$impact == .5 & t1$direction == "none" & t1$slope_group != "extreme" & t1$method %in% c(f$id, "tree_gated"), ]
t1$slope <- unname(c(low = .7, mid = 1, high = 1.4)[t1$slope_group]); k <- match(paste(t1$method, t1$slope), paste(f$id, f$slope))
s6 <- data.frame(method = t1$method, slope = t1$slope, estimate = f$estimate[k], estimate_mcse = f$mcse[k], type1 = t1$type1, type1_mcse = t1$type1_mcse)
put(s6[order(match(s6$method, c(unique(f$id), "tree_gated")), s6$slope), ], "tableS6.csv")
