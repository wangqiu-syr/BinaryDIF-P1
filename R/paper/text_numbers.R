## Numbers in the text that are in no table, figure or summary file.
## Run from the repository root, after relative_power_mcse.R:  Rscript R/paper/text_numbers.R
## Writes results/paper/text_numbers.csv: the section, what the number is, and its value.
D <- "results/power_extension"; S <- file.path(D, "summary")
out <- list(); add <- function(sec, what, ...) { v <- unlist(list(...)); out[[length(out) + 1]] <<- data.frame(section = sec, quantity = what, value = paste(signif(v, 5), collapse = "; ")) }
rates <- read.csv(file.path(S, "rates.csv")); cells <- unique(rates[, c("cell", "n_R", "n_F", "items", "direction", "impact", "dif")])
x <- readRDS(file.path(D, "replications.rds")); x$method <- as.character(x$method); x$item <- as.character(x$item)
x$dif_item <- x$item %in% c("i1", "i5", "i10"); x$flag <- x$p < .05; X <- split(x, paste(x$method, x$cell)); get <- function(m, k) X[[paste(m, k)]]
low <- c("i2", "i4", "i8"); high <- c("i3", "i6", "i9"); se <- function(v) sd(v) / sqrt(length(v)); three <- c("cml_purified", "mh_purified", "mimic_msp")
pick <- function(items, direction, impact, dif = NULL) cells$cell[cells$items == items & cells$direction == direction & cells$impact == impact & (is.null(dif) | cells$dif %in% dif)]
# Rate with the replication as the cluster (Equation 5); for several conditions, replications are taken within conditions
rate <- function(d) { id <- paste(d$cell, d$rep); f <- tapply(d$flag, id, sum, na.rm = TRUE); m <- tapply(!is.na(d$flag), id, sum); p <- sum(f) / sum(m); c(p, sd(f - p * m) / sqrt(length(f)) / mean(m)) }
row <- function(m, k) rates[rates$method == m & rates$cell == k, ]
z_diff <- function(a, b) (b$type1 - a$type1) / sqrt(a$type1_mcse^2 + b$type1_mcse^2)

## ---- 3.2 ------------------------------------------------------------------------------------------
e <- read.csv(file.path(S, "exact_vs_simulated.csv")); e <- e[e$hypothesis == "E1" & e$impact == 0 & e$item %in% c("i1", "i5", "i10") & grepl("^power", e$quantity), ]
add("3.2", "Computed against simulated power by item: comparisons; largest difference; largest in MCSE", nrow(e), max(abs(e$diff)), max(abs(e$z)))

## ---- 3.3 ------------------------------------------------------------------------------------------
rel <- read.csv("results/paper/relative_power_mcse.csv"); rel <- rel[rel$level == "condition", ]
q <- rel[rel$direction == "mixed" & rel$method %in% three, ]
add("3.3", "Mixed DIF, methods 4 to 6: values; lowest and highest relative power; more than 2 MCSE above 1", nrow(q), range(q$relative_power), sum(q$relative_power - 1 > 2 * q$mcse_delta))
k <- pick("Rasch", "one-way", 0, .8); k <- k[cells$n_R[match(k, cells$cell)] == cells$n_F[match(k, cells$cell)]]; k <- k[order(cells$n_R[match(k, cells$cell)])]
for (m in three) add("3.3", paste("False positives,", m, ": change from 50 to 150 and from 150 to 250 per group, in MCSE"), z_diff(row(m, k[1]), row(m, k[3])), z_diff(row(m, k[3]), row(m, k[4])))
q <- rates[rates$direction == "one-way" & rates$method %in% three, ]
add("4.5", "One-way DIF, methods 4 to 6: conditions; false-positive rate more than 2 MCSE above .05", nrow(q), sum(q$type1 - .05 > 2 * q$type1_mcse))

## ---- 3.4 ------------------------------------------------------------------------------------------
for (m in c("cml_oracle", "cml_purified", "mh_purified")) for (g in c("low", "high"))
  add("3.4", paste("Mean estimate,", m, ",", g, "slope, impact, no DIF: 150 + 150, 250 + 50, 400 + 100"), sapply(pick("2PL", "none", .5), function(k) { d <- get(m, k); mean(d$est[d$item %in% base::get(g)], na.rm = TRUE) }))
v <- subset(read.csv(file.path(S, "exact_vs_simulated.csv")), quantity == "artificial DIF (mean estimate, logits)" & impact == .5 & item %in% c(low, high))
add("3.4", "Computed false DIF: mean for low and for high slopes", mean(v$exact_corrected[v$item %in% low]), mean(v$exact_corrected[v$item %in% high]))
beyond <- function(m, ks, sel = TRUE) { d <- do.call(rbind, lapply(ks, function(k) get(m, k))); u <- tapply(d$est, paste(d$cell, d$item), function(v) { v <- v[!is.na(v)]; mean(v) / se(v) }); c(sum(abs(u) > 2), length(u), sum(u < 0)) }
for (m in c("mh_purified", "mimic_msp")) add("3.4", paste("Unequal slopes, impact, no DIF,", m, ": item estimates beyond 2 MCSE; estimates"), beyond(m, pick("2PL", "none", .5))[1:2])
for (m in c("cml_oracle", "cml_purified", "mh_purified", "mimic_msp", "irt2pl_purified")) { a <- pick("2PL", "one-way", 0, .8); b <- pick("2PL", "one-way", .5, .8)
  u <- sapply(1:3, function(i) c(row(m, b[i])$type1 - row(m, a[i])$type1, z_diff(row(m, a[i]), row(m, b[i])))); add("3.4", paste("Rise of the false-positive rate under impact, unequal slopes,", m, ": three sizes, then in MCSE"), u[1, ], u[2, ]) }

## ---- 3.5 ------------------------------------------------------------------------------------------
for (m in c("mh_purified", "lr_purified")) add("3.5", paste("Equal slopes, impact, no DIF,", m, ": item estimates beyond 2 MCSE; estimates; negative"), beyond(m, pick("Rasch", "none", .5)))

## ---- 3.6: the extreme estimate of method 11 ----------------------------------------------------------
a <- readRDS(file.path(D, "m11_aprime/replications_m11_aprime.rds")); a$item <- as.character(a$item)
k <- cells$cell[cells$n_R == 50 & cells$items == "Rasch" & cells$direction == "one-way" & cells$impact == 0 & cells$dif == .8]; d <- a[a$cell == k & a$item %in% c("i1", "i5", "i10"), ]
b <- function(d) { u <- d$est - .8; f <- tapply(u, d$rep, sum); n <- tapply(u, d$rep, length); q <- mean(u); c(q, sd(f - q * n) / sqrt(length(f)) / mean(n)) }
add("3.6", "2PL IRT LRT, 50 per group: estimates; largest", nrow(d), max(abs(d$est))); add("3.6", "Its bias and MCSE with and without the largest estimate", b(d), b(d[abs(d$est) < 50, ]))

## ---- S3: the untested item of anchortest counted as not flagged ----------------------------------------
u <- do.call(rbind, lapply(cells$cell, function(k) { d <- get("anchortest", k); d$flag[is.na(d$p)] <- FALSE; h <- cells[cells$cell == k, ]; o <- get("cml_oracle", k); null <- h$direction == "none"
  data.frame(h, error = mean(d$flag[null | !d$dif_item]), rel = if (null) NA else mean(d$flag[d$dif_item]) / mean(o$flag[o$dif_item])) }))
w <- u[u$items == "Rasch" & u$direction == "one-way" & u$impact == 0 & u$dif == .8, ]; w3 <- w[paste(w$n_R, w$n_F) %in% c("150 150", "250 50", "400 100"), ]
add("S3", "Untested item not flagged: relative power at 50 per group", w$rel[w$n_R == 50]); add("S3", "First column of Figure 2: false-positive rate; relative power", mean(w3$error), mean(w3$rel))
add("S3", "Type I error with equal means, lowest and highest", range(u$error[u$direction == "none" & u$impact == 0]))

## ---- S7: baseline MIMIC model with 250 per group and impact ---------------------------------------------
auc <- function(p, n, rp, rn) { r <- rank(c(p, n)); v1 <- (r[seq_along(p)] - rank(p)) / length(n); v0 <- 1 - (r[length(p) + seq_along(n)] - rank(n)) / length(p); a <- mean(v1)
  s <- as.vector(tapply((v1 - a) / length(p), factor(rp, 1:300), sum, default = 0)) + as.vector(tapply((v0 - a) / length(n), factor(rn, 1:300), sum, default = 0)); c(a, sqrt(300 / 299 * sum((s - mean(s))^2))) }
k <- pick("Rasch", "mixed", .5, .8); k <- k[cells$n_R[match(k, cells$cell)] == 250]; d <- get("mimic2011", k); n <- d[!d$dif_item, ]
for (i in c("i5", "i1", "i10")) { p <- d[d$item == i, ]; add("S7", paste("Baseline MIMIC, mixed DIF of 0.8,", i, "against the items without DIF: AUC and MCSE"), auc(-p$p, -n$p, p$rep, n$rep)) }
k <- pick("Rasch", "one-way", .5, .8); k <- k[cells$n_R[match(k, cells$cell)] == 250 & cells$n_F[match(k, cells$cell)] == 250]; d <- get("mimic2011", k)
add("S7", "Baseline MIMIC, one-way DIF of 0.8: mean estimate for items with and without DIF", mean(d$est[d$dif_item]), mean(d$est[!d$dif_item]))

## ---- S10: rules of Table 2 -----------------------------------------------------------------------------
n0 <- rates[rates$direction == "none", ]; s <- read.csv(file.path(S, "rates_slope_2pl.csv")); s <- s[s$direction == "none" & s$slope_group == "extreme" & s$method %in% c("cml_purified", "mh_purified"), ]
pw <- rates[rates$n_R != rates$n_F & rates$items == "Rasch" & rates$impact == 0 & rates$direction == "one-way" & rates$method %in% three, ]
add("S10", "Twice the largest MCSE: rule 1d; 2e; 2c; 2a; power in 1b", 2 * max(n0$type1_mcse[n0$n_R != n0$n_F & n0$items == "Rasch" & n0$impact == 0 & n0$method %in% three]), 2 * max(n0$type1_mcse[n0$items == "2PL" & n0$method == "mimic_msp"]),
    2 * max(s$type1_mcse[s$impact == 0]), 2 * max(s$type1_mcse[s$impact == .5]), 2 * max(pw$power_mcse))
hit <- pbinom(floor(.065 * 300 + 1e-9), 300, .05) - pbinom(ceiling(.035 * 300 - 1e-9) - 1, 300, .05)
add("S10", "Chance that an exactly true prediction fails: rule 1a; 3b at one size; 3b at one or more of three sizes", 1 - (2 * pnorm(2) - 1)^2, 1 - hit, 1 - hit^3)

## ---- S11 -----------------------------------------------------------------------------------------------
sl <- c(.7, 1, 1.4); lam <- (sl / 1.702) / sqrt(1 + (sl / 1.702)^2); add("S11", "Loadings for slopes of 0.7, 1.0 and 1.4", lam); add("S11", "Expected direct effect in the baseline MIMIC model, minus loading times 0.5", -.5 * lam)
for (g in c("low", "high")) for (im in c(0, .5)) { d <- do.call(rbind, lapply(pick("2PL", "none", im), function(k) get("cml_oracle", k))); d <- d[d$item %in% base::get(g), ]
  add("S11", paste("Known anchor, unequal slopes, no DIF,", g, "slope, impact", im, ": Type I error and MCSE; SD of the estimates over the mean standard error, mean of the ratios; ratio of the means"), rate(d), mean(tapply(d$est, paste(d$cell, d$item), sd) / tapply(d$se, paste(d$cell, d$item), mean)), mean(tapply(d$est, paste(d$cell, d$item), sd)) / mean(d$se)) }

o <- do.call(rbind, out); write.csv(o, "results/paper/text_numbers.csv", row.names = FALSE); options(width = 230); print(o, row.names = FALSE, right = FALSE)
