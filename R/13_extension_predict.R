## =============================================================================
## 13_extension_predict.R
## Exact (population) predictions for the P1 registered simulation, hypotheses E1-E3
## (papers/p1/protocol/p1_simulation_ADEMP.md). Run BEFORE registration; no data set is simulated.
##
## The tests in P1 are conditional-ML (CML) tests of the Rasch model. With 10 binary items the
## true pattern distribution of each group can be computed exactly (Rasch or 2PL, integrated over
## theta). The CML expected log-likelihood per person depends only on the item proportions and
## the raw-score distribution:  E[log L_c(b)] = -sum_i b_i E[y_i] - sum_r P(r) log gamma_r(b),
## with gamma_r the elementary symmetric functions of exp(-b). Maximizing n_R E_R + n_F E_F under
## a model gives its pseudo-true parameters; twice the gain of a larger model is the LR test's
## noncentrality. Under a misspecified truth (2PL data, Rasch model) the noncentrality of a
## clean item's test is the artificial DIF that the CML LRT will see (hypothesis E2).
##
## Run from the repository root:  Rscript R/13_extension_predict.R
## Output: results/power_extension/predictions_corrected.csv, predictions_corrected_log.txt
##
## CORRECTION (2026-11-22, after the full run). The version registered with the protocol (commit
## 5716f64; output predictions.csv, kept unchanged as the registered file) built the focal group at
## theta ~ N(+mu, 1). Protocol section 2 and the simulator (simulate_ext) use N(-mu, 1). Fixed in
## focal_summ(). E1 (mu = 0) and E3 (the global test is invariant under theta -> -theta, b -> -b,
## y -> 1 - y; the design is mirror-symmetric) do not change; in E2 at mu = 0.5 the artificial DIF
## changes sign and per-item values move to the mirror item. An orientation check against the
## generator's exact endorsement rates (X1) now runs before any prediction is computed.
## =============================================================================
source("R/power/exact_power.R")        # GRID_Z, GRID_W, patterns(), power_chi1(), power_chi(), z_known_theta()
out <- "results/power_extension"; dir.create(out, showWarnings = FALSE, recursive = TRUE)

b0  <- c(-1, -1, -1, 0, 0, 0, 0, 1, 1, 1)                    # difficulties (P0)
a2p <- c(1.0, 0.7, 1.4, 0.7, 1.0, 1.4, 1.0, 0.7, 1.4, 1.0)   # 2PL slopes (protocol section 2)
dif_items <- c(1, 5, 10); k <- length(b0)
sizes <- list(c(150, 150), c(250, 50), c(400, 100))
slope_group <- ifelse(a2p < 1, "low", ifelse(a2p > 1, "high", "mid"))

## true pattern distribution on item subset S: logit P_i = a_i (theta - b_i), theta ~ N(mu, 1)
pattern_p <- function(Y, a, b, mu) {
  th <- mu + GRID_Z
  eta <- sweep(outer(a, th), 1, a * b)                       # k x Q: a_i theta_q - a_i b_i
  L <- Y %*% plogis(eta, log.p = TRUE) + (1 - Y) %*% plogis(eta, log.p = TRUE, lower.tail = FALSE)
  L <- L + matrix(log(GRID_W), nrow(Y), length(th), byrow = TRUE)
  m <- apply(L, 1, max); exp(m + log(rowSums(exp(L - m))))
}
## sufficient summaries for CML: item proportions and raw-score distribution, per group
summ_group <- function(S, a, b, mu) {
  Y <- patterns(length(S)); p <- pattern_p(Y, a[S], b[S], mu); r <- rowSums(Y)
  list(m = colSums(Y * p), pr = tapply(p, factor(r, levels = 0:length(S)), sum))
}
log_gamma <- function(b) {                                   # log elementary symmetric functions, r = 0..k
  e <- exp(-b); g <- c(1, numeric(length(b)))
  for (i in seq_along(e)) g[2:(i + 1)] <- g[2:(i + 1)] + e[i] * g[1:i]
  log(g)
}
ell <- function(b, s) -sum(b * s$m) - sum(s$pr * log_gamma(b))   # CML expected log-lik per person
sz <- function(par) c(par, -sum(par))                        # sum-zero difficulties
## focal group: theta ~ N(-mu, 1) (protocol section 2); the reference group is N(0, 1)
focal_summ <- function(S, a, b, mu) summ_group(S, a, b, -mu)

## CML LR noncentrality for item j (position in S) against the other items of S as the anchor
cml_item <- function(S, j, a, bR, bF, mu, nR, nF) {
  sR <- summ_group(S, a, bR, 0); sF <- focal_summ(S, a, bF, mu); kk <- length(S)
  comp <- optim(rep(0, kk - 1), function(p) -(nR * ell(sz(p), sR) + nF * ell(sz(p), sF)),
                method = "BFGS", control = list(reltol = 1e-14, maxit = 2000))
  aug <- optim(c(comp$par, 0), function(p) { b <- sz(p[-kk]); bf <- b; bf[j] <- b[j] - p[kk]
                 -(nR * ell(b, sR) + nF * ell(bf, sF)) },
               method = "BFGS", control = list(reltol = 1e-14, maxit = 2000))
  c(ncp = 2 * (comp$value - aug$value), delta = aug$par[kk])   # delta > 0: easier for the focal group
}
## Andersen-type global CML test (the Rasch tree's first step): common vs separate difficulties
cml_global <- function(a, bR, bF, mu, nR, nF) {
  S <- seq_len(k); sR <- summ_group(S, a, bR, 0); sF <- focal_summ(S, a, bF, mu)
  f1 <- function(s) -optim(rep(0, k - 1), function(p) -ell(sz(p), s), method = "BFGS",
                           control = list(reltol = 1e-14, maxit = 2000))$value
  comp <- optim(rep(0, k - 1), function(p) -(nR * ell(sz(p), sR) + nF * ell(sz(p), sF)),
                method = "BFGS", control = list(reltol = 1e-14, maxit = 2000))
  c(ncp = 2 * (nR * f1(sR) + nF * f1(sF) + comp$value), df = k - 1)
}

## Orientation check: the focal group's expected item proportions at mu = 0.5 must equal the
## generator's exact values (R/14 x1_check(), theta_F ~ N(-mu, 1), validated against 10^6
## simulees; x1_endorsement.csv)
x1 <- read.csv(file.path(out, "x1_endorsement.csv"), stringsAsFactors = FALSE)
for (it in c("Rasch", "2PL")) {
  aa <- if (it == "2PL") a2p else rep(1, k)
  ex <- x1[x1$items == it & x1$group == "F" & x1$mu == 0.5 & x1$dif == 0, ]
  dev <- max(abs(focal_summ(1:k, aa, b0, 0.5)$m - ex$exact[match(paste0("i", 1:k), ex$item)]))
  if (!(dev < 1e-4)) stop(sprintf("orientation check failed (%s): max deviation %.2e", it, dev))
  cat(sprintf("orientation check (%s, mu = 0.5): max |focal proportion - X1 exact| = %.1e\n", it, dev))
}

rows <- list()
add <- function(...) rows[[length(rows) + 1]] <<- data.frame(...)

## ---- E1: Rasch, mu = 0, one-way DIF 0.8 on i1, i5, i10; unequal and balanced-equivalent sizes
bF <- b0; bF[dif_items] <- b0[dif_items] - 0.8
clean <- setdiff(1:k, dif_items); ones <- rep(1, k)
neq <- function(s) 2 / (1 / s[1] + 1 / s[2])
for (s in c(sizes, list(c(83.33, 83.33), c(160, 160)))) for (j in dif_items) {
  S <- sort(c(clean, j)); o <- cml_item(S, which(S == j), ones, b0, bF, 0, s[1], s[2])
  add(hypothesis = "E1", items = "Rasch", mu = 0, dif = 0.8, n_R = s[1], n_F = s[2], n_eq = round(neq(s), 1),
      item = paste0("i", j), slope = 1, quantity = "power, CML LRT with clean anchor",
      delta = o[["delta"]], ncp = o[["ncp"]], value = power_chi1(o[["ncp"]]))
  add(hypothesis = "E1", items = "Rasch", mu = 0, dif = 0.8, n_R = s[1], n_F = s[2], n_eq = round(neq(s), 1),
      item = paste0("i", j), slope = 1, quantity = "power, theta known",
      delta = 0.8, ncp = NA, value = power_z2(z_known_theta(b0[j], bF[j], s[1], s[2])))
}

## ---- E2: 2PL, no DIF, mu = 0 or 0.5; each item tested against all other items (Rasch CML LRT)
for (mu in c(0, 0.5)) for (s in sizes) for (j in 1:k) {
  o <- cml_item(1:k, j, a2p, b0, b0, mu, s[1], s[2])
  add(hypothesis = "E2", items = "2PL", mu = mu, dif = 0, n_R = s[1], n_F = s[2], n_eq = round(neq(s), 1),
      item = paste0("i", j), slope = a2p[j], quantity = "Type I, CML LRT, all other items as anchor",
      delta = o[["delta"]], ncp = o[["ncp"]], value = power_chi1(o[["ncp"]]))
}

## ---- E3: Rasch tree's global test, no DIF; 2PL (mu 0, 0.5) and Rasch (check: .05)
for (it in c("2PL", "Rasch")) for (mu in c(0, 0.5)) for (s in sizes) {
  a <- if (it == "2PL") a2p else ones
  g <- cml_global(a, b0, b0, mu, s[1], s[2])
  add(hypothesis = "E3", items = it, mu = mu, dif = 0, n_R = s[1], n_F = s[2], n_eq = round(neq(s), 1),
      item = "global (df 9)", slope = NA, quantity = "rejection rate of the global CML LR test",
      delta = NA, ncp = g[["ncp"]], value = power_chi(g[["ncp"]], g[["df"]]))
}

pred <- do.call(rbind, rows)
pred$delta <- round(pred$delta, 4); pred$ncp <- round(pred$ncp, 4); pred$value <- round(pred$value, 4)
write.csv(pred, file.path(out, "predictions_corrected.csv"), row.names = FALSE)
reg <- read.csv(file.path(out, "predictions.csv"), stringsAsFactors = FALSE)      # registered, unchanged
chg <- abs(pred$value - reg$value) > 1e-9 | abs(pred$delta - reg$delta) > 1e-9
chg[is.na(chg)] <- FALSE
sink(file.path(out, "predictions_corrected_log.txt"))
cat("Exact predictions for P1 E1-E3, CORRECTED (focal group at N(-mu, 1)) (", format(Sys.time(), tz = "UTC"), "UTC )\n")
cat("Rows that differ from the registered predictions.csv:", sum(chg), "of", nrow(pred), "\n")
print(table(paste(pred$hypothesis, "mu", pred$mu)[chg]))
cat("\n")
e1 <- aggregate(value ~ quantity + n_R + n_F + n_eq, pred[pred$hypothesis == "E1", ], mean)
cat("E1: mean power over i1, i5, i10\n"); print(e1, row.names = FALSE)
e2 <- pred[pred$hypothesis == "E2", ]; e2$slope_group <- slope_group[as.integer(sub("i", "", e2$item))]
cat("\nE2: Type I by slope group (mean over items) and the artificial DIF (delta, + = easier for focal)\n")
print(aggregate(cbind(value, delta) ~ mu + n_R + n_F + slope_group, e2, mean), row.names = FALSE)
cat("\nE2: per item at mu = 0.5\n"); print(e2[e2$mu == 0.5, c("n_R", "n_F", "item", "slope", "delta", "value")], row.names = FALSE)
cat("\nE3\n"); print(pred[pred$hypothesis == "E3", c("items", "mu", "n_R", "n_F", "ncp", "value")], row.names = FALSE)
cat("\n"); print(sessionInfo())
sink()
