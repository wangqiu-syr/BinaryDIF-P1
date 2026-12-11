## =============================================================================
## extension_methods.R
## P1 Part I, the registered simulation (papers/p1/protocol/p1_simulation_ADEMP.md, OSF
## https://osf.io/35nvh/). Generator, conditions and methods 1-13 for R/14_extension_run.R.
##
## Source after R/functions.R, R/power/pilot_methods.R and R/power/study_methods.R: methods 1-10
## call P0's own helpers (rasch_cml, robust_anchor_d, mimic_fit_fast, mimic_2011's model) and repeat
## P0's loops line for line, adding the DIF estimate and its SE. X3 checks that the statistics and
## p-values are P0's.
##
## Every method returns, per item: stat (signed: + = easier for the focal group), p (two-sided),
## est (the DIF estimate) and se. est is on the logit difficulty scale, b_R - b_F (+ = easier for
## the focal group), except for the two MIMIC methods (scale "mimic_latent": the direct effect of
## group on the item's latent response, delta parameterization, factor variance 1).
## =============================================================================

B_REF <- c(-1, -1, -1, 0, 0, 0, 0, 1, 1, 1)
DIF_ITEMS <- c(1L, 5L, 10L)
## 2PL slopes (protocol section 2): 1.0 on i1, i5, i10 (the DIF items) and i7; 0.7 on i2, i4, i8;
## 1.4 on i3, i6, i9
A_2PL <- c(1.0, 0.7, 1.4, 0.7, 1.0, 1.4, 1.0, 0.7, 1.4, 1.0)
SEED_A <- 20261122L          # Block A (P0's 40 conditions, new seeds)
SEED_B <- 20261121L          # Block B (20 new conditions)
SEED_P0 <- 20261119L         # P0's seeds: only for the code check X3

res4 <- function(stat, p, est, se) list(stat = stat, p = p, est = est, se = se)
na4 <- function(C = 10) res4(rep(NA_real_, C), rep(NA_real_, C), rep(NA_real_, C), rep(NA_real_, C))
fin <- function(v) ifelse(is.finite(v), v, NA_real_)

## ---- Data generation ----------------------------------------------------------------------------
## 2PL responses, P = plogis(a_j (theta - b_j)): the same draws, in the same order, as P0's
## respon_1pl() (one runif(k * n) filled column by column). With a = 1 the probabilities are
## bit-identical to respon_1pl()'s (multiplying by 1 is exact), so Rasch data equal P0's.
respon_2pl <- function(b, a, theta) {
  b <- as.vector(b); n <- length(theta); k <- length(b)
  p <- plogis(sweep(outer(theta, b, "-"), 2, a, "*"))
  matrix(as.integer(runif(k * n) < p), nrow = n, ncol = k)
}

## Effective balanced group size for E1
n_eq <- function(n_R, n_F) 2 / (1 / n_R + 1 / n_F)

## ---- Conditions ---------------------------------------------------------------------------------
## Block A: P0's 40 cells, numbered exactly as in R/08_power_study.R (study_cells()).
## Block B: 20 new cells, numbered 41-60 (the protocol gives the seed formula but not the cell
## numbers; 41-60 keeps every Block B seed apart from Block A's and P0's).
ext_cells <- function() {
  g <- expand.grid(dif = c(0.5, 0.8), impact = c(0, 0.5), direction = c("one-way", "mixed"),
                   n = c(50L, 100L, 150L, 250L), stringsAsFactors = FALSE)
  z <- expand.grid(dif = 0, impact = c(0, 0.5), direction = "none", n = c(50L, 100L, 150L, 250L),
                   stringsAsFactors = FALSE)
  A <- rbind(g, z)[, c("n", "direction", "impact", "dif")]
  A <- data.frame(block = "A", cell = seq_len(nrow(A)), n_R = A$n, n_F = A$n, items = "Rasch",
                  direction = A$direction, impact = A$impact, dif = A$dif, seed_base = SEED_A,
                  stringsAsFactors = FALSE)
  B <- expand.grid(dif = c(0, 0.8), impact = c(0, 0.5), items = c("Rasch", "2PL"),
                   size = c("150+150", "250+50", "400+100"), stringsAsFactors = FALSE)
  B <- B[!(B$items == "Rasch" & B$size == "150+150"), ]
  nn <- do.call(rbind, lapply(strsplit(B$size, "+", fixed = TRUE), as.integer))
  B <- data.frame(block = "B", cell = 40L + seq_len(nrow(B)), n_R = nn[, 1], n_F = nn[, 2],
                  items = B$items, direction = ifelse(B$dif > 0, "one-way", "none"),
                  impact = B$impact, dif = B$dif, seed_base = SEED_B, stringsAsFactors = FALSE)
  out <- rbind(A, B); rownames(out) <- NULL
  out
}
true_shift <- function(cell) {             # + = easier for the focal group, per item
  s <- numeric(length(B_REF))
  if (cell$direction == "one-way") s[DIF_ITEMS] <- cell$dif
  if (cell$direction == "mixed") s[DIF_ITEMS] <- cell$dif * c(1, -1, 1)
  s
}
item_slopes <- function(cell) if (cell$items == "2PL") A_2PL else rep(1, length(B_REF))
## Same order of draws as P0's simulate_cell(): reference thetas, reference responses, focal
## thetas, focal responses.
simulate_ext <- function(cell) {
  a <- item_slopes(cell)
  th_r <- rnorm(cell$n_R); ref <- respon_2pl(B_REF, a, th_r)
  th_f <- rnorm(cell$n_F, -cell$impact); foc <- respon_2pl(B_REF - true_shift(cell), a, th_f)
  dat <- data.frame(c(rep(0L, cell$n_R), rep(1L, cell$n_F)), rbind(ref, foc))
  names(dat) <- c("x", ITEMS)
  list(dat = dat, theta = c(th_r, th_f), a = a)
}
## Checksum of one data set, independent of R version (X2): the group vector and the responses as
## little-endian 4-byte integers, MD5 by tools::md5sum().
data_md5 <- function(dat) {
  f <- tempfile(); on.exit(unlink(f))
  con <- file(f, "wb"); writeBin(as.integer(unlist(dat, use.names = FALSE)), con, size = 4, endian = "little"); close(con)
  unname(tools::md5sum(f))
}

## ---- Method 1: theta known ----------------------------------------------------------------------
## As P0's oracle_theta() (glm of the item on group, theta as offset). `offs` is the offset per
## person and item: theta for P0's oracle; a_j * theta (true slope known) for the 2PL variant.
oracle_est <- function(resp, x, offs) {
  m <- vapply(seq_len(ncol(resp)), function(j) {
    f <- glm(resp[, j] ~ x, family = binomial, offset = offs[, j])
    cf <- coef(summary(f))["x", ]
    c(cf[["z value"]], cf[["Estimate"]], cf[["Std. Error"]]) }, numeric(3))
  res4(m[1, ], 2 * pnorm(-abs(m[1, ])), m[2, ], m[3, ])
}

## ---- Methods 2, 6, 7: CML likelihood-ratio tests ------------------------------------------------
## P0's cml_lr_signed() plus the estimate b_jR - b_jF and its SE from the augmented fit.
cml_lr_est <- function(resp, x, use, j) {
  keep <- sort(union(use, j))
  ll0 <- as.numeric(logLik(rasch_cml(resp[, keep, drop = FALSE])))
  r2 <- cbind(resp[, setdiff(keep, j), drop = FALSE],
              jR = ifelse(x == 0, resp[, j], NA), jF = ifelse(x == 1, resp[, j], NA))
  m1 <- rasch_cml(r2)
  ip <- psychotools::itempar(m1)
  lr <- max(0, 2 * (as.numeric(logLik(m1)) - ll0))
  d <- ip[["jR"]] - ip[["jF"]]
  V <- vcov(ip)
  se <- sqrt(V["jR", "jR"] + V["jF", "jF"] - 2 * V["jR", "jF"])
  c(sign(d) * sqrt(lr), d, se)
}
cml_test_est <- function(resp, x, anchor_of) {
  m <- vapply(seq_len(ncol(resp)), function(j)
    tryCatch(cml_lr_est(resp, x, anchor_of(j), j), error = function(e) rep(NA_real_, 3)), numeric(3))
  res4(m[1, ], 2 * pnorm(-abs(m[1, ])), m[2, ], m[3, ])
}
cml_purified_est <- function(resp, x, alpha = .05, nr_iter = 10) {
  all <- seq_len(ncol(resp)); r <- cml_test_est(resp, x, function(j) setdiff(all, j)); seen <- list(); it <- 0
  repeat {
    fl <- which(r$p < alpha)
    if (!length(fl) || it >= nr_iter || any(vapply(seen, identical, TRUE, fl))) break
    seen[[length(seen) + 1]] <- fl; it <- it + 1
    anc <- setdiff(all, fl); if (length(anc) < 2) break
    r <- cml_test_est(resp, x, function(j) setdiff(anc, j))
  }
  r
}
cml_robust_est <- function(resp, x, k = 5) {
  d <- tryCatch(robust_anchor_d(resp, x), error = function(e) NULL)
  all <- seq_len(ncol(resp))
  if (is.null(d) || anyNA(d) || any(!is.finite(d)))
    return(c(cml_test_est(resp, x, function(j) setdiff(all, j)), fallback = TRUE))
  dist <- abs(d - median(d))
  anchor_of <- function(j) { o <- setdiff(order(dist), j); sort(o[seq_len(k)]) }
  c(cml_test_est(resp, x, anchor_of), fallback = FALSE)
}

## ---- Method 5: Mantel-Haenszel, purified, no continuity correction ------------------------------
## P0's mh_one() plus the MH log odds ratio (sign flipped: + = focal favoured) and its
## Robins-Breslow-Greenland SE.
mh_one_est <- function(yj, x, score, correct = TRUE) {
  A <- E <- V <- num <- den <- 0; sPR <- sPSQR <- sQS <- 0
  for (s in unique(score)) {
    k <- score == s; Tk <- sum(k); if (Tk < 2) next
    nR <- sum(k & x == 0); nF <- Tk - nR; m1 <- sum(yj[k]); m0 <- Tk - m1
    if (nR == 0 || nF == 0 || m1 == 0 || m0 == 0) next
    a <- sum(yj[k & x == 0]); b <- nR - a; cc <- sum(yj[k & x == 1]); d <- nF - cc
    A <- A + a; E <- E + nR * m1 / Tk; V <- V + as.numeric(nR) * nF * m1 * m0 / (Tk^2 * (Tk - 1))
    Rk <- a * d / Tk; Sk <- b * cc / Tk; Pk <- (a + d) / Tk; Qk <- (b + cc) / Tk
    num <- num + Rk; den <- den + Sk
    sPR <- sPR + Pk * Rk; sPSQR <- sPSQR + Pk * Sk + Qk * Rk; sQS <- sQS + Qk * Sk
  }
  if (V == 0) return(rep(NA_real_, 3))
  chi <- (max(abs(A - E) - if (correct) .5 else 0, 0))^2 / V
  z <- -sign(log(num / den)) * sqrt(chi)
  se <- sqrt(sPR / (2 * num^2) + sPSQR / (2 * num * den) + sQS / (2 * den^2))
  c(z, fin(-log(num / den)), fin(se))
}
mh_test_est <- function(resp, x, anchor_of = function(j) setdiff(seq_len(ncol(resp)), j), correct = TRUE) {
  m <- vapply(seq_len(ncol(resp)), function(j)
    mh_one_est(resp[, j], x, rowSums(resp[, c(anchor_of(j), j), drop = FALSE]), correct), numeric(3))
  res4(m[1, ], 2 * pnorm(-abs(m[1, ])), m[2, ], m[3, ])
}
mh_purified_est <- function(resp, x, alpha = .05, nr_iter = 10, correct = TRUE) {
  C <- ncol(resp); r <- mh_test_est(resp, x, correct = correct); seen <- list(); it <- 0
  repeat {
    fl <- which(r$p < alpha)
    if (!length(fl) || it >= nr_iter || any(vapply(seen, identical, TRUE, fl))) break
    seen[[length(seen) + 1]] <- fl; it <- it + 1
    anc <- setdiff(seq_len(C), fl)
    r <- mh_test_est(resp, x, function(j) setdiff(anc, j), correct)
  }
  r
}

## ---- Methods 3, 4: MIMIC ------------------------------------------------------------------------
## Speed-up (2026-11-22): every MIMIC model of one data set has the same observed variables (the
## ten ordered items and the exogenous x), so lavaan's sample statistics (thresholds and
## polychorics, about 80% of a fit's time) are computed once per data set and reused through
## slotSampleStats/slotData. Estimates, SEs and z are bit-identical (tests/test_extension.R; X3).
## `cache` is an environment made once per replication (new_mimic_cache()).
new_mimic_cache <- function() new.env(parent = emptyenv())
mimic_fit_cached <- function(model, dat, items, cache = NULL) {
  if (is.null(cache)) return(mimic_fit_fast(model, dat, items))
  if (!is.null(cache$ss))
    return(lavaan::sem(model, data = dat, ordered = items, estimator = "WLSMV", parameterization = "delta",
                       std.lv = TRUE, test = "none", slotSampleStats = cache$ss, slotData = cache$dd))
  f <- mimic_fit_fast(model, dat, items)
  cache$ss <- f@SampleStats; cache$dd <- f@Data
  f
}
mimic_zes <- function(fit, which) {
  pe <- lavaan::parameterEstimates(fit); pe <- pe[pe$op == "~" & pe$rhs == "x", ]
  i <- match(which, pe$lhs)
  rbind(pe$z[i], pe$est[i], pe$se[i])
}
mimic_2011_est <- function(dat, items, cache = NULL) {
  m <- paste(paste("f1 =~", paste(items, collapse = " + ")), paste(paste0(items, " ~ x"), collapse = "\n"), sep = "\n")
  f <- tryCatch(suppressWarnings(mimic_fit_cached(m, dat, items, cache)), error = function(e) NULL)
  if (is.null(f)) return(na4(length(items)))
  z <- mimic_zes(f, items)
  res4(z[1, ], 2 * pnorm(-abs(z[1, ])), z[2, ], z[3, ])
}
## P0's mimic_msp() loop, unchanged, carrying the estimates and SEs along with z
mimic_msp_est <- function(dat, items, alpha = .05, max_iter = 4, cache = NULL) {
  C <- length(items); meas <- paste("f1 =~", paste(items, collapse = " + "))
  fit_z <- function(free, which) {
    m <- paste(meas, "f1 ~ x", paste(paste0(items[free], " ~ x"), collapse = "\n"), sep = "\n")
    f <- tryCatch(suppressWarnings(mimic_fit_cached(m, dat, items, cache)), error = function(e) NULL)
    if (is.null(f)) matrix(NA_real_, 3, length(which)) else mimic_zes(f, items[which])
  }
  flagged <- integer(0); seen <- list(); it <- 0; zz <- matrix(NA_real_, 3, C)
  repeat {
    it <- it + 1; zz <- matrix(NA_real_, 3, C)
    for (j in setdiff(seq_len(C), flagged)) zz[, j] <- fit_z(sort(c(flagged, j)), j)
    if (length(flagged)) zz[, flagged] <- fit_z(flagged, flagged)
    z <- zz[1, ]
    new <- which(2 * pnorm(-abs(z)) < alpha)
    if (identical(new, flagged) || it >= max_iter || length(new) >= C - 1 ||
        any(vapply(seen, identical, TRUE, new))) break
    seen[[length(seen) + 1]] <- new; flagged <- new
  }
  c(res4(zz[1, ], 2 * pnorm(-abs(zz[1, ])), zz[2, ], zz[3, ]), passes = it)
}

## ---- Methods 8, 9: Rasch tree (gate) and anchortest ---------------------------------------------
## P0's tree_variants() plus anchortest's final Wald estimates and SEs. P0 stored anchortest's
## tstat as the statistic; est is put on the protocol's sign (+ = easier for the focal group) by
## ANCHORTEST_SIGN, fixed by the sign check in tests/test_extension.R.
ANCHORTEST_SIGN <- 1
tree_variants_est <- function(resp, x, items, tie_seed) {
  if (!"package:psychotree" %in% search()) suppressPackageStartupMessages(library(psychotree))
  C <- ncol(resp); dd <- data.frame(x = factor(x)); dd$resp <- resp
  root_p <- tryCatch({
    tr <- psychotree::raschtree(resp ~ x, data = dd)
    partykit::info_node(partykit::node_party(tr))$test["p.value", 1]
  }, error = function(e) NA_real_)
  set.seed(tie_seed)
  at <- tryCatch(suppressWarnings(psychotools::anchortest(resp ~ x, data = dd, class = "forward",
                                                          select = "MTT")), error = function(e) NULL)
  out <- na4(C)
  if (!is.null(at)) {
    tt <- at$final_tests$test
    tested <- as.integer(sub("^.*?(\\d+)$", "\\1", names(tt$tstat)))
    out$stat[tested] <- tt$tstat; out$p[tested] <- tt$pvalues
    out$est[tested] <- ANCHORTEST_SIGN * tt$coefficients; out$se[tested] <- tt$sigma
  }
  list(tree_root_p = root_p, anchortest = out)
}

## ---- Method 10: bundle test ---------------------------------------------------------------------
## P0's bundle_test() plus the SE of the common shift, 1 / sqrt(1'V^-1 1).
bundle_est <- function(resp, x, D) {
  A <- setdiff(seq_len(ncol(resp)), D)
  vi <- do.call(cbind, lapply(D, function(j) cbind(ifelse(x == 0, resp[, j], NA), ifelse(x == 1, resp[, j], NA))))
  colnames(vi) <- as.vector(rbind(paste0("R", D), paste0("F", D)))
  r2 <- cbind(resp[, A, drop = FALSE], vi)
  ip <- psychotools::itempar(psychotools::raschmodel(r2)); V <- vcov(ip)
  C <- matrix(0, length(D), length(ip), dimnames = list(NULL, names(ip)))
  for (i in seq_along(D)) { C[i, paste0("R", D[i])] <- 1; C[i, paste0("F", D[i])] <- -1 }
  dl <- drop(C %*% ip); Vd <- C %*% V %*% t(C); w <- solve(Vd, rep(1, length(D)))
  z <- sum(w * dl) / sqrt(sum(w))
  res4(z, 2 * pnorm(-abs(z)), sum(w * dl) / sum(w), 1 / sqrt(sum(w)))
}

## ---- Method 12: logistic-regression DIF (Swaminathan & Rogers, 1990), purified -----------------
## The item regressed on the standardized matching score (sum of the anchor items other than the
## item itself; at the start, the rest score) and group. Uniform DIF: the 1-df likelihood-ratio
## test of the group term, signed by its coefficient; est = the group coefficient (logit), se its
## Wald SE. Purification as for the CML LRT: re-test every item against the unflagged items until
## the flagged set repeats (at most 10 passes). Returns the final anchor too (for method 13).
match_score <- function(resp, anc, j) {
  s <- rowSums(resp[, setdiff(anc, j), drop = FALSE])
  (s - mean(s)) / sd(s)
}
lr_one <- function(yj, x, s) {
  f1 <- suppressWarnings(glm(yj ~ s + x, family = binomial))
  f0 <- suppressWarnings(glm(yj ~ s, family = binomial))
  lr <- max(0, f0$deviance - f1$deviance); cf <- coef(summary(f1))["x", ]
  c(sign(cf[["Estimate"]]) * sqrt(lr), cf[["Estimate"]], cf[["Std. Error"]])
}
lr_test_est <- function(resp, x, anc) {
  m <- vapply(seq_len(ncol(resp)), function(j)
    tryCatch(lr_one(resp[, j], x, match_score(resp, anc, j)), error = function(e) rep(NA_real_, 3)), numeric(3))
  res4(m[1, ], 2 * pnorm(-abs(m[1, ])), m[2, ], m[3, ])
}
lr_purified_est <- function(resp, x, alpha = .05, nr_iter = 10) {
  all <- seq_len(ncol(resp)); anc <- all; r <- lr_test_est(resp, x, anc); seen <- list(); it <- 0
  repeat {
    fl <- which(r$p < alpha)
    if (!length(fl) || it >= nr_iter || any(vapply(seen, identical, TRUE, fl))) break
    seen[[length(seen) + 1]] <- fl; it <- it + 1
    a2 <- setdiff(all, fl); if (length(a2) < 2) break
    anc <- a2; r <- lr_test_est(resp, x, anc)
  }
  c(r, list(anchor = anc, passes = it))
}

## ---- Method 13: BROCA-DIF (probit BROCA of Wang, Diemer & Maier, 2013; exploratory) -------------
## P(y = 1) = Phi(b0 + b1 s + b2 g); priors N(0, 1e4); Albert-Chib Gibbs sampler with data
## augmentation. Returns post-burn-in draws, iterations x parameters x chains.
probit_gibbs <- function(y, X, n_iter = 2500, burn = 500, inits, prior_var = 1e4) {
  V <- solve(crossprod(X) + diag(1 / prior_var, ncol(X)))
  L <- t(chol(V)); VXt <- V %*% t(X); sgn <- 2 * y - 1; n <- length(y); p <- ncol(X)
  draws <- array(NA_real_, c(n_iter - burn, p, length(inits)))
  for (ch in seq_along(inits)) {
    beta <- inits[[ch]]
    for (it in seq_len(n_iter)) {
      mu <- drop(X %*% beta)
      ## truncated normal by inversion: L > 0 if y = 1, L < 0 if y = 0
      e <- -sgn * qnorm(log(runif(n)) + pnorm(sgn * mu, log.p = TRUE), log.p = TRUE)
      beta <- drop(VXt %*% (mu + e)) + drop(L %*% rnorm(p))
      if (it > burn) draws[it - burn, , ch] <- beta
    }
  }
  draws
}
## Potential scale reduction factor (Gelman & Rubin, 1992), no degrees-of-freedom correction
rhat <- function(m) {
  n <- nrow(m); W <- mean(apply(m, 2, var)); B <- n * var(colMeans(m))
  sqrt(((n - 1) / n * W + B / n) / W)
}
## AUC by Mann-Whitney (mid-ranks)
auc_mw <- function(score, y) {
  n1 <- sum(y == 1); n0 <- sum(y == 0); if (!n1 || !n0) return(NA_real_)
  (sum(rank(score)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
BROCA_INITS <- list(c(0, 0, 0), c(1, 2, -1))   # chain 1 at 0, chain 2 overdispersed
broca_one <- function(yj, x, s, n_iter = 2500, burn = 500) {
  X <- cbind(1, s, x)
  dr <- probit_gibbs(yj, X, n_iter, burn, BROCA_INITS)
  b2 <- c(dr[, 3, ]); b1 <- c(dr[, 2, ])
  q <- quantile(b2, c(.025, .975), names = FALSE)
  ## ROC part (descriptive): within a group the linear predictor orders persons by s (b1 > 0) or
  ## by -s (b1 < 0), so each draw's AUC is AUC(s) or 1 - AUC(s)
  aR <- auc_mw(s[x == 0], yj[x == 0]); aF <- auc_mw(s[x == 1], yj[x == 1]); pos <- mean(b1 > 0)
  c(stat = mean(b2) / sd(b2), p = 2 * min(mean(b2 > 0), mean(b2 < 0)),
    est = 1.702 * mean(b2), se = 1.702 * sd(b2), lo = q[1], hi = q[2], rhat = rhat(dr[, 3, ]),
    auc_R = pos * aR + (1 - pos) * (1 - aR), auc_F = pos * aF + (1 - pos) * (1 - aF),
    auc_diff = (2 * pos - 1) * (aF - aR))
}
## Matching and purification exactly as method 12: each item uses method 12's final anchor.
broca_est <- function(resp, x, anc, n_iter = 2500, burn = 500) {
  nm <- c("stat", "p", "est", "se", "lo", "hi", "rhat", "auc_R", "auc_F", "auc_diff")
  m <- vapply(seq_len(ncol(resp)), function(j)
    tryCatch(broca_one(resp[, j], x, match_score(resp, anc, j), n_iter, burn),
             error = function(e) setNames(rep(NA_real_, length(nm)), nm)), numeric(length(nm)))
  m <- t(m); colnames(m) <- nm
  fail <- is.na(m[, "rhat"]) | m[, "rhat"] > 1.05          # protocol: R-hat > 1.05 is a fit failure
  list(res = res4(m[, "stat"], m[, "p"], m[, "est"], m[, "se"]), diag = data.frame(m, fail = fail))
}

## ---- Method 11: 2PL multiple-group IRT likelihood-ratio test, purified anchor (mirt; laptop) -----
## Reference group N(0, 1); focal mean and variance free. Anchor items: slope and intercept equal
## across groups. Studied item j: slope equal; the 1-df test frees its intercept. Items flagged in
## an earlier pass (other than j) are free in both groups. est = (d_F - d_R) / a_j = b_R - b_F;
## se from the LR (|est| / sqrt(LR)). NOT RUN IN THE CLOUD: mirt is not installable there.
## Speed (2026-11-23, deviation logged): the compact model m0 depends only on the item set eq_d0
## (eq_a is the same set), so it is the same model for every studied item in the anchor. With a
## `cache` environment, each distinct m0 is fitted once per data set and reused. The fit is
## deterministic (check11), so results are identical to refitting; a failed fit is not cached.
irt2pl_lr_one <- function(dat, grp, anc, j, cache = NULL) {
  ids <- seq_len(ncol(dat))
  eq_d0 <- sort(union(setdiff(anc, j), j)); eq_d1 <- sort(setdiff(anc, j)); eq_a <- sort(union(setdiff(anc, j), j))
  syn <- function(eq_d) mirt::mirt.model(paste0(
    "F = 1-", ncol(dat), "\n",
    "CONSTRAINB = (", paste(eq_a, collapse = ","), ", a1)",
    if (length(eq_d)) paste0(", (", paste(eq_d, collapse = ","), ", d)") else ""))
  fit <- function(eq_d) mirt::multipleGroup(dat, syn(eq_d), group = grp, itemtype = "2PL",
                                            invariance = c("free_means", "free_var"), verbose = FALSE)
  key <- paste(eq_d0, collapse = ",")
  m0 <- if (!is.null(cache) && exists(key, envir = cache, inherits = FALSE)) get(key, envir = cache) else fit(eq_d0)
  if (!is.null(cache)) assign(key, m0, envir = cache)
  m1 <- fit(eq_d1)
  lr <- max(0, 2 * (mirt::extract.mirt(m1, "logLik") - mirt::extract.mirt(m0, "logLik")))
  cR <- mirt::coef(m1, simplify = TRUE)[["R"]]$items; cF <- mirt::coef(m1, simplify = TRUE)[["F"]]$items
  est <- (cF[j, "d"] - cR[j, "d"]) / cR[j, "a1"]
  c(sign(est) * sqrt(lr), est, if (lr > 0) abs(est) / sqrt(lr) else NA_real_)
}
irt2pl_purified_est <- function(resp, x, alpha = .05, nr_iter = 10) {
  dat <- as.data.frame(resp); names(dat) <- ITEMS
  grp <- factor(ifelse(x == 0, "R", "F"), levels = c("R", "F"))
  cache <- new.env()                                   # compact fits, shared across items and passes
  run <- function(anc) {
    m <- vapply(seq_len(ncol(resp)), function(j)
      tryCatch(irt2pl_lr_one(dat, grp, anc, j, cache), error = function(e) rep(NA_real_, 3)), numeric(3))
    res4(m[1, ], 2 * pnorm(-abs(m[1, ])), m[2, ], m[3, ])
  }
  all <- seq_len(ncol(resp)); r <- run(all); seen <- list(); it <- 0
  repeat {
    fl <- which(r$p < alpha)
    if (!length(fl) || it >= nr_iter || any(vapply(seen, identical, TRUE, fl))) break
    seen[[length(seen) + 1]] <- fl; it <- it + 1
    anc <- setdiff(all, fl); if (length(anc) < 2) break
    r <- run(anc)
  }
  c(r, passes = it)
}

## ---- MCSE (P0's ratio estimator, papers/p0/R/p0_tables.R) ----------------------------------------
## f = number flagged, t = number tested, one entry per replication. Rate = sum(f) / sum(t);
## MCSE = sqrt(var(f - R t) / reps) / mean(t).
rate_mcse <- function(f, t) {
  R <- sum(f) / sum(t)
  c(rate = R, mcse = sqrt(var(f - R * t) / length(f)) / mean(t), reps = length(f))
}
