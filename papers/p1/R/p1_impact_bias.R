## =============================================================================
## P1 §2.4, aim 4: why logistic regression (method 12), BROCA-DIF (13) and the MIMIC without the
## factor-on-group path (method 3) bias every item under impact. Not registered; added 2026-11-24,
## after the run. Population (pseudo-true) values, compared with the simulation's bias and coverage.
##
## Population: the 2^10 response patterns of each group, theta_R ~ N(0, 1), theta_F ~ N(-mu, 1),
## Rasch items b = B_REF, one-way DIF delta on i1, i5, i10 (focal b = b - delta), on the quadrature
## grid of R/power/exact_power.R (as mh_population() in R/15). Each pattern is a weighted record
## (weight n_g * P(pattern | g)); a weighted ML fit to these records is the pseudo-true value, the
## limit of the estimator as n grows with n_R : n_F fixed.
##  - LR / BROCA: glm of y_j on the matching score and x (logit; probit x 1.702 for BROCA, whose
##    flat N(0, 1e4) priors make the posterior mean the ML value in large samples). The matching
##    score is standardized in the code; an affine change of s leaves the x coefficient unchanged,
##    so the raw score is used. Three matching scores: the rest score (all nine other items, the
##    first purification pass), the clean anchor (the other clean items: purification done
##    perfectly), and the total score including item j (shown for contrast).
##  - MIMIC without f ~ x: all ten direct effects free and f uncorrelated with x, so the model's
##    implied probit regression of y_j on x is beta_j alone and is unrestricted. With conditional.x
##    (lavaan's default with a covariate) WLSMV fits these regressions first, so the pseudo-true
##    beta_j is qnorm(p_jF) - qnorm(p_jR): the probit difference of the two groups' endorsement
##    rates, with nothing matched. Checked against a lavaan fit to a large simulated data set.
## Output: papers/p1/results/impact_bias_population.csv, impact_bias_vs_sim.csv,
##         impact_bias_sessionInfo.txt. Run from the repo root: Rscript papers/p1/R/p1_impact_bias.R
## =============================================================================
set.seed(20261124)
OUT <- file.path("papers", "p1", "results")
ep <- new.env(); sys.source(file.path("R", "power", "exact_power.R"), envir = ep)   # GRID_Z, GRID_W, patterns()
B_REF <- c(-1, -1, -1, 0, 0, 0, 0, 1, 1, 1); DIF_ITEMS <- c(1L, 5L, 10L); K <- 10
Y <- ep$patterns(K); colnames(Y) <- paste0("i", 1:K)

pp <- function(b, mu) {                                    # pattern probabilities, Rasch, theta ~ N(mu, 1)
  th <- mu + ep$GRID_Z; eta <- -outer(b, th, "-")
  L <- Y %*% plogis(eta, log.p = TRUE) + (1 - Y) %*% plogis(eta, log.p = TRUE, lower.tail = FALSE)
  L <- L + matrix(log(ep$GRID_W), nrow(Y), length(th), byrow = TRUE)
  m <- apply(L, 1, max); as.vector(exp(m + log(rowSums(exp(L - m)))))
}
## posterior mean of theta given a score on a set of Rasch items (regression toward the group mean)
post_mean <- function(b, mu, items, sc) {
  th <- mu + ep$GRID_Z; eta <- -outer(b[items], th, "-")
  Yi <- Y[, items, drop = FALSE]
  L <- exp(Yi %*% plogis(eta, log.p = TRUE) + (1 - Yi) %*% plogis(eta, log.p = TRUE, lower.tail = FALSE))
  L <- sweep(L, 2, ep$GRID_W, "*"); s <- rowSums(Yi)
  num <- rowsum(L %*% th, s) / 2^(K - length(items)); den <- rowsum(rowSums(L), s) / 2^(K - length(items))
  setNames(as.vector(num / den), rownames(num))[as.character(sc)]
}

cells <- expand.grid(mu = c(0, 0.5), delta = c(0, 0.8), size = c("150+150", "250+50", "400+100"),
                     stringsAsFactors = FALSE)
rows <- list()
for (k in seq_len(nrow(cells))) {
  mu <- cells$mu[k]; dl <- cells$delta[k]; nn <- as.integer(strsplit(cells$size[k], "+", fixed = TRUE)[[1]])
  bF <- B_REF; bF[DIF_ITEMS] <- bF[DIF_ITEMS] - dl
  pR <- pp(B_REF, 0); pF <- pp(bF, -mu)
  d <- data.frame(rbind(Y, Y)); x <- rep(0:1, each = nrow(Y)); w <- c(nn[1] * pR, nn[2] * pF)
  clean <- if (dl > 0) setdiff(1:K, DIF_ITEMS) else 1:K
  for (j in 1:K) {
    yj <- d[[j]]
    sc <- list(rest = setdiff(1:K, j), clean_anchor = setdiff(clean, j), total = 1:K)
    est <- sapply(sc, function(it) {
      s <- rowSums(d[, it, drop = FALSE])
      c(lr = coef(suppressWarnings(glm(yj ~ s + x, family = quasibinomial, weights = w)))[["x"]],
        broca = 1.702 * coef(suppressWarnings(glm(yj ~ s + x, family = quasibinomial(link = "probit"),
                                                  weights = w)))[["x"]])
    })
    p_R <- sum(pR * Y[, j]); p_F <- sum(pF * Y[, j])
    rows[[length(rows) + 1]] <- data.frame(n_R = nn[1], n_F = nn[2], impact = mu, dif = dl,
      item = paste0("i", j), true_shift = if (j %in% DIF_ITEMS) dl else 0,
      lr_rest = est["lr", "rest"], lr_clean_anchor = est["lr", "clean_anchor"], lr_total = est["lr", "total"],
      broca_rest = est["broca", "rest"], broca_clean_anchor = est["broca", "clean_anchor"],
      broca_total = est["broca", "total"], mimic_no_fx = qnorm(p_F) - qnorm(p_R))
  }
}
pop <- do.call(rbind, rows); rownames(pop) <- NULL
num <- vapply(pop, is.double, TRUE) & !names(pop) %in% c("impact", "dif", "true_shift")
pop[num] <- lapply(pop[num], round, 4)
write.csv(pop, file.path(OUT, "impact_bias_population.csv"), row.names = FALSE)

## ---- Regression toward the group mean: E(theta | rest score of i2, group), 150 + 150, mu = 0.5 --
rr <- 0:9; items <- setdiff(1:K, 2)
kel <- data.frame(rest = rr, E_theta_R = post_mean(B_REF, 0, items, rr), E_theta_F = post_mean(B_REF, -0.5, items, rr))
kel$diff_F_minus_R <- kel$E_theta_F - kel$E_theta_R
write.csv(round(kel, 4), file.path(OUT, "impact_bias_posterior_theta.csv"), row.names = FALSE)

## ---- Check the MIMIC value with lavaan on 100,000 per group (mu = 0.5, no DIF) ---------------------
mimic_check <- NA_real_
if (requireNamespace("lavaan", quietly = TRUE)) {
  N <- 1e5; th <- c(rnorm(N), rnorm(N, -0.5))
  yy <- matrix(as.integer(runif(2 * N * K) < plogis(outer(th, B_REF, "-"))), ncol = K)
  dat <- data.frame(x = rep(0:1, each = N), yy); names(dat)[-1] <- paste0("i", 1:K)
  it <- paste0("i", 1:K)
  m <- paste(paste("f1 =~", paste(it, collapse = " + ")), paste(paste0(it, " ~ x"), collapse = "\n"), sep = "\n")
  f <- lavaan::sem(m, data = dat, ordered = it, estimator = "WLSMV", parameterization = "delta",
                   std.lv = TRUE, test = "none")
  pe <- lavaan::parameterEstimates(f); pe <- pe[pe$op == "~" & pe$rhs == "x", ]
  mimic_check <- data.frame(item = pe$lhs, lavaan_est = round(pe$est, 4),
    population = pop$mimic_no_fx[pop$impact == 0.5 & pop$dif == 0 & pop$n_R == 150])
  write.csv(mimic_check, file.path(OUT, "impact_bias_mimic_check.csv"), row.names = FALSE)
}

## ---- Compare with the simulation (clean items, Rasch, mu = 0.5) ------------------------------------
sim <- read.csv(file.path("results", "power_extension", "summary", "aim4_pooled.csv"))
sim <- sim[sim$items == "Rasch" & sim$impact == 0.5 & sim$item_group == "clean" &
           sim$method %in% c("lr_purified", "broca", "mimic2011") & sim$direction %in% c("none", "one-way") &
           sim$dif %in% c(0, 0.8), ]
key <- function(n_R, n_F, dif) paste(n_R, n_F, dif)
cl <- pop[pop$impact == 0.5 & pop$true_shift == 0, ]
cl_m <- aggregate(cbind(lr_rest, lr_clean_anchor, broca_rest, broca_clean_anchor, mimic_no_fx) ~ n_R + n_F + dif, cl, mean)
## Equal groups: the pseudo-true value depends on n_R : n_F only, so 150 + 150 serves 50-250 per group
pick <- function(n_R, n_F, dif) {
  i <- which(key(cl_m$n_R, cl_m$n_F, cl_m$dif) == key(n_R, n_F, dif))
  if (!length(i) && n_R == n_F) i <- which(key(cl_m$n_R, cl_m$n_F, cl_m$dif) == key(150, 150, dif))
  cl_m[i, ]
}
cmp <- do.call(rbind, lapply(seq_len(nrow(sim)), function(r) {
  s <- sim[r, ]; p <- pick(s$n_R, s$n_F, s$dif)
  pt <- switch(s$method, lr_purified = c(p$lr_rest, p$lr_clean_anchor), broca = c(p$broca_rest, p$broca_clean_anchor),
               mimic2011 = c(p$mimic_no_fx, p$mimic_no_fx))
  ## coverage if the estimate is normal around the pseudo-true value with the simulated empirical SE
  cov_pred <- function(b) pnorm(1.96 - abs(b) / s$mean_emp_se) - pnorm(-1.96 - abs(b) / s$mean_emp_se)
  data.frame(cell = s$cell, n_R = s$n_R, n_F = s$n_F, dif = s$dif, method = s$method, sim_bias = s$bias,
             bias_mcse = s$bias_mcse, pop_rest = pt[1], pop_clean_anchor = pt[2], emp_se = s$mean_emp_se,
             sim_coverage = s$coverage, coverage_pred_rest = cov_pred(pt[1]), coverage_pred_clean = cov_pred(pt[2]))
}))
cmp[, -(1:5)] <- lapply(cmp[, -(1:5)], round, 4)
cmp <- cmp[order(cmp$method, cmp$dif, cmp$n_R + cmp$n_F, cmp$n_R), ]
write.csv(cmp, file.path(OUT, "impact_bias_vs_sim.csv"), row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(OUT, "impact_bias_sessionInfo.txt"))

## ---- Purification under impact: the anchor shrinks, and the bias grows ---------------------------
## (a) Population value for clean item j matched on k other clean items (mean over all such anchors),
##     mu = 0.5, 150 + 150, no DIF; and with the three DIF items (delta = 0.8) added to the anchor.
bF8 <- B_REF; bF8[DIF_ITEMS] <- bF8[DIF_ITEMS] - 0.8
by_k <- list()
for (dl in c(0, 0.8)) {
  pR <- pp(B_REF, 0); pF <- pp(if (dl > 0) bF8 else B_REF, -0.5)
  d <- data.frame(rbind(Y, Y)); x <- rep(0:1, each = nrow(Y)); w <- c(150 * pR, 150 * pF)
  for (j in c(2L, 4L, 8L)) {                               # one clean item per difficulty level
    pool <- setdiff(setdiff(1:K, DIF_ITEMS), j)            # six other clean items
    for (k in 1:6) for (withdif in if (dl > 0) c(FALSE, TRUE) else FALSE) {
      sets <- combn(pool, k, simplify = FALSE)
      v <- vapply(sets, function(a) {
        s <- rowSums(d[, c(a, if (withdif) DIF_ITEMS), drop = FALSE])
        coef(suppressWarnings(glm(d[[j]] ~ s + x, family = quasibinomial, weights = w)))[["x"]]
      }, 0)
      by_k[[length(by_k) + 1]] <- data.frame(dif = dl, item = paste0("i", j), clean_in_anchor = k,
        dif_items_in_anchor = withdif, lr_pseudo_true = round(mean(v), 4))
    }
  }
}
write.csv(do.call(rbind, by_k), file.path(OUT, "impact_bias_by_anchor.csv"), row.names = FALSE)

## (b) Pilot simulation of method 12 as run (R/power/extension_methods.R, unchanged), recording the
##     final anchor: mu = 0.5, no DIF, 50 and 250 per group, 200 replications each. Seed 20261124 + n.
em <- new.env(); sys.source(file.path("R", "power", "extension_methods.R"), envir = em)
pil <- list()
for (n in c(50L, 250L)) {
  set.seed(20261124L + n)
  for (r in 1:200) {
    th <- c(rnorm(n), rnorm(n, -0.5)); x <- rep(0:1, each = n)
    resp <- matrix(as.integer(runif(2 * n * K) < plogis(outer(th, B_REF, "-"))), ncol = K)
    f <- em$lr_purified_est(resp, x)
    pil[[length(pil) + 1]] <- data.frame(n = n, rep = r, anchor_size = length(f$anchor),
      mean_est = mean(f$est), passes = f$passes)
  }
}
pil <- do.call(rbind, pil)
pil_s <- aggregate(cbind(mean_est, anchor_size) ~ n, pil, mean)
pil_s$share_full_anchor <- tapply(pil$anchor_size == K, pil$n, mean)
pil_s$share_anchor_le6 <- tapply(pil$anchor_size <= 6, pil$n, mean)
write.csv(round(pil_s, 4), file.path(OUT, "impact_bias_purification_pilot.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(OUT, "impact_bias_sessionInfo.txt"))
