## =============================================================================
## test_extension.R — unit tests for R/power/extension_methods.R (P1 Part I)
##   Rscript tests/test_extension.R          (from the repository root)
## Tests: the generator, the conditions and seeds, n_eq(), the MH estimate and SE (against
## stats::mantelhaen.test), the probit Gibbs sampler (known beta), the MCSE function, and the sign
## of every method's estimate on one large synthetic data set (a code check, not a pilot result).
## =============================================================================
source(file.path("R", "functions.R"))
source(file.path("R", "power", "pilot_methods.R"))
source(file.path("R", "power", "study_methods.R"))
source(file.path("R", "power", "extension_methods.R"))
suppressMessages({ library(lavaan); library(psychotree) })

results <- list()
check <- function(name, ok, detail = "") {
  results[[length(results) + 1]] <<- data.frame(test = name, pass = isTRUE(ok), detail = detail)
  cat(sprintf("[%s] %s %s\n", if (isTRUE(ok)) "PASS" else "FAIL", name, detail))
}

## ---- generator ------------------------------------------------------------------------------
set.seed(11); th <- rnorm(500); s <- .Random.seed
y1 <- respon_1pl(B_REF, th); assign(".Random.seed", s, envir = globalenv()); y2 <- respon_2pl(B_REF, rep(1, 10), th)
check("respon_2pl with a = 1 is identical to P0's respon_1pl", identical(y1, y2))

cells <- ext_cells()
p0_like <- function(cell) {                       # P0's simulate_cell(), R/08_power_study.R
  b_foc <- B_REF - true_shift(cell)
  th_r <- rnorm(cell$n_R); ref <- respon_1pl(B_REF, th_r)
  th_f <- rnorm(cell$n_R, -cell$impact); foc <- respon_1pl(b_foc, th_f)
  dat <- data.frame(c(rep(0L, cell$n_R), rep(1L, cell$n_R)), rbind(ref, foc)); names(dat) <- c("x", ITEMS)
  dat
}
same_all <- all(vapply(c(1, 7, 18, 33, 40), function(c) {
  set.seed(SEED_P0 + 1000L * c + 5L); a <- p0_like(cells[c, ])
  set.seed(SEED_P0 + 1000L * c + 5L); b <- simulate_ext(cells[c, ])$dat
  identical(a, b) }, TRUE))
check("simulate_ext() equals P0's simulate_cell() for Block A cells", same_all)

c2 <- cells[cells$items == "2PL" & cells$n_R == 400 & cells$impact == 0.5 & cells$dif == 0.8, ]
set.seed(1); d2 <- simulate_ext(c2)$dat
check("unequal groups: 400 + 100 rows and group sizes", nrow(d2) == 500 && sum(d2$x) == 100 && sum(d2$x == 0) == 400)

## ---- conditions and seeds --------------------------------------------------------------------
B <- cells[cells$block == "B", ]
check("60 cells: 40 in Block A, 20 in Block B", nrow(cells) == 60 && sum(cells$block == "A") == 40 && nrow(B) == 20)
check("Block B: no Rasch 150 + 150; 2PL x 3 sizes x 2 mu x 2 DIF = 12; Rasch 2 sizes = 8",
      !any(B$items == "Rasch" & B$n_R == 150) && sum(B$items == "2PL") == 12 && sum(B$items == "Rasch") == 8)
check("Block B design is fully crossed", all(table(B$items, B$n_R)[, c("250", "400")] == 4) && all(table(B$impact, B$dif) == 5))
check("2PL slopes: 1.0 on i1, i5, i7, i10; 0.7 on i2, i4, i8; 1.4 on i3, i6, i9",
      all(A_2PL[c(1, 5, 7, 10)] == 1) && all(A_2PL[c(2, 4, 8)] == 0.7) && all(A_2PL[c(3, 6, 9)] == 1.4))
seeds <- unlist(lapply(seq_len(nrow(cells)), function(i) cells$seed_base[i] + 1000L * cells$cell[i] + 1:300))
check("all 18,000 P1 seeds distinct", !anyDuplicated(seeds))
p0_seeds <- unlist(lapply(1:40, function(c) SEED_P0 + 1000L * c + 1:300))
check("Block B seeds do not overlap P0's seeds", !any(seeds[cells$block[rep(seq_len(60), each = 300)] == "B"] %in% p0_seeds))
check("(registered) Block A seeds overlap P0's seeds: A(c, r) = P0(c, r + 3)",
      all(SEED_A + 1000L * 7 + 1:297 == SEED_P0 + 1000L * 7 + 4:300),
      sprintf("%d of 12,000 Block A seeds are P0 seeds", sum(seeds[1:12000] %in% p0_seeds)))

## ---- n_eq --------------------------------------------------------------------------------------
check("n_eq(250, 50) = 83.33", abs(n_eq(250, 50) - 250 / 3) < 1e-12)
check("n_eq(400, 100) = 160", abs(n_eq(400, 100) - 160) < 1e-12)
check("n_eq(150, 150) = 150", abs(n_eq(150, 150) - 150) < 1e-12)

## ---- MH estimate and RBG SE against stats::mantelhaen.test -------------------------------------
set.seed(3); cl <- cells[cells$cell == 47, ]; dm <- simulate_ext(cl)$dat
resp <- as.matrix(dm[, ITEMS]); x <- dm$x; j <- 1; sc <- rowSums(resp)
o <- mh_one_est(resp[, j], x, sc, correct = FALSE)
keep <- sc %in% names(which(table(sc) >= 2))
tab <- table(factor(x[keep], levels = 0:1), factor(resp[keep, j], levels = 1:0), sc[keep])   # group x (1, 0) x score
mt <- mantelhaen.test(tab, correct = FALSE)
se_mt <- (log(mt$conf.int[2]) - log(mt$conf.int[1])) / (2 * qnorm(.975))
check("MH estimate = -log(common OR) of mantelhaen.test", abs(o[2] + log(mt$estimate)) < 1e-10,
      sprintf("est %.6f vs %.6f", o[2], -log(mt$estimate)))
check("MH SE = Robins-Breslow-Greenland SE of mantelhaen.test", abs(o[3] - se_mt) < 1e-8, sprintf("se %.6f vs %.6f", o[3], se_mt))
check("MH chi-square = mantelhaen.test statistic (no correction)", abs(o[1]^2 - mt$statistic) < 1e-8)

## ---- probit Gibbs sampler (Albert-Chib) on data with known beta ----------------------------------
set.seed(5); n <- 3000; beta <- c(-0.3, 0.9, 0.4)
X <- cbind(1, scale(rnorm(n))[, 1], rbinom(n, 1, .4)); yb <- as.integer(runif(n) < pnorm(X %*% beta))
t0 <- proc.time()[["elapsed"]]
dr <- probit_gibbs(yb, X, 2500, 500, BROCA_INITS)
tg <- proc.time()[["elapsed"]] - t0
pm <- apply(dr, 2, mean); psd <- apply(dr, 2, sd); rh <- apply(dr, 2, rhat)
ml <- coef(glm(yb ~ X[, 2] + X[, 3], family = binomial(link = "probit")))
check("Gibbs: posterior means within 3 posterior SD of the true beta", all(abs(pm - beta) < 3 * psd),
      paste(sprintf("%.3f", pm), collapse = ", "))
check("Gibbs: posterior means within .02 of the probit ML estimates", all(abs(pm - ml) < .02))
check("Gibbs: R-hat < 1.05 for all three coefficients", all(rh < 1.05), paste(sprintf("%.4f", rh), collapse = ", "))
check("Gibbs: 2 chains x 2,000 kept draws", identical(dim(dr), c(2000L, 3L, 2L)), sprintf("%.1f s for n = 3000", tg))
## rhat() on two chains with different means must exceed 1.05
check("rhat() detects non-mixing chains", rhat(cbind(rnorm(500), rnorm(500, 3))) > 1.05)
check("auc_mw() matches the pairwise definition",
      { s0 <- c(1, 2, 2, 3, 5); y0 <- c(0, 0, 1, 1, 1)
        pr <- outer(s0[y0 == 1], s0[y0 == 0], function(a, b) (a > b) + .5 * (a == b))
        abs(auc_mw(s0, y0) - mean(pr)) < 1e-12 })

## ---- MIMIC with cached lavaan sample statistics = P0's uncached fits -----------------------------
set.seed(SEED_B + 1000L * 47L + 2L); dmc <- simulate_ext(cells[cells$cell == 47, ])$dat
mc <- new_mimic_cache()
a11 <- mimic_2011(dmc, ITEMS); b11 <- mimic_2011_est(dmc, ITEMS, mc)
a4 <- mimic_msp(dmc, ITEMS); b4 <- mimic_msp_est(dmc, ITEMS, cache = mc)
b4u <- mimic_msp_est(dmc, ITEMS)
check("cached MIMIC 2011: z identical to P0's mimic_2011()", identical(a11$z, b11$stat))
check("cached M-SP: z identical to P0's mimic_msp(), estimates identical to uncached",
      identical(a4$z, b4$stat) && identical(b4u$est, b4$est) && identical(b4u$se, b4$se) && identical(a4$passes, b4$passes))

## ---- MCSE ------------------------------------------------------------------------------------
set.seed(9); f <- rbinom(300, 3, .2); t <- rep(3, 300)
m1 <- rate_mcse(f, t)
check("MCSE with t constant = SE of the per-replication proportion", abs(m1[["mcse"]] - sd(f / 3) / sqrt(300)) < 1e-12)
f2 <- rbinom(300, 7, .1); t2 <- rep(7, 300) - rbinom(300, 1, .1)
R <- sum(f2) / sum(t2); p0_formula <- sqrt(var(f2 - R * t2) / 300) / mean(t2)    # papers/p0/R/p0_tables.R
check("MCSE equals P0's ratio-estimator formula", abs(rate_mcse(f2, t2)[["mcse"]] - p0_formula) < 1e-15)

## ---- signs of the estimates (one large synthetic data set; DIF +0.8 on i1, i5, i10) -------------
set.seed(77)
big <- list(block = "T", cell = 99L, n_R = 1500L, n_F = 1500L, items = "Rasch", direction = "one-way",
            impact = 0.5, dif = 0.8, seed_base = 0L)
sb <- simulate_ext(big); resp <- as.matrix(sb$dat[, ITEMS]); x <- sb$dat$x
sg <- list(
  oracle = oracle_est(resp, x, matrix(sb$theta, nrow(resp), 10)),
  cml_purified = cml_purified_est(resp, x),
  mh_purified = mh_purified_est(resp, x, correct = FALSE),
  mimic_msp = mimic_msp_est(sb$dat, ITEMS),
  lr_purified = lr_purified_est(resp, x),
  bundle = bundle_est(resp, x, DIF_ITEMS))
tv <- tree_variants_est(resp, x, ITEMS, 1L); sg$anchortest <- tv$anchortest
set.seed(13); sg$broca <- broca_est(resp[, c(1:10)], x, sg$lr_purified$anchor, 1000, 200)$res
for (m in names(sg)) {
  e <- sg[[m]]$est; st <- sg[[m]]$stat; k <- if (m == "bundle") 1 else 1L
  check(sprintf("sign: %s estimate and statistic > 0 for i1 (DIF easier for the focal group)", m),
        isTRUE(e[k] > 0) && isTRUE(st[k] > 0), sprintf("est %.3f, stat %.2f", e[k], st[k]))
}
check("sign: anchortest estimate has the sign of its statistic", isTRUE(all(sign(sg$anchortest$est) == sign(sg$anchortest$stat), na.rm = TRUE)))

out <- do.call(rbind, results)
dir.create(file.path("results", "power_extension"), showWarnings = FALSE, recursive = TRUE)
write.csv(out, file.path("results", "power_extension", "unit_tests.csv"), row.names = FALSE)
cat(sprintf("\n%d of %d tests passed\n", sum(out$pass), nrow(out)))
if (!all(out$pass)) quit(status = 1)
