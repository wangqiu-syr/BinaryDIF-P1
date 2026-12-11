## =============================================================================
## 15_extension_summary.R
## P1 Part I: summaries of the registered simulation (papers/p1/protocol/p1_simulation_ADEMP.md,
## sections 5-6; OSF https://osf.io/35nvh/). Written after registration and after the full run
## (R/14_extension_run.R). Methods 1-10, 12 and 13; method 11 (mirt) runs later on the laptop and
## is summarised by the same code once its rows are in replications.rds.
##
##   Rscript R/15_extension_summary.R [out_dir] [cells|all] [B]
##     out_dir  default results/power_extension/summary
##     cells    comma-separated cell numbers (pilot) or "all" (default)
##     B        bootstrap replicates for the MCSE of size-adjusted power (default 1000)
##
## Reads ONLY P1's combined outputs in results/power_extension/ (replications.rds,
## replications_info.csv, replications_broca.rds), the registered predictions (predictions.csv), the
## corrected predictions (predictions_corrected.csv; see "Corrected predictions") and ext_cells().
## It never reads P0's results. Block A replication r <= 297 regenerates P0's replication r + 3
## (x2_log.txt; x3ext_log.txt), so Block A is not independent of P0 and is never pooled with it.
## A guard checks that every replication carries P1's registered seed (seed_base + 1000c + r).
## E1(b)'s balanced-design powers interpolated from P0 enter only as the protocol's fixed targets.
##
## Definitions (protocol section 5; P0's conventions, R/09_power_study_summary.R, kept for methods
## 1-10):
## - Flag: two-sided p < .05. BROCA-DIF (13): the protocol's rule, the 95% equal-tailed posterior
##   interval of beta2 excludes 0 (flag_interval, computed before rounding).
## - Rasch tree + anchortest (8, "tree_gated"): anchortest's flags only when the tree's root test
##   splits (p < .05); otherwise every item gets p = 1, as in P0.
## - Fit failures: an NA statistic, or BROCA's R-hat > 1.05. anchortest leaves one item per
##   replication untested by design (its first anchor item); untested items are not failures and
##   are not in any denominator, as in P0. Rates exclude failures ("type1", "power"), and are also
##   given with failures counted as non-flags ("_fail0").
## - Type I error: clean items pooled; power: i1, i5, i10 pooled; bundle: one test per replication.
##   MCSE: P0's ratio estimator with the replication as the cluster (rate_mcse()).
## - One-sided rule: stat >= 1.645 (one-way and no-DIF cells; BROCA's stat is the posterior mean /
##   SD of beta2). BH: Benjamini-Hochberg at .05 over
##   the 10 items of one method in one replication; fdr_bh = mean false discovery proportion.
## - Size-adjusted power: the critical p is the 5% quantile of the method's p-values over all items
##   in the no-DIF cell with the same group sizes, items and mu (P0's rule); the bundle uses its own
##   null p-values. MCSE by bootstrap over replications of both cells (B replicates, seed below).
## - Aim 4: bias, empirical SE, RMSE, coverage of est +/- 1.96 se (BROCA: 1.702 x its posterior
##   interval) against the true shift (logits, + = easier for the focal group). MIMIC (3, 4) is on
##   its own latent scale: no conversion is pre-specified, so only clean items (truth 0 on any
##   scale) get bias, RMSE and coverage. Pooled DIF-item bias is directional ((est - truth) x
##   sign(truth); negative = understated). Bundle: one-way and no-DIF cells only.
## - Method 11 (S2, 2026-12-07): est, se and stat from the A' rerun, two-sided p from the laptop rows
##   (see "Method 11's estimate" below). Robust n_F = 50 summaries (decision 4): aim4_robust_nF50.csv.
## - Aim 5: BROCA (13) minus logistic regression (12), paired by replication (P0's contribution
##   method, papers/p0/R/11_paired_mcse.R); "difference" if |diff| > 2 paired MCSE.
## =============================================================================
t_start <- Sys.time()
source(file.path("R", "power", "extension_methods.R"))     # ext_cells(), rate_mcse(); defines only
args <- commandArgs(trailingOnly = TRUE)
IN <- file.path("results", "power_extension")
OUT <- if (length(args) >= 1) args[1] else file.path(IN, "summary")
SEL <- if (length(args) >= 2) args[2] else "all"
B <- if (length(args) >= 3) as.integer(args[3]) else 1000L
SEED_BOOT <- 20261123L
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
A <- .05
DIFI <- c("i1", "i5", "i10"); LOW <- c("i2", "i4", "i8"); MID <- "i7"; HIGH <- c("i3", "i6", "i9")
METHODS <- c(oracle_theta = "1", oracle_theta_a = "1 (2PL)", cml_oracle = "2", mimic2011 = "3",
             mimic_msp = "4", mh_purified = "5", cml_purified = "6", cml_robust5 = "7 (k = 5)",
             cml_robust3 = "7 (k = 3)", tree_gated = "8", anchortest = "9", bundle = "10",
             irt2pl_purified = "11", lr_purified = "12", broca = "13")
LABELS <- c(oracle_theta = "Benchmark: theta known (offset theta)",
            oracle_theta_a = "Benchmark: theta and slopes known (2PL cells)",
            cml_oracle = "Benchmark: CML LRT, true clean anchor", mimic2011 = "MIMIC without impact path",
            mimic_msp = "MIMIC, scale purification (M-SP)", mh_purified = "Mantel-Haenszel, purified",
            cml_purified = "CML LRT, purified", cml_robust5 = "CML LRT, robust anchor (5 items)",
            cml_robust3 = "CML LRT, robust anchor (3 items)", tree_gated = "Rasch tree (gate) + anchortest",
            anchortest = "anchortest, no gate", bundle = "Bundle test of i1 + i5 + i10",
            irt2pl_purified = "2PL IRT LRT, purified (mirt; laptop, 100 replications)", lr_purified = "Logistic regression, purified", broca = "BROCA-DIF (exploratory)")
rnd <- function(d, k = 4) {
  i <- vapply(d, is.double, TRUE) & !names(d) %in% c("p_crit")
  d[i] <- lapply(d[i], round, k); if ("p_crit" %in% names(d)) d$p_crit <- signif(d$p_crit, 5); d }
wcsv <- function(d, f) write.csv(d, file.path(OUT, f), row.names = FALSE)

## ---- MH population values for E2 (added 2026-11-24, after the run) --------------------------------
## Why the purified MH was not expected to meet E2 rule (a): rule (a) applies the CML LRT's exact targets to MH.
## This computes MH's own large-sample values from the population, as R/13 does for the CML LRT:
## the 2^10 pattern probabilities of each group (2PL items, theta_R ~ N(0, 1), theta_F ~ N(-mu, 1);
## R/power/exact_power.R's grid), the expected 2 x 2 table of item j at each total score (all 10
## items, the studied item included, as in mh_test_est()) for n_R and n_F, then the pseudo-true MH
## log odds ratio (sign flipped: + = easier for the focal group) and the noncentrality of the MH
## chi-square without continuity correction, (sum a - sum E(a))^2 / sum V. Purification is ignored, so
## these are the unpurified test's values; the purified test as run is about .0025-.003 lower (review R1,
## 2026-12-06; wording corrected in S3, 2026-12-08). Not a registered prediction.
## Reproduces the values of the lost 2026-11-22 scratch script (from_code/2026-11-22_p1-summary.md).
mh_population <- function() {
  ep <- new.env(); sys.source(file.path("R", "power", "exact_power.R"), envir = ep)   # GRID_Z, GRID_W, patterns()
  b0 <- c(-1, -1, -1, 0, 0, 0, 0, 1, 1, 1); a2p <- c(1.0, 0.7, 1.4, 0.7, 1.0, 1.4, 1.0, 0.7, 1.4, 1.0)
  Y <- ep$patterns(10); s <- rowSums(Y)
  pp <- function(mu) {                                     # pattern probabilities, theta ~ N(mu, 1)
    th <- mu + ep$GRID_Z; eta <- sweep(outer(a2p, th), 1, a2p * b0)
    L <- Y %*% plogis(eta, log.p = TRUE) + (1 - Y) %*% plogis(eta, log.p = TRUE, lower.tail = FALSE)
    L <- L + matrix(log(ep$GRID_W), nrow(Y), length(th), byrow = TRUE)
    m <- apply(L, 1, max); as.vector(exp(m + log(rowSums(exp(L - m)))))
  }
  out <- list()
  for (mu in c(0, 0.5)) {
    pR <- pp(0); pF <- pp(-mu)
    for (sz in list(c(150, 150), c(250, 50), c(400, 100))) for (j in 1:10) {
      a <- sz[1] * tapply(pR * Y[, j], s, sum); n1 <- sz[1] * tapply(pR, s, sum); b <- n1 - a
      cc <- sz[2] * tapply(pF * Y[, j], s, sum); n2 <- sz[2] * tapply(pF, s, sum); d <- n2 - cc
      Tk <- n1 + n2; m1 <- a + cc; m0 <- b + d
      est <- -log(sum(a * d / Tk) / sum(b * cc / Tk))
      ncp <- (sum(a) - sum(n1 * m1 / Tk))^2 / sum(n1 * n2 * m1 * m0 / (Tk^2 * (Tk - 1)))
      out[[length(out) + 1]] <- data.frame(n_R = sz[1], n_F = sz[2], impact = mu, item = paste0("i", j),
        slope = a2p[j], mh_artificial_dif = est, mh_ncp = ncp,
        mh_type1 = pchisq(qchisq(.95, 1), 1, ncp = ncp, lower.tail = FALSE))
    }
  }
  d <- do.call(rbind, out)
  ext <- d[d$slope != 1, ]
  pooled <- aggregate(cbind(mh_type1 = mh_type1) ~ n_R + n_F + impact, ext, mean)
  pooled$item <- "slope group: extreme"; pooled$slope <- NA; pooled$mh_artificial_dif <- NA; pooled$mh_ncp <- NA
  d <- rbind(d, pooled[, names(d)])
  d[, c("mh_artificial_dif", "mh_ncp", "mh_type1")] <- lapply(d[, c("mh_artificial_dif", "mh_ncp", "mh_type1")], round, 4)
  d
}
if (SEL == "mhpop") {                                      # standalone: Rscript R/15_extension_summary.R <out_dir> mhpop
  mp <- mh_population(); wcsv(mp, "mh_population.csv")
  print(mp[mp$impact == 0.5 & (mp$slope %in% c(0.7, 1.4) | is.na(mp$slope)), ], row.names = FALSE)
  quit(save = "no")
}

## ---- Inputs and guards --------------------------------------------------------------------------
cells <- ext_cells()
x <- readRDS(file.path(IN, "replications.rds"))
info <- read.csv(file.path(IN, "replications_info.csv"), stringsAsFactors = FALSE)
br <- readRDS(file.path(IN, "replications_broca.rds"))
pred <- read.csv(file.path(IN, "predictions.csv"), stringsAsFactors = FALSE)
predc <- read.csv(file.path(IN, "predictions_corrected.csv"), stringsAsFactors = FALSE)
if (SEL != "all") {
  keep <- as.integer(strsplit(SEL, ",")[[1]])
  cells <- cells[cells$cell %in% keep, ]; x <- x[x$cell %in% keep, ]
  info <- info[info$cell %in% keep, ]; br <- br[br$cell %in% keep, ]
}
stopifnot(setequal(unique(x$cell), cells$cell), setequal(unique(info$cell), cells$cell),
          all(info$seed == cells$seed_base[match(info$cell, cells$cell)] + 1000L * info$cell + info$rep),
          all(info$block == cells$block[match(info$cell, cells$cell)]),
          all(table(info$cell) == 300), !anyDuplicated(info[, c("cell", "rep")]))
## Method 11 duplicate guard (S1 reconciliation, 2026-12-06; review consensus decision 2): method 11
## comes from ONE source, the laptop run's 100 replications per cell already in replications.rds.
## The cloud 300-replication run (replications_m11.rds) is a rates-only sensitivity analysis and is
## never read here; appending it would count method 11 twice.
stopifnot(!anyDuplicated(x[, c("cell", "rep", "method", "item")]))
m11_reps <- tapply(x$rep[x$method == "irt2pl_purified"], x$cell[x$method == "irt2pl_purified"], function(r) sort(unique(r)))
stopifnot(length(m11_reps) == nrow(cells), all(vapply(m11_reps, identical, TRUE, 1:100)),
          sum(x$method == "irt2pl_purified") == nrow(cells) * 100 * 10)
## Method 11's estimate, SE and signed statistic from the A' rerun (S2, 2026-12-07; review consensus
## decisions 1 and 2; spec results/power_extension/m11_aprime/2026-12-06_aprime_specification.md).
## The A' rerun repeats replications 1-100 on the cloud with est = d_F - d_R (final-pass m1), its Wald
## SE and stat = sign(d_F - d_R) sqrt(LR). Its two-sided decisions equal the laptop rows' in 60,000 of
## 60,000 (m11_aprime/guard_run.txt; rechecked below). The laptop p is kept, so every two-sided,
## BH and size-adjusted rate is unchanged; est and se (aim 4) and stat (the one-sided rule) come from
## the A' rows only. The old estimate formula is not used. The cloud 300 run is still not read.
m11a <- readRDS(file.path(IN, "m11_aprime", "replications_m11_aprime.rds"))
m11a <- m11a[m11a$cell %in% cells$cell, ]
i11 <- which(x$method == "irt2pl_purified")
k11 <- match(paste(x$cell[i11], x$rep[i11], x$item[i11]), paste(m11a$cell, m11a$rep, m11a$item))
stopifnot(nrow(m11a) == length(i11), !anyNA(k11), !anyDuplicated(k11),
          identical(x$true_shift[i11], m11a$true_shift[k11]), identical(m11a$true_d, m11a$true_shift),
          identical(x$p[i11] < A, m11a$p[k11] < A))
m11_check <- c(one_sided_changed = sum((x$stat[i11] >= qnorm(1 - A)) != (m11a$stat[k11] >= qnorm(1 - A)), na.rm = TRUE),
               se_na_laptop = sum(is.na(x$se[i11])), se_na_aprime = sum(is.na(m11a$se[k11])),
               est_na_aprime = sum(is.na(m11a$est[k11])))
x$est[i11] <- m11a$est[k11]; x$se[i11] <- m11a$se[k11]; x$stat[i11] <- m11a$stat[k11]
rm(m11a, i11, k11)
x$method <- as.character(x$method); x$item <- as.character(x$item)
x$direction <- cells$direction[match(x$cell, cells$cell)]
cell_id <- function(items, n_R, n_F, impact, direction, dif = 0) {
  i <- which(cells$items == items & cells$n_R == n_R & cells$n_F == n_F & cells$impact == impact &
               cells$direction == direction & cells$dif == dif)
  if (length(i) == 1) cells$cell[i] else NA_integer_ }
null_of <- function(c) { cc <- cells[cells$cell == c, ]; cell_id(cc$items, cc$n_R, cc$n_F, cc$impact, "none") }

## ---- Flags, failures, the gated tree ------------------------------------------------------------
ib <- which(x$method == "broca")
kb <- match(paste(x$cell[ib], x$rep[ib], x$item[ib]), paste(br$cell, br$rep, br$item))
stopifnot(!anyNA(kb), isTRUE(all.equal(x$p[ib], br$p[kb])))
at_na <- tapply(is.na(x$p[x$method == "anchortest"]),
                paste(x$cell, x$rep)[x$method == "anchortest"], sum)
x$untested <- x$method == "anchortest" & is.na(x$p)
x$fail <- is.na(x$p) & !x$untested
x$fail[ib] <- x$fail[ib] | br$fail[kb]
x$flag <- x$p < A
x$flag[ib] <- br$flag_interval[kb]
x$lo <- NA_real_; x$hi <- NA_real_
x$lo[ib] <- 1.702 * br$lo[kb]; x$hi[ib] <- 1.702 * br$hi[kb]
broca_disagree <- sum(br$flag_interval[kb] != (x$p[ib] < A))
broca_disagree_p05 <- sum(br$flag_interval[kb] != (x$p[ib] < A) & x$p[ib] == A)
tg <- x[x$method == "anchortest", ]
root <- info$tree_root_p[match(paste(tg$cell, tg$rep), paste(info$cell, info$rep))]
tg$method <- "tree_gated"
tg$p <- ifelse(root < A, tg$p, 1); tg$stat <- ifelse(root < A, tg$stat, 0)
tg$untested <- is.na(tg$p); tg$fail <- is.na(root)
tg$flag <- tg$p < A; tg$est <- NA_real_; tg$se <- NA_real_
x <- rbind(x, tg); rm(tg)
x$flag0 <- ifelse(x$untested, NA, ifelse(x$fail, FALSE, x$flag))        # failures as non-flags
x$flag[x$untested | x$fail] <- NA
x$p_use <- ifelse(is.na(x$flag), NA_real_, x$p)
x$flag_one <- ifelse(x$direction == "mixed" | is.na(x$flag), NA, x$stat >= qnorm(1 - A))
it <- x$item != "bundle"
x$p_bh <- NA_real_
x$p_bh[it] <- ave(x$p_use[it], x$cell[it], x$rep[it], x$method[it], FUN = function(p) p.adjust(p, "BH"))
x$flag_bh <- x$p_bh < A
is_dif <- x$true_shift != 0

## ---- Rates with MCSEs ---------------------------------------------------------------------------
## per replication: f = flags, t = tests, by group; then P0's ratio estimator per group
per_rep <- function(d, flag, by = c("cell", "method")) {
  ok <- !is.na(flag); cols <- c(by, "rep")
  key <- do.call(paste, c(unname(lapply(cols, function(v) d[[v]][ok])), sep = "|"))
  f <- rowsum(as.numeric(flag[ok]), key, reorder = FALSE); t <- rowsum(rep(1, sum(ok)), key, reorder = FALSE)
  out <- as.data.frame(do.call(rbind, strsplit(rownames(f), "|", fixed = TRUE)), stringsAsFactors = FALSE)
  names(out) <- cols; out <- type.convert(out, as.is = TRUE)
  out$f <- f[, 1]; out$t <- t[, 1]; out
}
summ_ft <- function(ft, name, by = c("cell", "method")) {
  idx <- split(seq_len(nrow(ft)), do.call(paste, c(unname(ft[by]), sep = "|")))
  v <- t(vapply(idx, function(i) rate_mcse(ft$f[i], ft$t[i]), numeric(3)))
  out <- data.frame(ft[vapply(idx, `[`, 0L, 1), by, drop = FALSE], v[, 1], v[, 2], v[, 3])
  names(out) <- c(by, name, paste0(name, "_mcse"), paste0(name, "_reps")); rownames(out) <- NULL; out
}
xk <- x[, c("cell", "method", "rep", "item")]
FT <- list()
rates <- unique(x[, c("cell", "method")])
for (mn in c("type1", "power")) for (fl in c("flag", "flag0", "flag_one", "flag_bh")) {
  s <- if (mn == "type1") !is_dif else is_dif
  nm <- paste0(mn, c(flag = "", flag0 = "_fail0", flag_one = "_one_sided", flag_bh = "_bh")[[fl]])
  ft <- per_rep(xk[s, ], x[[fl]][s]); FT[[nm]] <- ft
  if (nrow(ft)) rates <- merge(rates, summ_ft(ft, nm), by = c("cell", "method"), all.x = TRUE)
}
## BH false discovery proportion per replication (0 if nothing flagged)
s <- it & !is.na(x$flag_bh)
key <- paste(x$cell[s], x$method[s], x$rep[s], sep = "|")
Rr <- rowsum(as.numeric(x$flag_bh[s]), key, reorder = FALSE)[, 1]
Vr <- rowsum(as.numeric(x$flag_bh[s] & !is_dif[s]), key, reorder = FALSE)[, 1]
fdp <- data.frame(do.call(rbind, strsplit(names(Rr), "|", fixed = TRUE)), fdp = ifelse(Rr > 0, Vr / Rr, 0))
fdp <- aggregate(fdp ~ X1 + X2, fdp, function(v) c(m = mean(v), se = sd(v) / sqrt(length(v))))
fdp <- data.frame(cell = as.integer(fdp$X1), method = fdp$X2, fdr_bh = fdp$fdp[, "m"], fdr_bh_mcse = fdp$fdp[, "se"])
rates <- merge(rates, fdp, by = c("cell", "method"), all.x = TRUE)
fails <- aggregate(cbind(tests = 1, untested = untested, failed = fail) ~ cell + method, x, sum)
rates <- merge(rates, fails, by = c("cell", "method"), all.x = TRUE)

## ---- Size-adjusted power, bootstrap MCSE --------------------------------------------------------
set.seed(SEED_BOOT)
SA_METHODS <- setdiff(names(METHODS), "tree_gated")
xs <- x[x$method %in% SA_METHODS, c("cell", "method", "rep", "item", "p_use", "true_shift")]
grp <- split(seq_len(nrow(xs)), paste(xs$cell, xs$method))
pmat <- function(c, m, dif_only = FALSE) {
  i <- grp[[paste(c, m)]]; if (is.null(i)) return(NULL)
  d <- xs[i, ]; if (dif_only) d <- d[d$true_shift != 0, ]
  its <- unique(d$item); P <- matrix(NA_real_, 300, length(its))
  P[cbind(d$rep, match(d$item, its))] <- d$p_use; P }
sa_rows <- list(); SA_BOOT <- list()
for (c in cells$cell[cells$direction != "none"]) {
  c0 <- null_of(c); if (is.na(c0) || !c0 %in% cells$cell) next          # pilot subsets
  idd <- matrix(sample.int(300, 300 * B, TRUE), 300); idn <- matrix(sample.int(300, 300 * B, TRUE), 300)
  bt <- matrix(NA_real_, B, length(SA_METHODS), dimnames = list(NULL, SA_METHODS))
  for (m in SA_METHODS) {
    Pn <- pmat(c0, m); Pd <- pmat(c, m, TRUE); if (is.null(Pn) || is.null(Pd)) next
    crit <- quantile(Pn, A, na.rm = TRUE, names = FALSE)
    bt[, m] <- vapply(seq_len(B), function(b) mean(Pd[idd[, b], , drop = FALSE] <
      quantile(Pn[idn[, b], , drop = FALSE], A, na.rm = TRUE, names = FALSE), na.rm = TRUE), 0)
    sa_rows[[length(sa_rows) + 1]] <- data.frame(cell = c, method = m, null_cell = c0, p_crit = crit,
      power_size_adjusted = mean(Pd < crit, na.rm = TRUE), power_size_adjusted_mcse = sd(bt[, m]))
  }
  SA_BOOT[[as.character(c)]] <- bt
}
sa <- do.call(rbind, sa_rows)
rates <- merge(rates, sa, by = c("cell", "method"), all.x = TRUE)
rates <- merge(cells[, c("block", "cell", "n_R", "n_F", "items", "direction", "impact", "dif")], rates, by = "cell")
rates$method_no <- unname(METHODS[rates$method]); rates$label <- unname(LABELS[rates$method])
rates <- rates[order(rates$cell, match(rates$method, names(METHODS))), ]
lead <- c("block", "cell", "n_R", "n_F", "items", "direction", "impact", "dif", "method", "method_no", "label")
rates <- rates[, c(lead, setdiff(names(rates), lead))]
wcsv(rnd(rates), "rates.csv")
R_ <- function(cell, method, col) { v <- rates[rates$cell == cell & rates$method == method, col]
  if (length(v) == 1) v else NA_real_ }

## ---- Type I by slope group (2PL cells), item rates, tree split -----------------------------------
c2 <- cells$cell[cells$items == "2PL"]
SG <- list(low = LOW, mid = MID, high = HIGH, extreme = c(LOW, HIGH))
slope <- do.call(rbind, lapply(names(SG), function(g) {
  s <- x$cell %in% c2 & !is_dif & x$item %in% SG[[g]]
  if (!any(s)) return(NULL)
  d <- summ_ft(per_rep(xk[s, ], x$flag[s]), "type1"); d$slope_group <- g; d }))
if (!is.null(slope)) {
  slope <- merge(cells[, c("block", "cell", "n_R", "n_F", "items", "direction", "impact", "dif")], slope, by = "cell")
  slope <- slope[order(slope$cell, match(slope$method, names(METHODS)), match(slope$slope_group, names(SG))), ]
  wcsv(rnd(slope), "rates_slope_2pl.csv")
}
S_ <- function(cell, method, g, col = "type1") { if (is.null(slope)) return(NA_real_)
  v <- slope[slope$cell == cell & slope$method == method & slope$slope_group == g, col]; if (length(v) == 1) v else NA_real_ }
irates <- summ_ft(per_rep(xk[it, ], x$flag[it], c("cell", "method", "item")), "flag_rate", c("cell", "method", "item"))
irates$true_shift <- x$true_shift[match(paste(irates$cell, irates$item), paste(x$cell, x$item))]
irates <- irates[order(irates$cell, match(irates$method, names(METHODS)), match(irates$item, paste0("i", 1:10))), ]
wcsv(rnd(irates), "item_rates.csv")
I_ <- function(cell, method, item, col = "flag_rate") {
  v <- irates[irates$cell == cell & irates$method == method & irates$item == item, col]; if (length(v) == 1) v else NA_real_ }
ts <- data.frame(cell = info$cell, method = "tree_split", rep = info$rep, f = as.numeric(info$tree_root_p < A), t = 1)
tree <- summ_ft(ts[!is.na(ts$f), ], "split_rate")
tree <- merge(cells[, c("block", "cell", "n_R", "n_F", "items", "direction", "impact", "dif")], tree[, -2], by = "cell")
wcsv(rnd(tree), "tree_split.csv")
T_ <- function(cell, col = "split_rate") { v <- tree[tree$cell == cell, col]; if (length(v) == 1) v else NA_real_ }

## ---- Aim 4: bias, empirical SE, RMSE, coverage --------------------------------------------------
e <- x[x$method != "tree_gated" & !is.na(x$est) & !is.na(x$se) & !x$fail,
       c("cell", "rep", "method", "item", "est", "se", "true_shift", "scale", "lo", "hi")]
mixed <- cells$cell[cells$direction == "mixed"]
e$truth <- e$true_shift
e$truth[e$scale == "mimic_latent" & e$true_shift != 0] <- NA
e$truth[e$method == "bundle" & e$cell %in% mixed] <- NA
e$err <- e$est - e$truth
e$cov <- as.numeric(ifelse(e$method == "broca", e$lo <= e$truth & e$truth <= e$hi, abs(e$err) <= qnorm(.975) * e$se))
key <- paste(e$cell, e$method, e$item, sep = "|")
rs <- function(v) rowsum(v, key, reorder = FALSE)[, 1]
n <- rs(rep(1, nrow(e))); s1 <- rs(e$est); s2 <- rs(e$est^2)
k <- do.call(rbind, strsplit(names(n), "|", fixed = TRUE))
a4 <- data.frame(cell = as.integer(k[, 1]), method = k[, 2], item = k[, 3], scale = e$scale[match(names(n), key)],
                 n = unname(n), truth = unname(rs(e$truth) / n), mean_est = unname(s1 / n))
a4$bias <- a4$mean_est - a4$truth
a4$emp_se <- sqrt(pmax(0, (s2 - s1^2 / n) / (n - 1)))
a4$bias_mcse <- a4$emp_se / sqrt(n)
a4$emp_se_mcse <- a4$emp_se / sqrt(2 * (n - 1))
mse <- rs(e$err^2) / n
a4$rmse <- unname(sqrt(mse))
a4$rmse_mcse <- unname(sqrt(pmax(0, (rs(e$err^4) - n * mse^2) / (n - 1)) / n) / (2 * sqrt(mse)))
a4$mean_model_se <- unname(rs(e$se) / n)
a4$coverage <- unname(rs(e$cov) / n)
a4$coverage_mcse <- sqrt(a4$coverage * (1 - a4$coverage) / a4$n)
a4 <- merge(cells[, c("block", "cell", "n_R", "n_F", "items", "direction", "impact", "dif")], a4, by = "cell")
a4 <- a4[order(a4$cell, match(a4$method, names(METHODS)), match(a4$item, c(paste0("i", 1:10), "bundle"))), ]
wcsv(rnd(a4), "aim4_items.csv")
## pooled by item group; ratio estimators over replications
e2 <- e[!is.na(e$truth), ]
e2$grp <- ifelse(e2$item == "bundle", "bundle", ifelse(e2$true_shift != 0, "dif", "clean"))
e2$derr <- ifelse(e2$true_shift != 0, e2$err * sign(e2$true_shift), e2$err)
sub <- e2[e2$grp == "clean" & e2$cell %in% c2, ]
if (nrow(sub)) { sub$grp <- ifelse(sub$item %in% LOW, "clean_low", ifelse(sub$item %in% HIGH, "clean_high", "clean_a1"))
  e2 <- rbind(e2, sub) }
kr <- paste(e2$cell, e2$method, e2$grp, e2$rep, sep = "|")
rr <- function(v) rowsum(v, kr, reorder = FALSE)[, 1]
pr <- data.frame(do.call(rbind, strsplit(names(rr(rep(1, nrow(e2)))), "|", fixed = TRUE)), stringsAsFactors = FALSE)
names(pr) <- c("cell", "method", "grp", "rep")
pr$n <- rr(rep(1, nrow(e2))); pr$e <- rr(e2$derr); pr$e2 <- rr(e2$err^2); pr$c <- rr(e2$cov)
pidx <- split(seq_len(nrow(pr)), paste(pr$cell, pr$method, pr$grp, sep = "|"))
a4p <- do.call(rbind, lapply(pidx, function(i) {
  b <- rate_mcse(pr$e[i], pr$n[i]); m2 <- rate_mcse(pr$e2[i], pr$n[i]); cv <- rate_mcse(pr$c[i], pr$n[i])
  data.frame(cell = as.integer(pr$cell[i[1]]), method = pr$method[i[1]], item_group = pr$grp[i[1]],
             reps = length(i), estimates = sum(pr$n[i]), bias = b[[1]], bias_mcse = b[[2]],
             rmse = sqrt(m2[[1]]), rmse_mcse = m2[[2]] / (2 * sqrt(m2[[1]])), coverage = cv[[1]], coverage_mcse = cv[[2]]) }))
## mean empirical and model SE over the group's items
a4i <- a4[!is.na(a4$truth), ]
a4i$item_group <- ifelse(a4i$item == "bundle", "bundle", ifelse(a4i$truth != 0, "dif", "clean"))
sub <- a4i[a4i$item_group == "clean" & a4i$cell %in% c2, ]
if (nrow(sub)) { sub$item_group <- ifelse(sub$item %in% LOW, "clean_low", ifelse(sub$item %in% HIGH, "clean_high", "clean_a1"))
  a4i <- rbind(a4i, sub) }
mse_g <- aggregate(cbind(mean_emp_se = emp_se, mean_model_se = mean_model_se) ~ cell + method + item_group, a4i, mean)
a4p <- merge(a4p, mse_g, by = c("cell", "method", "item_group"), all.x = TRUE)
a4p <- merge(cells[, c("block", "cell", "n_R", "n_F", "items", "direction", "impact", "dif")], a4p, by = "cell")
GRP <- c("dif", "clean", "clean_low", "clean_a1", "clean_high", "bundle")
a4p <- a4p[order(a4p$cell, match(a4p$method, names(METHODS)), match(a4p$item_group, GRP)), ]
wcsv(rnd(a4p), "aim4_pooled.csv")

## ---- Aim 4, robust summaries for the cells with n_F = 50 (review consensus decision 4) ----------
## Added after the run (S2, 2026-12-07), not registered; shown alongside the registered bias,
## empirical SE, RMSE and coverage (copied from aim4_pooled.csv), not instead of them. Same estimands
## as above (MIMIC: clean items only; bundle: one-way and no-DIF cells). Per (cell, method, item group):
## - attempted: tested items with a defined truth (anchortest's untested anchor item excluded);
## - missing_est: failed test or NA estimate; missing_se: estimate present, SE NA (both are dropped
##   from the registered summaries);
## - boundary: |est| > 5 (logits; MIMIC latent units), the review's screen for degenerate fits
##   (consensus fact 8), an implementation choice of S2;
## - median_bias, mad: median and mad() (x 1.4826, the SD under normality) of the error over all
##   non-missing estimates, boundary ones included; DIF items directional, (est - truth) x sign(truth).
c50 <- cells$cell[cells$n_F == 50]
r <- x[x$cell %in% c50 & x$method != "tree_gated" & !x$untested,
       c("cell", "rep", "method", "item", "est", "se", "true_shift", "scale", "fail")]
r$truth <- r$true_shift
r$truth[r$scale == "mimic_latent" & r$true_shift != 0] <- NA
r$truth[r$method == "bundle" & r$cell %in% mixed] <- NA
r <- r[!is.na(r$truth), ]
r$miss_est <- r$fail | is.na(r$est)
r$miss_se <- !r$miss_est & is.na(r$se)
r$derr <- ifelse(r$true_shift != 0, (r$est - r$truth) * sign(r$true_shift), r$est - r$truth)
r$grp <- ifelse(r$item == "bundle", "bundle", ifelse(r$true_shift != 0, "dif", "clean"))
sub <- r[r$grp == "clean" & r$cell %in% c2, ]
if (nrow(sub)) { sub$grp <- ifelse(sub$item %in% LOW, "clean_low", ifelse(sub$item %in% HIGH, "clean_high", "clean_a1"))
  r <- rbind(r, sub) }
ridx <- split(seq_len(nrow(r)), paste(r$cell, r$method, r$grp, sep = "|"))
rob <- do.call(rbind, lapply(ridx, function(i) { d <- r[i, ]; u <- !d$miss_est
  data.frame(cell = d$cell[1], method = d$method[1], item_group = d$grp[1], attempted = nrow(d),
             missing_est = sum(d$miss_est), missing_se = sum(d$miss_se), boundary = sum(abs(d$est[u]) > 5),
             median_bias = if (any(u)) median(d$derr[u]) else NA_real_, mad = if (any(u)) mad(d$derr[u]) else NA_real_,
             max_abs_est = if (any(u)) max(abs(d$est[u])) else NA_real_) }))
reg <- a4p[, c("cell", "method", "item_group", "bias", "mean_emp_se", "rmse", "coverage")]
names(reg)[4:7] <- paste0("registered_", names(reg)[4:7])
rob <- merge(rob, reg, by = c("cell", "method", "item_group"), all.x = TRUE)
rob <- merge(cells[, c("block", "cell", "n_R", "n_F", "items", "direction", "impact", "dif")], rob, by = "cell")
rob <- rob[order(rob$cell, match(rob$method, names(METHODS)), match(rob$item_group, GRP)), ]
wcsv(rnd(rob), "aim4_robust_nF50.csv")
rob_tot <- aggregate(cbind(attempted, missing_est, missing_se, boundary) ~ method,
                     rob[rob$item_group %in% c("dif", "clean", "bundle"), ], sum)
rob_tot <- rob_tot[order(match(rob_tot$method, names(METHODS))), ]
rm(r, sub, ridx)
P_ <- function(cell, method, g, col) { v <- a4p[a4p$cell == cell & a4p$method == method & a4p$item_group == g, col]
  if (length(v) == 1) v else NA_real_ }
## README section 6.3: after purification, a clean item's apparent DIF at 0.8 logits (one-way) is
## about -0.17, -0.11, -0.07, -0.03 at 50, 100, 150, 250 per group; each DIF item is understated
## by the same amount. Descriptive comparison (Block A, Rasch).
r63 <- do.call(rbind, lapply(c(50, 100, 150, 250), function(nn) do.call(rbind, lapply(c(0, .5), function(mu) {
  c_ <- cell_id("Rasch", nn, nn, mu, "one-way", .8); if (is.na(c_) || !c_ %in% cells$cell) return(NULL)
  do.call(rbind, lapply(c("cml_purified", "mh_purified", "lr_purified"), function(m)
    data.frame(cell = c_, n = nn, impact = mu, method = m,
               readme_prediction = c(`50` = -.17, `100` = -.11, `150` = -.07, `250` = -.03)[[as.character(nn)]],
               clean_bias = P_(c_, m, "clean", "bias"), clean_bias_mcse = P_(c_, m, "clean", "bias_mcse"),
               dif_bias_directional = P_(c_, m, "dif", "bias"), dif_bias_mcse = P_(c_, m, "dif", "bias_mcse")))) }))))
if (!is.null(r63)) wcsv(rnd(r63), "aim4_readme63.csv")

## ---- Corrected predictions (R/13 bug fix, 2026-11-22) -------------------------------------------
## The registered predictions (predictions.csv; the numbers in protocol section 6) came from R/13 with
## the focal group at theta ~ N(+mu, 1); protocol section 2 and the simulator use N(-mu, 1). R/13 was
## corrected and rerun (predictions_corrected.csv; predictions.csv is kept as registered). Only E2 at
## mu = 0.5 changes: the artificial DIF changes sign and each item's values move to its mirror item
## (b -> -b, same slope: i1-i10, i2-i8, i3-i9). E1 (mu = 0), E3 (the global test is invariant under
## the mirror) and the slope-group means behind the E2(a) targets do not change. E2 is evaluated twice:
## as registered ("E2") and with the corrected predictions ("E2 corrected": the (a) targets and rule
## (b)'s direction taken from predictions_corrected.csv). The check confirms that each corrected E2
## value equals the registered value of the mirror item (artificial DIF negated).
PK <- c("hypothesis", "items", "mu", "dif", "n_R", "n_F", "item", "quantity")
stopifnot(identical(predc[, PK], pred[, PK]))
MIRROR <- c(i1 = "i10", i2 = "i8", i3 = "i9", i4 = "i4", i5 = "i5", i6 = "i6", i7 = "i7", i8 = "i2", i9 = "i3", i10 = "i1")
pcor <- data.frame(pred[, PK], value_registered = pred$value, value_corrected = predc$value,
                   delta_registered = pred$delta, delta_corrected = predc$delta, mirror_item = NA_character_,
                   mirror_value_registered = NA_real_, mirror_delta_registered_negated = NA_real_, stringsAsFactors = FALSE)
ii <- which(pcor$hypothesis == "E2" & pcor$mu == 0.5)
jj <- ii[match(paste(pcor$n_R[ii], pcor$n_F[ii], MIRROR[pcor$item[ii]]), paste(pcor$n_R[ii], pcor$n_F[ii], pcor$item[ii]))]
pcor$mirror_item[ii] <- unname(MIRROR[pcor$item[ii]])
pcor$mirror_value_registered[ii] <- pcor$value_registered[jj]
pcor$mirror_delta_registered_negated[ii] <- -pcor$delta_registered[jj]
rest <- setdiff(seq_len(nrow(pcor)), ii)
corr_dev <- c(other_rows = max(abs(c(pcor$value_corrected[rest] - pcor$value_registered[rest],
                                      pcor$delta_corrected[rest] - pcor$delta_registered[rest])), na.rm = TRUE),
              e2_type1_vs_mirror = max(abs(pcor$value_corrected - pcor$mirror_value_registered)[ii]),
              e2_delta_vs_mirror = max(abs(pcor$delta_corrected - pcor$mirror_delta_registered_negated)[ii]))
wcsv(pcor, "prediction_correction.csv")
PC_ <- function(nR, nF, its, col, mu = 0.5) {
  v <- pcor[pcor$hypothesis == "E2" & pcor$mu == mu & pcor$n_R == nR & pcor$n_F == nF & pcor$item %in% its, col]
  if (length(v)) mean(v) else NA_real_ }

## ---- E1-E3 decision rules (protocol section 6) --------------------------------------------------
H <- list()
addH <- function(hyp, rule, method, cell, quantity, observed, mcse, target, lower, upper, strict = FALSE) {
  pass <- if (is.na(observed)) NA else if (strict) observed > lower && observed < upper else
    observed >= lower - 1e-12 && observed <= upper + 1e-12
  f <- function(v) sub("^(-?)0\\.", "\\1.", sprintf("%.3f", v))
  crit <- if (is.finite(lower) && is.finite(upper)) sprintf("[%s, %s]", f(lower), f(upper)) else
    if (is.finite(lower)) paste(if (strict) ">" else "≥", f(lower)) else paste(if (strict) "<" else "≤", f(upper))
  H[[length(H) + 1]] <<- data.frame(hypothesis = hyp, rule = rule, method = method, cell = cell, quantity = quantity,
    observed = observed, mcse = mcse, target = target, lower = lower, upper = upper, criterion = crit, pass = pass) }
## E1: Rasch items, mu = 0
c150 <- cell_id("Rasch", 150, 150, 0, "one-way", .8)     # Block A cell (P1's own replications)
c250 <- cell_id("Rasch", 250, 50, 0, "one-way", .8); c400 <- cell_id("Rasch", 400, 100, 0, "one-way", .8)
n250 <- cell_id("Rasch", 250, 50, 0, "none"); n400 <- cell_id("Rasch", 400, 100, 0, "none")
for (z in list(list(c250, .531, "250+50"), list(c400, .803, "400+100"))) {
  o <- R_(z[[1]], "cml_oracle", "power"); s_ <- R_(z[[1]], "cml_oracle", "power_mcse")
  addH("E1", "a", "cml_oracle", z[[1]], paste("power, i1/i5/i10,", z[[3]]), o, s_, z[[2]], z[[2]] - 2 * s_, z[[2]] + 2 * s_) }
E1B <- list(cml_purified = c(.402, .705), mh_purified = c(.402, .693), mimic_msp = c(.399, .698))
for (m in names(E1B)) {
  for (k in 1:2) { c_ <- c(c250, c400)[k]; tg_ <- E1B[[m]][k]
    addH("E1", "b", m, c_, paste("power,", c("250+50", "400+100")[k]), R_(c_, m, "power"), R_(c_, m, "power_mcse"),
         tg_, tg_ - .05, tg_ + .05) }
  d <- R_(c150, m, "power") - R_(c250, m, "power")
  addH("E1", "c", m, paste(c150, c250, sep = "-"), "power 150+150 minus 250+50", d,
       sqrt(R_(c150, m, "power_mcse")^2 + R_(c250, m, "power_mcse")^2), .125, .125, Inf)
  for (k in 1:2) { c_ <- c(n250, n400)[k]
    addH("E1", "d", m, c_, paste("Type I (10 items), no DIF,", c("250+50", "400+100")[k]), R_(c_, m, "type1"),
         R_(c_, m, "type1_mcse"), .05, .035, .065) }
}
## E2: 2PL items, no DIF. "Pooled" = the six extreme-slope items (i2, i4, i8, i3, i6, i9).
SZ <- list(`150+150` = c(150, 150), `250+50` = c(250, 50), `400+100` = c(400, 100))
E2A <- c(`150+150` = .076, `250+50` = .064, `400+100` = .078)           # protocol section 6
e2c <- function(sz, mu) cell_id("2PL", SZ[[sz]][1], SZ[[sz]][2], mu, "none")
## mean estimated DIF of an item group: per-replication mean over its items; MCSE over replications
grp_mean_est <- function(cell, method, its) {
  d <- x[x$cell == cell & x$method == method & x$item %in% its & !x$fail & !is.na(x$est), ]
  if (!nrow(d)) return(c(NA_real_, NA_real_))
  v <- tapply(d$est, d$rep, mean); c(mean(v), sd(v) / sqrt(length(v))) }
## h: label; targets: rule (a) per size; dir_high, dir_low: predicted sign of the mean estimate per size (b)
e2_rules <- function(h, targets, dir_high, dir_low) {
  sgn <- function(d) if (d > 0) list(lo = 0, hi = Inf) else list(lo = -Inf, hi = 0)
  for (m in c("cml_purified", "mh_purified")) {
    for (sz in names(SZ)) { c_ <- e2c(sz, .5)
      addH(h, "a", m, c_, paste("Type I, 6 extreme-slope items, mu 0.5,", sz), S_(c_, m, "extreme"),
           S_(c_, m, "extreme", "type1_mcse"), targets[[sz]], targets[[sz]] - .03, targets[[sz]] + .03)
      if (sz != "250+50") addH(h, "a", m, c_, paste("Type I, 6 extreme-slope items, mu 0.5,", sz, "(above .065)"),
                               S_(c_, m, "extreme"), S_(c_, m, "extreme", "type1_mcse"), .065, .065, Inf, strict = TRUE) }
    for (sz in names(SZ)) { c_ <- e2c(sz, .5)
      hh <- grp_mean_est(c_, m, HIGH); ll <- grp_mean_est(c_, m, LOW); bh <- sgn(dir_high[[sz]]); bl <- sgn(dir_low[[sz]])
      addH(h, "b", m, c_, paste("mean est, high-slope items, mu 0.5,", sz), hh[1], hh[2], NA, bh$lo, bh$hi, strict = TRUE)
      addH(h, "b", m, c_, paste("mean est, low-slope items, mu 0.5,", sz), ll[1], ll[2], NA, bl$lo, bl$hi, strict = TRUE) }
    for (sz in names(SZ)) { c_ <- e2c(sz, 0)
      addH(h, "c", m, c_, paste("Type I, 6 extreme-slope items, mu 0,", sz), S_(c_, m, "extreme"),
           S_(c_, m, "extreme", "type1_mcse"), .05, .035, .065) }
    d <- S_(e2c("400+100", .5), m, "extreme") - S_(e2c("250+50", .5), m, "extreme")
    addH(h, "d", m, paste(e2c("400+100", .5), e2c("250+50", .5), sep = "-"),
         "Type I (6 extreme), mu 0.5: 400+100 minus 250+50", d,
         sqrt(S_(e2c("400+100", .5), m, "extreme", "type1_mcse")^2 + S_(e2c("250+50", .5), m, "extreme", "type1_mcse")^2),
         NA, 0, Inf, strict = TRUE)
  }
  for (sz in names(SZ)) for (mu in c(0, .5)) { c_ <- e2c(sz, mu)
    addH(h, "e", "mimic_msp", c_, sprintf("Type I (10 items), mu %.1f, %s", mu, sz), R_(c_, "mimic_msp", "type1"),
         R_(c_, "mimic_msp", "type1_mcse"), .05, .035, .065) }
}
e2_rules("E2", E2A, c(`150+150` = 1, `250+50` = 1, `400+100` = 1), c(`150+150` = -1, `250+50` = -1, `400+100` = -1))
E2A_corr <- vapply(SZ, function(z) round(PC_(z[1], z[2], c(LOW, HIGH), "value_corrected"), 3), 0)
e2_rules("E2 corrected", E2A_corr, vapply(SZ, function(z) sign(PC_(z[1], z[2], HIGH, "delta_corrected")), 0),
         vapply(SZ, function(z) sign(PC_(z[1], z[2], LOW, "delta_corrected")), 0))
## E3: Rasch tree split rate, 2PL items, no DIF
E3A <- c(`150+150` = .092, `250+50` = .072, `400+100` = .095)
for (sz in names(SZ)) { c_ <- e2c(sz, .5)
  addH("E3", "a", "tree_split", c_, paste("split rate, mu 0.5,", sz), T_(c_), T_(c_, "split_rate_mcse"),
       E3A[[sz]], E3A[[sz]] - .03, E3A[[sz]] + .03)
  if (sz != "250+50") addH("E3", "a", "tree_split", c_, paste("split rate, mu 0.5,", sz, "(above .065)"), T_(c_),
                           T_(c_, "split_rate_mcse"), .065, .065, Inf, strict = TRUE) }
for (sz in names(SZ)) { c_ <- e2c(sz, 0)
  addH("E3", "b", "tree_split", c_, paste("split rate, mu 0,", sz), T_(c_), T_(c_, "split_rate_mcse"), .05, .035, .065) }
hyp <- do.call(rbind, H); hyp$cell <- as.character(hyp$cell)
wcsv(rnd(hyp), "hypotheses.csv")
ok <- function(h, r, m = NULL) { p <- hyp$pass[hyp$hypothesis == h & hyp$rule == r & (if (is.null(m)) TRUE else hyp$method %in% m)]
  if (anyNA(p) || !length(p)) NA else all(p) }
verdict <- function(supported, partly) if (is.na(supported)) "not evaluable (cells missing)" else
  if (supported) "Supported" else if (isTRUE(partly)) "Partly supported" else "Not supported"
v1 <- verdict(ok("E1", "a") && ok("E1", "b") && ok("E1", "c") && ok("E1", "d"), ok("E1", "b") && ok("E1", "c"))
e2_test <- function(m, h) c(a = ok(h, "a", m), b = ok(h, "b", m), c = ok(h, "c", m), d = ok(h, "d", m))
e2_verdict <- function(h) { tc <- e2_test("cml_purified", h); tm <- e2_test("mh_purified", h)
  list(v = verdict(all(tc) && all(tm) && ok(h, "e"), (tc[["a"]] && tc[["b"]]) || (tm[["a"]] && tm[["b"]])),
       rules = paste(c(sprintf("CML (%s) %s", names(tc), tc), sprintf("MH (%s) %s", names(tm), tm),
                       sprintf("M-SP (e) %s", ok(h, "e"))), collapse = "; ")) }
v2 <- e2_verdict("E2"); v2c <- e2_verdict("E2 corrected")
v3 <- verdict(ok("E3", "a") && ok("E3", "b"), FALSE)
verd <- data.frame(hypothesis = c("E1", "E2", "E2 corrected", "E3"),
  predictions = c("registered", "registered (protocol section 6)", "corrected, a deviation (R/13 bug fix; predictions_corrected.csv)", "registered"),
  verdict = c(v1, v2$v, v2c$v, v3),
  rules_passed = c(paste(sprintf("(%s) %s", letters[1:4], c(ok("E1", "a"), ok("E1", "b"), ok("E1", "c"), ok("E1", "d"))), collapse = "; "),
                   v2$rules, v2c$rules,
                   paste(sprintf("(%s) %s", c("a", "b"), c(ok("E3", "a"), ok("E3", "b"))), collapse = "; ")))
wcsv(verd, "hypotheses_verdicts.csv")

## ---- Aim 3: exact (population) vs simulated, every prediction in predictions.csv ---------------
## exact_registered: predictions.csv. exact_corrected: predictions_corrected.csv (differs only in E2 at
## mu = 0.5). diff and z are against exact_corrected.
ex <- list()
for (i in seq_len(nrow(pred))) {
  p <- pred[i, ]; pc <- predc[i, ]
  if (p$hypothesis == "E1") {
    c_ <- cell_id("Rasch", p$n_R, p$n_F, 0, "one-way", .8); if (is.na(c_) || !c_ %in% cells$cell) next
    m <- if (grepl("clean anchor", p$quantity)) "cml_oracle" else "oracle_theta"
    ex[[length(ex) + 1]] <- data.frame(hypothesis = "E1", cell = c_, item = p$item, quantity = p$quantity, method = m,
      exact_registered = p$value, exact_corrected = pc$value, simulated = I_(c_, m, p$item), mcse = I_(c_, m, p$item, "flag_rate_mcse"))
  }
  if (p$hypothesis == "E2") {
    c_ <- cell_id("2PL", p$n_R, p$n_F, p$mu, "none"); if (is.na(c_) || !c_ %in% cells$cell) next
    ex[[length(ex) + 1]] <- data.frame(hypothesis = "E2", cell = c_, item = p$item, quantity = p$quantity, method = "cml_oracle",
      exact_registered = p$value, exact_corrected = pc$value, simulated = I_(c_, "cml_oracle", p$item),
      mcse = I_(c_, "cml_oracle", p$item, "flag_rate_mcse"))
    j <- a4$cell == c_ & a4$method == "cml_oracle" & a4$item == p$item
    ex[[length(ex) + 1]] <- data.frame(hypothesis = "E2", cell = c_, item = p$item,
      quantity = "artificial DIF (mean estimate, logits)", method = "cml_oracle", exact_registered = p$delta,
      exact_corrected = pc$delta, simulated = if (any(j)) a4$mean_est[j] else NA, mcse = if (any(j)) a4$bias_mcse[j] else NA)
  }
  if (p$hypothesis == "E3") {
    c_ <- cell_id(p$items, p$n_R, p$n_F, p$mu, "none"); if (is.na(c_) || !c_ %in% cells$cell) next
    ex[[length(ex) + 1]] <- data.frame(hypothesis = "E3", cell = c_, item = "global", quantity = p$quantity,
      method = "tree_split", exact_registered = p$value,
      exact_corrected = pc$value,
      simulated = T_(c_), mcse = T_(c_, "split_rate_mcse"))
  }
}
## pooled rows: E1 mean over i1, i5, i10 (pooled simulated power); E2 slope groups (cml_oracle)
for (c_ in intersect(c(c150, c250, c400), cells$cell)) for (m in c("cml_oracle", "oracle_theta")) {
  q <- if (m == "cml_oracle") "power, CML LRT with clean anchor" else "power, theta known"
  cc <- cells[cells$cell == c_, ]; pv <- pred$value[pred$hypothesis == "E1" & pred$quantity == q & pred$n_R == cc$n_R & pred$n_F == cc$n_F]
  ex[[length(ex) + 1]] <- data.frame(hypothesis = "E1", cell = c_, item = "mean i1/i5/i10", quantity = q, method = m,
    exact_registered = mean(pv), exact_corrected = mean(predc$value[predc$hypothesis == "E1" & predc$quantity == q & predc$n_R == cc$n_R & predc$n_F == cc$n_F]),
    simulated = R_(c_, m, "power"), mcse = R_(c_, m, "power_mcse")) }
for (c_ in intersect(cells$cell[cells$items == "2PL" & cells$direction == "none"], cells$cell)) for (g in c("low", "mid", "high", "extreme")) {
  cc <- cells[cells$cell == c_, ]
  pv <- pred$value[pred$hypothesis == "E2" & pred$mu == cc$impact & pred$n_R == cc$n_R & pred$n_F == cc$n_F & pred$item %in% SG[[g]]]
  ex[[length(ex) + 1]] <- data.frame(hypothesis = "E2", cell = c_, item = paste("slope group:", g),
    quantity = "Type I, CML LRT with all other items as anchor", method = "cml_oracle", exact_registered = mean(pv),
    exact_corrected = PC_(cc$n_R, cc$n_F, SG[[g]], "value_corrected", mu = cc$impact),
    simulated = S_(c_, "cml_oracle", g), mcse = S_(c_, "cml_oracle", g, "type1_mcse")) }
exs <- do.call(rbind, ex)
if (!is.null(exs)) {
  exs$diff <- exs$simulated - exs$exact_corrected; exs$z <- exs$diff / exs$mcse
  exs <- merge(cells[, c("block", "cell", "n_R", "n_F", "items", "impact")], exs, by = "cell")
  exs <- exs[order(exs$hypothesis, exs$cell, exs$quantity, exs$item, method = "radix"), ]
  wcsv(rnd(exs), "exact_vs_simulated.csv")
}

## ---- Aim 5: BROCA-DIF (13) vs logistic regression (12), paired by replication -----------------
contrib <- function(ft) { R <- sum(ft$f) / sum(ft$t); data.frame(rep = ft$rep, u = (ft$f - R * ft$t) / mean(ft$t)) }
paired_mcse <- function(fa, fb) { m <- merge(contrib(fa), contrib(fb), by = "rep"); sd(m$u.x - m$u.y) / sqrt(nrow(m)) }
a5 <- list()
for (c_ in cells$cell) for (ms in c("type1", "power", "power_size_adjusted")) {
  if (ms != "type1" && cells$direction[cells$cell == c_] == "none") next
  lr <- R_(c_, "lr_purified", ms); bc <- R_(c_, "broca", ms)
  if (ms == "power_size_adjusted") {
    bt <- SA_BOOT[[as.character(c_)]]; md <- if (is.null(bt)) NA else sd(bt[, "broca"] - bt[, "lr_purified"])
  } else {
    ft <- FT[[ms]]; md <- paired_mcse(ft[ft$cell == c_ & ft$method == "broca", ], ft[ft$cell == c_ & ft$method == "lr_purified", ])
  }
  a5[[length(a5) + 1]] <- data.frame(cell = c_, measure = ms, lr_purified = lr, lr_mcse = R_(c_, "lr_purified", paste0(ms, "_mcse")),
    broca = bc, broca_mcse = R_(c_, "broca", paste0(ms, "_mcse")), diff_broca_minus_lr = bc - lr, diff_mcse_paired = md)
}
a5 <- do.call(rbind, a5)
a5$described_as <- ifelse(is.na(a5$diff_mcse_paired), NA, ifelse(abs(a5$diff_broca_minus_lr) > 2 * a5$diff_mcse_paired, "difference", "none"))
a5 <- merge(cells[, c("block", "cell", "n_R", "n_F", "items", "direction", "impact", "dif")], a5, by = "cell")
a5 <- a5[order(a5$cell, match(a5$measure, c("type1", "power", "power_size_adjusted"))), ]
wcsv(rnd(a5), "aim5_broca_vs_lr.csv")
## BROCA diagnostics and the descriptive ROC part
br$dif_item <- br$item %in% DIFI & br$cell %in% cells$cell[cells$direction != "none"]
bd <- do.call(rbind, lapply(split(br, br$cell), function(d) data.frame(
  cell = d$cell[1], fits = nrow(d), rhat_fail = sum(d$fail), rhat_max = max(d$rhat, na.rm = TRUE),
  rhat_over_1.01 = sum(d$rhat > 1.01, na.rm = TRUE), interval_vs_p05_disagree = sum(d$flag_interval != (d$p < A)),
  auc_R_dif = mean(d$auc_R[d$dif_item]), auc_F_dif = mean(d$auc_F[d$dif_item]), auc_diff_dif = mean(d$auc_diff[d$dif_item]),
  auc_R_clean = mean(d$auc_R[!d$dif_item]), auc_F_clean = mean(d$auc_F[!d$dif_item]), auc_diff_clean = mean(d$auc_diff[!d$dif_item]))))
bd <- merge(cells[, c("block", "cell", "n_R", "n_F", "items", "direction", "impact", "dif")], bd, by = "cell")
wcsv(rnd(bd), "broca_diagnostics.csv")

## ---- Fit failures and per-replication diagnostics -----------------------------------------------
ff <- rates[, c("block", "cell", "method", "tests", "untested", "failed")]
rf <- aggregate(fail ~ cell + method + rep, x, any)
rf <- aggregate(cbind(reps_with_failure = fail) ~ cell + method, rf, sum)
ff <- merge(ff, rf, by = c("cell", "method"))
ff <- ff[order(ff$cell, match(ff$method, names(METHODS))), ]
wcsv(ff, "fit_failures.csv")
pd <- aggregate(cbind(msp_passes, lr_passes, robust5_fallback, robust3_fallback, tree_root_na = is.na(tree_root_p)) ~ cell,
                info, function(v) c(mean = mean(v), max = max(v), sum = sum(v)), na.action = na.pass)
pd <- data.frame(cell = pd$cell, msp_passes_mean = pd$msp_passes[, "mean"], msp_passes_max = pd$msp_passes[, "max"],
                 lr_passes_mean = pd$lr_passes[, "mean"], lr_passes_max = pd$lr_passes[, "max"],
                 robust5_fallbacks = pd$robust5_fallback[, "sum"], robust3_fallbacks = pd$robust3_fallback[, "sum"],
                 tree_root_na = pd$tree_root_na[, "sum"])
wcsv(rnd(pd, 3), "replication_diagnostics.csv")

## ---- MH population values (explains MH and E2 rule (a); see mh_population() above) ---------------
mp <- mh_population(); wcsv(mp, "mh_population.csv")
mpx <- mp[mp$item == "slope group: extreme" & mp$impact == 0.5, ]
mpx <- mpx[order(match(paste(mpx$n_R, mpx$n_F), c("150 150", "250 50", "400 100"))), ]

## ---- Report -------------------------------------------------------------------------------------
f3 <- function(v) ifelse(is.na(v), "–", sub("^(-?)0\\.", "\\1.", sprintf("%.3f", v)))
mdt <- function(d) c(paste("|", paste(names(d), collapse = " | "), "|"), paste("|", paste(rep("---", ncol(d)), collapse = " | "), "|"),
                     apply(d, 1, function(r) paste("|", paste(r, collapse = " | "), "|")))
hy <- hyp
tab <- data.frame(H = hy$hypothesis, rule = hy$rule, method = hy$method, cell = hy$cell, quantity = hy$quantity,
                  observed = f3(hy$observed), MCSE = f3(hy$mcse), criterion = hy$criterion,
                  pass = ifelse(is.na(hy$pass), "–", ifelse(hy$pass, "yes", "**no**")), check.names = FALSE)
a5s <- aggregate(cbind(cells = 1, difference = described_as == "difference") ~ measure + block, a5, sum)
md <- c("# P1 Part I: registered summary (methods 1–13)", "",
        sprintf("Generated %s by `R/15_extension_summary.R` from `results/power_extension/` (cells: %s; size-adjusted MCSE bootstrap B = %d, seed %d).",
                format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), SEL, B, SEED_BOOT), "",
        "**Block A is not independent of P0.** Block A replication r ≤ 297 regenerates P0's replication r + 3; it is never pooled with P0 here, and this script reads no P0 result. Method 11 (`mirt`) ran on the author's laptop with 100 replications per condition, as the pilot decided under protocol §7.", "",
        "## Verdicts (protocol §6)", "", mdt(verd), "",
        "## Decision rules", "", "Observed values are point estimates; only E1(a) uses the MCSE. E2 \"pooled\" Type I = the six extreme-slope items (i2, i4, i8, i3, i6, i9); E2(b) and (c) are checked at each size, E2(d) at μ = 0.5; E1(d) and E2(e) pool all ten (clean) items. \"E2 corrected\" rows use the corrected predictions (see below).", "",
        mdt(tab), "",
        "**Corrected predictions (R/13 bug fix).** The registered predictions (`predictions.csv`, the numbers in protocol §6) were computed by `R/13_extension_predict.R` with the focal group at θ ~ N(+μ, 1); the protocol and the simulator use N(−μ, 1). R/13 was corrected (focal group at −μ, checked against the generator's exact endorsement rates) and rerun: `predictions_corrected.csv`. Only E2 at μ = 0.5 changes: the artificial DIF changes sign (high-slope items harder for the focal group, low-slope items easier) and per-item values move to the mirror item. E2 is therefore shown twice: as registered (\"E2\") and, as a deviation, with the corrected predictions (\"E2 corrected\": rule (b)'s direction reversed; the (a) targets are unchanged). Both keep the registered rule (a), which applies the CML LRT's targets to MH as well. See `prediction_correction.csv`.", "",
        sprintf("**MH population values (not registered; added after the run).** Rule (a) applies the CML LRT's exact Type I targets to the purified MH. MH's own population values for the six extreme-slope items at μ = 0.5 are %s at 150 + 150, 250 + 50 and 400 + 100 (CML LRT: .076, .064, .078); its artificial DIF is about half the CML LRT's. These are the unpurified test's values (the purified test as run is about .0025–.003 lower), so MH was expected to stay below .065 at all three sizes, although it could have exceeded it by chance. See `mh_population.csv` and `mh_population()`.",
                paste(sub("^0", "", sprintf("%.3f", mpx$mh_type1)), collapse = ", ")), "",
        "## Aim 5: BROCA-DIF minus logistic regression (paired MCSE)", "",
        "Cells where |difference| > 2 paired MCSE, by measure and block:", "", mdt(a5s), "",
        "## Checks", "",
        sprintf("- Fit failures (NA statistic, or BROCA R-hat > 1.05): %d of %d item tests; anchortest's untested first anchor item: exactly 1 per replication (%s).",
                sum(x$fail), nrow(x), if (all(at_na == 1)) "yes" else "no"),
        sprintf("- BROCA: %d of %d item fits disagree between the interval rule and p < .05, %d of them at p = .05 exactly (posterior tail count of 100 of 4,000 draws); the interval rule is used.",
                broca_disagree, length(ib), broca_disagree_p05),
        sprintf("- Corrected predictions: each corrected E2 value at μ = 0.5 equals the registered value of its mirror item (artificial DIF negated) within %.1e (Type I) and %.1e (artificial DIF); all other rows differ by at most %.1e (rounding to 4 decimals).",
                corr_dev[["e2_type1_vs_mirror"]], corr_dev[["e2_delta_vs_mirror"]], corr_dev[["other_rows"]]),
        sprintf("- Method 11: est, SE and the signed statistic come from the A' rerun (`m11_aprime/replications_m11_aprime.rds`, replications 1–100); its two-sided decisions equal the laptop rows' in all %d item tests, and the laptop p is kept. One-sided decisions changed in %d item tests; SEs missing: %d in the laptop rows, %d in the A' rows.",
                nrow(cells) * 1000L, m11_check[["one_sided_changed"]], m11_check[["se_na_laptop"]], m11_check[["se_na_aprime"]]),
        sprintf("- Robust n_F = 50 summaries (`aim4_robust_nF50.csv`; not registered, added in S2): over the dif, clean and bundle groups, %s.",
                paste(sprintf("%s %d missing estimates, %d missing SEs, %d boundary (|est| > 5)", rob_tot$method, rob_tot$missing_est,
                              rob_tot$missing_se, rob_tot$boundary)[rob_tot$missing_est + rob_tot$missing_se + rob_tot$boundary > 0], collapse = "; ")),
        "", "## Files", "",
        "`rates.csv`, `rates_slope_2pl.csv`, `item_rates.csv`, `tree_split.csv`, `hypotheses.csv`, `hypotheses_verdicts.csv`, `prediction_correction.csv`, `exact_vs_simulated.csv`, `aim4_items.csv`, `aim4_pooled.csv`, `aim4_robust_nF50.csv`, `aim4_readme63.csv`, `aim5_broca_vs_lr.csv`, `mh_population.csv`, `broca_diagnostics.csv`, `fit_failures.csv`, `replication_diagnostics.csv`, `summary_log.txt`, `summary_sessionInfo.txt`.")
writeLines(md, file.path(OUT, "summary_report.md"))
log <- c(sprintf("R/15_extension_summary.R: %d cells, %d replications, %d rows; B = %d; %.1f min",
                 nrow(cells), nrow(info), nrow(x), B, as.numeric(Sys.time() - t_start, units = "mins")),
         capture.output(print(verd, row.names = FALSE)),
         sprintf("fit failures: %d; BROCA interval vs p<.05 disagreements: %d (%d at p = .05)", sum(x$fail), broca_disagree, broca_disagree_p05),
         sprintf("corrected predictions vs mirror of registered (E2, mu 0.5): max |diff| Type I %.1e, delta %.1e; other rows %.1e",
                 corr_dev[["e2_type1_vs_mirror"]], corr_dev[["e2_delta_vs_mirror"]], corr_dev[["other_rows"]]),
         sprintf("method 11 from the A' rows: one-sided decisions changed %d; SE NA laptop %d, A' %d; est NA A' %d",
                 m11_check[["one_sided_changed"]], m11_check[["se_na_laptop"]], m11_check[["se_na_aprime"]], m11_check[["est_na_aprime"]]),
         "robust n_F = 50 (dif, clean, bundle groups), by method:", capture.output(print(rob_tot, row.names = FALSE)))
writeLines(log); writeLines(log, file.path(OUT, "summary_log.txt"))
writeLines(capture.output(sessionInfo()), file.path(OUT, "summary_sessionInfo.txt"))
