## =============================================================================
## 14_extension_run.R
## P1 Part I: the registered simulation (papers/p1/protocol/p1_simulation_ADEMP.md; OSF
## https://osf.io/35nvh/, protocol commit 5716f64). Written after registration.
## Methods in R/power/extension_methods.R; unit tests in tests/test_extension.R.
##
##   Rscript R/14_extension_run.R run   [cores] [reps] [cells|all] [out_dir] [mirt]
##   Rscript R/14_extension_run.R x1                      # data-generation check
##   Rscript R/14_extension_run.R x2                      # checksums of every data set (c, r)
##   Rscript R/14_extension_run.R x3    [cores] [reps]    # code check with P0's seeds
##   Rscript R/14_extension_run.R pilot_report [dir] [prefix] [cores]   # timing and failures only, no rates
##
## Method 11 (mirt) on the author's laptop (Windows, R 4.5.1), in this order:
##   Rscript R/14_extension_run.R x2laptop                # MD5 of every data set vs checksums.csv
##   Rscript R/14_extension_run.R check11                 # method 11 on 6 non-analysis data sets
##   Rscript R/14_extension_run.R run11 [cores] [reps] [cells|all] [out_dir]   # method 11 only
##   Rscript R/14_extension_run.R combine11 [dir]         # its rows into replications.rds
##
## Seeds: replication r of cell c uses set.seed(seed_base + 1000c + r); Block A (cells 1-40)
## seed_base 20261122, Block B (cells 41-60) 20261121; X3 uses P0's 20261119. anchortest's
## tie-breaking uses seed + 7 (as in P0), BROCA-DIF's sampler seed + 13.
## One file per replication; reruns skip finished files. Method 11 (mirt) runs with `run11`
## (method 11 only, same seeds and data sets) or with the argument `mirt` of `run` (all methods).
## =============================================================================
source(file.path("R", "functions.R"))
source(file.path("R", "power", "pilot_methods.R"))
source(file.path("R", "power", "study_methods.R"))
source(file.path("R", "power", "extension_methods.R"))
suppressMessages({ library(lavaan); library(psychotree) })
OUT <- file.path("results", "power_extension")

one_rep_ext <- function(cell, r, out_dir, seed_base = cell$seed_base, ext = TRUE, use_mirt = FALSE) {
  f <- file.path(out_dir, sprintf("cell%02d_%04d.rds", cell$cell, r))
  if (file.exists(f)) return(invisible(f))
  seed <- seed_base + 1000L * cell$cell + r
  set.seed(seed); sim <- simulate_ext(cell)
  dat <- sim$dat; resp <- as.matrix(dat[, ITEMS]); x <- dat$x
  shift <- true_shift(cell); clean <- which(shift == 0)
  secs <- numeric(0)
  timed <- function(name, expr) {
    t0 <- proc.time()[["elapsed"]]; v <- expr; secs[name] <<- proc.time()[["elapsed"]] - t0; v }
  safe <- function(expr) tryCatch(expr, error = function(e) na4())
  res <- list()
  ## methods 1-10, in P0's order (R/08_power_study.R)
  res$oracle_theta <- timed("oracle_theta", safe(oracle_est(resp, x, matrix(sim$theta, nrow(resp), ncol(resp)))))
  mc <- new_mimic_cache()                                     # lavaan sample statistics, shared by 3 and 4
  res$mimic2011 <- timed("mimic2011", safe(mimic_2011_est(dat, ITEMS, mc)))
  res$mh_purified <- timed("mh_purified", safe(mh_purified_est(resp, x, correct = FALSE)))
  res$cml_purified <- timed("cml_purified", safe(cml_purified_est(resp, x)))
  res$cml_robust5 <- timed("cml_robust5", safe(cml_robust_est(resp, x, k = 5)))
  res$cml_robust3 <- timed("cml_robust3", safe(cml_robust_est(resp, x, k = 3)))
  res$cml_oracle <- timed("cml_oracle", safe(cml_test_est(resp, x, function(j)
    setdiff(if (length(clean) == 10) seq_len(10) else clean, j))))
  msp <- timed("mimic_msp", tryCatch(mimic_msp_est(dat, ITEMS, cache = mc), error = function(e) c(na4(), passes = NA)))
  res$mimic_msp <- msp[c("stat", "p", "est", "se")]
  set.seed(seed + 7L)                                         # anchortest() breaks ties at random
  tv <- timed("tree_anchortest", tryCatch(tree_variants_est(resp, x, ITEMS, seed + 7L), error = function(e) NULL))
  res$anchortest <- if (is.null(tv)) na4() else tv$anchortest
  bu <- timed("bundle", tryCatch(bundle_est(resp, x, DIF_ITEMS), error = function(e) na4(1)))
  br <- NULL; lr <- NULL; ir <- NULL
  if (ext) {
    ## method 1, 2PL variant: slope known (offset a_j * theta); identical to oracle_theta for Rasch
    if (cell$items == "2PL")
      res$oracle_theta_a <- timed("oracle_theta_a", safe(oracle_est(resp, x, outer(sim$theta, sim$a))))
    lr <- timed("lr_purified", tryCatch(lr_purified_est(resp, x), error = function(e) NULL))
    res$lr_purified <- if (is.null(lr)) na4() else lr[c("stat", "p", "est", "se")]
    set.seed(seed + 13L)
    br <- timed("broca", tryCatch(broca_est(resp, x, if (is.null(lr)) seq_len(10) else lr$anchor),
                                  error = function(e) NULL))
    res$broca <- if (is.null(br)) na4() else br$res
    if (use_mirt) {
      ir <- timed("irt2pl_purified", tryCatch(irt2pl_purified_est(resp, x), error = function(e) NULL))
      res$irt2pl_purified <- if (is.null(ir)) na4() else ir[c("stat", "p", "est", "se")]
    }
  }
  long <- do.call(rbind, lapply(names(res), function(m)
    data.frame(method = m, item = ITEMS, stat = res[[m]]$stat, p = res[[m]]$p, est = res[[m]]$est,
               se = res[[m]]$se, true_shift = shift)))
  long <- rbind(long, data.frame(method = "bundle", item = "bundle", stat = bu$stat, p = bu$p,
                                 est = bu$est, se = bu$se, true_shift = mean(shift[DIF_ITEMS])))
  long$scale <- ifelse(long$method %in% c("mimic2011", "mimic_msp"), "mimic_latent", "logit")
  info <- data.frame(block = cell$block, cell = cell$cell, rep = r, seed = seed,
                     tree_root_p = if (is.null(tv)) NA_real_ else tv$tree_root_p,
                     msp_passes = msp$passes,
                     robust5_fallback = isTRUE(res$cml_robust5$fallback),
                     robust3_fallback = isTRUE(res$cml_robust3$fallback),
                     lr_passes = if (is.null(lr)) NA_integer_ else lr$passes,
                     irt2pl_passes = if (is.null(ir)) NA_integer_ else ir$passes,
                     secs_total = sum(secs), t(setNames(secs, paste0("secs_", names(secs)))),
                     R = R.version.string, stringsAsFactors = FALSE)
  out <- list(res = data.frame(cell = cell$cell, rep = r, seed = seed, long), info = info,
              broca = if (is.null(br)) NULL else data.frame(cell = cell$cell, rep = r, item = ITEMS, br$diag))
  tmp <- paste0(f, ".tmp"); saveRDS(out, tmp); file.rename(tmp, f)   # atomic: a stopped run leaves no half-written .rds
  invisible(f)
}

## ---- Method 11 only (author's laptop, mirt) ------------------------------------------------------
## Same seed, hence the same data set, as one_rep_ext(); methods 1-10, 12 and 13 are not rerun (the
## cloud run has them). The data set's MD5 is stored so that combine11 checks each replication
## against checksums.csv (X2). mirt's EM fit draws no random numbers (check11 verifies this), so
## method 11 needs no seed of its own and gives what it would give inside one_rep_ext().
one_rep_11 <- function(cell, r, out_dir, seed_base = cell$seed_base) {
  f <- file.path(out_dir, sprintf("cell%02d_%04d.rds", cell$cell, r))
  if (file.exists(f)) return(invisible(f))
  seed <- seed_base + 1000L * cell$cell + r
  set.seed(seed); sim <- simulate_ext(cell)
  dat <- sim$dat; resp <- as.matrix(dat[, ITEMS]); x <- dat$x
  t0 <- proc.time()[["elapsed"]]
  ir <- tryCatch(irt2pl_purified_est(resp, x), error = function(e) NULL)
  secs <- proc.time()[["elapsed"]] - t0
  res <- if (is.null(ir)) na4() else ir[c("stat", "p", "est", "se")]
  long <- data.frame(method = "irt2pl_purified", item = ITEMS, stat = res$stat, p = res$p, est = res$est,
                     se = res$se, true_shift = true_shift(cell), scale = "logit")
  info <- data.frame(block = cell$block, cell = cell$cell, rep = r, seed = seed, md5 = data_md5(dat),
                     irt2pl_passes = if (is.null(ir)) NA_integer_ else ir$passes,
                     secs_total = secs, secs_irt2pl_purified = secs, R = R.version.string,
                     mirt = as.character(utils::packageVersion("mirt")), stringsAsFactors = FALSE)
  out <- list(res = data.frame(cell = cell$cell, rep = r, seed = seed, long), info = info, broca = NULL)
  tmp <- paste0(f, ".tmp"); saveRDS(out, tmp); file.rename(tmp, f)
  invisible(f)
}

## One job, and a socket worker's start-up; both at top level, so a worker receives them without the
## caller's environment.
run_one <- function(j, rep_fun, out_dir, ...) tryCatch(rep_fun(j$cell, j$r, out_dir, ...),
                                                        error = function(e) message("job failed: ", conditionMessage(e)))
worker_init <- function(wd) { setwd(wd); source(file.path("R", "14_extension_run.R")); NULL }
## Windows (the laptop) cannot fork, so there each worker is a socket worker that sources this script;
## elsewhere forked workers (mclapply), as in the cloud run. options(p1.psock = TRUE) forces sockets.
run_jobs <- function(cells, reps, out_dir, cores, rep_fun = one_rep_ext, ...) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  jobs <- do.call(c, lapply(seq_len(nrow(cells)), function(i) lapply(reps, function(r) list(cell = cells[i, ], r = r))))
  jobs <- jobs[order(-vapply(jobs, function(j) j$cell$n_R + j$cell$n_F, 0))]     # large data sets first
  t0 <- Sys.time()
  if (cores > 1 && getOption("p1.psock", .Platform$OS.type == "windows")) {
    cl <- parallel::makePSOCKcluster(cores, outfile = ""); on.exit(parallel::stopCluster(cl))
    parallel::clusterCall(cl, worker_init, getwd())
    parallel::parLapplyLB(cl, jobs, run_one, rep_fun = rep_fun, out_dir = out_dir, ..., chunk.size = 1)
  } else
    parallel::mclapply(jobs, run_one, rep_fun = rep_fun, out_dir = out_dir, ..., mc.cores = cores, mc.preschedule = FALSE)
  as.numeric(Sys.time() - t0, units = "mins")
}

## ---- X1: data generation ------------------------------------------------------------------------
x1_check <- function() {
  set.seed(20261122L); n <- 1e6
  endorse_exact <- function(b, a, m) vapply(seq_along(b), function(j)
    integrate(function(t) plogis(a[j] * (t - b[j])) * dnorm(t, m, 1), -Inf, Inf, rel.tol = 1e-10)$value, 0)
  conf <- expand.grid(items = c("Rasch", "2PL"), group = c("R", "F"), mu = c(0, 0.5), dif = c(0, 0.8),
                      stringsAsFactors = FALSE)
  conf <- conf[!(conf$group == "R" & (conf$mu > 0 | conf$dif > 0)), ]          # reference: N(0, 1), no DIF
  rows <- lapply(seq_len(nrow(conf)), function(i) {
    cf <- conf[i, ]; a <- if (cf$items == "2PL") A_2PL else rep(1, 10)
    b <- B_REF - if (cf$group == "F" && cf$dif > 0) replace(numeric(10), DIF_ITEMS, cf$dif) else 0
    m <- if (cf$group == "F") -cf$mu else 0
    sim <- colMeans(respon_2pl(b, a, rnorm(n, m)))
    data.frame(cf, item = ITEMS, simulated = sim, exact = endorse_exact(b, a, m), diff = sim - endorse_exact(b, a, m))
  })
  end <- do.call(rbind, rows)
  ## 2PL slope recovery: marginal ML (normal theta, 121-point grid on [-6, 6]) on 1e5 simulees
  th <- rnorm(1e5); y <- respon_2pl(B_REF, A_2PL, th)
  key <- apply(y, 1, paste, collapse = ""); tab <- table(key)
  pat <- do.call(rbind, lapply(strsplit(names(tab), ""), as.integer)); cnt <- as.vector(tab)
  q <- seq(-6, 6, length.out = 121); w <- dnorm(q); w <- w / sum(w)
  nll <- function(par) {
    a <- par[1:10]; b <- par[11:20]
    P <- plogis(sweep(outer(q, b, "-"), 2, a, "*"))                 # nodes x items
    lp <- pat %*% t(log(P)) + (1 - pat) %*% t(log(1 - P))           # patterns x nodes
    mx <- apply(lp, 1, max)
    -sum(cnt * (mx + log(drop(exp(lp - mx) %*% w))))
  }
  fit <- optim(c(rep(1, 10), rep(0, 10)), nll, method = "BFGS", control = list(maxit = 1000, reltol = 1e-12))
  slopes <- data.frame(item = ITEMS, true_a = A_2PL, est_a = fit$par[1:10], diff = fit$par[1:10] - A_2PL,
                       true_b = B_REF, est_b = fit$par[11:20])
  list(endorse = end, slopes = slopes, convergence = fit$convergence,
       pass_endorse = all(abs(end$diff) <= .002), pass_slopes = all(abs(slopes$diff) <= .05) && fit$convergence == 0)
}

## ---- X2: checksums --------------------------------------------------------------------------------
x2_check <- function(reps = 1:300) {
  cells <- ext_cells()
  md5_of <- function(cell, r, base) { set.seed(base + 1000L * cell$cell + r); data_md5(simulate_ext(cell)$dat) }
  ck <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
    cl <- cells[i, ]
    data.frame(block = cl$block, cell = cl$cell, rep = reps, seed = cl$seed_base + 1000L * cl$cell + reps,
               md5 = vapply(reps, function(r) md5_of(cl, r, cl$seed_base), ""),
               md5_again = vapply(reps, function(r) md5_of(cl, r, cl$seed_base), ""), stringsAsFactors = FALSE)
  }))
  ## overlap with P0: Block A replication r against P0's replication r + 3 (same cell, P0's seeds)
  A <- cells[cells$block == "A", ]
  ov <- do.call(rbind, lapply(seq_len(nrow(A)), function(i) {
    rr <- reps[reps + 3 <= 300]
    data.frame(cell = A$cell[i], rep = rr, same_as_p0_rep_plus3 =
                 ck$md5[ck$cell == A$cell[i]][match(rr, reps)] == vapply(rr + 3, function(r) md5_of(A[i, ], r, SEED_P0), ""))
  }))
  list(checksums = ck, regeneration_identical = all(ck$md5 == ck$md5_again),
       unique_within_p1 = !anyDuplicated(ck$md5), overlap_p0 = ov)
}

## ---- X2 on the laptop: every data set's MD5 against the cloud's checksums.csv --------------------
## Protocol section 7, X2: data set (c, r) has the same checksum on regeneration and on both machines
## (cloud R 4.3.3, laptop R 4.5.1). Seeds are part of the key, so a seed difference is a mismatch.
x2_laptop <- function(reps = 1:300, file = file.path(OUT, "checksums.csv")) {
  cloud <- read.csv(file, stringsAsFactors = FALSE)
  cloud <- cloud[cloud$rep %in% reps, ]
  r <- x2_check(reps)
  m <- merge(cloud, r$checksums[, c("block", "cell", "rep", "seed", "md5")], by = c("block", "cell", "rep", "seed"),
             suffixes = c("_cloud", "_laptop"), all = TRUE)
  m$same <- !is.na(m$md5_cloud) & !is.na(m$md5_laptop) & m$md5_cloud == m$md5_laptop
  list(compared = nrow(m), matched = sum(m$same), mismatches = m[!m$same, ], cloud_rows = nrow(cloud),
       regeneration_identical = r$regeneration_identical, overlap_p0 = r$overlap_p0,
       pass = all(m$same) && nrow(m) == nrow(cloud) && r$regeneration_identical)
}

## ---- X3: code check against P0's stored statistics ---------------------------------------------
x3_check <- function(cores, reps = 1:20, out_dir = file.path(OUT, "x3_runs")) {
  cells <- ext_cells(); A <- cells[cells$block == "A", ]
  mins <- run_jobs(A, reps, out_dir, cores, seed_base = SEED_P0, ext = FALSE)
  new <- do.call(rbind, lapply(list.files(out_dir, "\\.rds$", full.names = TRUE), function(f) readRDS(f)$res))
  old <- readRDS(file.path("results", "power_study", "replications.rds"))
  old <- old[old$rep %in% reps & old$method != "difLRT", ]
  old$method <- as.character(old$method); old$item <- as.character(old$item)
  m <- merge(old, new[, c("cell", "rep", "method", "item", "stat", "p")], by = c("cell", "rep", "method", "item"),
             suffixes = c("_p0", "_new"), all = TRUE)
  m$stat_new_r <- round(m$stat_new, 4); m$p_new_r <- signif(m$p_new, 4)
  same <- function(a, b) (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & abs(a - b) <= 1e-12 * pmax(1, abs(a)))
  m$stat_ok <- same(m$stat_p0, m$stat_new_r); m$p_ok <- same(m$p_p0, m$p_new_r)
  by_method <- aggregate(cbind(rows = 1, stat_ok, p_ok, missing_new = is.na(stat_new) & !is.na(stat_p0)) ~ method,
                         data = transform(m, stat_ok = as.integer(stat_ok), p_ok = as.integer(p_ok)), FUN = sum, na.action = na.pass)
  list(by_method = by_method, mismatches = m[!(m$stat_ok & m$p_ok), ], minutes = mins,
       pass = all(m$stat_ok & m$p_ok) && nrow(m) == nrow(old))
}

## ---- Extended code check: Block A replication r against P0's stored replication r + 3 ----------
## The registered Block A seeds regenerate P0's data sets (x2_log.txt), so methods 1-10 must
## reproduce P0's stored statistics for r <= 297. Statistics only; no rate is computed.
P0_METHODS <- c("oracle_theta", "mimic2011", "mh_purified", "cml_purified", "cml_robust5", "cml_robust3",
                "cml_oracle", "mimic_msp", "anchortest", "bundle")
x3_extended <- function(dir) {
  fs <- list.files(dir, "^cell(0[1-9]|[1-3][0-9]|40)_[0-9]+\\.rds$", full.names = TRUE)
  new <- do.call(rbind, lapply(fs, function(f) { d <- readRDS(f)$res; d[d$rep <= 297 & d$method %in% P0_METHODS,
                                                                       c("cell", "rep", "method", "item", "stat", "p")] }))
  new$rep <- new$rep + 3L
  old <- readRDS(file.path("results", "power_study", "replications.rds"))
  old <- old[old$method != "difLRT", ]; old$method <- as.character(old$method); old$item <- as.character(old$item)
  m <- merge(new, old, by = c("cell", "rep", "method", "item"), suffixes = c("_new", "_p0"), all.x = TRUE)
  same <- function(a, b) (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & abs(a - b) <= 1e-12 * pmax(1, abs(a)))
  ok <- same(m$stat_p0, round(m$stat_new, 4)) & same(m$p_p0, signif(m$p_new, 4))
  list(rows = nrow(m), replications = length(fs), mismatches = m[!ok, ], pass = all(ok))
}

## ---- Combine the replication files into tracked, compact outputs (no rate is computed) -----------
## res: stat rounded to 4 decimals, p to 4 significant digits (as P0), est and se to 5 decimals.
## BROCA: the protocol's flag (95% interval excludes 0) is computed before rounding.
combine_runs <- function(dir, out_dir = OUT, prefix = "replications") {
  fs <- list.files(dir, "\\.rds$", full.names = TRUE)
  obj <- lapply(fs, readRDS)
  res <- do.call(rbind, lapply(obj, function(o) o$res[, setdiff(names(o$res), "seed")]))
  res$stat <- round(res$stat, 4); res$p <- signif(res$p, 4); res$est <- round(res$est, 5); res$se <- round(res$se, 5)
  for (v in c("method", "item", "scale")) res[[v]] <- factor(res[[v]])
  infos <- lapply(obj, `[[`, "info"); cols <- unique(unlist(lapply(infos, names)))
  info <- do.call(rbind, lapply(infos, function(i) { i[setdiff(cols, names(i))] <- NA; i[cols] }))
  br <- do.call(rbind, lapply(obj, `[[`, "broca"))
  if (!is.null(br)) {
    br$flag_interval <- br$lo > 0 | br$hi < 0
    num <- vapply(br, is.numeric, TRUE) & !names(br) %in% c("cell", "rep"); br[num] <- lapply(br[num], round, 5)
  }
  saveRDS(res, file.path(out_dir, paste0(prefix, ".rds")), compress = "xz")
  write.csv(info, file.path(out_dir, paste0(prefix, "_info.csv")), row.names = FALSE)
  if (!is.null(br)) saveRDS(br, file.path(out_dir, paste0(prefix, "_broca.rds")), compress = "xz")
  c(files = length(fs), rows = nrow(res))
}

## ---- Method 11 code check (laptop, before the pilot): 6 data sets that are not analysis data -------
## Seeds 1000c + r (seed_base 0), far from every registered seed. First one bare fit, so that an error
## shows its message (irt2pl_purified_est() turns item errors into NA). Then method 11 on each data
## set: time, passes, items without a result, mirt's warnings, estimates beside the true shifts. Last,
## one data set refitted under two RNG states: identical results mean mirt draws no random numbers.
## A code check on non-analysis data; no rate is computed.
check11 <- function(cells = c(1L, 42L, 60L), reps = 1:2) {
  cl <- ext_cells(); warn <- character(0)
  data_of <- function(c, r) { set.seed(1000L * c + r); simulate_ext(cl[cl$cell == c, ])$dat }
  d <- data_of(cells[1], reps[1])
  bare <- irt2pl_lr_one(d[, ITEMS], factor(ifelse(d$x == 0, "R", "F"), levels = c("R", "F")), seq_len(10), 1L)
  rows <- list()
  for (c in cells) for (r in reps) {
    d <- data_of(c, r); w0 <- length(warn); t0 <- proc.time()[["elapsed"]]
    ir <- withCallingHandlers(irt2pl_purified_est(as.matrix(d[, ITEMS]), d$x), warning = function(w) {
      warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") })
    rows[[length(rows) + 1]] <- data.frame(cell = c, rep = r, seed = 1000L * c + r, item = ITEMS,
                                           true_shift = true_shift(cl[cl$cell == c, ]), est = ir$est, se = ir$se,
                                           stat = ir$stat, p = ir$p, passes = ir$passes, warnings = length(warn) - w0,
                                           secs = proc.time()[["elapsed"]] - t0)
  }
  tab <- do.call(rbind, rows)
  d <- data_of(cells[1], reps[1])
  set.seed(1); a <- suppressWarnings(irt2pl_purified_est(as.matrix(d[, ITEMS]), d$x))
  set.seed(2); b <- suppressWarnings(irt2pl_purified_est(as.matrix(d[, ITEMS]), d$x))
  list(bare = bare, table = tab, warnings = table(warn), deterministic = identical(a, b),
       pass = all(is.finite(bare[1:2])) && !anyNA(tab[, c("stat", "est")]) && identical(a, b))
}

## ---- Method 11: combine the laptop's files; add their rows to replications.rds --------------------
## Writes replications_mirt.rds and replications_mirt_info.csv (as combine_runs). The rows go into
## replications.rds only if every replication's MD5 matches checksums.csv (X2) and all 60 cells have
## replications 1..k for one k (300, or 100 under protocol section 7). Earlier irt2pl_purified rows
## are replaced; the cloud's rows are kept as they are.
combine11 <- function(dir = file.path(OUT, "runs_mirt"), out_dir = OUT, in_dir = OUT) {
  n <- combine_runs(dir, out_dir, prefix = "replications_mirt")
  info <- read.csv(file.path(out_dir, "replications_mirt_info.csv"), stringsAsFactors = FALSE)
  ck <- read.csv(file.path(in_dir, "checksums.csv"), stringsAsFactors = FALSE)
  md5_ok <- info$md5 == ck$md5[match(paste(info$cell, info$rep), paste(ck$cell, ck$rep))]
  md5_ok <- !is.na(md5_ok) & md5_ok
  k <- table(factor(info$cell, levels = ext_cells()$cell))
  complete <- all(k > 0) && length(unique(as.vector(k))) == 1 &&
    all(tapply(info$rep, info$cell, function(r) setequal(r, seq_len(max(r)))))
  merged <- all(md5_ok) && complete
  if (merged) {
    x <- readRDS(file.path(in_dir, "replications.rds")); m11 <- readRDS(file.path(out_dir, "replications_mirt.rds"))
    stopifnot(identical(names(x), names(m11)))
    x <- rbind(x[x$method != "irt2pl_purified", ], m11); rownames(x) <- NULL
    saveRDS(x, file.path(out_dir, "replications.rds"), compress = "xz")
  }
  list(files = n[["files"]], rows = n[["rows"]], md5_mismatches = sum(!md5_ok), cells = sum(k > 0),
       reps_per_cell = sort(unique(as.vector(k[k > 0]))), complete = complete, merged = merged,
       items_without_result = sum(is.na(readRDS(file.path(out_dir, "replications_mirt.rds"))$stat)))
}

## ---- Pilot report: timing and fit failures only. No p-value, flag or estimate is read. -----------
pilot_report <- function(dir, full_reps = 300, cores = 4) {
  fs <- list.files(dir, "\\.rds$", full.names = TRUE)
  obj <- lapply(fs, readRDS)
  ## 2PL cells have one more timing column (oracle_theta_a): align columns before binding
  infos <- lapply(obj, function(o) o$info)
  cols <- unique(unlist(lapply(infos, names)))
  info <- do.call(rbind, lapply(infos, function(i) { i[setdiff(cols, names(i))] <- NA; i[cols] }))
  info <- info[, c("block", "cell", "rep", grep("^secs_", cols, value = TRUE),     # run11 files: method 11 only
                   intersect(c("msp_passes", "lr_passes", "irt2pl_passes", "robust5_fallback", "robust3_fallback"), cols))]
  ## completion: a method "returns a result" in a replication unless all its item statistics are NA
  comp <- do.call(rbind, lapply(obj, function(o) {
    d <- o$res[, c("cell", "rep", "method", "stat")]
    aggregate(cbind(n_na = is.na(stat), n = 1) ~ cell + rep + method, data = d, FUN = sum, na.action = na.pass) }))
  comp$returned <- comp$n_na < comp$n
  ## BROCA: R-hat only (fit failure = R-hat > 1.05 or no fit)
  br <- do.call(rbind, lapply(obj, function(o) if (!is.null(o$broca)) o$broca[, c("cell", "rep", "item", "rhat", "fail")]))
  cells <- ext_cells()
  secs_cols <- grep("^secs_", names(info), value = TRUE)
  tm <- aggregate(info[, secs_cols], by = list(cell = info$cell), FUN = function(v) mean(v, na.rm = TRUE))
  tm <- merge(cells[, c("block", "cell", "n_R", "n_F", "items")], tm, by = "cell")
  proj <- data.frame(method = sub("^secs_", "", secs_cols),
                     pilot_cpu_hours = vapply(secs_cols, function(s) sum(info[[s]], na.rm = TRUE), 0) / 3600,
                     full_cpu_hours = vapply(secs_cols, function(s) sum(tm[[s]], na.rm = TRUE), 0) * full_reps / 3600)
  proj[[sprintf("full_wall_hours_%dcores", cores)]] <- proj$full_cpu_hours / cores
  fails <- aggregate(cbind(reps = 1, returned = returned, partial_na = n_na > 0 & returned) ~ cell + method,
                     data = comp, FUN = sum)
  fails$returned_share <- fails$returned / fails$reps
  bfail <- if (is.null(br)) NULL else aggregate(cbind(fits = 1, rhat_fail = fail, rhat_max = rhat) ~ cell,
                                                data = transform(br, fail = as.integer(fail)),
                                                FUN = function(v) if (all(v %in% 0:1)) sum(v) else max(v, na.rm = TRUE), na.action = na.pass)
  has <- function(v) v %in% names(info)
  other <- c(if (has("msp_passes")) c(msp_passes_na = sum(is.na(info$msp_passes))),
             if (has("robust5_fallback")) c(robust5_fallbacks = sum(info$robust5_fallback),
                                            robust3_fallbacks = sum(info$robust3_fallback)),
             if (has("lr_passes")) c(lr_passes_max = max(info$lr_passes, na.rm = TRUE)),
             if (has("irt2pl_passes") && any(!is.na(info$irt2pl_passes)))    # the cloud's files: all NA
               c(irt2pl_passes_na = sum(is.na(info$irt2pl_passes)),
                                         irt2pl_passes_max = max(info$irt2pl_passes, na.rm = TRUE)))
  list(files = length(fs), timing_by_cell = tm, projection = proj, completion = fails, broca_rhat = bfail, other = other)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  mode <- if (length(args)) args[1] else "run"
  dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
  if (mode == "run") {
    cores <- if (length(args) >= 2) as.integer(args[2]) else 4L
    reps <- seq_len(if (length(args) >= 3) as.integer(args[3]) else 300L)
    cells <- ext_cells()
    if (length(args) >= 4 && args[4] != "all") cells <- cells[cells$cell %in% as.integer(strsplit(args[4], ",")[[1]]), ]
    out_dir <- if (length(args) >= 5) args[5] else file.path(OUT, "runs")
    use_mirt <- length(args) >= 6 && args[6] == "mirt"
    if (use_mirt && !requireNamespace("mirt", quietly = TRUE)) stop("argument `mirt` needs the mirt package")
    cat(sprintf("P1 extension: %d cells x %d replications, %d cores, mirt = %s -> %s\n",
                nrow(cells), length(reps), cores, use_mirt, out_dir))
    mins <- run_jobs(cells, reps, out_dir, cores, use_mirt = use_mirt)
    cat(sprintf("Done in %.1f min\n", mins))
    print(sessionInfo())
  }
  if (mode == "x1") {
    t0 <- Sys.time(); r <- x1_check()
    write.csv(r$endorse, file.path(OUT, "x1_endorsement.csv"), row.names = FALSE)
    write.csv(r$slopes, file.path(OUT, "x1_slopes.csv"), row.names = FALSE)
    msg <- c(sprintf("X1 endorsement: max |simulated - exact| = %.5f over %d group x item rates (criterion .002): %s",
                     max(abs(r$endorse$diff)), nrow(r$endorse), if (r$pass_endorse) "PASS" else "FAIL"),
             sprintf("X1 slopes: max |a_hat - a| = %.4f (criterion .05), optim convergence %d: %s",
                     max(abs(r$slopes$diff)), r$convergence, if (r$pass_slopes) "PASS" else "FAIL"),
             sprintf("minutes: %.1f", as.numeric(Sys.time() - t0, units = "mins")))
    writeLines(msg); writeLines(msg, file.path(OUT, "x1_log.txt"))
  }
  if (mode == "x2") {
    t0 <- Sys.time(); r <- x2_check()
    write.csv(r$checksums[, c("block", "cell", "rep", "seed", "md5")], file.path(OUT, "checksums.csv"), row.names = FALSE)
    write.csv(ext_cells(), file.path(OUT, "cells.csv"), row.names = FALSE)
    ov <- r$overlap_p0
    msg <- c(sprintf("X2 regeneration: %d data sets, identical on regeneration: %s", nrow(r$checksums),
                     if (r$regeneration_identical) "PASS" else "FAIL"),
             sprintf("X2 all %d P1 data sets distinct: %s", nrow(r$checksums), r$unique_within_p1),
             sprintf("Seed overlap: Block A replication r equals P0 replication r + 3 (same cell) in %d of %d comparisons",
                     sum(ov$same_as_p0_rep_plus3), nrow(ov)),
             sprintf("minutes: %.1f", as.numeric(Sys.time() - t0, units = "mins")))
    writeLines(msg); writeLines(msg, file.path(OUT, "x2_log.txt"))
  }
  if (mode == "x3") {
    cores <- if (length(args) >= 2) as.integer(args[2]) else 4L
    reps <- seq_len(if (length(args) >= 3) as.integer(args[3]) else 20L)
    r <- x3_check(cores, reps)
    write.csv(r$by_method, file.path(OUT, "x3_by_method.csv"), row.names = FALSE)
    if (nrow(r$mismatches)) write.csv(r$mismatches, file.path(OUT, "x3_mismatches.csv"), row.names = FALSE)
    msg <- c(sprintf("X3 code check (P0 seeds, %d Block A cells x %d replications, methods 1-10): %s",
                     40L, length(reps), if (r$pass) "PASS" else "FAIL"),
             capture.output(print(r$by_method, row.names = FALSE)),
             sprintf("mismatching rows: %d; minutes: %.1f", nrow(r$mismatches), r$minutes))
    writeLines(msg); writeLines(c(msg, capture.output(sessionInfo())), file.path(OUT, "x3_log.txt"))
  }
  if (mode == "pilot_report") {
    dir <- if (length(args) >= 2) args[2] else file.path(OUT, "pilot_runs")
    pf <- if (length(args) >= 3) args[3] else "pilot"            # "run" for the full run's report; "mirt_pilot" on the laptop
    cores <- if (length(args) >= 4) as.integer(args[4]) else 4L  # the laptop: the cores run11 will use
    r <- pilot_report(dir, cores = cores)
    write.csv(r$timing_by_cell, file.path(OUT, paste0(pf, "_timing_by_cell.csv")), row.names = FALSE)
    write.csv(r$projection, file.path(OUT, paste0(pf, "_projection.csv")), row.names = FALSE)
    write.csv(r$completion, file.path(OUT, paste0(pf, "_completion.csv")), row.names = FALSE)
    if (!is.null(r$broca_rhat)) write.csv(r$broca_rhat, file.path(OUT, paste0(pf, "_broca_rhat.csv")), row.names = FALSE)
    pr <- r$projection; wall <- sprintf("full_wall_hours_%dcores", cores)
    pr$pilot_cpu_hours <- round(pr$pilot_cpu_hours, 3); pr$full_cpu_hours <- round(pr$full_cpu_hours, 2)
    pr[[wall]] <- round(pr[[wall]], 2)
    msg <- c(sprintf("Pilot report: %d replication files in %s (timing and failures only; no rates read)", r$files, dir),
             capture.output(print(pr, row.names = FALSE)),
             sprintf("Lowest share of replications returning a result, by method (X4 criterion .99):"),
             capture.output(print(aggregate(returned_share ~ method, data = r$completion, FUN = min), row.names = FALSE)),
             capture.output(print(r$other)))
    if ("irt2pl_purified" %in% r$projection$method) {           # protocol section 7: the 48-hour rule, timing alone
      h <- r$projection[[wall]][r$projection$method == "irt2pl_purified"]
      msg <- c(msg, sprintf(paste("Method 11 (mirt): %.1f wall hours projected for 300 replications per condition on %d cores",
                                  "(%.1f h for 100). Protocol section 7, more than 48 h -> 100 replications: run %d."),
                            h, cores, h / 3, if (h > 48) 100L else 300L))
    }
    writeLines(msg); writeLines(msg, file.path(OUT, paste0(pf, "_log.txt")))
  }
  if (mode == "x2laptop") {
    t0 <- Sys.time(); r <- x2_laptop()
    if (nrow(r$mismatches)) write.csv(r$mismatches, file.path(OUT, "x2_laptop_mismatches.csv"), row.names = FALSE)
    rng <- paste(RNGkind(), collapse = "/")
    msg <- c(sprintf("X2 laptop (%s, RNG %s): %d data sets, identical on regeneration: %s", R.version.string, rng,
                     r$cloud_rows, if (r$regeneration_identical) "PASS" else "FAIL"),
             sprintf("X2 laptop vs cloud (results/power_extension/checksums.csv, R 4.3.3): %d of %d MD5s match: %s",
                     r$matched, r$cloud_rows, if (r$pass) "PASS" else "FAIL"),
             sprintf("Seed overlap: Block A replication r equals P0 replication r + 3 (same cell) in %d of %d comparisons",
                     sum(r$overlap_p0$same_as_p0_rep_plus3), nrow(r$overlap_p0)),
             sprintf("minutes: %.1f", as.numeric(Sys.time() - t0, units = "mins")))
    writeLines(msg); writeLines(c(msg, capture.output(sessionInfo())), file.path(OUT, "x2_laptop_log.txt"))
  }
  if (mode %in% c("check11", "run11") && !requireNamespace("mirt", quietly = TRUE))
    stop("method 11 needs the mirt package: install.packages(\"mirt\")")
  if (mode == "check11") {
    t0 <- Sys.time(); r <- check11()
    write.csv(r$table, file.path(OUT, "mirt_check11.csv"), row.names = FALSE)
    by_set <- do.call(rbind, lapply(split(r$table, paste(r$table$cell, r$table$rep)), function(s)
      data.frame(cell = s$cell[1], rep = s$rep[1], secs = round(s$secs[1], 1), passes = s$passes[1],
                 warnings = s$warnings[1], items_na = sum(is.na(s$stat)),
                 true_shift = paste(sprintf("%.1f", s$true_shift), collapse = " "),
                 est_i1_to_i10 = paste(sprintf("%.2f", s$est), collapse = " "))))
    msg <- c(sprintf("Method 11 code check (%s, mirt %s; 6 non-analysis data sets, seeds 1000c + r): %s", R.version.string,
                     utils::packageVersion("mirt"), if (r$pass) "PASS" else "FAIL"),
             sprintf("Bare fit (cell 1, item i1, all items anchors): z = %.3f, est = %.3f, se = %.3f",
                     r$bare[1], r$bare[2], r$bare[3]),
             sprintf("Same result under two RNG states (mirt draws no random numbers): %s", r$deterministic),
             capture.output(print(by_set[order(by_set$cell, by_set$rep), ], row.names = FALSE)),
             "mirt warnings (count):", if (length(r$warnings)) capture.output(print(r$warnings)) else "none",
             sprintf("minutes: %.1f", as.numeric(Sys.time() - t0, units = "mins")))
    writeLines(msg); writeLines(c(msg, capture.output(sessionInfo())), file.path(OUT, "mirt_check11_log.txt"))
  }
  if (mode == "run11") {
    cores <- if (length(args) >= 2) as.integer(args[2]) else 4L
    reps <- seq_len(if (length(args) >= 3) as.integer(args[3]) else 300L)
    cells <- ext_cells()
    if (length(args) >= 4 && args[4] != "all") cells <- cells[cells$cell %in% as.integer(strsplit(args[4], ",")[[1]]), ]
    out_dir <- if (length(args) >= 5) args[5] else file.path(OUT, "runs_mirt")
    cat(sprintf("P1 extension, method 11 only: %d cells x %d replications, %d cores -> %s\n",
                nrow(cells), length(reps), cores, out_dir))
    mins <- run_jobs(cells, reps, out_dir, cores, rep_fun = one_rep_11)
    cat(sprintf("Done in %.1f min\n", mins))
    writeLines(c(sprintf("run11: %d cells x %d replications, %d cores, %.1f min -> %s", nrow(cells), length(reps), cores, mins, out_dir),
                 capture.output(sessionInfo())), file.path(OUT, paste0(basename(out_dir), "_sessionInfo.txt")))
  }
  if (mode == "combine11") {
    dir <- if (length(args) >= 2) args[2] else file.path(OUT, "runs_mirt")
    r <- combine11(dir)
    msg <- c(sprintf("combine11: %d files, %d rows -> replications_mirt.rds, replications_mirt_info.csv", r$files, r$rows),
             sprintf("MD5 against checksums.csv (X2): %d mismatches; cells %d of 60, replications per cell %s, complete: %s",
                     r$md5_mismatches, r$cells, paste(r$reps_per_cell, collapse = ","), r$complete),
             sprintf("Items without a result (all replications): %d", r$items_without_result),
             if (r$merged) "Rows added to replications.rds (earlier irt2pl_purified rows replaced). Next: Rscript R/15_extension_summary.R"
             else "NOT added to replications.rds (MD5 mismatch or incomplete run); replications.rds unchanged")
    writeLines(msg); writeLines(msg, file.path(OUT, "replications_mirt_log.txt"))
  }
  if (mode == "x3ext") {
    dir <- if (length(args) >= 2) args[2] else file.path(OUT, "runs")
    r <- x3_extended(dir)
    if (nrow(r$mismatches)) write.csv(r$mismatches, file.path(OUT, "x3ext_mismatches.csv"), row.names = FALSE)
    msg <- sprintf("X3 extended (Block A replication r vs P0 replication r + 3, r <= 297, methods 1-10): %s; %d replication files, %d rows, %d mismatches",
                   if (r$pass) "PASS" else "FAIL", r$replications, r$rows, nrow(r$mismatches))
    writeLines(msg); writeLines(msg, file.path(OUT, "x3ext_log.txt"))
  }
  if (mode == "combine") {
    dir <- if (length(args) >= 2) args[2] else file.path(OUT, "runs")
    od <- if (length(args) >= 3) args[3] else OUT
    print(combine_runs(dir, od))
  }
}
