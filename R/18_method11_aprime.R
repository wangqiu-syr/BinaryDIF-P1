## =============================================================================
## 18_method11_aprime.R
## P1 S2: the A' rerun of method 11 (2PL multiple-group IRT likelihood-ratio test, purified anchor),
## replications 1-100 of all 60 cells. Specification, written and committed before any run on study
## seeds: results/power_extension/m11_aprime/2026-12-06_aprime_specification.md (consensus
## from_code/2026-12-06_p1-review-consensus.md, section 7; decisions 2, 7, 8).
##
## Code base: main's method 11 code (R/power/extension_methods.R, irt2pl_lr_one() and
## irt2pl_purified_est(); the code behind aded6fc, cache c59619b). It is not edited; this file
## repeats its models, mirt calls and purification loop line for line and adds outputs:
##   est  = d_F - d_R (studied item's intercepts in the final-pass augmented fit m1), its Wald SE
##          from m1's information matrix, stat = sign(d_F - d_R) * sqrt(LR);
##   per pass: the anchor, each item's flag, m1's slopes and intercepts (all items, both groups),
##   the focal mean and variance, per-fit convergence, the raw LR; the final anchor; distinct
##   non-converged fits.
## Guard (decision 7, cloud): per replication, the old-signed statistic sign(est_old) * sqrt(LR) and
## p must be identical() to the cloud run's unrounded values (results/power_extension/m11_runs/,
## rebuilt by `Rscript R/16_method11.R restore`), and the number of purification passes must equal
## its irt2pl_passes. A mismatch writes STOP (no job starts after it) and is reported, not fixed.
## `guard` mode adds the decision check against the laptop rows (replications.rds).
##
## Run from the repository root:
##   Rscript R/18_method11_aprime.R unit                     # non-study seeds, large delta: sign and scale
##   Rscript R/18_method11_aprime.R test                     # 2 data sets (cells 46, 59, rep 1) + guard
##   Rscript R/18_method11_aprime.R pilot [cores]            # rep 1 of each of the 60 cells + guard
##   Rscript R/18_method11_aprime.R run   [cores] [minutes]  # reps 1-100; no job starts after `minutes`
##   Rscript R/18_method11_aprime.R guard [pilot|run]        # exact guard + laptop decision check, report
##   Rscript R/18_method11_aprime.R checkpoint               # pack new runs/ files into checkpoint/ (tracked)
##   Rscript R/18_method11_aprime.R restore                  # unpack checkpoint/ into runs/ (new machine)
##   Rscript R/18_method11_aprime.R combine                  # replications_m11_aprime.rds and info files
## =============================================================================
ROOT <- normalizePath(".")
OUT <- file.path("results", "power_extension")
AP <- file.path(OUT, "m11_aprime")
CLOUD_RUNS <- file.path(OUT, "m11_runs")            # the cloud run's unrounded files (R/16 restore)
MODE <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(file.exists(file.path(OUT, "checksums.csv")), file.exists(file.path("R", "power", "extension_methods.R")))

setup_worker <- function(root) {
  setwd(root)
  source(file.path("R", "power", "extension_methods.R"))
  assign("ITEMS", paste0("i", 1:10), envir = globalenv())
  ck <- utils::read.csv(file.path("results", "power_extension", "checksums.csv"), stringsAsFactors = FALSE)
  assign("CK", stats::setNames(ck$md5, paste(ck$cell, ck$rep)), envir = globalenv())
  suppressPackageStartupMessages(library(mirt))
  invisible(TRUE)
}
setup_worker(ROOT)

## ---- A' method 11 -------------------------------------------------------------------------------
## The model syntax and the multipleGroup() call are main's irt2pl_lr_one() verbatim.
ap_syn <- function(n, eq_a, eq_d) mirt::mirt.model(paste0(
  "F = 1-", n, "\n",
  "CONSTRAINB = (", paste(eq_a, collapse = ","), ", a1)",
  if (length(eq_d)) paste0(", (", paste(eq_d, collapse = ","), ", d)") else ""))
ap_fit <- function(dat, grp, eq_a, eq_d, ...) mirt::multipleGroup(dat, ap_syn(ncol(dat), eq_a, eq_d), group = grp,
                                                              itemtype = "2PL", invariance = c("free_means", "free_var"),
                                                              verbose = FALSE, ...)
## one studied item j given anchor anc; `cache` holds compact fits m0 for the whole data set (as
## main); `fits` records every distinct fitted model (key "eq_a|eq_d") and whether it converged
ap_lr_one <- function(dat, grp, anc, j, cache, fits) {
  eq_d0 <- sort(union(setdiff(anc, j), j)); eq_d1 <- sort(setdiff(anc, j)); eq_a <- sort(union(setdiff(anc, j), j))
  key <- paste(eq_d0, collapse = ",")
  m0 <- if (exists(key, envir = cache, inherits = FALSE)) get(key, envir = cache) else ap_fit(dat, grp, eq_a, eq_d0)
  assign(key, m0, envir = cache)
  k0 <- paste(key, key, sep = "|"); assign(k0, isTRUE(mirt::extract.mirt(m0, "converged")), envir = fits)
  m1 <- ap_fit(dat, grp, eq_a, eq_d1)
  conv1 <- isTRUE(mirt::extract.mirt(m1, "converged"))
  assign(paste(paste(eq_a, collapse = ","), paste(eq_d1, collapse = ","), sep = "|"), conv1, envir = fits)
  lr_raw <- 2 * (mirt::extract.mirt(m1, "logLik") - mirt::extract.mirt(m0, "logLik"))
  lr <- max(0, lr_raw)                                   # decision 8: as run
  cf <- mirt::coef(m1, simplify = TRUE); cR <- cf[["R"]]$items; cF <- cf[["F"]]$items
  est_old <- (cF[j, "d"] - cR[j, "d"]) / cR[j, "a1"]
  est <- cF[j, "d"] - cR[j, "d"]
  list(v = c(stat_old = sign(est_old) * sqrt(lr), est_old = est_old,
             se_old = if (lr > 0) abs(est_old) / sqrt(lr) else NA_real_,
             stat = sign(est) * sqrt(lr), est = est, lr_raw = lr_raw,
             mean_F = unname(cf[["F"]]$means[1]), var_F = unname(cf[["F"]]$cov[1, 1]),
             conv0 = isTRUE(mirt::extract.mirt(m0, "converged")), conv1 = conv1),
       par = cbind(a_R = cR[, "a1"], d_R = cR[, "d"], a_F = cF[, "a1"], d_F = cF[, "d"]),
       m1 = m1, eq_a = eq_a, eq_d1 = eq_d1)
}
## Wald SE of d_F - d_R for item j in the final-pass fit m1: m1's model refitted with SE = TRUE
## (mirt's default SE.type, Oakes); the EM is deterministic, so its estimates must be identical to m1's.
## A failure (error, a non-finite entry, a variance <= 0, or estimates not identical to m1's) is a
## failed Wald SE: se = NA and the reason is stored.
ap_wald <- function(dat, grp, o, j) {
  warn <- character(0)
  ms <- tryCatch(withCallingHandlers(
    ap_fit(dat, grp, o$eq_a, o$eq_d1, SE = TRUE),
    warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") }),
    error = function(e) e)
  if (inherits(ms, "error")) return(list(se = NA_real_, fail = paste("error:", conditionMessage(ms)), warn = warn))
  sv <- mirt::mod2values(ms); s1 <- mirt::mod2values(o$m1)
  if (!identical(sv$value, s1$value)) return(list(se = NA_real_, fail = "estimates differ from m1", warn = warn))
  pn <- function(g) sv$parnum[sv$group == g & sv$item == ITEMS[j] & sv$name == "d"]
  V <- tryCatch(mirt::extract.mirt(ms, "vcov"), error = function(e) NULL)
  if (is.null(V)) return(list(se = NA_real_, fail = "no vcov", warn = warn))
  ix <- match(paste0("d.", c(pn("R"), pn("F"))), colnames(V))
  if (anyNA(ix)) return(list(se = NA_real_, fail = "d not in vcov", warn = warn))
  vv <- V[ix[1], ix[1]] + V[ix[2], ix[2]] - 2 * V[ix[1], ix[2]]
  if (!all(is.finite(V[ix, ix])) || !is.finite(vv) || V[ix[1], ix[1]] <= 0 || V[ix[2], ix[2]] <= 0 || vv <= 0)
    return(list(se = NA_real_, fail = "non-finite or non-positive variance", warn = warn))
  list(se = sqrt(vv), fail = "", warn = warn)
}
## purification loop: main's irt2pl_purified_est() verbatim (alpha .05, at most 10 iterations,
## stop on a repeated flag set or fewer than 2 anchor items), recording every pass
irt2pl_aprime_est <- function(resp, x, alpha = .05, nr_iter = 10) {
  dat <- as.data.frame(resp); names(dat) <- ITEMS
  grp <- factor(ifelse(x == 0, "R", "F"), levels = c("R", "F"))
  cache <- new.env(); fits <- new.env(); passes_log <- list()
  run <- function(anc) {
    o <- lapply(seq_len(ncol(resp)), function(j)
      tryCatch(ap_lr_one(dat, grp, anc, j, cache, fits), error = function(e) conditionMessage(e)))
    ok <- !vapply(o, is.character, NA)
    vn <- c("stat_old", "est_old", "se_old", "stat", "est", "lr_raw", "mean_F", "var_F", "conv0", "conv1")
    v <- t(vapply(o, function(z) if (is.list(z)) z$v else stats::setNames(rep(NA_real_, length(vn)), vn), numeric(length(vn))))
    stat_old <- unname(v[, "stat_old"])
    p <- 2 * pnorm(-abs(stat_old))
    list(anc = anc, o = o, v = v, p = p, err = ifelse(ok, "", vapply(o, function(z) if (is.character(z)) z else "", "")),
         old = res4(stat_old, p, unname(v[, "est_old"]), unname(v[, "se_old"])))
  }
  keep <- function(pr, fl) list(anchor = pr$anc, flags = fl, v = pr$v, p = pr$p, err = pr$err,
                                par = lapply(pr$o, function(z) if (is.list(z)) z$par else NULL))
  all <- seq_len(ncol(resp)); pr <- run(all); r <- pr$old; seen <- list(); it <- 0
  repeat {
    fl <- which(r$p < alpha)
    passes_log[[length(passes_log) + 1]] <- keep(pr, fl)
    if (!length(fl) || it >= nr_iter || any(vapply(seen, identical, TRUE, fl))) break
    seen[[length(seen) + 1]] <- fl; it <- it + 1
    anc <- setdiff(all, fl); if (length(anc) < 2) break
    pr <- run(anc); r <- pr$old
  }
  ## final pass: pr (the anchor that produced r)
  w <- lapply(seq_len(ncol(resp)), function(j)
    if (is.list(pr$o[[j]])) ap_wald(dat, grp, pr$o[[j]], j) else list(se = NA_real_, fail = "no fit", warn = character(0)))
  fl_fit <- unlist(as.list(fits));
  list(old = c(r, passes = it),
       new = res4(unname(pr$v[, "stat"]), pr$p, unname(pr$v[, "est"]), vapply(w, `[[`, 0, "se")),
       final = data.frame(item = ITEMS, lr_raw = unname(pr$v[, "lr_raw"]), mean_F = unname(pr$v[, "mean_F"]),
                          var_F = unname(pr$v[, "var_F"]), conv0 = as.logical(pr$v[, "conv0"]), conv1 = as.logical(pr$v[, "conv1"]),
                          se_fail = vapply(w, `[[`, "", "fail"), se_warn = vapply(w, function(z) paste(z$warn, collapse = " | "), ""),
                          fit_error = pr$err, stringsAsFactors = FALSE),
       final_anchor = pr$anc, passes_log = passes_log,
       fits = data.frame(model = names(fl_fit), converged = unname(fl_fit), stringsAsFactors = FALSE))
}

## ---- one replication ------------------------------------------------------------------------------
cloud_file <- function(cell, r) file.path(CLOUD_RUNS, sprintf("cell%02d_%04d.rds", cell, r))
guard_one <- function(cell, r, old) {
  cf <- cloud_file(cell, r)
  if (!file.exists(cf)) return(list(ok = FALSE, msg = sprintf("cell %d rep %d: cloud file missing", cell, r)))
  c0 <- readRDS(cf)
  s_ok <- identical(as.numeric(old$stat), as.numeric(c0$res$stat))
  p_ok <- identical(as.numeric(old$p), as.numeric(c0$res$p))
  n_ok <- identical(as.numeric(old$passes), as.numeric(c0$info$irt2pl_passes))
  list(ok = s_ok && p_ok && n_ok, stat_ok = s_ok, p_ok = p_ok, passes_ok = n_ok,
       est_old_identical = identical(as.numeric(old$est), as.numeric(c0$res$est)),
       se_old_identical = identical(as.numeric(old$se), as.numeric(c0$res$se)),
       msg = if (s_ok && p_ok && n_ok) "" else
         sprintf("GUARD FAIL cell %d rep %d: stat %s, p %s, passes %s (rerun %s, cloud %s)", cell, r, s_ok, p_ok, n_ok,
                 format(old$passes), format(c0$info$irt2pl_passes)))
}
ap_rep <- function(cell, r, out_dir) {
  f <- file.path(out_dir, sprintf("cell%02d_%04d.rds", cell$cell, r))
  if (file.exists(f)) return(invisible(f))
  seed <- cell$seed_base + 1000L * cell$cell + r
  set.seed(seed); sim <- simulate_ext(cell)
  md5 <- data_md5(sim$dat)
  if (!identical(md5, unname(CK[paste(cell$cell, r)])))
    stop(sprintf("X2 FAIL: cell %d rep %d MD5 %s differs from checksums.csv", cell$cell, r, md5))
  resp <- as.matrix(sim$dat[, ITEMS]); x <- sim$dat$x
  t0 <- proc.time()[["elapsed"]]
  ir <- tryCatch(irt2pl_aprime_est(resp, x), error = function(e) e)
  secs <- proc.time()[["elapsed"]] - t0
  if (inherits(ir, "error")) {
    g <- list(ok = FALSE, msg = sprintf("GUARD FAIL cell %d rep %d: replication error: %s", cell$cell, r, conditionMessage(ir)))
    ir <- NULL
  } else g <- guard_one(cell$cell, r, ir$old)
  ts <- true_shift(cell); a <- item_slopes(cell)
  nw <- if (is.null(ir)) na4() else ir$new
  od <- if (is.null(ir)) na4() else ir$old
  out <- list(
    res = data.frame(cell = cell$cell, rep = r, seed = seed, method = "irt2pl_purified_aprime", item = ITEMS,
                     stat = nw$stat, p = nw$p, est = nw$est, se = nw$se, true_shift = ts, true_d = a * ts,
                     scale = "2pl_intercept", stat_old = od$stat, est_old = od$est, se_old = od$se,
                     stringsAsFactors = FALSE),
    final = if (is.null(ir)) NULL else ir$final,
    passes_log = if (is.null(ir)) NULL else ir$passes_log,
    fits = if (is.null(ir)) NULL else ir$fits,
    guard = g,
    info = data.frame(block = cell$block, cell = cell$cell, rep = r, seed = seed, md5 = md5,
                      passes = if (is.null(ir)) NA_real_ else ir$old$passes,
                      final_anchor = if (is.null(ir)) NA_character_ else paste(ir$final_anchor, collapse = ","),
                      flag_sets = if (is.null(ir)) NA_character_ else
                        paste(vapply(ir$passes_log, function(z) paste0("{", paste(z$flags, collapse = ","), "}"), ""), collapse = " "),
                      fits_distinct = if (is.null(ir)) NA_integer_ else nrow(ir$fits),
                      fits_nonconverged = if (is.null(ir)) NA_integer_ else sum(!ir$fits$converged),
                      fit_errors_final = if (is.null(ir)) NA_integer_ else sum(nzchar(ir$final$fit_error)),
                      se_fail = if (is.null(ir)) NA_integer_ else sum(nzchar(ir$final$se_fail)),
                      lr_raw_neg = if (is.null(ir)) NA_integer_ else sum(ir$final$lr_raw < 0, na.rm = TRUE),
                      guard_ok = isTRUE(g$ok), secs = secs, R = R.version.string,
                      mirt = as.character(utils::packageVersion("mirt")), stringsAsFactors = FALSE))
  tmp <- sprintf("%s.%d.tmp", f, Sys.getpid()); saveRDS(out, tmp); file.rename(tmp, f)
  if (!isTRUE(g$ok)) { cat(g$msg, "\n", file = file.path(out_dir, "STOP"), append = TRUE) }
  invisible(f)
}

## all (cell, rep) jobs, largest data sets first, on a PSOCK cluster; finished files are skipped;
## no job starts after the deadline or once STOP exists (a guard failure)
run_jobs <- function(reps, out_dir, cores, deadline = Inf) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (file.exists(file.path(out_dir, "STOP"))) stop("STOP exists in ", out_dir, ": a guard failure; see that file")
  cells <- ext_cells()
  jobs <- do.call(c, lapply(seq_len(nrow(cells)), function(i) lapply(reps, function(r) list(cell = cells[i, ], r = r))))
  done <- vapply(jobs, function(j) file.exists(file.path(out_dir, sprintf("cell%02d_%04d.rds", j$cell$cell, j$r))), NA)
  jobs <- jobs[!done]
  jobs <- jobs[order(-vapply(jobs, function(j) j$cell$n_R + j$cell$n_F, 0))]
  one <- function(j, od, dl) {
    if (Sys.time() > dl || file.exists(file.path(od, "STOP"))) return("__deferred__")
    tryCatch({ ap_rep(j$cell, j$r, od); "" }, error = function(e) conditionMessage(e))
  }
  t0 <- Sys.time()
  if (cores > 1 && length(jobs)) {
    cl <- parallel::makeCluster(cores); on.exit(parallel::stopCluster(cl))
    parallel::clusterCall(cl, setup_worker, ROOT)
    parallel::clusterExport(cl, c("ap_syn", "ap_fit", "ap_lr_one", "ap_wald", "irt2pl_aprime_est", "cloud_file",
                                  "guard_one", "ap_rep", "AP", "CLOUD_RUNS"), envir = environment(ap_rep))
    msg <- parallel::parLapplyLB(cl, jobs, one, od = out_dir, dl = deadline)
  } else msg <- lapply(jobs, one, od = out_dir, dl = deadline)
  msg <- unlist(msg)
  list(minutes = as.numeric(Sys.time() - t0, units = "mins"), skipped = sum(done),
       finished = sum(!nzchar(msg)), deferred = sum(msg == "__deferred__"),
       errors = msg[nzchar(msg) & msg != "__deferred__"])
}

## exact guard over a folder + the decision check against the laptop rows
guard_report <- function(dir) {
  fs <- list.files(dir, "^cell.*\\.rds$", full.names = TRUE)
  obj <- lapply(fs, readRDS)
  info <- do.call(rbind, lapply(obj, `[[`, "info"))
  g <- do.call(rbind, lapply(obj, function(o) data.frame(cell = o$info$cell, rep = o$info$rep, ok = isTRUE(o$guard$ok),
    stat_ok = isTRUE(o$guard$stat_ok), p_ok = isTRUE(o$guard$p_ok), passes_ok = isTRUE(o$guard$passes_ok),
    est_old_identical = isTRUE(o$guard$est_old_identical), se_old_identical = isTRUE(o$guard$se_old_identical))))
  res <- do.call(rbind, lapply(obj, `[[`, "res"))
  lap <- readRDS(file.path(OUT, "replications.rds"))
  lap <- lap[lap$method == "irt2pl_purified", c("cell", "rep", "item", "p")]
  lap$item <- as.character(lap$item)
  m <- merge(res[, c("cell", "rep", "item", "p")], lap, by = c("cell", "rep", "item"), suffixes = c("_rerun", "_laptop"))
  dec_same <- (m$p_rerun < .05 & !is.na(m$p_rerun)) == (m$p_laptop < .05 & !is.na(m$p_laptop))
  c(sprintf("Folder %s: %d replication files (%d item rows)", dir, length(fs), nrow(res)),
    sprintf("Exact guard (identical() vs the cloud run's unrounded files, %s): %d of %d replications pass; stat %d, p %d, passes %d",
            CLOUD_RUNS, sum(g$ok), nrow(g), sum(g$stat_ok), sum(g$p_ok), sum(g$passes_ok)),
    sprintf("  (diagnostic, not part of the guard) old est identical in %d, old se identical in %d replications",
            sum(g$est_old_identical), sum(g$se_old_identical)),
    if (any(!g$ok)) c("  Failing replications:", utils::capture.output(print(utils::head(g[!g$ok, ], 20), row.names = FALSE))),
    sprintf("Decision check (two-sided p < .05) vs the laptop rows (replications.rds, irt2pl_purified): %d of %d item tests match (%d rows matched by key)",
            sum(dec_same), length(dec_same), nrow(m)),
    sprintf("Guard verdict: %s", if (all(g$ok) && all(dec_same) && nrow(m) == nrow(res)) "PASS" else "FAIL"),
    "",
    sprintf("Counts: distinct fits %d, non-converged %d; final-pass fit errors %d; Wald SE failures %d; raw LR < 0 in %d item tests",
            sum(info$fits_distinct, na.rm = TRUE), sum(info$fits_nonconverged, na.rm = TRUE),
            sum(info$fit_errors_final, na.rm = TRUE), sum(info$se_fail, na.rm = TRUE), sum(info$lr_raw_neg, na.rm = TRUE)),
    sprintf("Seconds per replication: mean %.1f, max %.1f", mean(info$secs), max(info$secs)))
}

## ---- unit test on synthetic data (non-study seeds, large delta) ---------------------------------
## Seeds 7770001-7770004; study seeds are 20261121/2 + 1000 c + r >= 20262122 (P0's >= 20261119).
unit_test <- function() {
  cells <- ext_cells()
  base <- cells[cells$cell == 59, ]                    # 2PL, 400+100 (largest), one-way
  rows <- list()
  for (k in 1:4) {
    cl <- base; cl$dif <- 1.5; cl$impact <- if (k %% 2) 0 else 0.5
    cl$direction <- if (k >= 3) "mixed" else "one-way"
    set.seed(7770000L + k); sim <- simulate_ext(cl)
    resp <- as.matrix(sim$dat[, ITEMS]); x <- sim$dat$x
    ir <- irt2pl_aprime_est(resp, x)
    td <- item_slopes(cl) * true_shift(cl)
    rows[[k]] <- data.frame(seed = 7770000L + k, direction = cl$direction, impact = cl$impact, item = ITEMS,
                            true_d = td, est = ir$new$est, se = ir$new$se, stat = ir$new$stat, p = ir$new$p,
                            est_old = ir$old$est, stat_old = ir$old$stat, se_fail = ir$final$se_fail,
                            passes = ir$old$passes, final_anchor = paste(ir$final_anchor, collapse = ","))
  }
  d <- do.call(rbind, rows)
  dif <- d$true_d != 0
  chk <- c(
    sign_est = all(sign(d$est[dif]) == sign(d$true_d[dif])),
    sign_stat = all(sign(d$stat[dif]) == sign(d$true_d[dif])),
    stat_sign_is_est_sign = all(sign(d$stat) == sign(d$est) | d$stat == 0, na.rm = TRUE),
    dif_items_flagged = all(d$p[dif] < .05),
    scale_dif_within_3se = all(abs(d$est[dif] - d$true_d[dif]) < 3 * d$se[dif]),
    scale_nodif_within_3se = mean(abs(d$est[!dif]) < 3 * d$se[!dif]) >= .9,
    se_present = all(!is.na(d$se)),
    est_equals_old_times_slope_sign = all(sign(d$est) == sign(d$est_old), na.rm = TRUE))
  list(d = d, chk = chk)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  mode <- if (length(args)) args[1] else "test"
  arg_int <- function(i, default) if (length(args) >= i) as.integer(args[i]) else default
  sess <- capture.output(sessionInfo())
  dir.create(AP, showWarnings = FALSE)
  need_cloud <- function() if (length(list.files(CLOUD_RUNS, "\\.rds$")) < 18000)
    stop("The cloud run's files are not in ", CLOUD_RUNS, ": run `Rscript R/16_method11.R restore` first")

  if (mode == "unit") {
    t0 <- Sys.time(); u <- unit_test()
    lines <- c("A' unit test: synthetic data, non-study seeds 7770001-7770004, cell 59's design (2PL, 400+100) with delta 1.5",
               sprintf("minutes: %.1f", as.numeric(Sys.time() - t0, units = "mins")),
               utils::capture.output(print(u$chk)), sprintf("Verdict: %s", if (all(u$chk)) "PASS" else "FAIL"), "",
               utils::capture.output(print(transform(u$d, est = round(est, 3), se = round(se, 3), stat = round(stat, 3),
                                                     p = signif(p, 3), est_old = round(est_old, 3), stat_old = round(stat_old, 3)),
                                           row.names = FALSE)), "", sess)
    writeLines(lines[1:(length(u$chk) + 4)]); writeLines(lines, file.path(AP, "unit_test.txt"))
  }

  if (mode %in% c("test", "pilot", "run")) {
    need_cloud()
    cores <- arg_int(2, max(1L, parallel::detectCores()))
    minutes <- if (mode == "run" && length(args) >= 3) as.numeric(args[3]) else Inf
    out_dir <- file.path(AP, switch(mode, test = "test_runs", pilot = "pilot_runs", run = "runs"))
    if (mode == "test") {
      cells <- ext_cells(); dir.create(out_dir, showWarnings = FALSE)
      t0 <- Sys.time()
      for (cc in c(46L, 59L)) ap_rep(cells[cells$cell == cc, ], 1L, out_dir)
      r <- list(minutes = as.numeric(Sys.time() - t0, units = "mins"), skipped = 0, finished = 2, deferred = 0, errors = character(0))
    } else {
      r <- run_jobs(if (mode == "pilot") 1L else 1:100, out_dir, cores, deadline = Sys.time() + minutes * 60)
    }
    n_files <- length(list.files(out_dir, "^cell.*\\.rds$"))
    msg <- c(sprintf("%s  A' %s on %d cores, start budget %s min: %.1f min; %d already done, %d finished, %d deferred, %d failed; %d files on disk%s",
                     format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), mode, cores, format(minutes), r$minutes,
                     r$skipped, r$finished, r$deferred, length(r$errors), n_files,
                     if (file.exists(file.path(out_dir, "STOP"))) "; STOP: GUARD FAILURE" else ""),
             if (length(r$errors)) c("First errors:", utils::head(unique(r$errors), 10)))
    writeLines(msg)
    lf <- file.path(AP, sprintf("%s_log.txt", mode))
    if (!file.exists(lf)) writeLines(c(sprintf("sessionInfo() of the %s:", mode), sess, "", "Chunks:"), lf)
    cat(msg, file = lf, sep = "\n", append = TRUE)
  }

  if (mode == "guard") {
    need_cloud()
    which_dir <- if (length(args) >= 2) args[2] else "run"
    dir <- file.path(AP, switch(which_dir, test = "test_runs", pilot = "pilot_runs", run = "runs"))
    lines <- c(sprintf("A' guard report, %s (%s)", which_dir, format(Sys.time(), "%Y-%m-%d %H:%M %Z")), guard_report(dir))
    if (file.exists(file.path(dir, "STOP"))) lines <- c(lines, "", "STOP file:", readLines(file.path(dir, "STOP")))
    writeLines(lines); writeLines(lines, file.path(AP, sprintf("guard_%s.txt", which_dir)))
  }

  if (mode == "checkpoint") {
    rd <- file.path(AP, "runs"); cd <- file.path(AP, "checkpoint")
    dir.create(cd, showWarnings = FALSE)
    mf <- file.path(cd, "manifest.csv")
    man <- if (file.exists(mf)) utils::read.csv(mf, stringsAsFactors = FALSE) else data.frame(file = character(0), part = integer(0))
    fs <- setdiff(list.files(rd, "^cell.*\\.rds$"), man$file)
    if (length(fs)) {
      part <- if (nrow(man)) max(man$part) + 1L else 1L
      obj <- stats::setNames(lapply(file.path(rd, fs), readRDS), fs)
      saveRDS(obj, file.path(cd, sprintf("part_%03d.rds", part)), compress = "xz")
      man <- rbind(man, data.frame(file = fs, part = part))
      utils::write.csv(man, mf, row.names = FALSE)
    }
    cat(sprintf("Checkpoint: %d new files packed; %d files in %d parts\n", length(fs), nrow(man), length(unique(man$part))))
  }

  if (mode == "restore") {
    rd <- file.path(AP, "runs"); cd <- file.path(AP, "checkpoint")
    dir.create(rd, showWarnings = FALSE); n <- 0L
    for (pf in list.files(cd, "^part_.*\\.rds$", full.names = TRUE)) {
      obj <- readRDS(pf)
      for (nm in names(obj)) if (!file.exists(file.path(rd, nm))) { saveRDS(obj[[nm]], file.path(rd, nm)); n <- n + 1L }
    }
    cat(sprintf("Restore: %d files written to %s\n", n, rd))
  }

  if (mode == "combine") {
    obj <- lapply(list.files(file.path(AP, "runs"), "^cell.*\\.rds$", full.names = TRUE), readRDS)
    res <- do.call(rbind, lapply(obj, function(o) cbind(o$res, o$final[, setdiff(names(o$final), "item")])))
    info <- do.call(rbind, lapply(obj, `[[`, "info"))
    fits <- do.call(rbind, lapply(obj, function(o) if (!is.null(o$fits)) cbind(cell = o$info$cell, rep = o$info$rep, o$fits)))
    passes <- lapply(obj, function(o) list(cell = o$info$cell, rep = o$info$rep, passes_log = o$passes_log))
    saveRDS(res, file.path(AP, "replications_m11_aprime.rds"), compress = "xz")
    saveRDS(passes, file.path(AP, "passes_m11_aprime.rds"), compress = "xz")
    utils::write.csv(info[order(info$cell, info$rep), ], file.path(AP, "replications_m11_aprime_info.csv"), row.names = FALSE)
    utils::write.csv(fits, file.path(AP, "fits_m11_aprime.csv"), row.names = FALSE)
    cat(sprintf("Combined %d replication files, %d rows\n", length(obj), nrow(res)))
  }
}
