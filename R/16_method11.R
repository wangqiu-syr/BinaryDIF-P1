## =============================================================================
## 16_method11.R
## P1 Part I, method 11 only: 2PL multiple-group IRT likelihood-ratio test with a purified anchor
## (mirt). Protocol papers/p1/protocol/p1_simulation_ADEMP.md, section 4 (method 11) and section 7
## (X2, X4, the pilot rule); OSF https://osf.io/35nvh/. Written after registration.
##
## Methods 1-10, 12 and 13 ran in the cloud (R/14_extension_run.R). This script regenerates the
## same data sets (same generator and seeds) and runs method 11 alone. Every replication checks
## its data set's MD5 against results/power_extension/checksums.csv (the cloud's) and stops on a
## mismatch. Needs base R and the mirt package only; runs on Windows, macOS and Linux.
## Run from the repository root:
##
##   Rscript R/16_method11.R test                    # 2 data sets: code check and timing
##   Rscript R/16_method11.R x2                      # MD5 of all 18,000 data sets vs checksums.csv (base R only)
##   Rscript R/16_method11.R pilot  [cores]          # 20 replications x 60 cells; timing only
##   Rscript R/16_method11.R report [pilot|run] [cores]   # timing, projection, completion (no rates)
##   Rscript R/16_method11.R run    [cores] [reps] [minutes]   # full run: 300, or 100 under the 48-h rule;
##                                                   # with minutes, no job starts after that many minutes
##   Rscript R/16_method11.R checkpoint              # pack new m11_runs files into m11_checkpoint/ (tracked)
##   Rscript R/16_method11.R restore                 # unpack m11_checkpoint/ into m11_runs/ (new machine)
##   Rscript R/16_method11.R combine                 # replications_m11.rds, replications_m11_info.csv
##
## One file per replication in results/power_extension/m11_pilot/ or m11_runs/ (untracked);
## reruns skip finished files, so a stopped run resumes where it left off. In the cloud the run goes
## in chunks under 2 h (minutes argument); after each chunk, checkpoint packs the new files into
## results/power_extension/m11_checkpoint/part_NNN.rds, which is committed, so a new container can
## restore and continue.
##
## Note (S1 reconciliation, 2026-12-06): this script produced the cloud 300-replication run with the
## method 11 code of commit 142f797 (irt2pl_purified_est() returning `nonconverged`). The merged
## R/power/extension_methods.R keeps main's code, which produced the primary laptop rows (aded6fc,
## cache c59619b) and returns no `nonconverged`, so `test`, `pilot` and `run` no longer run as is.
## `x2`, `checkpoint`, `restore` and `combine` do not call it.
## =============================================================================
ROOT <- normalizePath(".")
OUT <- file.path("results", "power_extension")
MODE <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(file.exists(file.path(OUT, "checksums.csv")), file.exists(file.path("R", "power", "extension_methods.R")))

setup_worker <- function(root, need_mirt = TRUE) {
  setwd(root)
  source(file.path("R", "power", "extension_methods.R"))
  assign("ITEMS", paste0("i", 1:10), envir = globalenv())
  ck <- utils::read.csv(file.path("results", "power_extension", "checksums.csv"), stringsAsFactors = FALSE)
  assign("CK", stats::setNames(ck$md5, paste(ck$cell, ck$rep)), envir = globalenv())
  if (need_mirt) suppressPackageStartupMessages(library(mirt))
  invisible(TRUE)
}
setup_worker(ROOT, need_mirt = !identical(MODE, "x2"))

## one replication of one cell; the data set is the cloud's (seed_base + 1000c + r)
m11_rep <- function(cell, r, out_dir) {
  f <- file.path(out_dir, sprintf("cell%02d_%04d.rds", cell$cell, r))
  if (file.exists(f)) return(invisible(f))
  seed <- cell$seed_base + 1000L * cell$cell + r
  set.seed(seed); sim <- simulate_ext(cell)
  md5 <- data_md5(sim$dat)
  if (!identical(md5, unname(CK[paste(cell$cell, r)])))
    stop(sprintf("X2 FAIL: cell %d rep %d MD5 %s differs from checksums.csv", cell$cell, r, md5))
  resp <- as.matrix(sim$dat[, ITEMS]); x <- sim$dat$x
  t0 <- proc.time()[["elapsed"]]
  ir <- tryCatch(irt2pl_purified_est(resp, x), error = function(e) NULL)
  secs <- proc.time()[["elapsed"]] - t0
  res <- if (is.null(ir)) na4() else ir[c("stat", "p", "est", "se")]
  out <- list(
    res = data.frame(cell = cell$cell, rep = r, seed = seed, method = "irt2pl_purified", item = ITEMS,
                     stat = res$stat, p = res$p, est = res$est, se = res$se, true_shift = true_shift(cell),
                     scale = "logit", stringsAsFactors = FALSE),
    info = data.frame(block = cell$block, cell = cell$cell, rep = r, seed = seed, md5 = md5,
                      irt2pl_passes = if (is.null(ir)) NA_integer_ else ir$passes,
                      irt2pl_nonconverged = if (is.null(ir)) NA_real_ else ir$nonconverged,
                      secs_irt2pl_purified = secs, R = R.version.string,
                      mirt = as.character(utils::packageVersion("mirt")), stringsAsFactors = FALSE))
  tmp <- sprintf("%s.%d.tmp", f, Sys.getpid()); saveRDS(out, tmp); file.rename(tmp, f)
  invisible(f)
}

## all (cell, rep) jobs, largest data sets first, on a PSOCK cluster (works on Windows)
## jobs already on disk are skipped; with a deadline, jobs not started by then are deferred
run_jobs <- function(reps, out_dir, cores, deadline = Inf) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  cells <- ext_cells()
  jobs <- do.call(c, lapply(seq_len(nrow(cells)), function(i) lapply(reps, function(r) list(cell = cells[i, ], r = r))))
  done <- vapply(jobs, function(j) file.exists(file.path(out_dir, sprintf("cell%02d_%04d.rds", j$cell$cell, j$r))), NA)
  jobs <- jobs[!done]
  jobs <- jobs[order(-vapply(jobs, function(j) j$cell$n_R + j$cell$n_F, 0))]
  one <- function(j, od, dl) {
    if (Sys.time() > dl) return("__deferred__")
    tryCatch({ m11_rep(j$cell, j$r, od); "" }, error = function(e) conditionMessage(e))
  }
  t0 <- Sys.time()
  if (cores > 1 && length(jobs)) {
    cl <- parallel::makeCluster(cores); on.exit(parallel::stopCluster(cl))
    parallel::clusterCall(cl, setup_worker, ROOT)
    parallel::clusterExport(cl, "m11_rep", envir = environment(m11_rep))
    msg <- parallel::parLapplyLB(cl, jobs, one, od = out_dir, dl = deadline)
  } else {
    msg <- lapply(jobs, one, od = out_dir, dl = deadline)
  }
  msg <- unlist(msg)
  list(minutes = as.numeric(Sys.time() - t0, units = "mins"), skipped = sum(done),
       finished = sum(!nzchar(msg)), deferred = sum(msg == "__deferred__"),
       errors = msg[nzchar(msg) & msg != "__deferred__"])
}

read_runs <- function(dir) {
  fs <- list.files(dir, "\\.rds$", full.names = TRUE)
  lapply(fs, readRDS)
}

## timing, projection and completion only: no p-value, flag or estimate is read
m11_report <- function(dir, cores, full_reps = c(300, 100)) {
  obj <- read_runs(dir)
  info <- do.call(rbind, lapply(obj, `[[`, "info"))
  comp <- do.call(rbind, lapply(obj, function(o) data.frame(cell = o$res$cell[1], rep = o$res$rep[1],
                                                            returned = any(!is.na(o$res$stat)),
                                                            partial_na = any(is.na(o$res$stat)) && any(!is.na(o$res$stat)))))
  cells <- ext_cells()
  tm <- aggregate(cbind(secs = secs_irt2pl_purified, passes = irt2pl_passes, nonconverged = irt2pl_nonconverged) ~ cell,
                  info, mean, na.action = na.pass)
  tm <- merge(cells[, c("block", "cell", "n_R", "n_F", "items", "direction", "impact")], tm, by = "cell")
  proj <- data.frame(reps_per_cell = full_reps, cpu_hours = sum(tm$secs) * full_reps / 3600)
  proj$wall_hours <- proj$cpu_hours / cores
  cr <- aggregate(cbind(reps = 1, returned = returned, partial_na = partial_na) ~ cell, comp, sum)
  cr$returned_share <- cr$returned / cr$reps
  list(files = length(obj), timing = tm, projection = proj, completion = cr,
       nonconverged_total = sum(info$irt2pl_nonconverged, na.rm = TRUE),
       mirt = unique(info$mirt), R = unique(info$R))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  mode <- if (length(args)) args[1] else "test"
  arg_int <- function(i, default) if (length(args) >= i) as.integer(args[i]) else default
  sess <- capture.output(sessionInfo())

  if (mode == "test") {
    cells <- ext_cells()
    tests <- list(list(cell = cells[cells$cell == 46, ], r = 1L), list(cell = cells[cells$cell == 59, ], r = 1L))
    lines <- character(0)
    for (tj in tests) {
      cl <- tj$cell; seed <- cl$seed_base + 1000L * cl$cell + tj$r
      set.seed(seed); sim <- simulate_ext(cl)
      md5_ok <- identical(data_md5(sim$dat), unname(CK[paste(cl$cell, tj$r)]))
      resp <- as.matrix(sim$dat[, ITEMS]); x <- sim$dat$x
      t1 <- system.time(a <- irt2pl_purified_est(resp, x, use_cache = TRUE))[["elapsed"]]
      t2 <- system.time(b <- irt2pl_purified_est(resp, x, use_cache = FALSE))[["elapsed"]]
      same <- isTRUE(all.equal(a[c("stat", "p", "est", "se")], b[c("stat", "p", "est", "se")], tolerance = 0))
      lines <- c(lines, sprintf("cell %d (%s, %d+%d, %s, impact %.1f) rep %d: MD5 matches checksums.csv: %s",
                                cl$cell, cl$items, cl$n_R, cl$n_F, cl$direction, cl$impact, tj$r, md5_ok),
                 sprintf("  seconds: %.1f with the m0 cache, %.1f without; identical results: %s; passes %d; non-converged fits %d",
                         t1, t2, same, a$passes, a$nonconverged),
                 capture.output(print(data.frame(item = ITEMS, true_shift = true_shift(cl), stat = round(a$stat, 3),
                                                 p = signif(a$p, 3), est = round(a$est, 3), se = round(a$se, 3)), row.names = FALSE)))
    }
    writeLines(lines); writeLines(c(lines, "", sess), file.path(OUT, "m11_test_log.txt"))
  }

  if (mode == "x2") {
    t0 <- Sys.time(); cells <- ext_cells()
    ck <- utils::read.csv(file.path(OUT, "checksums.csv"), stringsAsFactors = FALSE)
    here <- unlist(lapply(seq_len(nrow(cells)), function(i) vapply(1:300, function(r) {
      cl <- cells[i, ]; set.seed(cl$seed_base + 1000L * cl$cell + r); data_md5(simulate_ext(cl)$dat) }, "")))
    key <- unlist(lapply(cells$cell, function(c) paste(c, 1:300)))
    same <- here == ck$md5[match(key, paste(ck$cell, ck$rep))]
    msg <- c(sprintf("X2 (this machine vs the cloud's checksums.csv): %d of %d data sets identical: %s",
                     sum(same), length(same), if (all(same)) "PASS" else "FAIL"),
             sprintf("R: %s; platform: %s; RNG: %s; minutes: %.1f", R.version.string, R.version$platform,
                     paste(RNGkind(), collapse = "/"), as.numeric(Sys.time() - t0, units = "mins")))
    writeLines(msg); writeLines(c(msg, "", sess), file.path(OUT, "m11_x2_log.txt"))
  }

  if (mode %in% c("pilot", "run")) {
    cores <- arg_int(2, max(1L, parallel::detectCores() - 1L))
    reps <- seq_len(if (mode == "pilot") 20L else arg_int(3, 300L))
    minutes <- if (mode == "run" && length(args) >= 4) as.numeric(args[4]) else Inf
    out_dir <- file.path(OUT, if (mode == "pilot") "m11_pilot" else "m11_runs")
    cat(sprintf("Method 11 %s: 60 cells x %d replications, %d cores -> %s\n", mode, length(reps), cores, out_dir))
    r <- run_jobs(reps, out_dir, cores, deadline = Sys.time() + minutes * 60)
    n_files <- length(list.files(out_dir, "\\.rds$"))
    msg <- c(sprintf("%s  Method 11 %s: 60 cells x %d replications on %d cores, start budget %s min: %.1f min; %d already done, %d finished, %d deferred, %d failed; %d of %d files on disk",
                     format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), mode, length(reps), cores, format(minutes), r$minutes,
                     r$skipped, r$finished, r$deferred, length(r$errors), n_files, 60L * length(reps)),
             if (length(r$errors)) c("First errors:", utils::head(unique(r$errors), 10)))
    writeLines(msg)
    lf <- file.path(OUT, sprintf("m11_%s_log.txt", mode))
    if (mode == "run") {
      if (!file.exists(lf)) writeLines(c("sessionInfo() of the run:", sess, "", "Chunks:"), lf)
      cat(msg, file = lf, sep = "\n", append = TRUE)
    } else writeLines(c(msg, "", sess), lf)
  }

  if (mode == "checkpoint") {
    rd <- file.path(OUT, "m11_runs"); cd <- file.path(OUT, "m11_checkpoint")
    dir.create(cd, showWarnings = FALSE)
    mf <- file.path(cd, "manifest.csv")
    man <- if (file.exists(mf)) utils::read.csv(mf, stringsAsFactors = FALSE) else data.frame(file = character(0), part = integer(0))
    fs <- setdiff(list.files(rd, "\\.rds$"), man$file)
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
    rd <- file.path(OUT, "m11_runs"); cd <- file.path(OUT, "m11_checkpoint")
    dir.create(rd, showWarnings = FALSE)
    n <- 0L
    for (pf in list.files(cd, "^part_.*\\.rds$", full.names = TRUE)) {
      obj <- readRDS(pf)
      for (nm in names(obj)) if (!file.exists(file.path(rd, nm))) { saveRDS(obj[[nm]], file.path(rd, nm)); n <- n + 1L }
    }
    cat(sprintf("Restore: %d files written to %s\n", n, rd))
  }

  if (mode == "report") {
    which_dir <- if (length(args) >= 2) args[2] else "pilot"
    cores <- arg_int(3, max(1L, parallel::detectCores() - 1L))
    r <- m11_report(file.path(OUT, if (which_dir == "pilot") "m11_pilot" else "m11_runs"), cores)
    pf <- file.path(OUT, sprintf("m11_%s_", which_dir))
    write.csv(r$timing, paste0(pf, "timing_by_cell.csv"), row.names = FALSE)
    write.csv(r$completion, paste0(pf, "completion.csv"), row.names = FALSE)
    msg <- c(sprintf("Method 11 %s report: %d replication files (timing and completion only; no rates read)", which_dir, r$files),
             sprintf("mirt %s; %s", paste(r$mirt, collapse = ","), paste(r$R, collapse = ",")),
             "Projection for the full run (protocol section 7: if > 48 h, run 100 replications):",
             capture.output(print(transform(r$projection, cpu_hours = round(cpu_hours, 1), wall_hours = round(wall_hours, 1)),
                                  row.names = FALSE)),
             sprintf("(wall hours on %d cores)", cores),
             sprintf("Lowest share of replications returning a result (X4 criterion .99): %.3f", min(r$completion$returned_share)),
             sprintf("Replications with some items NA: %d; non-converged fits in total: %d",
                     sum(r$completion$partial_na), r$nonconverged_total))
    writeLines(msg); writeLines(msg, paste0(pf, "report.txt"))
  }

  if (mode == "combine") {
    obj <- read_runs(file.path(OUT, "m11_runs"))
    res <- do.call(rbind, lapply(obj, function(o) o$res[, setdiff(names(o$res), "seed")]))
    res$stat <- round(res$stat, 4); res$p <- signif(res$p, 4); res$est <- round(res$est, 5); res$se <- round(res$se, 5)
    for (v in c("method", "item", "scale")) res[[v]] <- factor(res[[v]])
    info <- do.call(rbind, lapply(obj, `[[`, "info"))
    saveRDS(res, file.path(OUT, "replications_m11.rds"), compress = "xz")
    write.csv(info[order(info$cell, info$rep), ], file.path(OUT, "replications_m11_info.csv"), row.names = FALSE)
    cat(sprintf("Combined %d replication files, %d rows\n", length(obj), nrow(res)))
  }
}
