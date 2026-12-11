## =============================================================================
## 19_s2_summary_diff.R
## S2 part 2 check (2026-12-07): R/15's summary outputs before and after method 11's A' rows and the
## robust n_F = 50 summaries were added. Every row outside method 11 must be unchanged; for method 11
## the script lists the columns that changed and how many rows. Files only in the new folder are listed.
##
##   Rscript R/19_s2_summary_diff.R <old_dir> <new_dir> <out_file>
## =============================================================================
args <- commandArgs(trailingOnly = TRUE)
OLD <- args[1]; NEW <- args[2]; OUTF <- args[3]
M11 <- "irt2pl_purified"
out <- c(sprintf("R/19_s2_summary_diff.R: old = %s, new = %s", OLD, NEW), "")
ok_all <- TRUE
for (f in sort(list.files(OLD, pattern = "\\.csv$"))) {
  a <- read.csv(file.path(OLD, f), stringsAsFactors = FALSE)
  b <- read.csv(file.path(NEW, f), stringsAsFactors = FALSE)
  if (!identical(names(a), names(b)) || nrow(a) != nrow(b)) {
    out <- c(out, sprintf("%s: STRUCTURE DIFFERS (cols %d vs %d, rows %d vs %d)", f, ncol(a), ncol(b), nrow(a), nrow(b)))
    ok_all <- FALSE; next }
  m <- if ("method" %in% names(a)) a$method == M11 else rep(FALSE, nrow(a))
  if ("method" %in% names(a)) stopifnot(identical(a$method, b$method))
  same_other <- identical(a[!m, ], b[!m, ])
  if (!same_other) ok_all <- FALSE
  line <- sprintf("%s: %d rows; outside method 11 (%d rows) %s", f, nrow(a), sum(!m),
                  if (same_other) "identical" else "DIFFER")
  if (any(m)) {
    ch <- vapply(names(a), function(v) sum(!mapply(identical, a[m, v], b[m, v])), 0L)
    ch <- ch[ch > 0]
    line <- paste0(line, sprintf("; method 11 (%d rows): %s", sum(m),
                                 if (length(ch)) paste(sprintf("%s %d", names(ch), ch), collapse = ", ") else "unchanged"))
  }
  out <- c(out, line)
}
for (f in c("summary_log.txt")) {
  a <- readLines(file.path(OLD, f)); b <- readLines(file.path(NEW, f))
  same <- length(b) >= length(a) && identical(a[-1], b[seq_along(a)][-1])
  if (!same) ok_all <- FALSE
  out <- c(out, sprintf("%s: old lines 2-%d (verdicts and checks; line 1 has the run time) %s in new; new adds %d lines", f,
                        length(a), if (same) "identical" else "DIFFER", length(b) - length(a)))
}
new_only <- setdiff(list.files(NEW), list.files(OLD))
out <- c(out, "", sprintf("Files only in new: %s", if (length(new_only)) paste(new_only, collapse = ", ") else "none"),
         sprintf("All rows outside method 11 identical: %s", if (ok_all) "YES" else "NO"))
writeLines(out); writeLines(out, OUTF)
