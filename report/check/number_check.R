## number_check.R: every number in report/report.md must appear in the V2 report it was cut from
## (lab notebook, commit 47bd734, papers/p1/report/report.md) or in a text file under
## results/power_extension/. Also lists the lines of report.md that are not in V2 (the edits).
##   Rscript report/check/number_check.R <path to the V2 report.md> [out_file]
args <- commandArgs(trailingOnly = TRUE)
v2_path <- args[1]
out_file <- if (length(args) >= 2) args[2] else file.path("report", "check", "number_check.txt")
rd <- function(f) readLines(f, encoding = "UTF-8", warn = FALSE)
new <- rd(file.path("report", "report.md")); old <- rd(v2_path)
num_re <- "[0-9]+(?:[,.][0-9]+)*|\\.[0-9]+"
toks <- function(x) unlist(regmatches(x, gregexpr(num_re, x, perl = TRUE)))
res_files <- list.files(file.path("results", "power_extension"), recursive = TRUE, full.names = TRUE,
                        pattern = "\\.(csv|txt|md)$")
src_old <- unique(toks(old))
src_res <- unique(unlist(lapply(res_files, function(f) toks(rd(f)))))
## a results file may give 0.529 where the text says .529, or 11880 where it says 11,880
norm <- function(t) { t <- gsub(",", "", t); sub("^0(?=\\.)", "", t, perl = TRUE) }
src_res_n <- unique(norm(src_res))
nt <- toks(new)
in_old <- nt %in% src_old
in_res <- norm(nt) %in% src_res_n
missing <- unique(nt[!in_old & !in_res])
## numbers that were in V2 but are no longer in the new report (what the cut removed)
gone <- setdiff(src_old, unique(nt))
added_lines <- setdiff(new, old); added_lines <- added_lines[nzchar(added_lines)]
out <- c(
  "report/check/number_check.R",
  sprintf("New report: report/report.md (%d lines)", length(new)),
  sprintf("Source: %s (%d lines; lab notebook 47bd734:papers/p1/report/report.md)", basename(v2_path), length(old)),
  sprintf("Results files read: %d text files under results/power_extension/", length(res_files)),
  "",
  sprintf("Numeric tokens in the new report: %d (%d distinct)", length(nt), length(unique(nt))),
  sprintf("  found in the V2 report:              %d", sum(in_old)),
  sprintf("  not in V2 but in results files:      %d", sum(!in_old & in_res)),
  sprintf("  NOT FOUND: %d %s", length(missing), if (length(missing)) paste(missing, collapse = " ") else ""),
  "",
  sprintf("Distinct numbers in V2 that no longer appear in the new report: %d", length(gone)),
  paste(" ", strwrap(paste(gone, collapse = " "), 96)),
  "",
  sprintf("Lines in the new report that are not lines of V2 (the edits): %d", length(added_lines)),
  paste0("  | ", added_lines),
  "",
  sprintf("RESULT: %s", if (length(missing) == 0) "PASS" else "FAIL"))
writeLines(out, out_file, useBytes = TRUE)
cat(out, sep = "\n")
