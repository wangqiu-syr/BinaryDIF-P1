## number_check.R: every number in report/report.md must appear in the V2 report it was cut from
## (lab notebook, commit 47bd734, papers/p1/report/report.md) or in a text file under
## results/power_extension/ or papers/p1/results/ (e.g. a sessionInfo). Also lists the lines of report.md that are not in V2 (the edits).
##   Rscript report/check/number_check.R <path to the V2 report.md> [out_file]
args <- commandArgs(trailingOnly = TRUE)
v2_path <- args[1]
out_file <- if (length(args) >= 2) args[2] else file.path("report", "check", "number_check.txt")
rd <- function(f) readLines(f, encoding = "UTF-8", warn = FALSE)
new <- rd(file.path("report", "report.md")); old <- rd(v2_path)
num_re <- "[0-9]+(?:[,.][0-9]+)*|\\.[0-9]+"
toks <- function(x) unlist(regmatches(x, gregexpr(num_re, x, perl = TRUE)))
res_files <- c(list.files(file.path("results", "power_extension"), recursive = TRUE, full.names = TRUE,
                          pattern = "\\.(csv|txt|md)$"),
               list.files(file.path("papers", "p1", "results"), full.names = TRUE, pattern = "\\.(csv|txt|md)$"))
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

## ---- Part 2: Table 3 (recommendations), its note and findings 1-5 are not in V2, and most of
## their numbers are derived (ranges, ratios), so they are recomputed here from
## results/power_extension/summary/rates.csv and rates_slope_2pl.csv and compared with the text.
## Rounding is half-up (e.g. .0715 -> .072).
sm <- file.path("results", "power_extension", "summary")
rt <- read.csv(file.path(sm, "rates.csv")); sl <- read.csv(file.path(sm, "rates_slope_2pl.csv"))
rh <- function(x, d) floor(x * 10^d + 0.5 + 1e-9) / 10^d
fm <- function(x, d = 3) { s <- formatC(rh(x, d), format = "f", digits = d); sub("^0\\.", ".", s) }
bm <- rt[rt$method == "cml_oracle" & rt$direction == "one-way", ]
key <- function(d) paste(d$n_R, d$n_F, d$items, d$impact, d$dif)
rel_of <- function(d) d$power / bm$power[match(key(d), key(bm))]
meth <- c("5" = "mh_purified", "4" = "mimic_msp", "11" = "irt2pl_purified", "6" = "cml_purified",
          "7" = "cml_robust5", "8" = "tree_gated", "9" = "anchortest", "12" = "lr_purified",
          "13" = "broca", "3" = "mimic2011")
conds <- list(c("Rasch", 0), c("Rasch", 0.5), c("2PL", 0), c("2PL", 0.5))
## rating symbols: recommended, partly, not recommended
SYM <- c(ok = "✅", part = "⚠️", no = "❌")
cell_re <- paste0("(", paste(SYM, collapse = "|"), ") (\\.[0-9]+)–(\\.[0-9]+)(?: \\[(\\.[0-9]+)\\])?; ([0-9.]+)")
t3_start <- which(new == "**Table 3**"); t3_rows <- new[t3_start:(t3_start + 15)]
t3_rows <- t3_rows[grepl("^\\| [0-9]+ \\|", t3_rows)]
p2 <- character(0); p2_bad <- 0; p2_warn <- 0; p2_tokens <- character(0)
for (row in t3_rows) {
  no <- sub("^\\| ([0-9]+) \\|.*$", "\\1", row); m <- meth[[no]]
  cells <- regmatches(row, gregexpr(cell_re, row, perl = TRUE))[[1]]
  for (j in seq_along(conds)) {
    cd <- conds[[j]]; it <- cd[1]; mu <- as.numeric(cd[2])
    nd <- rt[rt$method == m & rt$items == it & rt$impact == mu & rt$direction == "none", ]
    ow <- rt[rt$method == m & rt$items == it & rt$impact == mu & rt$direction == "one-way", ]
    lo <- min(nd$type1); hi <- max(nd$type1); rel <- mean(rel_of(ow))
    ex <- if (it == "2PL") max(sl$type1[sl$method == m & sl$impact == mu & sl$direction == "none" &
                                         sl$slope_group %in% c("low", "high")]) else NA
    want <- sprintf("%s–%s%s; %s", fm(lo), fm(hi),
                    if (it == "2PL" && mu == 0.5) sprintf(" [%s]", fm(ex)) else "", fm(rel, 2))
    p2_tokens <- c(p2_tokens, fm(lo), fm(hi), fm(rel, 2), if (it == "2PL" && mu == 0.5) fm(ex))
    sym <- sub(" .*$", "", cells[j]); got <- sub("^[^ ]+ ", "", cells[j])
    ok <- identical(got, want); if (!ok) p2_bad <- p2_bad + 1
    ## the note's rating rule: all ten items within .035-.065; where the data have them, the
    ## lowest- and highest-slope items not above .065 (inflation only)
    inband <- lo >= .035 && hi <= .065 && (is.na(ex) || ex <= .065)
    rule <- if (inband && rel >= .70) SYM[["ok"]] else if (hi > .065 && rel < .70) SYM[["no"]] else SYM[["part"]]
    if (sym != rule) p2_warn <- p2_warn + 1
    p2 <- c(p2, sprintf("  %-4s %-16s %-5s %-24s %s%s", no, m, paste0(it, ",", mu), cells[j],
                        if (ok) "numbers OK" else paste("NUMBERS DIFFER, data:", want),
                        if (sym != rule) sprintf("; rating rule gives %s%s", rule,
                          if (!is.na(ex)) sprintf(" (extreme-slope max %s)", fm(ex)) else "") else ""))
  }
}
## the note's tree ranges and the findings' derived numbers
tr <- rt[rt$method == "tree_gated" & rt$direction == "one-way", ]; tr$rel <- rel_of(tr)
tr$neq <- round(2 / (1 / tr$n_R + 1 / tr$n_F))
rng <- function(v, d = 2) if (fm(min(v), d) == fm(max(v), d)) fm(min(v), d) else paste0(fm(min(v), d), "–", fm(max(v), d))
sev <- c("lr_purified", "broca", "mimic2011"); four <- c("mh_purified", "mimic_msp", "irt2pl_purified", "cml_purified")
fo <- rt[rt$method %in% four & rt$direction == "one-way", ]
sv <- rt[rt$method %in% sev & rt$direction == "one-way" & rt$impact == 0.5, ]; sv$rel <- rel_of(sv)
claims <- list(
  c("tree, DIF 0.5, 50 per group",   rng(tr$rel[tr$dif == 0.5 & tr$neq == 50])),
  c("tree, DIF 0.5, 100 per group",  rng(tr$rel[tr$dif == 0.5 & tr$neq == 100])),
  c("tree, DIF 0.5, 150 per group",  rng(tr$rel[tr$dif == 0.5 & tr$neq == 150])),
  c("tree, DIF 0.5, 250 per group",  rng(tr$rel[tr$dif == 0.5 & tr$neq == 250])),
  c("tree, DIF 0.8, 50 per group",   rng(tr$rel[tr$dif == 0.8 & tr$neq == 50])),
  c("tree, DIF 0.8, 250 + 50",       rng(tr$rel[tr$dif == 0.8 & tr$neq == 83])),
  c("tree, DIF 0.8, 100 per group",  rng(tr$rel[tr$dif == 0.8 & tr$neq == 100])),
  c("tree, DIF 0.8, n_eq 150-160",   rng(tr$rel[tr$dif == 0.8 & tr$neq %in% c(150, 160)])),
  c("tree, DIF 0.8, 250 per group",  rng(tr$rel[tr$dif == 0.8 & tr$neq == 250])),
  c("finding 1: Type I under impact (3 methods)",
    rng(rt$type1[rt$method %in% sev & rt$direction == "none" & rt$impact == 0.5], 2)),
  c("finding 1: power / benchmark, LR and BROCA-DIF, impact",
    rng(sapply(c("lr_purified", "broca"), function(m) sapply(c("Rasch", "2PL"), function(i)
      mean(sv$rel[sv$method == m & sv$items == i]))), 2)),
  c("finding 1: power / benchmark, MIMIC 2011, impact",
    rng(sapply(c("Rasch", "2PL"), function(i) mean(sv$rel[sv$method == "mimic2011" & sv$items == i])), 2)),
  c("finding 2: power / benchmark, four methods (table cells)",
    rng(unlist(lapply(four, function(m) lapply(conds, function(cd) {
      o <- fo[fo$method == m & fo$items == cd[1] & fo$impact == as.numeric(cd[2]), ]; mean(rel_of(o)) }))), 2)),
  c("finding 2: Type I range, four methods, all items, Rasch items and 2PL items without impact",
    rng(rt$type1[rt$method %in% four & rt$direction == "none" & !(rt$items == "2PL" & rt$impact == 0.5)], 3)),
  c("finding 2: Table 3 bracket (lowest/highest-slope max), 2PL with impact: MH / M-SP / 2PL IRT LRT / CML LRT",
    paste(sapply(c("mh_purified", "mimic_msp", "irt2pl_purified", "cml_purified"), function(m)
      fm(max(sl$type1[sl$method == m & sl$impact == 0.5 & sl$direction == "none" & sl$slope_group %in% c("low", "high")]))),
      collapse = " / ")),
  c("finding 4: raw power, Rasch items, DIF 0.8, n_eq 150-160: tree",
    rng(rt$power[rt$method == "tree_gated" & rt$items == "Rasch" & rt$direction == "one-way" & rt$dif == 0.8 &
                 round(2 / (1 / rt$n_R + 1 / rt$n_F)) %in% c(150, 160)])),
  c("finding 4: raw power, Rasch items, DIF 0.8, n_eq 150-160: Mantel-Haenszel",
    rng(rt$power[rt$method == "mh_purified" & rt$items == "Rasch" & rt$direction == "one-way" & rt$dif == 0.8 &
                 round(2 / (1 / rt$n_R + 1 / rt$n_F)) %in% c(150, 160)])),
  c("finding 4: tree power / MH power at 50 per group (%)",
    local({ k <- function(d) paste(d$n_R, d$n_F, d$items, d$impact, d$dif)
      a <- rt[rt$method == "tree_gated" & rt$direction == "one-way" & rt$n_R == 50 & rt$n_F == 50, ]
      b <- rt[rt$method == "mh_purified" & rt$direction == "one-way", ]
      v <- 100 * a$power / b$power[match(k(a), k(b))]; sprintf("%.0f–%.0f", min(v), max(v)) })),
  c("finding 1: anchortest, highest Type I without impact (all items)",
    fm(max(rt$type1[rt$method == "anchortest" & rt$direction == "none" & rt$impact == 0]))),
  c("finding 3: bracket source, 2PL with impact: MH / M-SP / 2PL IRT LRT / CML LRT (low slope, 400 + 100)",
    paste(sapply(c("mh_purified", "mimic_msp", "irt2pl_purified", "cml_purified"), function(m)
      fm(sl$type1[sl$method == m & sl$impact == 0.5 & sl$direction == "none" & sl$slope_group == "low" &
                  sl$n_R == 400 & sl$n_F == 100])), collapse = " / ")),
  c("finding 3: MCSE at those cells: MH / M-SP / 2PL IRT LRT",
    paste(sapply(c("mh_purified", "mimic_msp", "irt2pl_purified"), function(m)
      fm(sl$type1_mcse[sl$method == m & sl$impact == 0.5 & sl$direction == "none" & sl$slope_group == "low" &
                       sl$n_R == 400 & sl$n_F == 100])), collapse = " / ")),
  c("finding 3: replications of the 2PL IRT LRT (method 11), slope-group cells",
    paste(unique(sl$type1_reps[sl$method == "irt2pl_purified"]), collapse = " ")),
  c("finding 3: extreme-slope pool, 400 + 100, impact: CML LRT / MH",
    paste(sapply(c("cml_purified", "mh_purified"), function(m)
      fm(sl$type1[sl$method == m & sl$impact == 0.5 & sl$direction == "none" & sl$slope_group == "extreme" &
                  sl$n_R == 400 & sl$n_F == 100])), collapse = " / ")),
  c("finding 4: tree, highest Type I over all ten items, no-DIF conditions",
    fm(max(rt$type1[rt$method == "tree_gated" & rt$direction == "none"]))),
  c("finding 4: tree, highest single-item flag rate, no-DIF conditions (item_rates.csv)",
    local({ ir <- read.csv(file.path(sm, "item_rates.csv"))
      nc <- unique(rt$cell[rt$direction == "none"])
      fm(max(ir$flag_rate[ir$method == "tree_gated" & ir$cell %in% nc])) })),
  c("finding 4: tree power / MH power at 50 per group, mixed DIF (%)",
    local({ k <- function(d) paste(d$n_R, d$n_F, d$items, d$impact, d$dif)
      a <- rt[rt$method == "tree_gated" & rt$direction == "mixed" & rt$n_R == 50 & rt$n_F == 50, ]
      b <- rt[rt$method == "mh_purified" & rt$direction == "mixed", ]
      v <- 100 * a$power / b$power[match(k(a), k(b))]; sprintf("%.0f–%.0f", min(v), max(v)) })),
  c("finding 4: raw power, Rasch items, DIF 0.8, 250 per group: tree",
    rng(rt$power[rt$method == "tree_gated" & rt$items == "Rasch" & rt$direction == "one-way" & rt$dif == 0.8 &
                 rt$n_R == 250 & rt$n_F == 250])),
  c("finding 4: raw power, Rasch items, DIF 0.8, 250 per group: Mantel-Haenszel",
    rng(rt$power[rt$method == "mh_purified" & rt$items == "Rasch" & rt$direction == "one-way" & rt$dif == 0.8 &
                 rt$n_R == 250 & rt$n_F == 250])),
  c("Table 3 note: Type I MCSE over all 10 items, no-DIF: median, methods 3-9, 12, 13 / method 11",
    paste(fm(median(rt$type1_mcse[rt$direction == "none" & rt$method %in% setdiff(meth, "irt2pl_purified")])),
          fm(median(rt$type1_mcse[rt$direction == "none" & rt$method == "irt2pl_purified"])), sep = " / ")),
  c("finding 5: clean-anchor benchmark power at 250 + 50 (Rasch, no impact)",
    fm(rt$power[rt$method == "cml_oracle" & rt$n_R == 250 & rt$n_F == 50 & rt$items == "Rasch" &
                rt$impact == 0 & rt$direction == "one-way"])))
p2c <- vapply(claims, function(cl) sprintf("  %-70s %s", cl[1], cl[2]), "")
p2_tokens <- unique(c(p2_tokens, unlist(strsplit(vapply(claims, `[`, "", 2), "–"))))
## a token missing from V2 and the results files passes if Part 2 recomputed it
missing_after <- setdiff(missing, p2_tokens)
out <- c(
  "report/check/number_check.R",
  sprintf("New report: report/report.md (%d lines)", length(new)),
  sprintf("Source: %s (%d lines; lab notebook 47bd734:papers/p1/report/report.md)", basename(v2_path), length(old)),
  sprintf("Results files read: %d text files under results/power_extension/ and papers/p1/results/", length(res_files)),
  "",
  sprintf("Numeric tokens in the new report: %d (%d distinct)", length(nt), length(unique(nt))),
  sprintf("  found in the V2 report:              %d", sum(in_old)),
  sprintf("  not in V2 but in results files:      %d", sum(!in_old & in_res)),
  sprintf("  NOT FOUND: %d %s", length(missing), if (length(missing)) paste(missing, collapse = " ") else ""),
  "",
  sprintf("Distinct numbers in V2 that no longer appear in the new report: %d", length(gone)),
  paste(" ", strwrap(paste(gone, collapse = " "), 96)),
  "",
  "Part 2: Table 3 recomputed from summary/rates.csv and rates_slope_2pl.csv",
  "  (cell: Type I range over no-DIF conditions [extreme-slope max]; mean power / clean-anchor benchmark)",
  p2,
  sprintf("  Table 3 cells checked: %d; numbers differing from the data: %d; ratings differing from the note's rule: %d",
          length(p2) , p2_bad, p2_warn),
  "",
  "Part 2: derived numbers in the Table 3 note, the findings and the abstract (data value; compare with the text)",
  p2c,
  "",
  sprintf("Tokens not found in V2 or the results files: %d; of these, recomputed in Part 2: %d; still NOT FOUND: %d %s",
          length(missing), length(missing) - length(missing_after), length(missing_after),
          paste(missing_after, collapse = " ")),
  "",
  sprintf("Lines in the new report that are not lines of V2 (the edits): %d", length(added_lines)),
  paste0("  | ", added_lines),
  "",
  sprintf("RESULT: %s", if (length(missing_after) == 0 && p2_bad == 0) "PASS" else "FAIL"))
writeLines(out, out_file, useBytes = TRUE)
cat(out, sep = "\n")
