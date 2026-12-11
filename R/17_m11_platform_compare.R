## =============================================================================
## 17_m11_platform_compare.R
## P1 Part I, method 11 (2PL IRT LRT, purified; mirt): laptop run vs cloud run, replications 1-100.
## Written 2026-12-06 in the S1 reconciliation (review consensus, from_code/2026-12-06_p1-review-
## consensus.md, sections 2.2 and 2.5). Reads stored rows only; fits nothing; base R.
##
##   laptop (primary, decision 2): results/power_extension/replications.rds, method irt2pl_purified
##          (aded6fc; 100 replications per cell; R 4.5.1, mirt 1.48)
##   cloud  (sensitivity, rates only): results/power_extension/replications_m11.rds, reps 1-100
##          (142f797; 300 replications per cell)
## Both files store stat to 4 decimals, p to 4 significant digits, est and se to 5 decimals, so
## "identical" below means identical at that stored rounding.
##
##   Rscript R/17_m11_platform_compare.R
## Output: results/power_extension/m11_platform_compare/ (compare.txt, by_cell.csv, sessionInfo.txt)
## =============================================================================
OUT <- file.path("results", "power_extension", "m11_platform_compare")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
key <- c("cell", "rep", "item")
x <- readRDS(file.path("results", "power_extension", "replications.rds"))
lap <- x[x$method == "irt2pl_purified", c(key, "stat", "p", "est", "se", "true_shift")]
cld <- readRDS(file.path("results", "power_extension", "replications_m11.rds"))
cld <- cld[cld$rep <= 100, c(key, "stat", "p", "est", "se")]
for (d in c("lap", "cld")) { v <- get(d); v$item <- as.character(v$item); assign(d, v) }
stopifnot(nrow(lap) == 60000, nrow(cld) == 60000, !anyDuplicated(lap[, key]), !anyDuplicated(cld[, key]))
m <- merge(lap, cld, by = key, suffixes = c("_lap", "_cld"))
stopifnot(nrow(m) == 60000)

same <- function(a, b) (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b)
flag <- function(p) !is.na(p) & p < .05
m$flag_lap <- flag(m$p_lap); m$flag_cld <- flag(m$p_cld)
m$dec_same <- m$flag_lap == m$flag_cld
m$stat_same <- same(m$stat_lap, m$stat_cld); m$p_same <- same(m$p_lap, m$p_cld)
m$est_same <- same(m$est_lap, m$est_cld); m$se_same <- same(m$se_lap, m$se_cld)
## one-sided decisions use the sign of the statistic
m$sign_same <- same(sign(m$stat_lap), sign(m$stat_cld))

## estimate breakdown with near-zero slopes (consensus 2.5), from the primary laptop rows
deg <- function(d, s) c(abs_est_gt5 = sum(abs(d[[paste0("est_", s)]]) > 5, na.rm = TRUE),
                        se_na_stat_present = sum(is.na(d[[paste0("se_", s)]]) & !is.na(d[[paste0("stat_", s)]])),
                        stat_na = sum(is.na(d[[paste0("stat_", s)]])))
dl <- deg(m, "lap"); dc <- deg(m, "cld")

bc <- do.call(rbind, lapply(split(m, m$cell), function(d) data.frame(cell = d$cell[1], rows = nrow(d),
  decisions_differ = sum(!d$dec_same), stat_differ = sum(!d$stat_same), p_differ = sum(!d$p_same),
  est_differ = sum(!d$est_same), se_differ = sum(!d$se_same), stat_sign_differ = sum(!d$sign_same),
  lap_abs_est_gt5 = sum(abs(d$est_lap) > 5, na.rm = TRUE), cld_abs_est_gt5 = sum(abs(d$est_cld) > 5, na.rm = TRUE),
  lap_se_na = sum(is.na(d$se_lap) & !is.na(d$stat_lap)))))
write.csv(bc, file.path(OUT, "by_cell.csv"), row.names = FALSE)

dd <- m[!m$est_same, ]
txt <- c("Method 11, laptop (primary) vs cloud, replications 1-100 of 60 cells (60,000 item tests)",
         sprintf("Generated %s by R/17_m11_platform_compare.R; values compared at the stored rounding.", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC")),
         "",
         sprintf("Test decisions (two-sided p < .05) identical: %d of %d", sum(m$dec_same), nrow(m)),
         sprintf("Sign of the statistic identical:            %d of %d", sum(m$sign_same), nrow(m)),
         sprintf("stat identical: %d; p identical: %d; est identical: %d; se identical: %d",
                 sum(m$stat_same), sum(m$p_same), sum(m$est_same), sum(m$se_same)),
         sprintf("Largest |stat difference|: %.4f; largest |p difference|: %.4g",
                 max(abs(m$stat_lap - m$stat_cld), na.rm = TRUE), max(abs(m$p_lap - m$p_cld), na.rm = TRUE)),
         sprintf("Rows where est differs: median |est| laptop %.3f vs all rows %.3f; median se laptop %.3f vs all rows %.3f",
                 median(abs(dd$est_lap), na.rm = TRUE), median(abs(m$est_lap), na.rm = TRUE),
                 median(dd$se_lap, na.rm = TRUE), median(m$se_lap, na.rm = TRUE)),
         "",
         "Estimate breakdown, est = (d_F - d_R) / a (consensus 2.5):",
         sprintf("  laptop: |est| > 5 in %d rows; se missing with a statistic present (LR cut to 0) in %d rows; stat missing in %d rows",
                 dl[["abs_est_gt5"]], dl[["se_na_stat_present"]], dl[["stat_na"]]),
         sprintf("  cloud:  |est| > 5 in %d rows; se missing with a statistic present (LR cut to 0) in %d rows; stat missing in %d rows",
                 dc[["abs_est_gt5"]], dc[["se_na_stat_present"]], dc[["stat_na"]]),
         "",
         "Per cell: by_cell.csv.")
writeLines(txt, file.path(OUT, "compare.txt")); writeLines(txt)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
