## =============================================================================
## 20_s3_checks.R
## P1 S3 (2026-12-08): the counts and checks quoted in the report's deviations section (§2.5) and in
## the exhibit fixes (R1's minors 8 and 11). Reads only stored outputs; nothing random; no rerun.
##   Rscript R/20_s3_checks.R            -> results/power_extension/summary_s3/s3_checks.txt
## =============================================================================
IN <- file.path("results", "power_extension"); SM <- file.path(IN, "summary")
OUTD <- file.path(IN, "summary_s3"); dir.create(OUTD, showWarnings = FALSE)
out <- c("R/20_s3_checks.R (P1 S3, 2026-12-08)", "")
add <- function(f, ...) out <<- c(out, if (...length()) sprintf(f, ...) else f)
r <- read.csv(file.path(SM, "rates.csv")); s <- read.csv(file.path(SM, "rates_slope_2pl.csv")); s <- s[s$direction == "none", ]   # Type I only
ev <- read.csv(file.path(SM, "exact_vs_simulated.csv"))
SZ <- list(c(150, 150), c(250, 50), c(400, 100))

## 1. E2 rules (c) and (d): the implementation as run, and the alternative readings (deviation (g))
add("1. E2 rules (c) and (d), purified CML LRT and purified MH (2PL, no DIF)")
for (m in c("cml_purified", "mh_purified")) {
  ext0 <- sapply(SZ, function(z) s$type1[s$method == m & s$n_R == z[1] & s$n_F == z[2] & s$impact == 0 & s$slope_group == "extreme"])
  all0 <- sapply(SZ, function(z) r$type1[r$method == m & r$n_R == z[1] & r$n_F == z[2] & r$items == "2PL" & r$impact == 0 & r$direction == "none"])
  add("  %s (c) as run, six extreme-slope items, mu 0: %s -> all in [.035, .065]: %s", m,
      paste(sprintf("%.4f", ext0), collapse = ", "), all(ext0 >= .035 & ext0 <= .065))
  add("  %s (c) alternative, all ten items, mu 0:      %s -> all in [.035, .065]: %s", m,
      paste(sprintf("%.4f", all0), collapse = ", "), all(all0 >= .035 & all0 <= .065))
  for (mu in c(0.5, 0)) {
    d <- sapply(list(c(400, 100), c(250, 50)), function(z)
      s$type1[s$method == m & s$n_R == z[1] & s$n_F == z[2] & s$impact == mu & s$slope_group == "extreme"])
    add("  %s (d) at mu %.1f (%s): 400+100 %.4f vs 250+50 %.4f -> exceeds: %s", m, mu,
        if (mu == 0.5) "as run" else "alternative", d[1], d[2], d[1] > d[2])
  }
}

## 2. Method 11: LR cut to 0 (decision 8), counted in the three stored method 11 files (deviation (f))
add(""); add("2. Method 11, item tests with the LR cut to 0 (LR = max(0, raw LR); stat 0, p = 1)")
cl <- readRDS(file.path(IN, "replications_m11.rds"))                       # cloud run, 300 replications
cut_cl <- is.na(cl$se) & !is.na(cl$stat)
add("  cloud run, reps 1-300: %d of %d item tests (se missing, stat present; stat == 0 in all: %s)",
    sum(cut_cl), nrow(cl), all(cl$stat[cut_cl] == 0))
add("  cloud run, reps 1-100: %d of %d item tests", sum(cut_cl & cl$rep <= 100), sum(cl$rep <= 100))
ap <- readRDS(file.path(IN, "m11_aprime", "replications_m11_aprime.rds"))  # A' rerun, reps 1-100
add("  A' rerun, reps 1-100: raw LR < 0 in %d, raw LR < -0.01 in %d, of %d item tests; stat == 0 in all with raw LR < 0: %s",
    sum(ap$lr_raw < 0, na.rm = TRUE), sum(ap$lr_raw < -0.01, na.rm = TRUE), nrow(ap), all(ap$stat[which(ap$lr_raw < 0)] == 0))
k <- function(d) paste(d$cell, d$rep, d$item)
add("  the A' rerun's raw LR < 0 rows are the cloud run's cut rows in reps 1-100: %s",
    setequal(k(ap[which(ap$lr_raw < 0), ]), k(cl[cut_cl & cl$rep <= 100, ])))
lap <- readRDS(file.path(IN, "replications.rds")); lap <- lap[lap$method == "irt2pl_purified", ]   # laptop, primary
add("  laptop run (primary), reps 1-100: %d of %d item tests (se missing, stat present)",
    sum(is.na(lap$se) & !is.na(lap$stat)), nrow(lap))
rm(lap, cl)

## 3. R1 minor 8: CML LRT (all other items as anchor) Type I by slope group against exact, 2PL, no DIF
add(""); add("3. E2 slope groups, CML LRT with all other items as anchor: simulated minus exact (6 cells: 3 sizes x 2 impacts)")
q <- "Type I, CML LRT with all other items as anchor"
for (g in c("low", "high", "mid", "extreme")) {
  e <- ev[ev$hypothesis == "E2" & ev$quantity == q & ev$item == paste("slope group:", g), ]
  add("  %-7s above exact in %d of %d cells; z: %s", g, sum(e$diff > 0), nrow(e),
      paste(sprintf("%+.1f", e$z[order(e$impact, e$n_R)]), collapse = " "))
}
add("  all comparisons: %d; |z| > 2: %d; |z| > 2.58: %d", nrow(ev[!is.na(ev$z), ]), sum(abs(ev$z) > 2, na.rm = TRUE),
    sum(abs(ev$z) > 2.58, na.rm = TRUE))

## 4. Figure 2/2a, rates above the .14 cap (drawn as labelled arrows)
add(""); add("4. Type I by slope group above .14 (2PL, no DIF; methods in Figures 2 and 2a)")
fm <- c("cml_purified", "mh_purified", "mimic_msp", "irt2pl_purified", "lr_purified", "tree_gated", "broca")
h <- s[s$direction == "none" & s$method %in% fm & s$type1 > .14, ]
for (i in seq_len(nrow(h))) add("  %s %d + %d mu %.1f %s: %.4f", h$method[i], h$n_R[i], h$n_F[i], h$impact[i], h$slope_group[i], h$type1[i])
h2 <- s[s$direction == "none" & s$method %in% fm & s$type1 <= .14 & s$type1 + 2 * s$type1_mcse > .14, ]
add("  error bars (±2 MCSE) crossing .14 with the point below it: %d", nrow(h2))

## 5. Figure 1 redesign (lead session, 2026-12-08): power at mu = 0.5, and clean-item Type I at mu = 0 in the same cells
add(""); add("5. Rasch items, one-way DIF of 0.8: power at mu = 0.5 and clean-item Type I at mu = 0 (all six sizes)")
m5 <- c("cml_oracle", "cml_purified", "mh_purified", "mimic_msp", "irt2pl_purified", "tree_gated", "lr_purified", "broca")
f5 <- r[r$items == "Rasch" & r$direction == "one-way" & r$dif == 0.8 & r$method %in% m5, ]
for (m in m5) { a <- f5[f5$method == m & f5$impact == 0.5, ]; b <- f5[f5$method == m & f5$impact == 0, ]
  add("  %-16s power mu 0.5: %.3f-%.3f; clean-item Type I mu 0: %.3f-%.3f", m, min(a$power), max(a$power), min(b$type1), max(b$type1)) }
writeLines(out, file.path(OUTD, "s3_checks.txt")); cat(out, sep = "\n")
