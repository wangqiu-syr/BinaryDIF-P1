# P1 report tables, Part I (report §2.4): Tables 2–4, built only from the summary CSVs in
# results/power_extension/summary/ and P0's results/power_study/rates.csv. Run from the repository root:
#   LC_ALL=C.UTF-8 Rscript papers/p1/R/p1_tables_part1.R
# Writes papers/p1/results/report_tables_part1.md (markdown tables pasted into report §2.4).
# Tables 2-4 (aims 1-3) and Table 5 (aim 4: bias, RMSE and coverage of the DIF estimates).
out <- "papers/p1/results"; dir.create(out, showWarnings = FALSE, recursive = TRUE)
rd <- function(f) read.csv(file.path("results/power_extension/summary", f))
f3 <- function(x) ifelse(is.na(x), "–", sub("^(-?)0\\.", "\\1.", sprintf("%.3f", x)) |> sub(pattern = "^-", replacement = "−"))
f2 <- function(x) ifelse(is.na(x), "–", sub("^(-?)0\\.", "\\1.", sprintf("%.2f", x)) |> sub(pattern = "^-", replacement = "−"))
fs <- function(x) sub("^-", "−", sprintf("%+.3f", x))          # signed logits
fz <- function(x) sub("^-", "−", sprintf("%.1f", x))
md <- character(0); add <- function(...) md <<- c(md, ...)
r <- rd("rates.csv"); tr <- rd("tree_split.csv"); ev <- rd("exact_vs_simulated.csv")
sizes <- list(c(150, 150), c(250, 50), c(400, 100))

# ---- Table 2: all methods in P0's 40 conditions (Block A, Rasch items, equal groups)
meth2 <- c(oracle_theta = "Benchmark: θ known", cml_oracle = "Benchmark: CML LRT, clean anchor",
           mimic2011 = "MIMIC without impact path", mimic_msp = "MIMIC, scale purification (M-SP)",
           mh_purified = "Mantel–Haenszel, purified", cml_purified = "CML LRT, purified",
           cml_robust5 = "CML LRT, robust anchor (5 items)", cml_robust3 = "CML LRT, robust anchor (3 items)",
           tree_gated = "Rasch tree (gate) + anchortest", anchortest = "anchortest, no gate",
           irt2pl_purified = "2PL IRT LRT, purified (mirt)†", lr_purified = "Logistic regression, purified",
           broca = "BROCA-DIF (exploratory)")
added <- c("irt2pl_purified", "lr_purified", "broca")
A <- r[r$block == "A", ]
p0 <- read.csv("results/power_study/rates.csv")
key <- function(d, n) paste(n, d$impact, d$direction, d$dif, d$method)
A$p0_type1 <- p0$type1[match(key(A, A$n_R), key(p0, p0$n))]
A$p0_power <- p0$power[match(key(A, A$n_R), key(p0, p0$n))]
# Block A replication r <= 297 regenerates P0's replication r + 3 (seed bases 20261122 vs 20261119), so the
# rates of methods 1-10 are not an independent replication of P0. Agreement is logged as a consistency check only.
dd <- with(A[!(A$method %in% added) & A$method %in% names(meth2), ], c(type1 - p0_type1, power - p0_power))
cat(sprintf("Block A vs P0, methods 1-10: max |difference| %.4f over %d rates (shared data sets)\n",
            max(abs(dd), na.rm = TRUE), sum(!is.na(dd))))
add("TABLE_P1_METHODS",
    "| Method | Type I, no DIF, μ = 0 (n = 50–250) | Type I, no DIF, μ = 0.5 (n = 50–250) | Power, one-way 0.8, μ = 0: n = 50 / 100 / 150 / 250 |",
    "|---|---|---|---|")
for (m in names(meth2)) {
  d <- A[A$method == m, ]
  t0 <- d$type1[d$direction == "none" & d$impact == 0]; t5 <- d$type1[d$direction == "none" & d$impact == 0.5]
  pw <- d[d$direction == "one-way" & d$impact == 0 & d$dif == 0.8, ]; pw <- pw$power[order(pw$n_R)]
  add(sprintf("| %s | %s–%s | %s–%s | %s |", meth2[m], f3(min(t0)), f3(max(t0)), f3(min(t5)), f3(max(t5)),
              paste(f2(pw), collapse = " / ")))
}

# ---- Table 3: the extension conditions (Block B, plus the Rasch 150 + 150 cells of Block A for reference)
meth3 <- c(cml_purified = "CML", mh_purified = "MH", mimic_msp = "M-SP", irt2pl_purified = "mirt†", lr_purified = "LR")
row3 <- function(nR, nF, it, mu, dir) {
  d <- r[r$n_R == nR & r$n_F == nF & r$items == it & r$impact == mu & r$direction == dir & (dir == "none" | r$dif == 0.8), ]
  v <- sapply(names(meth3), function(m) { x <- d[d$method == m, ]; if (dir == "none") x$type1 else x$power })
  t <- tr[tr$n_R == nR & tr$n_F == nF & tr$items == it & tr$impact == mu & tr$direction == dir & (dir == "none" | tr$dif == 0.8), ]
  bench <- d[d$method == "cml_oracle", ]
  c(v, tree = t$split_rate, bench = if (dir == "none") NA else bench$power)
}
add("", "TABLE_P1_EXTENSION",
    paste0("| Groups | Items | μ | ", paste(meth3, collapse = " | "), " | Tree split | Benchmark power |"),
    paste0("|", strrep("---|", 3 + length(meth3) + 2)))
for (dir in c("none", "one-way")) {
  add(sprintf("| **%s** |  |  |%s", if (dir == "none") "Panel A: no DIF (Type I error, all 10 items)" else
              "Panel B: one-way DIF of 0.8 logits on i1, i5, i10 (power)", strrep("  |", length(meth3) + 2)))
  for (s in sizes) for (it in c("Rasch", "2PL")) for (mu in c(0, 0.5)) {
    v <- row3(s[1], s[2], it, mu, dir)
    add(sprintf("| %d + %d | %s | %s | %s | %s | %s |", s[1], s[2], it, mu,
                paste(f3(v[names(meth3)]), collapse = " | "), f3(v["tree"]), f3(v["bench"])))
  }
}

# ---- Table 4: exact against simulated
e4 <- function(hyp, q, nR, nF, it, mu, item) ev[ev$hypothesis == hyp & ev$quantity == q & ev$n_R == nR & ev$n_F == nF &
                                            ev$items == it & ev$impact == mu & ev$item %in% item, ]
add("", "TABLE_P1_EXACT", "| Quantity | Groups | μ | Exact | Simulated (MCSE)‡ | z‡ |", "|---|---|---|---|---|---|")
rowx <- function(lab, sz, mu, ex, sim, mc) add(sprintf("| %s | %s | %s | %s | %s (%s) | %s |", lab, sz, mu, ex, sim, mc,
                                                       fz((as.numeric(sub("−", "-", sim)) - as.numeric(sub("−", "-", ex))) / as.numeric(mc))))
for (q in c("power, CML LRT with clean anchor", "power, theta known")) for (s in sizes) {
  ex <- mean(e4("E1", q, s[1], s[2], "Rasch", 0, c("i1", "i5", "i10"))$exact_corrected)
  m <- if (q == "power, theta known") "oracle_theta" else "cml_oracle"
  d <- r[r$n_R == s[1] & r$n_F == s[2] & r$items == "Rasch" & r$impact == 0 & r$direction == "one-way" & r$dif == 0.8 & r$method == m, ]
  lab <- if (m == "cml_oracle") "E1: power, CML LRT with clean anchor (i1, i5, i10)" else "E1: power, θ known (i1, i5, i10)"
  add(sprintf("| %s | %d + %d | 0 | %s | %s (%s) | %s |", lab, s[1], s[2], f3(ex), f3(d$power), f3(d$power_mcse),
              fz((d$power - ex) / d$power_mcse)))
}
for (mu in c(0, 0.5)) for (s in sizes) {
  x <- e4("E2", "Type I, CML LRT with all other items as anchor", s[1], s[2], "2PL", mu, "slope group: extreme")
  add(sprintf("| E2: Type I, CML LRT with all other items as anchor (six items with a = 0.7 or 1.4) | %d + %d | %s | %s | %s (%s) | %s |",
              s[1], s[2], mu, f3(x$exact_corrected), f3(x$simulated), f3(x$mcse), fz(x$z)))
}
for (g in list(c("high", "i3", "i6", "i9"), c("low", "i2", "i4", "i8"))) for (s in sizes) {
  x <- e4("E2", "artificial DIF (mean estimate, logits)", s[1], s[2], "2PL", 0.5, g[-1])
  add(sprintf("| E2: artificial DIF, CML estimate, logits (a = %s: %s) | %d + %d | 0.5 | %s | %s (%s) | %s to %s |",
              if (g[1] == "high") "1.4" else "0.7", paste(g[-1], collapse = ", "), s[1], s[2],
              fs(mean(x$exact_corrected)), fs(mean(x$simulated)), f3(max(x$mcse)), fz(min(x$z)), fz(max(x$z))))
}
for (mu in c(0, 0.5)) for (s in sizes) {
  x <- e4("E3", "rejection rate of the global CML LR test", s[1], s[2], "2PL", mu, "global")
  add(sprintf("| E3: global CML LR test (df = 9), 2PL items | %d + %d | %s | %s | %s (%s) | %s |",
              s[1], s[2], mu, f3(x$exact_corrected), f3(x$simulated), f3(x$mcse), fz(x$z)))
}
# ---- Table 5: aim 4, bias, RMSE and coverage of the DIF estimates (150 + 150, Rasch, one-way DIF of 0.8)
a4 <- rd("aim4_pooled.csv")
meth5 <- meth2[setdiff(names(meth2), "tree_gated")]          # the tree gate gives no estimate of its own
add("", "TABLE_P1_AIM4",
    "| Method | DIF items: bias | RMSE | Coverage | Clean items: bias | RMSE | Coverage |",
    "|---|---|---|---|---|---|---|")
for (mu in c(0, 0.5)) {
  add(sprintf("| **%s** |  |  |  |  |  |  |", if (mu == 0) "Panel A: no impact (μ = 0)" else "Panel B: impact (μ = 0.5 SD)"))
  for (m in names(meth5)) {
    g <- function(grp, col) { x <- a4[a4$block == "A" & a4$n_R == 150 & a4$items == "Rasch" & a4$direction == "one-way" &
                                       a4$dif == 0.8 & a4$impact == mu & a4$method == m & a4$item_group == grp, col]
                              if (length(x) == 1) x else NA }
    add(sprintf("| %s | %s | %s | %s | %s | %s | %s |", meth5[m],
                f3(g("dif", "bias")), f3(g("dif", "rmse")), f3(g("dif", "coverage")),
                f3(g("clean", "bias")), f3(g("clean", "rmse")), f3(g("clean", "coverage"))))
  }
}
writeLines(md, file.path(out, "report_tables_part1.md"))
writeLines(capture.output(sessionInfo()), file.path(out, "p1_tables_part1_sessionInfo.txt"))
