# P1 report figures, Part I (report §2.4): built only from the summary CSVs in
# results/power_extension/summary/. Run from the repository root:
#   LC_ALL=C.UTF-8 Rscript papers/p1/R/p1_figures.R   (a UTF-8 locale is needed for μ and –)
# Figure 1: power against n_eq (E1). Figure 2: Type I error by slope group (E2).
# Figure 3: BROCA-DIF against logistic regression (aim 5, exploratory).
# Figure 4: aim 4, bias and coverage of the clean items' DIF estimates against group size.
# S3 (2026-12-08): Figure 1 redesigned (both impacts, 2 x 4 panels, tree added); the Rasch tree (method 8) added to Figure 2; Figure 2a merged into Figure 2 (BROCA-DIF,
# method 13, now in Figure 2). Figure 2's y-axis stops at .14: off-scale rates are not drawn, their lines break,
# and an arrow in the method's colour, labelled with the rate, marks each at the top edge. The .035-.065 band is
# drawn only where rule E2(c) applies (mu = 0); the black dash is in the legend as E2(a)'s target. Figure 4 picks up method 11's A' rows from aim4_pooled.csv.
# 2026-12-10: legend and panel labels use P0's method names (P0 report, Table 7; method 8 without "(baseline)"). Figure 4's legend
# now has 4 rows (the longer names do not fit in 3); Figure 2's x limits are unname()d (ggplot2 >= 4 labels named limits
# by their names; no change under 3.4.4).
suppressPackageStartupMessages(library(ggplot2))
set.seed(20261124)  # nothing random below; set for the record
out <- "papers/p1/results"; dir.create(out, showWarnings = FALSE, recursive = TRUE)
rd <- function(f) read.csv(file.path("results/power_extension/summary", f))

# Methods shown, in fixed order, with fixed colours (categorical slots 1-5, validated) and shapes
meth <- c(cml_purified = "CML LRT, purified", mh_purified = "Mantel–Haenszel, purified",
          mimic_msp = "MIMIC with scale purification (M-SP)", irt2pl_purified = "2PL IRT LRT, purified (mirt)",
          lr_purified = "Logistic regression, purified")
cols <- setNames(c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"), meth)
shps <- setNames(c(16, 17, 15, 18, 25), meth)
# BROCA-DIF (method 13) is categorical slot 6 (the six-slot palette validated)
meth6 <- c(meth, broca = "BROCA-DIF (exploratory)")
cols6 <- setNames(c(cols, "#008300"), meth6); shps6 <- setNames(c(shps, 4), meth6)
# The Rasch tree (method 8: tree gate + anchortest) takes categorical slot 7 (#6250d6, as in Figure 4's validated
# 7-slot palette; the tree has no estimate, so it never shares a figure with Figure 4's MIMIC slot-7 series)
tree <- c(tree_gated = "Rasch tree + anchortest")
meth2t <- c(meth, tree); cols2t <- setNames(c(cols, "#6250d6"), meth2t); shps2t <- setNames(c(shps, 3), meth2t)
meth7 <- c(meth, tree, meth6["broca"]); cols7 <- setNames(c(cols2t, "#008300"), meth7); shps7 <- setNames(c(shps2t, 4), meth7)
ink <- "#0b0b0b"; ink2 <- "#52514e"; grid <- "#e4e3df"; benchcol <- "#52514e"
theme_p1 <- theme_minimal(base_size = 10, base_family = "DejaVu Sans") +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = grid, linewidth = .3),
        axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink),
        strip.text = element_text(colour = ink, face = "bold", hjust = 0),
        legend.position = "bottom", legend.title = element_blank(), legend.text = element_text(colour = ink),
        plot.background = element_rect(fill = "white", colour = NA))
fmt <- function(x) sub("^0\\.", ".", sprintf("%.2f", x))

# ---- Figure 1: power against n_eq (Rasch items, one-way DIF of 0.8 logits), at μ = 0 and at μ = 0.5
# Redesigned in S3 (2026-12-08) at the author's request: both impacts, so that the methods whose power collapses
# under impact (logistic regression, BROCA-DIF) are not shown only at μ = 0. 2 x 4 panels, fixed scales.
r <- rd("rates.csv")
m1 <- c(cml_oracle = "CML LRT, true clean anchor (benchmark)", cml_purified = meth[["cml_purified"]],
        mh_purified = meth[["mh_purified"]], mimic_msp = meth[["mimic_msp"]], irt2pl_purified = meth[["irt2pl_purified"]],
        tree, lr_purified = meth[["lr_purified"]], broca = meth6[["broca"]])
f1 <- r[r$items == "Rasch" & r$direction == "one-way" & r$dif == 0.8 & r$method %in% names(m1), ]
stopifnot(nrow(f1) == length(m1) * 6 * 2)                 # 8 methods x 6 sizes x 2 impacts
f1$n_eq <- 2 / (1 / f1$n_R + 1 / f1$n_F)
lev1 <- c(eq = "Equal groups (50, 100, 150, 250 per group), joined",
          uneq = "Unequal groups, not joined: 250 + 50 (n_eq 83.3), 400 + 100 (n_eq 160)")
f1$design <- factor(ifelse(f1$n_R == f1$n_F, lev1[["eq"]], lev1[["uneq"]]), levels = lev1)
f1$panel <- factor(m1[f1$method], levels = m1)
s1 <- c("No impact (μ = 0)", "Impact (μ = 0.5 SD)", "Exact power, CML LRT with clean anchor (μ = 0)")
f1$what <- factor(ifelse(f1$impact == 0, s1[1], s1[2]), levels = s1)
bal <- f1[f1$n_R == f1$n_F, ]
# Exact power of the clean-anchor CML LRT (the benchmark), mean over i1, i5, i10. The CML functions below
# are copied from R/13_extension_predict.R (commit dae28be) so that this script does not rerun R/13.
# With μ = 0 the pseudo-true parameters do not depend on n, so the noncentrality is exactly
# proportional to n_eq: compute it once at 100 + 100 and scale.
source("R/power/exact_power.R")         # GRID_Z, GRID_W, patterns(), power_chi1()
b0 <- c(-1, -1, -1, 0, 0, 0, 0, 1, 1, 1); dif_items <- c(1, 5, 10); k <- 10; ones <- rep(1, k)
pattern_p <- function(Y, a, b, mu) {
  th <- mu + GRID_Z; eta <- sweep(outer(a, th), 1, a * b)
  L <- Y %*% plogis(eta, log.p = TRUE) + (1 - Y) %*% plogis(eta, log.p = TRUE, lower.tail = FALSE)
  L <- L + matrix(log(GRID_W), nrow(Y), length(th), byrow = TRUE)
  m <- apply(L, 1, max); exp(m + log(rowSums(exp(L - m))))
}
summ_group <- function(S, a, b, mu) {
  Y <- patterns(length(S)); p <- pattern_p(Y, a[S], b[S], mu); r <- rowSums(Y)
  list(m = colSums(Y * p), pr = tapply(p, factor(r, levels = 0:length(S)), sum))
}
log_gamma <- function(b) { e <- exp(-b); g <- c(1, numeric(length(b)))
  for (i in seq_along(e)) g[2:(i + 1)] <- g[2:(i + 1)] + e[i] * g[1:i]; log(g) }
ell <- function(b, s) -sum(b * s$m) - sum(s$pr * log_gamma(b))
sz <- function(par) c(par, -sum(par))
cml_item <- function(S, j, a, bR, bF, mu, nR, nF) {
  sR <- summ_group(S, a, bR, 0); sF <- summ_group(S, a, bF, -mu); kk <- length(S)
  comp <- optim(rep(0, kk - 1), function(p) -(nR * ell(sz(p), sR) + nF * ell(sz(p), sF)),
                method = "BFGS", control = list(reltol = 1e-14, maxit = 2000))
  aug <- optim(c(comp$par, 0), function(p) { b <- sz(p[-kk]); bf <- b; bf[j] <- b[j] - p[kk]
                 -(nR * ell(b, sR) + nF * ell(bf, sF)) },
               method = "BFGS", control = list(reltol = 1e-14, maxit = 2000))
  2 * (comp$value - aug$value)
}
bF <- b0; bF[dif_items] <- b0[dif_items] - 0.8; clean <- setdiff(1:k, dif_items)
ncp100 <- sapply(dif_items, function(j) { S <- sort(c(clean, j)); cml_item(S, which(S == j), ones, b0, bF, 0, 100, 100) })
ex <- data.frame(n_eq = seq(40, 275, by = 1))
ex$power <- sapply(ex$n_eq, function(n) mean(power_chi1(ncp100 * n / 100)))
chk <- mean(power_chi1(ncp100 * 1.5))   # protocol E1: .781 at 150 + 150
if (abs(chk - .781) > .001) stop(sprintf("exact curve check failed: %.4f at 150 + 150, protocol .781", chk))
ex <- merge(ex, data.frame(panel = factor(levels(f1$panel), levels = levels(f1$panel))))
ex$what <- factor(s1[3], levels = s1)
c1 <- setNames(c("#2a78d6", "#eb6834", ink2), s1); l1 <- setNames(c("solid", "42", "11"), s1)
p1 <- ggplot(f1, aes(n_eq, power, colour = what, linetype = what)) +
  geom_line(data = ex, linewidth = .45) +
  geom_line(data = bal, aes(group = what), linewidth = .55) +
  geom_errorbar(aes(ymin = power - 2 * power_mcse, ymax = power + 2 * power_mcse), width = 0, linewidth = .45,
                linetype = "solid") +
  geom_point(aes(shape = design), size = 1.9, stroke = .8, fill = "white") +
  facet_wrap(~panel, nrow = 2, labeller = label_wrap_gen(20)) +
  scale_colour_manual(values = c1, name = NULL, drop = FALSE) +
  scale_linetype_manual(values = l1, name = NULL, drop = FALSE) +
  scale_shape_manual(values = c(16, 21), name = NULL) +
  guides(colour = guide_legend(order = 1, nrow = 1, override.aes = list(shape = NA, linewidth = .6)),
         linetype = guide_legend(order = 1, nrow = 1),
         shape = guide_legend(order = 2, nrow = 2, override.aes = list(colour = ink2, linetype = 0))) +
  scale_x_continuous(breaks = c(50, 100, 150, 250), limits = c(40, 275)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, .2), labels = fmt) +
  labs(x = expression(paste("Harmonic-mean group size, ", n[eq] == 2 / (1/n[R] + 1/n[F]))),
       y = "Power (mean over the three DIF items)") +
  theme_p1 + theme(panel.grid.major.x = element_blank(), legend.box = "vertical", legend.spacing.y = unit(0, "pt"),
                   strip.text = element_text(colour = ink, face = "bold", hjust = 0, size = 8.5),
                   panel.spacing.x = unit(.9, "lines"))
ggsave(file.path(out, "figure1_power_neq.pdf"), p1, width = 7.5, height = 5.4, device = cairo_pdf)
ggsave(file.path(out, "figure1_power_neq.png"), p1, width = 7.5, height = 5.4, dpi = 300, bg = "white")

# ---- Figure 2: Type I error by slope group (2PL items, no DIF)
s <- rd("rates_slope_2pl.csv")
f2 <- s[s$direction == "none" & s$method %in% names(meth7), ]
f2$method <- factor(meth7[f2$method], levels = meth7)
slev <- c(low = "0.7", mid = "1.0", high = "1.4", extreme = "0.7 and 1.4\npooled")
f2$slope <- factor(slev[f2$slope_group], levels = slev)
f2$size <- factor(paste0(f2$n_R, " + ", f2$n_F), levels = c("150 + 150", "250 + 50", "400 + 100"))
f2$imp <- factor(ifelse(f2$impact == 0, "No impact (μ = 0)", "Impact (μ = 0.5 SD)"),
                 levels = c("No impact (μ = 0)", "Impact (μ = 0.5 SD)"))
# y-axis capped at .14. Off-scale rates get y = NA: no point, no error bar, and the connecting line breaks there
# (rows are kept, so the dodge positions of the other methods do not move). Error bars of on-scale points that
# reach above .14 are clipped at the edge by coord_cartesian.
CAP <- .14; k <- length(meth7); dodge <- .9
stopifnot(all(table(f2$method, f2$slope, f2$size, f2$imp) == 1))   # every method in every slope group
f2$off <- f2$type1 > CAP
f2$y <- ifelse(f2$off, NA, f2$type1)
f2$lo <- ifelse(f2$off, NA, f2$type1 - 2 * f2$type1_mcse); f2$hi <- ifelse(f2$off, NA, f2$type1 + 2 * f2$type1_mcse)
# Arrows at the off-scale points' dodged x (reproduces position_dodge: centre + (i - (k + 1)/2) * width / k)
up <- f2[f2$off, ]
up$x <- as.numeric(up$slope) + (as.numeric(up$method) - (k + 1) / 2) * dodge / k
up$lab <- sub("^0", "", sprintf("%.3f", up$type1))
# E2 rule (a)'s target: the exact Type I error of the CML LRT with all other items as anchor, mean of the six
# extreme-slope items, at μ = 0.5 (protocol §6: .076, .064, .078); drawn in the pooled column
pred <- data.frame(size = factor(c("150 + 150", "250 + 50", "400 + 100"), levels = levels(f2$size)),
                   imp = factor("Impact (μ = 0.5 SD)", levels = levels(f2$imp)), y = c(.076, .064, .078),
                   what = "E2(a) target, CML LRT (exact)")
band <- data.frame(imp = factor("No impact (μ = 0)", levels = levels(f2$imp)))   # rule E2(c): .05 ± .015 at μ = 0
dg <- position_dodge(width = dodge)
p2 <- ggplot(f2, aes(slope, y, colour = method, shape = method, fill = method, group = method)) +
  geom_rect(data = band, aes(xmin = -Inf, xmax = Inf, ymin = .035, ymax = .065), inherit.aes = FALSE,
            fill = "#ecebe7") +
  geom_vline(xintercept = 3.5, colour = grid, linewidth = .4) +
  geom_hline(yintercept = .05, colour = ink2, linewidth = .3) +
  geom_segment(data = pred, aes(x = 4 - dodge / 2, xend = 4 + dodge / 2, y = y, yend = y, linetype = what),
               inherit.aes = FALSE, colour = ink, linewidth = .8) +
  geom_line(data = f2[f2$slope_group != "extreme", ], position = dg, linewidth = .35, alpha = .4, na.rm = TRUE) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = dg, width = 0, linewidth = .4, na.rm = TRUE) +
  geom_point(position = dg, size = 1.8, na.rm = TRUE) +
  geom_segment(data = up, aes(x = x, xend = x, y = CAP - .013, yend = CAP - .0005), inherit.aes = FALSE,
               colour = cols7[as.character(up$method)], linewidth = .5,
               arrow = arrow(length = unit(.055, "inches"), type = "closed")) +
  geom_text(data = up, aes(x = x, y = CAP - .015, label = lab), inherit.aes = FALSE, colour = ink2, size = 2,
            angle = 90, hjust = 1, family = "DejaVu Sans") +
  facet_grid(imp ~ size) +
  coord_cartesian(ylim = c(0, CAP), expand = FALSE, clip = "on") +
  scale_colour_manual(values = cols7) + scale_fill_manual(values = cols7) + scale_shape_manual(values = shps7) +
  scale_linetype_manual(values = "solid", name = NULL) +
  scale_y_continuous(labels = fmt, breaks = seq(0, CAP, .02)) +
  scale_x_discrete(limits = unname(slev), expand = expansion(add = .55)) +
  labs(x = "Item slope (a)", y = "Type I error (pooled over the items in the slope group)") +
  guides(colour = guide_legend(nrow = 3, order = 1), shape = guide_legend(nrow = 3, order = 1),
         fill = guide_legend(nrow = 3, order = 1),
         linetype = guide_legend(order = 2, override.aes = list(linewidth = .8, colour = ink))) +
  theme_p1 + theme(panel.grid.major.x = element_blank(), strip.text.y = element_text(angle = 270, hjust = .5),
                   panel.spacing.y = unit(1.1, "lines"), legend.box = "vertical", legend.spacing.y = unit(0, "pt"))
ggsave(file.path(out, "figure2_type1_slope.pdf"), p2, width = 7.5, height = 6.4, device = cairo_pdf)
ggsave(file.path(out, "figure2_type1_slope.png"), p2, width = 7.5, height = 6.4, dpi = 300, bg = "white")

# ---- Figure 3: BROCA-DIF against logistic regression (aim 5, exploratory), all 60 conditions
# Paired difference (BROCA-DIF minus logistic regression) against logistic regression's own rate, ±2 paired MCSE.
# Colour = which method has the higher rate (red BROCA-DIF, blue logistic regression, grey equal);
# filled = a difference by the protocol's rule (|difference| > 2 paired MCSE), open = a tie (no difference).
a5 <- rd("aim5_broca_vs_lr.csv")
a5$measure <- factor(c(type1 = "Type I error", power = "Power", power_size_adjusted = "Size-adjusted power")[a5$measure],
                     levels = c("Type I error", "Power", "Size-adjusted power"))
a5$higher <- factor(ifelse(a5$diff_broca_minus_lr > 0, "BROCA-DIF higher",
                    ifelse(a5$diff_broca_minus_lr < 0, "Logistic regression higher", "Equal rates")),
                    levels = c("BROCA-DIF higher", "Logistic regression higher", "Equal rates"))
a5$rule <- factor(ifelse(a5$described_as == "difference", "Difference (> 2 paired MCSE)", "Tie (≤ 2 paired MCSE)"),
                  levels = c("Difference (> 2 paired MCSE)", "Tie (≤ 2 paired MCSE)"))
hcol <- c("BROCA-DIF higher" = "#d03b3b", "Logistic regression higher" = "#2a78d6", "Equal rates" = "#8a8984")
p3 <- ggplot(a5, aes(lr_purified, diff_broca_minus_lr, colour = higher)) +
  geom_hline(yintercept = 0, colour = ink2, linewidth = .3) +
  geom_errorbar(aes(ymin = diff_broca_minus_lr - 2 * diff_mcse_paired, ymax = diff_broca_minus_lr + 2 * diff_mcse_paired),
                width = 0, linewidth = .4, alpha = .55) +
  geom_point(aes(shape = rule), size = 2, stroke = .8, fill = "white") +
  facet_wrap(~measure, ncol = 3, scales = "free_x") +
  scale_colour_manual(values = hcol, name = "Colour: which rate is higher") +
  scale_shape_manual(values = c(16, 21), name = "Fill: paired difference") +
  guides(colour = guide_legend(order = 1, override.aes = list(shape = 16, size = 2.4)),
         shape = guide_legend(order = 2, override.aes = list(colour = ink2, size = 2.4))) +
  scale_x_continuous(labels = fmt, breaks = function(l) if (l[2] > .6) c(.25, .5, .75) else seq(.1, .5, .1), expand = expansion(mult = .06)) +
  scale_y_continuous(labels = function(x) sub("0\\.", ".", sprintf("%+.3f", x)) |> sub(pattern = "^-", replacement = "−")) +
  labs(x = "Rate of logistic regression (purified) in the condition",
       y = "BROCA-DIF − logistic regression\n(difference in rate)") +
  theme_p1 + theme(panel.spacing.x = unit(1.4, "lines"), legend.box = "vertical", legend.spacing.y = unit(0, "pt"),
                   legend.title = element_text(colour = ink, size = 9))
ggsave(file.path(out, "figure3_broca_vs_lr.pdf"), p3, width = 7.5, height = 4.2, device = cairo_pdf)
ggsave(file.path(out, "figure3_broca_vs_lr.png"), p3, width = 7.5, height = 4.2, dpi = 300, bg = "white")

# ---- Figure 4: aim 4, clean-item DIF estimates (Block A, Rasch items, one-way DIF of 0.8 logits on i1, i5, i10)
# Bias (truth 0) and coverage of est ± 1.96 SE, pooled over the seven clean items, against n per group.
# M-SP and the baseline MIMIC estimate on their own latent scale (no conversion pre-specified): drawn dashed; their
# bias is in latent units, not logits, so only its sign and trend compare with the others. Coverage compares directly.
a4 <- rd("aim4_pooled.csv")
m4 <- c(cml_oracle = "CML LRT, true clean anchor (benchmark)", meth6[c("cml_purified", "mh_purified", "irt2pl_purified",
                                                             "lr_purified", "broca", "mimic_msp")],
        mimic2011 = "MIMIC, baseline specification")
c4 <- c(setNames("#52514e", m4[1]), cols6[m4[2:7]], setNames("#6250d6", m4[8]))   # 7-slot palette validated
s4 <- c(setNames(1, m4[1]), shps6[m4[2:7]], setNames(0, m4[8]))
l4 <- setNames(ifelse(names(m4) %in% c("mimic_msp", "mimic2011"), "22", "solid"), m4)
f4 <- a4[a4$block == "A" & a4$items == "Rasch" & a4$direction == "one-way" & a4$dif == 0.8 &
         a4$item_group == "clean" & a4$method %in% names(m4), ]
f4 <- rbind(data.frame(f4[, c("n_R", "impact", "method")], what = "Bias (logits; MIMIC: latent units)",
                       y = f4$bias, se = f4$bias_mcse),
            data.frame(f4[, c("n_R", "impact", "method")], what = "Coverage of the 95% interval",
                       y = f4$coverage, se = f4$coverage_mcse))
f4$what <- factor(f4$what, levels = unique(f4$what))
f4$method <- factor(m4[f4$method], levels = m4)
f4$imp <- factor(ifelse(f4$impact == 0, "No impact (μ = 0)", "Impact (μ = 0.5 SD)"),
                 levels = c("No impact (μ = 0)", "Impact (μ = 0.5 SD)"))
ref4 <- data.frame(what = factor(levels(f4$what), levels = levels(f4$what)), y = c(0, .95))
dg4 <- position_dodge(width = 14)
p4 <- ggplot(f4, aes(n_R, y, colour = method, shape = method, fill = method, linetype = method)) +
  geom_hline(data = ref4, aes(yintercept = y), colour = ink2, linewidth = .3) +
  geom_line(position = dg4, linewidth = .45, alpha = .7) +
  geom_errorbar(aes(ymin = y - 2 * se, ymax = y + 2 * se), position = dg4, width = 0, linewidth = .4) +
  geom_point(position = dg4, size = 1.9, stroke = .8) +
  facet_grid(what ~ imp, scales = "free_y", switch = "y") +
  scale_colour_manual(values = c4) + scale_fill_manual(values = c4) + scale_shape_manual(values = s4) +
  scale_linetype_manual(values = l4) +
  scale_x_continuous(breaks = c(50, 100, 150, 250)) +
  scale_y_continuous(labels = function(x) sub("0\\.", ".", sprintf("%.2f", x)) |> sub(pattern = "^-", replacement = "−")) +
  labs(x = "Group size (equal groups, n per group)", y = NULL) +
  guides(colour = guide_legend(nrow = 4), shape = guide_legend(nrow = 4), fill = guide_legend(nrow = 4),
         linetype = guide_legend(nrow = 4)) +
  theme_p1 + theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 90, hjust = .5),
                   panel.grid.major.x = element_blank())
ggsave(file.path(out, "figure4_aim4_clean_bias.pdf"), p4, width = 7.5, height = 6.2, device = cairo_pdf)
ggsave(file.path(out, "figure4_aim4_clean_bias.png"), p4, width = 7.5, height = 6.2, dpi = 300, bg = "white")

writeLines(capture.output(sessionInfo()), file.path(out, "p1_figures_sessionInfo.txt"))
