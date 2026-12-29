# Figure S1: BROCA-DIF minus logistic regression, all 60 conditions
# Run from the repository root:  Rscript R/paper/figureS1.R
source("R/paper/figure_style.R")
rows <- c("Rasch items (equal slopes)", "2PL items (unequal slopes)")
d <- read.csv(file.path(src, "aim5_broca_vs_lr.csv"))
d <- transform(d, rate = diff_broca_minus_lr, mcse = diff_mcse_paired, impact = impact_f(impact),
               what = factor(measure, c("type1", "power", "power_size_adjusted"), c("Type I error or\nfalse positives", "Power", "Size-adjusted power")),
               row = factor(items, c("Rasch", "2PL"), rows))
stopifnot(nrow(d) == 144, !anyNA(d$rate))
above <- "More than 2 MCSE above 0"; within <- "Within 2 MCSE of 0"
d$res <- ifelse(d$rate > 2 * d$mcse, above, within)
stopifnot(!any(d$rate < -2 * d$mcse), identical(d$res == within, d$described_as == "none"))
# Numbers for the note
cat("Symbols per panel\n"); print(table(d$row, d$what))
cat("Largest positive, negative and absolute difference\n")
print(sapply(split(d$rate, d$what), function(v) round(c(max = max(v), min = min(v), abs = max(abs(v))), 4)))
h <- subset(d, res == above)
cat("Conditions with BROCA-DIF higher, by impact\n")
print(do.call(rbind, lapply(split(h, list(h$what, h$impact), drop = TRUE), function(v)
  data.frame(n = nrow(v), max_diff = round(max(v$rate), 4), lr_min = round(min(v$lr_purified), 4), lr_max = round(max(v$lr_purified), 4)))))
print(table(d$what, d$res))
rc <- setNames(c("#882255", "grey55"), c(above, within))
d <- d[order(d$res == above), ]
half <- function(r, first) {
  e <- subset(d, row == r)
  p <- ggplot(e, aes(lr_purified, rate, colour = res, shape = impact)) +
    geom_blank(data = data.frame(lr_purified = c(0, .52, 0, 1, 0, 1), rate = 0, what = factor(rep(levels(d$what), each = 2), levels(d$what))),
               aes(lr_purified, rate), inherit.aes = FALSE) +
    geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) +
    geom_linerange(aes(ymin = rate - 2 * mcse, ymax = rate + 2 * mcse), linewidth = .4, show.legend = FALSE) +
    geom_point(size = 1.8, stroke = .7, fill = "white") +
    facet_grid(row ~ what, scales = "free_x") +
    scale_x_continuous("Logistic regression rate (measure in the column heading)", labels = dec,
                       breaks = function(l) if (l[2] < .7) c(.1, .2, .3, .4, .5) else c(.2, .4, .6, .8)) +
    scale_y_continuous("BROCA-DIF minus\nlogistic regression", labels = dec, limits = c(-.035, .035), breaks = c(-.02, 0, .02)) +
    scale_colour_manual("BROCA-DIF minus logistic regression:", values = rc, guide = guide_legend(order = 1)) +
    scale_shape_manual("Impact:", values = c(none = 16, half = 21), labels = c(none = "None (filled)", half = "0.5 SD (open)"),
                       guide = guide_legend(order = 2, override.aes = list(colour = "grey20"))) +
    theme_fig + theme(legend.key.width = unit(12, "pt"), legend.spacing.x = unit(20, "pt"), panel.spacing.x = unit(8, "pt"))
  if (first) p + theme(axis.text.x = element_blank(), axis.title.x = element_blank()) else
    p + theme(strip.text.x = element_blank()) + guides(colour = "none", shape = "none")
}
stopifnot(max(abs(d$rate) + 2 * d$mcse) <= .035)
pa <- half(rows[1], TRUE); pb <- half(rows[2], FALSE)
xr <- function(p) lapply(ggplot_build(p)$layout$panel_params, function(q) q$x.range)
stopifnot(identical(xr(pa), xr(pb)))       # each column has the same x range in A and B
p <- pa / pb + plot_layout(guides = "collect") + plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(2, "pt"))
save_fig(p, "figureS1", 5.2)
cat("Figure S1: points match,", same(pa, subset(d, row == rows[1])) + same(pb, subset(d, row == rows[2])), "\n")
