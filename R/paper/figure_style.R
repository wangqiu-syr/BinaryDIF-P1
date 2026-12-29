# Shared style of the figures. Sourced by figure1.R, figures.R, figureS1.R, figureS3.R and auc.R.
# Run every figure script from the repository root. The font is Arial.
suppressWarnings(suppressPackageStartupMessages({library(ggplot2); library(patchwork)}))

src <- "results/power_extension/summary"
out <- "results/paper/figures"
font <- "Arial"

# One colour per method, the same in every figure. * marks 100 replications.
lab <- c(cml_purified = "CML LRT", mh_purified = "MH", mimic_msp = "M-SP",
         irt2pl_purified = "2PL IRT LRT*", cml_oracle = "Known anchor",
         lr_purified = "Logistic\nregression", broca = "BROCA-DIF",
         mimic2011 = "MIMIC,\nbaseline", tree = "Rasch tree")
cols <- setNames(c("#332288", "#117733", "#44AA99", "#999933", "#000000",
                   "#AA4499", "#882255", "#661100", "#777777"), unname(lab))
sizes <- c("150 + 150", "250 + 50", "400 + 100")
impact_lab <- c(none = "None", half = "0.5 SD")

dec <- function(x) {                       # .05 instead of 0.05, and a real minus sign
  s <- sub("^(-?)0\\.", "\\1.", formatC(x, format = "f", digits = 2))
  s[abs(x) < 1e-9] <- "0"
  sub("^-", "\u2212", s)
}
impact_f <- function(x) factor(ifelse(x == 0, "none", "half"), levels = c("none", "half"))
panel_f <- function(m, keep) factor(unname(lab[m]), levels = unname(lab[keep]))

theme_fig <- theme_minimal(base_size = 9, base_family = font) +
  theme(text = element_text(colour = "grey10"),
        axis.text = element_text(size = 8, colour = "grey20"),
        axis.title = element_text(size = 9),
        strip.text = element_text(size = 9, colour = "grey10"),
        strip.text.x = element_text(face = "bold", vjust = 0),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
        panel.border = element_rect(colour = "grey75", fill = NA, linewidth = 0.35),
        panel.spacing.x = unit(5, "pt"), panel.spacing.y = unit(11, "pt"),
        legend.position = "bottom", legend.text = element_text(size = 9),
        legend.title = element_text(size = 9), legend.key.width = unit(30, "pt"),
        legend.margin = margin(0, 0, 0, 0),
        plot.tag = element_text(size = 10, face = "bold"),
        plot.margin = margin(2, 2, 4, 2))

band <- list(annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.035, ymax = 0.065, fill = "grey90"),
             geom_hline(yintercept = 0.05, colour = "grey45", linewidth = 0.35))
impact_scales <- list(
  scale_linetype_manual("Impact", values = c(none = "solid", half = "22"), labels = impact_lab,
                        guide = guide_legend(override.aes = list(colour = "grey20"))),
  scale_shape_manual("Impact", values = c(none = 16, half = 21), labels = impact_lab),
  scale_colour_manual(values = cols, guide = "none"))

# One block of panels. d needs x, rate, mcse, panel, impact, row; x is shifted by +/- shift for impact.
block <- function(d, xs, ys, shift, under = NULL, strips = TRUE, x_text = TRUE, right = TRUE, lines = TRUE) {
  d$xx <- d$x + ifelse(d$impact == "none", -shift, shift)
  lim <- ys$limits
  d$lo <- d$rate - 2 * d$mcse
  d$hi <- d$rate + 2 * d$mcse
  if (lim[1] == 0) d$lo <- pmax(d$lo, 0)
  stopifnot(!anyNA(d[c("x", "rate", "mcse", "panel", "impact", "row")]), min(d$lo) >= lim[1], max(d$hi) <= lim[2])
  p <- ggplot(d, aes(xx, rate, colour = panel, linetype = impact, shape = impact)) + under +
    geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 0.45, linetype = "solid", show.legend = FALSE) +
    geom_line(data = if (lines) d else d[0, ], linewidth = 0.6) +
    geom_point(size = 1.8, stroke = 0.7, fill = "white") +
    facet_grid(row ~ panel) + xs + ys + impact_scales + theme_fig
  if (!strips) p <- p + theme(strip.text.x = element_blank())
  if (!x_text) p <- p + theme(axis.text.x = element_blank(), axis.title.x = element_blank())
  if (!right) p <- p + theme(strip.text.y = element_blank())
  p
}

save_fig <- function(p, name, height) {
  ggsave(file.path(out, paste0(name, ".png")), p, width = 6.5, height = height, dpi = 300,
         bg = "white", device = ragg::agg_png)
  ggsave(file.path(out, paste0(name, ".pdf")), p, width = 6.5, height = height, device = cairo_pdf)
}
# Drawn points against the source values
same <- function(p, d) {
  k <- which(sapply(p$layers, function(l) inherits(l$geom, "GeomPoint")))[1]
  stopifnot(isTRUE(all.equal(sort(layer_data(p, k)$y), sort(d$rate))))
  nrow(d)
}
