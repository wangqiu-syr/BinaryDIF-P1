# Figure S3: what a slope is, why it matters, and how the methods treat it (Section S11).
# Saved replications only. Run from the repository root:
#   Rscript R/paper/figureS3.R
# Writes results/paper/figures/figureS3 (.png, .pdf) and results/paper/figureS3_values.csv.
source("R/paper/figure_style.R")
res <- "results/power_extension"; here <- "results/paper"
SL <- c(0.7, 1, 1.4); mu <- 0.5
num <- function(v, d = 2) sub("^-", "\u2212", formatC(v, format = "f", digits = d))

## ---- (C) Mean estimate by slope in cell 59 (400 + 100, unequal slopes, impact, no DIF) ------------
a <- setNames(c(1, .7, 1.4, .7, 1, 1.4, 1, .7, 1.4, 1), paste0("i", 1:10))
MT <- data.frame(
  id = c("oracle_theta_a", "mimic_msp", "irt2pl_purified", "oracle_theta", "cml_oracle", "cml_purified", "cml_robust5",
         "mh_purified", "anchortest", "mimic2011", "lr_purified", "broca"),
  group = rep(c("A", "B", "C"), c(3, 6, 3)),
  name = c("1b. \u03b8 known, true slopes", "4. M-SP\u2020", "11. 2PL IRT LRT*", "1. \u03b8 known, slope of 1", "2. Known anchor",
           "6. CML LRT", "7. Robust anchor", "5. MH", "9. Anchortest alone", "3. MIMIC, baseline\u2020", "12. Logistic regression", "13. BROCA-DIF"),
  colour = c("#555555", "#44AA99", "#999933", "#555555", "#000000", "#332288", "#4477AA", "#117733", "#CC6677", "#661100", "#AA4499", "#882255"))
x <- readRDS(file.path(res, "replications.rds")); x <- x[x$cell == 59, ]
x$method <- as.character(x$method); x$item <- as.character(x$item)
m11 <- readRDS(file.path(res, "m11_aprime/replications_m11_aprime.rds")); m11 <- m11[m11$cell == 59, ]   # corrected estimates of method 11
i <- which(x$method == "irt2pl_purified"); k <- match(paste(x$rep[i], x$item[i]), paste(m11$rep, m11$item)); stopifnot(!anyNA(k))
x$est[i] <- m11$est[k]
d <- do.call(rbind, lapply(MT$id, function(m) do.call(rbind, lapply(SL, function(s) {
  z <- x[x$method == m & x$item %in% names(a)[a == s] & !is.na(x$est), ]
  f <- tapply(z$est, z$rep, sum); n <- tapply(z$est, z$rep, length); q <- sum(f) / sum(n)
  data.frame(id = m, slope = s, estimate = q, mcse = sqrt(var(f - q * n) / length(f)) / mean(n), reps = length(f)) }))))
p <- read.csv(file.path(src, "aim4_pooled.csv")); p <- p[p$cell == 59, ]
sv <- p[match(paste(d$id, c("clean_low", "clean_a1", "clean_high")[match(d$slope, SL)]), paste(p$method, p$item_group)), ]
j <- !is.na(sv$bias); cat("Against aim4_pooled.csv:", sum(j), "of", nrow(d), "values, largest difference", signif(max(abs(d$estimate - sv$bias)[j], abs(d$mcse - sv$bias_mcse)[j]), 2), "\n")
stopifnot(max(abs(d$estimate - sv$bias)[j]) < 6e-5)
d <- merge(d, MT, by = "id"); d <- d[order(match(d$id, MT$id), d$slope), ]
write.csv(transform(d[c("group", "id", "slope", "estimate", "mcse", "reps")], estimate = round(estimate, 5), mcse = round(mcse, 5)), file.path(here, "figureS3_values.csv"), row.names = FALSE)

ylim <- c(-0.36, 0.20); stopifnot(all(d$estimate - 2 * d$mcse > ylim[1]), all(d$estimate + 2 * d$mcse < ylim[2]))
ttl <- c(A = "I. Slopes represented,\nmeans may differ", B = "II. One common slope\nassumed", C = "III. Slopes estimated,\ndifference in means\nnot represented")
panelC <- function(g) {
  z <- d[d$group == g, ]; ids <- MT$id[MT$group == g]; n <- length(ids)
  z$x <- match(z$slope, SL) + (match(z$id, ids) - (n + 1) / 2) * 0.11
  z$name <- factor(z$name, levels = MT$name[MT$group == g])
  sh <- setNames(ifelse(grepl("\u2020", levels(z$name)), 23, 16), levels(z$name))
  q <- ggplot(z, aes(x, estimate, colour = name, shape = name)) +
    geom_hline(yintercept = 0, colour = "grey45", linewidth = 0.35) +
    geom_line(linewidth = 0.35, alpha = 0.45) +
    geom_linerange(aes(ymin = estimate - 2 * mcse, ymax = estimate + 2 * mcse), linewidth = 0.45, show.legend = FALSE) +
    geom_point(size = 1.8, stroke = 0.7, fill = "white") +
    scale_colour_manual(NULL, values = setNames(MT$colour[MT$group == g], levels(z$name))) + scale_shape_manual(NULL, values = sh) +
    scale_x_continuous("Slope of the item", breaks = 1:3, labels = c("0.7", "1.0", "1.4"), limits = c(0.55, 3.45)) +
    scale_y_continuous(if (g == "A") "Mean DIF estimate" else NULL, limits = ylim, breaks = seq(-0.3, 0.2, 0.1), labels = function(v) num(v, 1), expand = c(0, 0)) +
    ggtitle(ttl[[g]]) + theme_fig +
    theme(legend.direction = "vertical", legend.key.width = unit(14, "pt"), legend.key.height = unit(11, "pt"), legend.text = element_text(size = 8),
          legend.justification = "top", plot.title = element_text(size = 9, face = "bold", lineheight = 1))
  if (g != "A") q <- q + theme(axis.text.y = element_blank())
  q
}

## ---- (A) What a slope is ---------------------------------------------------------------------------
gc <- expand.grid(theta = seq(-4, 4, 0.05), a = SL); gc$p <- plogis(gc$a * gc$theta); gc$s <- factor(gc$a, labels = c("0.7", "1.0", "1.4"))
sc <- c("0.7" = "grey62", "1.0" = "grey38", "1.4" = "black"); lt <- c("0.7" = "22", "1.0" = "solid", "1.4" = "62")
pA <- ggplot(gc, aes(theta, p, colour = s, linetype = s)) +
  geom_vline(xintercept = c(-mu, 0), colour = "grey55", linewidth = 0.35, linetype = c("dotted", "solid")) +
  geom_line(linewidth = 0.7) +
  annotate("text", x = -mu - 0.12, y = 0.97, label = "Focal\nmean", hjust = 1, vjust = 1, size = 2.8, family = font, lineheight = 0.9) +
  annotate("text", x = 0.12, y = 0.03, label = "Reference\nmean", hjust = 0, vjust = 0, size = 2.8, family = font, lineheight = 0.9) +
  scale_colour_manual("Slope", values = sc) + scale_linetype_manual("Slope", values = lt) +
  scale_x_continuous("Ability", breaks = seq(-4, 4, 2), labels = function(v) num(v, 0), expand = c(0, 0)) +
  scale_y_continuous("Probability of endorsement", limits = c(0, 1), breaks = seq(0, 1, .25), labels = function(v) ifelse(v %in% 0:1, v, dec(v)), expand = c(0, 0)) +
  ggtitle("What a slope is") + theme_fig + theme(legend.key.width = unit(22, "pt"), plot.title = element_text(size = 9, face = "bold"))

## ---- (B) Why it matters -----------------------------------------------------------------------------
bd <- data.frame(x = 1:3, s = c("0.7", "1.0", "1.4"), v = SL * mu)
pB <- ggplot(bd, aes(x, v)) + geom_col(aes(fill = s), width = 0.5, show.legend = FALSE) +
  geom_hline(yintercept = mu, colour = "#CC3311", linewidth = 0.5, linetype = "22") +
  geom_text(aes(label = num(v)), y = 0.03, vjust = 0, size = 2.9, family = font, colour = c("black", "white", "white")) +
  annotate("text", x = 0.5, y = mu + 0.02, label = "Expected with equal slopes", hjust = 0, vjust = 0, size = 2.8, family = font, colour = "#CC3311") +
  annotate("text", x = 1, y = 0.425, label = "Easier for the\nfocal group", size = 2.8, family = font, lineheight = 0.9) +
  annotate("text", x = 3, y = 0.775, label = "Harder for the\nfocal group", size = 2.8, family = font, lineheight = 0.9) +
  scale_fill_manual(values = sc) +
  scale_x_continuous("Slope of the item", breaks = 1:3, labels = bd$s, limits = c(0.45, 3.55)) +
  scale_y_continuous("Decrease in mean log odds", limits = c(0, 0.9), breaks = seq(0, 0.8, 0.2), labels = function(v) num(v, 1), expand = c(0, 0)) +
  ggtitle("Why it matters: impact of 0.5 SD") + theme_fig + theme(plot.title = element_text(size = 9, face = "bold"))

top <- (pA + labs(tag = "A")) + (pB + labs(tag = "B"))
bot <- (panelC("A") + labs(tag = "C")) + panelC("B") + panelC("C") + plot_layout(widths = c(1, 1.35, 1))
save_fig(wrap_elements(full = top) / wrap_elements(full = bot) + plot_layout(heights = c(1, 1.45)), "figureS3", 6.8)
print(d[c("group", "name", "slope", "estimate", "mcse")], row.names = FALSE, digits = 4)
