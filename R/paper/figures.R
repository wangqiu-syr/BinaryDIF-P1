# Figures 2 to 6, from the saved results. Run from the repository root, after relative_power_mcse.R and auc.R:
#   Rscript R/paper/figures.R
# Writes results/paper/figures/figure2 to figure6 (.png, .pdf) and results/paper/figure_values.csv.
source("R/paper/figure_style.R")
res <- "results/power_extension"; here <- "results/paper"

## ---- Methods in the order of Table 5, with the colours of Figure S2 -------------------------------
MT <- data.frame(
  id = c("oracle_theta", "cml_oracle", "mimic_msp", "mh_purified", "cml_purified", "irt2pl_purified",
         "cml_robust5", "anchortest", "tree_gated", "mimic2011", "lr_purified", "broca", "bundle"),
  no = c(1, 2, 4, 5, 6, 11, 7, 9, 8, 3, 12, 13, 10),
  group = c("B", "B", "P", "P", "P", "P", "O", "O", "O", "N", "N", "N", "J"),
  colour = c("#555555", "#000000", "#44AA99", "#117733", "#332288", "#999933", "#4477AA", "#CC6677", "#777777",
             "#661100", "#AA4499", "#882255", "#997700"),
  strip = c("1. \u03b8 known", "2. Known\nanchor", "4. M-SP", "5. MH", "6. CML LRT", "11. 2PL\nIRT LRT*", "7. Robust\nanchor",
            "9. Anchortest\nalone", "8. Rasch tree\n+ anchortest", "3. MIMIC,\nbaseline", "12. Logistic\nregression", "13.\nBROCA-DIF", "10. Bundle test"),
  row = c("1. \u03b8 known", "2. Known anchor", "4. M-SP", "5. MH", "6. CML LRT", "11. 2PL IRT LRT*", "7. Robust anchor", "9. Anchortest alone",
          "8. Rasch tree + anchortest", "3. MIMIC, baseline", "12. Logistic regression", "13. BROCA-DIF", "10. Bundle test\u2020"))
GR <- c(B = "Benchmarks", P = "Purified anchor", O = "Other anchor search", N = "Matching needs equal means", J = "Joint test of three items")
# Row 1b of Figure 2: method 1 with the true slopes, run for the 2PL items only. It is in no other figure.
M2 <- MT[c(1, 1:13), ]; M2[2, c("id", "no", "row")] <- c("oracle_theta_a", "1b", "1b. \u03b8 known, true slopes")
no_of <- setNames(M2$no, M2$id); col_of <- setNames(MT$colour, MT$id)

## ---- Rates, and relative power with its paired MCSE (delta method, as in relative_power_mcse.R) -----------------
rates <- read.csv(file.path(src, "rates.csv")); rates <- rates[rates$method %in% M2$id, ]
cells <- unique(rates[, c("cell", "n_R", "n_F", "items", "direction", "impact", "dif")])
rates$n_eq <- 2 / (1 / rates$n_R + 1 / rates$n_F)
x <- readRDS(file.path(res, "replications.rds")); x$method <- as.character(x$method); x$item <- as.character(x$item)
xa <- x[x$method %in% c("oracle_theta", "oracle_theta_a") & x$item != "bundle" & !is.na(x$p), ]   # all ten items, for the AUC of row 1b
x <- x[x$item != "bundle" & x$true_shift != 0 & x$method %in% M2$id, ]; x$flag <- x$p < .05
br <- readRDS(file.path(res, "replications_broca.rds")); i <- which(x$method == "broca")
k <- match(paste(x$cell[i], x$rep[i], x$item[i]), paste(br$cell, br$rep, br$item)); x$flag[i] <- ifelse(br$fail[k], NA, br$flag_interval[k])
info <- read.csv(file.path(res, "replications_info.csv")); tg <- x[x$method == "anchortest", ]
root <- info$tree_root_p[match(paste(tg$cell, tg$rep), paste(info$cell, info$rep))]
tg$method <- "tree_gated"; tg$flag <- ifelse(root < .05, tg$flag, FALSE); x <- rbind(x, tg)
sp <- split(x, paste(x$cell, x$method))
ft <- function(d, R) { d <- d[!is.na(d$flag) & d$rep <= R, ]; g <- factor(d$rep, seq_len(R))
  cbind(as.vector(tapply(d$flag, g, sum, default = 0)), as.vector(table(g))) }
rel <- do.call(rbind, lapply(cells$cell[cells$direction != "none"], function(ce) do.call(rbind, lapply(setdiff(M2$id, "bundle"), function(m) { if (is.null(sp[[paste(ce, m)]])) return(NULL)
  R <- if (m == "irt2pl_purified") 100 else 300
  a <- ft(sp[[paste(ce, m)]], R); b <- ft(sp[[paste(ce, "cml_oracle")]], R)
  P <- sum(a[, 1]) / sum(a[, 2]); K <- sum(b[, 1]) / sum(b[, 2]); q <- P / K
  e <- ((a[, 1] - P * a[, 2]) / mean(a[, 2]) - q * (b[, 1] - K * b[, 2]) / mean(b[, 2])) / K
  data.frame(cell = ce, method = m, power_check = P, rel = q, rel_mcse = sd(e) / sqrt(R)) }))))
old <- merge(rel, subset(read.csv(file.path(here, "relative_power_mcse.csv")), level == "condition"), by = c("cell", "method"))
cat("Relative power against relative_power_mcse.csv:", nrow(old), "values, largest difference", signif(max(abs(old$rel - old$relative_power)), 2),
    "; MCSE", signif(max(abs(old$rel_mcse - old$mcse_delta)), 2), "\n")
rr <- merge(rates, rel, by = c("cell", "method"), all.x = TRUE)
stopifnot(max(abs(rr$power_check - rr$power), na.rm = TRUE) < 6e-5)
auc <- read.csv(file.path(here, "auc.csv"))
# AUC of row 1b, computed as in auc.R; the same code is first checked on method 1
auc_of <- function(ce, m) { d <- xa[xa$cell == ce & xa$method == m, ]; pos <- d$item %in% c("i1", "i5", "i10"); P <- -d$p[pos]; N <- -d$p[!pos]
  r <- rank(c(P, N)); v1 <- (r[seq_along(P)] - rank(P)) / length(N); v0 <- 1 - (r[length(P) + seq_along(N)] - rank(N)) / length(P); a <- mean(v1)
  g <- function(v, k) as.vector(tapply(v, factor(k, 1:300), sum, default = 0)); s <- g((v1 - a) / length(P), d$rep[pos]) + g((v0 - a) / length(N), d$rep[!pos])
  c(a, sqrt(300 / 299 * sum((s - mean(s))^2))) }
c2 <- cells$cell[cells$items == "2PL" & cells$direction == "one-way" & cells$dif == .8]; stopifnot(length(c2) == 6)
t1 <- t(sapply(c2, auc_of, m = "oracle_theta")); a1 <- auc[auc$method == "oracle_theta", ]; a1 <- a1[match(c2, a1$cell), ]
cat("AUC code checked on method 1, largest difference:", signif(max(abs(t1 - as.matrix(a1[c("auc", "auc_mcse")]))), 2), "\n"); stopifnot(max(abs(t1 - as.matrix(a1[c("auc", "auc_mcse")]))) < 6e-5)
tb1 <- t(sapply(c2, auc_of, m = "oracle_theta_a")); a1$method <- "oracle_theta_a"; a1$no <- NA; a1[setdiff(names(a1), c("cell", "block", "n_R", "n_F", "items", "direction", "impact", "dif", "no", "method"))] <- NA
a1$auc <- tb1[, 1]; a1$auc_mcse <- tb1[, 2]; auc <- rbind(auc, a1)
VAL <- list()                                      # every plotted value
keep_val <- function(fig, panel, d, measure) {
  g <- function(v, a = NA) if (v %in% names(d)) d[[v]] else a
  VAL[[length(VAL) + 1]] <<- data.frame(figure = fig, panel = panel, no = unname(no_of[as.character(d$method)]), method = d$method, measure = measure,
    n_R = g("n_R"), n_F = g("n_F"), n_eq = round(g("n_eq", NA_real_), 1), items = g("items"), direction = g("direction"), dif = g("dif"), impact = g("impact"),
    slope = g("slope"), value = round(d$val, 4), mcse = round(d$mcse, 4), min_of_sizes = round(g("lo3", NA_real_), 4), max_of_sizes = round(g("hi3", NA_real_), 4))
}

## ==== Figure 2: overview =============================================================================
three <- with(rr, paste(n_R, n_F) %in% c("150 150", "250 50", "400 100"))
pick <- function(d, dir, v, s, name) { d <- d[d$direction == dir & (dir == "none" | d$dif == .8) & !is.na(d[[v]]), ]
  g <- split(d, paste(d$method, d$items, d$impact)); stopifnot(all(vapply(g, nrow, 1L) == 3))
  do.call(rbind, lapply(g, function(z) data.frame(method = z$method[1], measure = name, items = z$items[1], impact = z$impact[1], val = mean(z[[v]]),
    mcse = sqrt(sum(z[[s]]^2)) / 3, lo3 = min(z[[v]]), hi3 = max(z[[v]])))) }
r3 <- rr[three, ]; r3b <- r3[r3$method != "bundle", ]
a3 <- auc[paste(auc$n_R, auc$n_F) %in% c("150 150", "250 50", "400 100"), ]
ov <- rbind(pick(r3, "none", "type1", "type1_mcse", "type1"), pick(r3b, "one-way", "type1", "type1_mcse", "false_positive_oneway"),
            pick(r3b, "one-way", "rel", "rel_mcse", "relative_power_oneway"), pick(a3, "one-way", "auc", "auc_mcse", "auc_oneway"))
stopifnot(nrow(ov) == 13 * 4 * 2 + 12 * 4 * 2 + 8)   # 8 values of row 1b
cat("Largest MCSE of an overview value:\n"); print(round(tapply(ov$mcse, ov$measure, max), 4)); print(round(tapply(ov$mcse[ov$method != "irt2pl_purified"], ov$measure[ov$method != "irt2pl_purified"], max), 4))
ov$direction <- ifelse(ov$measure == "type1", "none", "one-way"); ov$dif <- ifelse(ov$measure == "type1", 0, .8)
for (v in unique(ov$measure)) keep_val(2, NA, ov[ov$measure == v, ], paste0(v, ", mean of three sizes"))

ms <- c("type1", "false_positive_oneway", "relative_power_oneway", "auc_oneway")
gap_g <- .85; yy <- numeric(nrow(M2)); y0 <- 0; hd <- data.frame()
for (g in names(GR)) { y0 <- y0 - gap_g; hd <- rbind(hd, data.frame(y = y0 + .08, lab = GR[[g]])); for (j in which(M2$group == g)) { y0 <- y0 - 1; yy[j] <- y0 + .25 } }
xpos <- function(ms_i, items, imp) (ms_i - 1) * 4.35 + (items == "2PL") * 2 + (imp > 0) + 1
f <- merge(expand.grid(method = M2$id, measure = ms, items = c("Rasch", "2PL"), impact = c(0, .5), stringsAsFactors = FALSE), ov, all.x = TRUE)
f$y <- yy[match(f$method, M2$id)]; f$x <- xpos(match(f$measure, ms), f$items, f$impact); f$rate <- f$measure %in% ms[1:2]
lerp <- function(p, cl) { p[is.na(p)] <- 0; rgb(colorRamp(cl, space = "Lab")(pmin(pmax(p, 0), 1)), maxColorValue = 255) }
l2 <- log2(pmax(f$val, .006) / .05)                 # rates: distance from .05 on a ratio scale; the ends are 1/8 and 8 times .05
f$fill <- ifelse(f$rate, ifelse(l2 < 0, lerp(-l2 / 3, c("#F7F7F7", "#B2ABD2", "#542788")), lerp(l2 / 3, c("#F7F7F7", "#FDB863", "#B35806", "#7F3B08"))),
                 lerp((f$val - .2) / .8, c("#F7FBFF", "#C6DBEF", "#8FBFE0", "#2A6DAE", "#08306B")))
f$fill[is.na(f$val)] <- "#FFFFFF"
lum <- function(h) { v <- t(col2rgb(h)) / 255; v <- ifelse(v <= .03928, v / 12.92, ((v + .055) / 1.055)^2.4); as.vector(v %*% c(.2126, .7152, .0722)) }
f$ink <- ifelse(1.05 / (lum(f$fill) + .05) > (lum(f$fill) + .05) / .05, "#FFFFFF", "#000000")
f$ink[f$measure == ms[3] & !is.na(f$val) & round(f$val, 2) >= .75 & round(f$val, 2) <= .77] <- "#FFFFFF"   # one text colour for the middle blues
con <- ifelse(f$ink == "#FFFFFF", 1.05 / (lum(f$fill) + .05), (lum(f$fill) + .05) / .05); cat("Figure 2, lowest text contrast:", round(min(con), 1), "\n")
f3 <- function(v, k) sub("^0\\.", ".", formatC(v, format = "f", digits = k))
f$txt <- ifelse(is.na(f$val), "\u2013", ifelse(f$rate, f3(f$val, 3), f3(f$val, 2)))
h1 <- data.frame(x = xpos(1:4, "Rasch", 0) + 1.5, lab = c("Type I error,\nno DIF", "False positives,\none-way DIF", "Relative power,\none-way DIF", "AUC,\none-way DIF"))
h2 <- data.frame(x = c(xpos(1:4, "Rasch", 0), xpos(1:4, "2PL", 0)) + .5, lab = rep(c("Equal\nslopes", "Unequal\nslopes"), each = 4))
h3 <- unique(f[, c("x", "impact")])
tx <- function(d, y, size, ...) geom_text(data = d, aes(x, y, label = lab), y = y, size = size / .pt, family = font, lineheight = .95, colour = "grey10", ...)
p2 <- ggplot(f) + geom_tile(aes(x, y, fill = fill), width = .96, height = .94) + geom_text(aes(x, y, label = txt, colour = ink), size = 8 / .pt, family = font) +
  scale_fill_identity() + scale_colour_identity() +
  geom_text(data = data.frame(y = yy, lab = M2$row), aes(.4, y, label = lab), hjust = 1, size = 8.5 / .pt, family = font, colour = "grey10") +
  geom_text(data = hd, aes(-5.5, y, label = lab), hjust = 0, size = 8.5 / .pt, family = font, fontface = "italic", colour = "grey30") +
  geom_text(data = h1, aes(x, 3.6, label = lab), size = 9 / .pt, family = font, fontface = "bold", lineheight = .95, colour = "grey10") +
  geom_text(data = h2, aes(x, 1.75, label = lab), size = 8.5 / .pt, family = font, lineheight = .95, colour = "grey10") +
  geom_text(data = h3, aes(x, .45, label = ifelse(impact == 0, "0", "0.5")), size = 8.5 / .pt, family = font, colour = "grey10") +
  annotate("text", .4, .45, label = "Impact (SD)", hjust = 1, size = 8.5 / .pt, family = font, colour = "grey30") +
  scale_x_continuous(expand = expansion(add = .05), limits = c(-5.6, 17.6)) + scale_y_continuous(expand = expansion(add = c(.1, .1)), limits = c(min(yy) - .5, 4.3)) +
  theme_void() + theme(plot.margin = margin(2, 2, 2, 2))
cat("Row 1b:\n"); print(ov[ov$method == "oracle_theta_a", c("measure", "items", "impact", "val", "mcse", "lo3", "hi3")], row.names = FALSE, digits = 4)
save_fig(p2, "figure2", 5.4)

## ==== Common parts of Figures 3 to 6 =====================================================================
strip_f <- function(m, ids, dag = character(0)) { l <- MT$strip; l[MT$id %in% dag] <- paste0(l[MT$id %in% dag], "\u2020")
  factor(l[match(m, MT$id)], l[MT$id %in% ids]) }
cmap <- function(dag = character(0)) { l <- MT$strip; l[MT$id %in% dag] <- paste0(l[MT$id %in% dag], "\u2020"); setNames(MT$colour, l) }
th4 <- theme_fig + theme(strip.text.x = element_text(size = 8, face = "plain", vjust = 0, lineheight = .95, margin = margin(1, 0, 3, 0)), strip.clip = "off",
  strip.text.y = element_text(size = 8), plot.title = element_text(size = 8.5, face = "italic", colour = "grey30", margin = margin(0, 0, 3, 0)),
  plot.title.position = "panel", panel.spacing.x = unit(4, "pt"), panel.spacing.y = unit(6, "pt"), plot.background = element_blank(), axis.title = element_text(size = 9),
  legend.text = element_text(size = 8.5), legend.title = element_text(size = 8.5), plot.margin = margin(1, 3, 3, 1))
bars <- function(d, lim) { d$lo <- d$val - 2 * d$mcse; d$hi <- d$val + 2 * d$mcse; if (lim[1] == 0) d$lo <- pmax(d$lo, 0)
  if (lim[2] == 1) d$hi <- pmin(d$hi, 1)
  stopifnot(!anyNA(d[c("val", "mcse")]), min(d$lo) >= lim[1], max(d$hi) <= lim[2]); d }
no_y <- theme(axis.text.y = element_blank(), axis.title.y = element_blank()); no_x <- theme(axis.text.x = element_blank(), axis.title.x = element_blank())
no_r <- theme(strip.text.y = element_blank())
nx <- function(t = "Harmonic-mean group size, ") scale_x_continuous(bquote(.(t) * italic(n)[eq]), breaks = c(50, 150, 250), limits = c(36, 268))
pts <- function(p) { k <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomPoint"), TRUE))[1]; layer_data(p, k)$y }
drawn <- list(); chk <- function(fig, p, d) { stopifnot(isTRUE(all.equal(sort(pts(p)), sort(d$val)))); drawn[[fig]] <<- sum(drawn[[fig]], nrow(d)); p }

## ==== Figure 3: power by harmonic-mean group size =========================================================
ids12 <- setdiff(MT$id, "bundle")
d3 <- rates[rates$method %in% ids12 & rates$items == "Rasch" & rates$impact == 0 & rates$direction == "one-way" & rates$dif == .8, ]
d3$val <- d3$power; d3$mcse <- d3$power_mcse; stopifnot(nrow(d3) == 12 * 6)
keep_val(3, NA, d3, "power")
e <- subset(read.csv(file.path(src, "exact_vs_simulated.csv")), hypothesis == "E1" & method == "cml_oracle" & impact == 0)
pw <- function(n) pchisq(qchisq(.95, 1), 1, n, lower.tail = FALSE)
e1 <- subset(e, n_R == 150 & n_F == 150 & item %in% c("i1", "i5", "i10")); stopifnot(nrow(e1) == 3)
ncp <- vapply(e1$exact_corrected, function(p) uniroot(function(z) pw(z) - p, c(.01, 40), tol = 1e-9)$root, 0) / 150
curve <- function(n) vapply(n, function(k) mean(pw(ncp * k)), 0)
cat("\nFigure 3, computed power at n_eq = 83.33 and 160:", round(curve(c(250 / 3, 160)), 4), "; for 250 + 50 and 400 + 100:",
    round(e$exact_corrected[grepl("^mean", e$item) & e$n_R != e$n_F], 4), "\n")
cv <- data.frame(n_eq = seq(40, 264, 2)); cv$val <- curve(cv$n_eq)
VAL[[length(VAL) + 1]] <- data.frame(figure = 3, panel = NA, no = 2, method = "computed curve, known anchor", measure = "computed power", n_R = NA, n_F = NA, n_eq = cv$n_eq,
  items = "Rasch", direction = "one-way", dif = .8, impact = 0, slope = NA, value = round(cv$val, 4), mcse = NA, min_of_sizes = NA, max_of_sizes = NA)
kd <- c("Equal groups", "Unequal groups")
g3 <- function(g, left, bottom) {
  d <- d3[MT$group[match(d3$method, MT$id)] == g, ]; d$panel <- strip_f(d$method, MT$id[MT$group == g]); d$kind <- factor(ifelse(d$n_R == d$n_F, kd[1], kd[2]), kd)
  d <- bars(d, c(0, 1))
  p <- ggplot(d, aes(n_eq, val, colour = panel)) + geom_line(data = cv, aes(n_eq, val, linetype = "Computed power, known anchor"), inherit.aes = FALSE, colour = "grey55", linewidth = .5) +
    geom_linerange(aes(ymin = lo, ymax = hi), linewidth = .4, show.legend = FALSE) + geom_line(data = d[d$n_R == d$n_F, ], linewidth = .5, show.legend = FALSE) +
    geom_point(aes(shape = kind, size = kind)) + facet_wrap(~panel, nrow = 1) + nx() + scale_y_continuous("Power", limits = c(0, 1), breaks = seq(0, 1, .25), labels = dec) +
    scale_colour_manual(values = cmap(), guide = "none") + scale_size_manual(values = setNames(c(1.4, 2.7), kd), guide = "none") +
    scale_shape_manual(NULL, values = setNames(c(16, 18), kd), guide = guide_legend(order = 1, override.aes = list(size = c(2, 3.4), colour = "grey20"))) +
    scale_linetype_manual(NULL, values = "solid", guide = guide_legend(order = 2)) + labs(title = GR[[g]]) + th4 + theme(legend.key.width = unit(18, "pt"))
  p <- chk("3", p, d); if (!left) p <- p + no_y; if (!bottom) p <- p + no_x; p }
p3 <- (g3("B", TRUE, FALSE) + g3("P", FALSE, FALSE) + plot_layout(widths = c(2, 4))) / (g3("O", TRUE, TRUE) + g3("N", FALSE, TRUE) + plot_layout(widths = c(3, 3))) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_fig(p3, "figure3", 4.9)

## ==== Figure 4: the cost of an unknown anchor ===============================================================
ids4 <- c("cml_oracle", MT$id[MT$group %in% c("P", "O")])
d4 <- rr[rr$method %in% ids4 & rr$items == "Rasch" & rr$impact == 0 & rr$dif == .8, ]; stopifnot(nrow(d4) == 8 * 10)
A4 <- transform(d4, val = rel, mcse = rel_mcse); B4 <- transform(d4, val = type1, mcse = type1_mcse)
keep_val(4, "A", A4, "relative power"); keep_val(4, "B", B4, "false-positive rate")
k4 <- c("One-way DIF, equal groups", "One-way DIF, unequal groups", "Mixed DIF, equal groups")
cat("Figure 4 ranges with bars:", round(c(range(A4$val - 2 * A4$mcse, A4$val + 2 * A4$mcse), range(B4$val - 2 * B4$mcse, B4$val + 2 * B4$mcse)), 3), "\n")
g4 <- function(D, g, ys, under, bottom, tag = NULL) {
  ids <- intersect(MT$id[MT$group == g], ids4); d <- D[D$method %in% ids, ]; d$panel <- strip_f(d$method, ids)
  d$kind <- factor(ifelse(d$direction == "mixed", k4[3], ifelse(d$n_R == d$n_F, k4[1], k4[2])), k4); d$xx <- d$n_eq + ifelse(d$direction == "mixed", 5, -5)
  d <- bars(d, ys$limits)
  p <- ggplot(d, aes(xx, val, colour = panel)) + under + geom_linerange(aes(ymin = lo, ymax = hi), linewidth = .4, show.legend = FALSE) +
    geom_line(data = d[d$n_R == d$n_F, ], aes(linetype = direction), linewidth = .5) + geom_point(aes(shape = kind, size = kind), stroke = .6, fill = "white") +
    facet_wrap(~panel, nrow = 1) + nx() + ys + scale_colour_manual(values = cmap(), guide = "none") + scale_size_manual(values = setNames(c(1.4, 2.7, 1.5), k4), guide = "none") +
    scale_linetype_manual(values = c("one-way" = "solid", mixed = "22"), guide = "none") +
    scale_shape_manual(NULL, values = setNames(c(16, 18, 21), k4), guide = guide_legend(override.aes = list(size = c(2, 3.4, 2), colour = "grey20"))) +
    labs(title = if (g == "B") "Benchmark" else GR[[g]], tag = tag) + th4 + theme(legend.key.width = unit(12, "pt"))
  p <- chk("4", p, d); if (g != "B") p <- p + no_y; if (!bottom) p <- p + no_x + theme(axis.title.x = element_blank()); p }
yA <- scale_y_continuous("Relative power", limits = c(.2, 1.2), breaks = seq(.2, 1, .2), labels = dec, expand = expansion(0))
yB <- scale_y_continuous("False-positive rate", limits = c(0, .15), breaks = c(0, .05, .10, .15), labels = dec, expand = expansion(add = c(.002, 0)))
one <- geom_hline(yintercept = 1, colour = "grey45", linewidth = .35)
xt <- function(p, on) if (on) p else p + theme(axis.title.x = element_blank())
w4 <- plot_layout(widths = c(1, 4, 3))
p4 <- (g4(A4, "B", yA, one, FALSE, "A") + g4(A4, "P", yA, one, FALSE) + g4(A4, "O", yA, one, FALSE) + w4) /
  (xt(g4(B4, "B", yB, band, TRUE, "B"), FALSE) + g4(B4, "P", yB, band, TRUE) + xt(g4(B4, "O", yB, band, TRUE), FALSE) + w4) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_fig(p4, "figure4", 4.7)

## ==== Figure 5: unequal slopes with impact ====================================================================
s <- read.csv(file.path(src, "rates_slope_2pl.csv"))
d5 <- s[s$direction == "none" & s$method %in% ids12 & s$slope_group != "extreme", ]; stopifnot(nrow(d5) == 12 * 3 * 2 * 3)
d5$val <- d5$type1; d5$mcse <- d5$type1_mcse; d5$slope <- unname(c(low = .7, mid = 1, high = 1.4)[d5$slope_group])
keep_val(5, "A", d5, "Type I error")
t5 <- subset(read.csv(file.path(src, "tree_split.csv")), direction == "none" & items == "2PL"); stopifnot(nrow(t5) == 6)
t5$val <- t5$split_rate; t5$mcse <- t5$split_rate_mcse; t5$method <- "tree_gated"; keep_val(5, "B", t5, "split rate of the Rasch tree")
imps <- function(leg = TRUE) list(scale_linetype_manual("Impact", values = c(none = "solid", half = "22"), labels = impact_lab, guide = if (leg) guide_legend(override.aes = list(colour = "grey20")) else "none"),
  scale_shape_manual("Impact", values = c(none = 16, half = 21), labels = impact_lab, guide = if (leg) "legend" else "none"))
lines2 <- function(d, dx) { d$im <- impact_f(d$impact); d$xx <- d$x + ifelse(d$impact == 0, -dx, dx); d }
draw2 <- function(d, under, ln = TRUE, leg = TRUE, dag = character(0)) ggplot(d, aes(xx, val, colour = panel, linetype = im, shape = im)) + under +
  geom_linerange(aes(ymin = lo, ymax = hi), linewidth = .4, linetype = "solid", show.legend = FALSE) + geom_line(data = if (ln) d else d[0, ], linewidth = .5) +
  geom_point(size = 1.5, stroke = .6, fill = "white") + scale_colour_manual(values = cmap(dag), guide = "none") + imps(leg) + th4 + theme(legend.key.width = unit(26, "pt"))
g5 <- function(g, lim, br, left, right, bottom, tag = NULL) {
  d <- d5[MT$group[match(d5$method, MT$id)] == g, ]; d$panel <- strip_f(d$method, MT$id[MT$group == g]); d$size <- factor(paste(d$n_R, "+", d$n_F), sizes)
  d$x <- match(d$slope, c(.7, 1, 1.4)); d <- bars(lines2(d, .1), lim)
  p <- draw2(d, band) + facet_grid(size ~ panel) + scale_x_continuous("Item slope", breaks = 1:3, labels = c("0.7", "1.0", "1.4"), limits = c(.6, 3.4)) +
    scale_y_continuous("Type I error", limits = lim, breaks = br, labels = dec, expand = expansion(add = c(lim[2] * .015, 0))) + labs(title = paste0(GR[[g]], if (lim[2] > .5) " (axis to .80)"), tag = tag)
  p <- chk("5", p, d); if (!left) p <- p + no_y; if (!right) p <- p + no_r; if (!bottom) p <- p + theme(axis.title.x = element_blank()); p }
L1 <- c(0, .17); b1 <- c(0, .05, .10, .15); L2 <- c(0, .8); b2 <- c(0, .2, .4, .6, .8)
tb <- transform(t5, panel = strip_f("tree_gated", "tree_gated"), size = factor(paste(n_R, "+", n_F), sizes), x = ifelse(impact == 0, 1, 2)); tb <- bars(lines2(tb, 0), L1)
p5b <- chk("5", draw2(tb, band, FALSE, FALSE) + facet_wrap(~size, nrow = 1) + scale_x_continuous("Impact", breaks = 1:2, labels = unname(impact_lab), limits = c(.4, 2.6)) +
  scale_y_continuous("Split rate", limits = L1, breaks = b1, labels = dec, expand = expansion(add = c(.002, 0))) + labs(title = "Global test of the Rasch tree (method 8)", tag = "B"), tb)
p5 <- (g5("B", L1, b1, TRUE, FALSE, FALSE, "A") + g5("P", L1, b1, FALSE, TRUE, FALSE) + plot_layout(widths = c(2, 4))) /
  (g5("O", L1, b1, TRUE, FALSE, TRUE) + g5("N", L2, b2, TRUE, TRUE, TRUE) + theme(axis.title.y = element_blank()) + plot_layout(widths = c(3, 3))) /
  (p5b + plot_spacer() + plot_layout(widths = c(3, 3))) + plot_layout(heights = c(3, 3, 1), guides = "collect") & theme(legend.position = "bottom")
save_fig(p5, "figure5", 8.2)

## ==== Figure 6: bias and coverage of items without DIF ==========================================================
ids6 <- c("cml_oracle", "mimic_msp", "mh_purified", "irt2pl_purified", "mimic2011", "lr_purified", "broca"); mim <- c("mimic_msp", "mimic2011")
a6 <- read.csv(file.path(src, "aim4_pooled.csv"))
a6 <- a6[a6$method %in% ids6 & a6$item_group == "clean" & a6$items == "Rasch" & a6$n_R == a6$n_F & (a6$direction == "none" | (a6$direction == "one-way" & a6$dif == .8)), ]
stopifnot(nrow(a6) == 7 * 4 * 2 * 2); a6$n_eq <- a6$n_R
A6 <- transform(a6, val = bias, mcse = bias_mcse); B6 <- transform(a6, val = coverage, mcse = coverage_mcse)
keep_val(6, "A", A6, "bias"); keep_val(6, "B", B6, "coverage")
g6 <- function(D, g, ys, y0, bottom, tag = NULL) {
  ids <- intersect(MT$id[MT$group == g], ids6); d <- D[D$method %in% ids, ]; d$panel <- strip_f(d$method, ids, mim); d$x <- d$n_R
  d$size <- factor(ifelse(d$direction == "none", "No DIF", "One-way DIF"), c("No DIF", "One-way DIF")); d <- bars(lines2(d, 5), ys$limits)
  p <- draw2(d, geom_hline(yintercept = y0, colour = "grey45", linewidth = .35), dag = mim) + facet_grid(size ~ panel) + ys +
    scale_x_continuous("Group size (equal groups)", breaks = c(50, 150, 250), limits = c(36, 268)) + labs(title = if (g == "B") "Benchmark" else GR[[g]], tag = tag)
  p <- chk("6", p, d); if (g != "B") p <- p + no_y; if (g != "N") p <- p + no_r; if (!bottom) p <- p + no_x; p }
yb <- scale_y_continuous("Bias (logits; latent units for \u2020)", limits = c(-.46, .08), breaks = c(-.4, -.2, 0), labels = dec, expand = expansion(0))
yc <- scale_y_continuous("Coverage", limits = c(.3, 1), breaks = c(.4, .6, .8, 1), labels = dec, expand = expansion(add = c(0, .02)))
w6 <- plot_layout(widths = c(1, 3, 3))
p6 <- (g6(A6, "B", yb, 0, FALSE, "A") + g6(A6, "P", yb, 0, FALSE) + g6(A6, "N", yb, 0, FALSE) + w6) /
  (xt(g6(B6, "B", yc, .95, TRUE, "B"), FALSE) + g6(B6, "P", yc, .95, TRUE) + xt(g6(B6, "N", yc, .95, TRUE), FALSE) + w6) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_fig(p6, "figure6", 6.2)

## ---- Values ----------------------------------------------------------------------------------------------------
V <- do.call(rbind, VAL); write.csv(V, file.path(here, "figure_values.csv"), row.names = FALSE, na = "")
cat("\nPoints drawn and equal to their source:", paste0("Figure ", names(drawn), ": ", unlist(drawn), collapse = ", "), "\nValues saved:", nrow(V), "\n"); print(table(V$figure, V$measure %in% "computed power"))
