# Figure 1: what DIF is, what impact is, and the four questions.
# Run from the repository root:  Rscript R/paper/figure1.R
# Every value is computed from the model or read from predictions_corrected.csv. Writes results/paper/figures/figure1 (.png, .pdf).
# Sign: + = easier for the focal group. Under impact the focal group has the lower mean (-0.5).
source("R/paper/figure_style.R")   # fonts, theme_fig, save_fig()
source("R/power/exact_power.R")                      # GRID_Z, GRID_W, patterns(), power_chi1(); writes nothing
pred <- read.csv("results/power_extension/predictions_corrected.csv")

b0 <- c(-1, -1, -1, 0, 0, 0, 0, 1, 1, 1); dif_items <- c(1, 5, 10); delta <- 0.8; impact <- 0.5
near <- function(x, y, tol) stopifnot(all(abs(x - y) < tol))

## ---- values --------------------------------------------------------------------------------
# A: two item curves
p_item <- function(theta, b) plogis(theta - b)
bR <- 0; bF <- bR - delta
at_half <- function(b) uniroot(function(t) p_item(t, b) - .5, c(-5, 5), tol = 1e-10)$root
dist_A <- at_half(bR) - at_half(bF)

# C: computed power of the known-anchor test. Functions as in R/13_extension_predict.R (that script writes files, so it is not sourced)
summ <- function(b) { Y <- patterns(length(b)); p <- exp(pattern_logp(Y, b)); list(m = colSums(Y * p), pr = tapply(p, factor(rowSums(Y), 0:length(b)), sum)) }
log_gamma <- function(b) { e <- exp(-b); g <- c(1, numeric(length(b))); for (i in seq_along(e)) g[2:(i + 1)] <- g[2:(i + 1)] + e[i] * g[1:i]; log(g) }
ell <- function(b, s) -sum(b * s$m) - sum(s$pr * log_gamma(b)); sz <- function(p) c(p, -sum(p))
known <- setdiff(1:10, dif_items); ctl <- list(reltol = 1e-14, maxit = 2000)
S <- lapply(dif_items, function(j) { s <- sort(c(known, j)); bf <- b0; bf[j] <- b0[j] - delta; list(j = which(s == j), R = summ(b0[s]), F = summ(bf[s])) })
power1 <- function(nR, nF) mean(vapply(S, function(s) {
  comp <- optim(rep(0, 7), function(p) -(nR * ell(sz(p), s$R) + nF * ell(sz(p), s$F)), method = "BFGS", control = ctl)
  aug <- optim(c(comp$par, 0), function(p) { b <- sz(p[-8]); f <- b; f[s$j] <- b[s$j] - p[8]; -(nR * ell(b, s$R) + nF * ell(f, s$F)) }, method = "BFGS", control = ctl)
  power_chi1(2 * (comp$value - aug$value)) }, 0))
pw <- expand.grid(nR = seq(50, 500, 10), nF = c(50, 100, 150)); pw$power <- mapply(power1, pw$nR, pw$nF)
mk <- data.frame(nR = c(250, 400, 150), nF = c(50, 100, 150)); mk$power <- mapply(power1, mk$nR, mk$nF)
e1 <- pred[pred$hypothesis == "E1" & grepl("CML", pred$quantity), ]
mk$csv <- mapply(function(r, f) mean(e1$value[e1$n_R == r & e1$n_F == f]), mk$nR, mk$nF); near(mk$power, mk$csv, 1e-3)

# D: groups placed on one scale by equal mean difficulty over all ten items
truth <- replace(numeric(10), dif_items, delta); bf <- b0 - truth
est <- (b0 - mean(b0)) - (bf - mean(bf)); an <- data.frame(item = 1:10, truth, est)

# E: false DIF by slope (2PL items, no DIF, impact 0.5), from the csv at 150 + 150
fd <- pred[pred$hypothesis == "E2" & pred$mu == 0.5 & pred$n_R == 150 & pred$n_F == 150, c("item", "slope", "delta")]; stopifnot(nrow(fd) == 10)
fm <- aggregate(delta ~ slope, fd, mean)
fd <- fd[order(fd$slope, as.integer(sub("i", "", fd$item))), ]
fd$x <- match(fd$slope, fm$slope) + ave(fd$slope, fd$slope, FUN = function(v) (seq_along(v) - mean(seq_along(v))) * .09)

# F: difference in log odds of item 4 at the same score (Rasch items, no DIF, impact 0.5)
score_given_theta <- function(b, th) { P <- outer(th, b, function(t, d) plogis(t - d)); D <- matrix(0, length(th), length(b) + 1); D[, 1] <- 1
  for (i in seq_along(b)) D[, 1:(i + 1)] <- D[, 1:(i + 1)] * (1 - P[, i]) + cbind(0, D[, 1:i, drop = FALSE]) * P[, i]; D }
joint <- function(mu) { th <- mu + GRID_Z; D <- score_given_theta(b0[-4], th); p <- plogis(th - b0[4]); list(y1 = colSums(GRID_W * p * D), y0 = colSums(GRID_W * (1 - p) * D)) }  # rest score 0 to 9
jR <- joint(0); jF <- joint(-impact); lo <- function(a, b) log(a / b)
rest <- lo(jF$y1, jF$y0) - lo(jR$y1, jR$y0)                                             # rest score 0 to 9
total <- lo(jF$y1[1:9], jF$y0[2:10]) - lo(jR$y1[1:9], jR$y0[2:10])                      # total score 1 to 9: y = 1 needs rest = t - 1
sc <- rbind(data.frame(score = 1:9, d = total, match = "total"), data.frame(score = 0:9, d = rest, match = "rest"))

## ---- check values ---------------------------------------------------------------
near(dist_A, .8, 1e-6); near(mk$power, c(.531, .803, .781), 6e-4); near(est - truth, -.24, 1e-9); near(total, 0, 1e-9)
cat("A distance", dist_A, "\n"); print(mk); print(an); print(fd); print(fm); cat("F total: max |d|", max(abs(total)), "\nF rest, score 0 to 9:", round(rest, 4), "\n")

## ---- drawing: two group colours, everything else grey or black ---------------------------------
colR <- "#1B4F8A"; colF <- "#D4680A"; ink <- "grey10"
tx <- function(x, y, l, ..., colour = ink, hjust = 0) annotate("text", x = x, y = y, label = l, size = 8 / .pt, family = font, colour = colour, hjust = hjust, lineheight = .95, ...)
ttl <- function(title, sub) labs(title = title, subtitle = sub)
th <- theme_fig + theme(plot.title = element_text(size = 9.5, face = "bold", margin = margin(0, 0, 2, 0)), plot.subtitle = element_text(size = 8.5, margin = margin(0, 0, 4, 0), lineheight = 1),
  plot.title.position = "plot", panel.grid.major = element_blank(), panel.grid.major.y = element_blank(), axis.ticks = element_line(colour = "grey60", linewidth = .3), legend.position = "none", plot.margin = margin(3, 7, 7, 3))
sgn <- function(x) { s <- formatC(abs(x), format = "f", digits = 2); ifelse(s == "0.00", s, paste0(ifelse(x > 0, "+", "\u2212"), s)) }
num <- function(x) sub("^-", "\u2212", format(x, trim = TRUE)); one <- function(x) sub("^-", "\u2212", sprintf("%.1f", round(x, 1) + 0)); ar <- function(e = "last") arrow(length = unit(4, "pt"), ends = e, type = "closed")

cv <- expand.grid(theta = seq(-3.5, 3.5, .05), g = c("R", "F")); cv$p <- p_item(cv$theta, ifelse(cv$g == "R", bR, bF)); cv$d <- dnorm(cv$theta, ifelse(cv$g == "R", 0, -impact))
gs <- list(scale_colour_manual(values = c(R = colR, F = colF)), scale_linetype_manual(values = c(R = "solid", F = "42")))
xa <- scale_x_continuous("Ability", breaks = -3:3, labels = num, limits = c(-3.5, 3.5), expand = c(0, 0))

A <- ggplot(cv, aes(theta, p, colour = g, linetype = g)) + geom_line(linewidth = .8) + gs + xa +
  annotate("segment", x = bR, xend = bF, y = .5, yend = .5, arrow = ar("both"), linewidth = .45, colour = ink) +
  annotate("segment", x = 1, xend = 1, y = 0, yend = p_item(1, bF), linewidth = .35, linetype = "12", colour = "grey40") +
  annotate("point", x = 1, y = p_item(1, c(bR, bF)), size = 1.8, colour = c(colR, colF)) + tx(1.15, .25, sprintf("Same ability:\n%s and %s", sprintf("%.2f", p_item(1, bR)), sprintf("%.2f", p_item(1, bF)))) +
  tx(-.95, .57, "0.8 logits apart", hjust = 1) + tx(-.75, .8, "Focal group", colour = colF, hjust = 1) + tx(1.12, .66, "Reference group", colour = colR) +
  scale_y_continuous("Probability of endorsing", limits = c(0, 1), breaks = c(0, .5, 1), labels = one, expand = c(0, 0)) + ttl("A. What DIF is", "At equal ability, the item is easier\nfor one group") + th
B <- ggplot(cv, aes(theta, d, colour = g, linetype = g)) + geom_line(linewidth = .8) + gs + xa +
  annotate("segment", x = c(0, -impact), xend = c(0, -impact), y = 0, yend = dnorm(0), linewidth = .35, colour = c(colR, colF)) +
  annotate("segment", x = 0, xend = -impact, y = .43, yend = .43, arrow = ar("both"), linewidth = .45, colour = ink) +
  tx(.2, .435, "Means 0.5 SD apart") + tx(-1.75, .29, "Focal group", colour = colF, hjust = 1) + tx(1.12, .25, "Reference group", colour = colR) +
  scale_y_continuous("Share of respondents", limits = c(0, .48), breaks = NULL, expand = c(0, 0)) + ttl("B. What impact is", "The groups differ in mean ability.\nThis is not DIF") + th

C <- ggplot(pw, aes(nR, power, group = nF)) + geom_line(aes(linetype = factor(nF)), linewidth = .6, colour = ink) +
  scale_linetype_manual(values = c("50" = "solid", "100" = "42", "150" = "12")) + geom_point(data = mk, size = 2, colour = ink) +
  tx(mk$nR + c(0, 0, 12), mk$power + c(-.085, -.085, .15), sprintf("%d + %d: %s", mk$nR, mk$nF, sprintf("%.3f", mk$power)), hjust = .5) +
  tx(rep(508, 3), pw$power[pw$nR == 500], c("50 focal", "100 focal", "150 focal")) +
  scale_x_continuous("Size of the reference group", breaks = seq(100, 500, 100), limits = c(50, 650), expand = c(0, 0)) +
  scale_y_continuous("Computed power", limits = c(0, 1.06), breaks = seq(0, 1, .2), labels = one, expand = c(0, 0)) +
  ttl("C. Question 1: Unequal groups", "The smaller group limits power,\nhowever large the other group is") + th

D <- ggplot(an, aes(item)) + geom_hline(yintercept = 0, colour = "grey60", linewidth = .35) +
  geom_segment(aes(xend = item, y = truth - .045, yend = est + .05), arrow = arrow(length = unit(3, "pt")), linewidth = .35, colour = "grey40") +
  geom_point(aes(y = truth), shape = 21, fill = "white", size = 2, stroke = .6, colour = ink) + geom_point(aes(y = est), size = 2, colour = ink) +
  annotate("point", x = 1.9, y = c(1.17, 1.02), shape = c(21, 16), size = 2, fill = "white", colour = ink) + tx(2.3, c(1.17, 1.02), c("True DIF", "Estimate, all ten items as the anchor")) +
  tx(6, .62, "Every estimate\nshifts by \u22120.24") +
  scale_x_continuous("Item", breaks = 1:10, limits = c(.4, 10.6), expand = c(0, 0)) + scale_y_continuous("DIF (logits)", limits = c(-.4, 1.28), breaks = c(0, .4, .8), labels = one, expand = c(0, 0)) +
  ttl("D. Question 2: Unknown anchor", "DIF items in the anchor make items\nwithout DIF look different") + th

E <- ggplot(fd, aes(x, delta)) + geom_hline(yintercept = 0, colour = "grey60", linewidth = .35) + geom_point(size = 1.8, colour = ink) +
  tx(1:3 + .24, fm$delta + c(0, .025, 0), sgn(round(fm$delta, 2))) + tx(3.6, .215, "Looks easier for the focal group", hjust = 1) + tx(.45, -.215, "Looks harder for the focal group") +
  scale_x_continuous("Slope of the item", breaks = 1:3, labels = c("0.7", "1.0", "1.4"), limits = c(.4, 3.65), expand = c(0, 0)) +
  scale_y_continuous("False DIF (logits)", limits = c(-.25, .25), breaks = c(-.2, -.1, 0, .1, .2), labels = one, expand = c(0, 0)) +
  ttl("E. Question 3: Unequal slopes with impact", "Assuming equal slopes creates false DIF.\nEach point is an item without DIF") + th

G <- ggplot(sc, aes(score, d, shape = match, linetype = match)) + geom_line(linewidth = .5, colour = ink) + geom_point(aes(size = match), stroke = .6, fill = "white", colour = ink) +
  annotate("point", x = c(0, 10), y = 0, shape = 4, size = 1.8, stroke = .6, colour = ink) +
  tx(-.3, -.047, "No value: nobody\nendorsed the item") + tx(10.3, -.047, "No value: everybody\nendorsed the item", hjust = 1) +
  scale_shape_manual(values = c(total = 18, rest = 22)) + scale_size_manual(values = c(total = 3, rest = 2)) + scale_linetype_manual(values = c(total = "solid", rest = "42")) +
  tx(5, .03, "Total score, all 10 items: no difference", hjust = .5) + tx(4.5, -.123, "Rest score, the other 9 items:\nitem looks harder for the focal group", hjust = .5) +
  scale_x_continuous("Score on which respondents are matched", breaks = 0:10, limits = c(-.5, 10.5), expand = c(0, 0)) +
  scale_y_continuous("Difference in log odds", limits = c(-.24, .06), breaks = c(-.2, -.1, 0), labels = one, expand = c(0, 0)) +
  ttl("F. Question 4: Matching", "With impact, the choice of score matters.\nExample: item 4 of the ten (difficulty 0, no DIF)") + th

save_fig(wrap_plots(A, B, C, D, E, G, ncol = 2), "figure1", 7.6)
