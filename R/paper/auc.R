# AUC of the 13 methods in the 42 conditions with DIF, and Figure S2. Exploratory, not registered.
# Uses the saved replications only. Run from the repository root:
#   Rscript R/paper/auc.R
# Positives: tests of items 1, 5 and 10. Negatives: tests of the seven items without DIF in the same data sets.
# Method 10 has one test per data set; its negatives are the data sets of the matching condition without DIF.
source("R/paper/figure_style.R")
res <- "results/power_extension"
A <- .05
M <- c("oracle_theta", "cml_oracle", "mimic2011", "mimic_msp", "mh_purified", "cml_purified", "cml_robust5",
       "tree_gated", "anchortest", "bundle", "irt2pl_purified", "lr_purified", "broca")
rates <- read.csv(file.path(src, "rates.csv"))
cells <- unique(rates[, c("cell", "block", "n_R", "n_F", "items", "direction", "impact", "dif")])
null_of <- function(k) with(cells, cell[items == items[cell == k] & n_R == n_R[cell == k] & n_F == n_F[cell == k] &
                                          impact == impact[cell == k] & direction == "none"])

## ---- Evidence -----------------------------------------------------------------------------------
x <- readRDS(file.path(res, "replications.rds"))
x$method <- as.character(x$method); x$item <- as.character(x$item)
x <- x[x$method %in% M, c("cell", "rep", "method", "item", "stat", "p")]
x$pos <- x$item %in% c("i1", "i5", "i10", "bundle")
x$flag <- x$p < A
x$ev <- -x$p                                   # same order as 1 - p, without its rounding near 1
br <- readRDS(file.path(res, "replications_broca.rds"))
i <- which(x$method == "broca")
k <- match(paste(x$cell[i], x$rep[i], x$item[i]), paste(br$cell, br$rep, br$item)); stopifnot(!anyNA(k))
x$ev[i] <- ifelse(br$fail[k], NA, abs(x$stat[i])); x$flag[i] <- br$flag_interval[k]
info <- read.csv(file.path(res, "replications_info.csv"))
tr <- x[x$method == "anchortest", ]
root <- info$tree_root_p[match(paste(tr$cell, tr$rep), paste(info$cell, info$rep))]; stopifnot(!anyNA(root))
tr$method <- "tree_gated"; tr$p <- pmax(root, tr$p); tr$ev <- -tr$p; tr$flag <- tr$p < A
x <- rbind(x, tr)
cat("Tests without evidence (left out), all 60 conditions:\n"); print(table(x$method[is.na(x$ev)]))
ix <- split(seq_len(nrow(x)), paste(x$cell, x$method))
get1 <- function(k, m, reps = 1:300) { d <- x[ix[[paste(k, m)]], ]; d[d$rep %in% reps & !is.na(d$ev), ] }

## ---- AUC and its influence values, summed within a replication ----------------------------------
# a: AUC. ip, in: summed influence of the positives and of the negatives in each replication.
auc1 <- function(pos, neg, reps) {
  n1 <- nrow(pos); n0 <- nrow(neg)
  r <- rank(c(pos$ev, neg$ev)); rp <- rank(pos$ev); rn <- rank(neg$ev)
  v1 <- (r[seq_len(n1)] - rp) / n0                      # share of negatives below each positive, ties 1/2
  v0 <- 1 - (r[n1 + seq_len(n0)] - rn) / n1             # share of positives above each negative, ties 1/2
  a <- mean(v1); stopifnot(abs(a - mean(v0)) < 1e-10)
  s <- function(v, g) { o <- numeric(max(reps)); t <- tapply(v, g, sum); o[as.integer(names(t))] <- t; o[reps] }
  list(a = a, ip = s((v1 - a) / n1, pos$rep), i0 = s((v0 - a) / n0, neg$rep), n1 = n1, n0 = n0,
       sens = mean(pos$flag), fpr = mean(neg$flag))
}
se <- function(u) sqrt(length(u) / (length(u) - 1) * sum((u - mean(u))^2))
one <- function(k, m, reps) {
  d <- get1(k, m, reps)
  if (m == "bundle") auc1(d, get1(null_of(k), m, reps), reps) else auc1(d[d$pos, ], d[!d$pos, ], reps)
}
al <- list()
for (k in cells$cell[cells$direction != "none"]) {
  ref <- list(one(k, "cml_oracle", 1:300), one(k, "cml_oracle", 1:100))
  for (m in M) {
    reps <- if (m == "irt2pl_purified") 1:100 else 1:300
    f <- one(k, m, reps); g <- ref[[if (m == "irt2pl_purified") 2 else 1]]
    if (m == "bundle") {        # the data sets without DIF come from another condition with its own seeds
      s_auc <- sqrt(se(f$ip)^2 + se(f$i0)^2); s_d <- sqrt(se(f$ip - g$ip - g$i0)^2 + se(f$i0)^2)
    } else {
      s_auc <- se(f$ip + f$i0); s_d <- se(f$ip + f$i0 - g$ip - g$i0)
    }
    al[[length(al) + 1]] <- data.frame(cell = k, no = match(m, M), method = m, auc = f$a, auc_mcse = s_auc,
      diff_from_2 = f$a - g$a, diff_mcse = if (m == "cml_oracle") NA else s_d, sens05 = f$sens, fpr05 = f$fpr,
      n_pos = f$n1, n_neg = f$n0)
  }
}
o <- merge(cells, do.call(rbind, al), by = "cell")
o <- o[order(o$cell, o$no), ]; o$z <- o$diff_from_2 / o$diff_mcse
stopifnot(nrow(o) == 42 * 13)
w <- o; num <- c("auc", "auc_mcse", "diff_from_2", "diff_mcse", "sens05", "fpr05"); w[num] <- round(w[num], 4); w$z <- round(w$z, 2)
write.csv(w, "results/paper/auc.csv", row.names = FALSE)

## ---- Paired differences from method 2 -----------------------------------------------------
cat("\nPaired difference from method 2\n")
ow <- o[o$direction == "one-way", ]; mx <- o[o$direction == "mixed", ]
summ <- function(q) do.call(rbind, lapply(split(q, q$no), function(v) data.frame(no = v$no[1], method = v$method[1], n = nrow(v),
  min = round(min(v$diff_from_2), 3), max = round(max(v$diff_from_2), 3), below2 = sum(v$z < -2, na.rm = TRUE),
  above2 = sum(v$z > 2, na.rm = TRUE), z_closest = round(max(v$z), 1))))
cat("One-way DIF\n"); print(summ(ow), row.names = FALSE); cat("Mixed DIF\n"); print(summ(mx), row.names = FALSE)
c1 <- ow$method %in% M[c(4:9, 11)]; cat("Methods 4 to 9 and 11, one-way: below by more than 2 MCSE in", sum(ow$z[c1] < -2), "of", sum(c1), "\n")
c2 <- mx$no %in% c(4, 5, 6, 11); cat("Methods 4, 5, 6, 11, mixed: largest absolute difference", round(max(abs(mx$diff_from_2[c2])), 4),
  "; beyond 2 MCSE in", sum(abs(mx$z[c2]) > 2), "of", sum(c2), "\n")

## ---- Sensitivity and false-positive rate at .05 against rates.csv --------------------------
cat("\nLargest absolute difference from rates.csv at .05\n")
r3 <- merge(o, rates[, c("cell", "method", "type1", "power", "failed", "untested")], by = c("cell", "method")); stopifnot(nrow(r3) == 546)
r3$t1 <- r3$type1                                     # for the bundle test this is empty in conditions with DIF
b <- r3$method == "bundle"; nc <- vapply(r3$cell[b], null_of, 0L)
fb <- vapply(nc, function(k) mean(get1(k, "bundle")$flag), 0)
rb <- rates[rates$method == "bundle", ]; r3$t1[b] <- rb$type1[match(nc, rb$cell)]
stopifnot(isTRUE(all.equal(fb, r3$fpr05[b])))
print(do.call(rbind, lapply(split(r3, r3$no), function(v) data.frame(no = v$no[1], method = v$method[1],
  sens = round(max(abs(v$sens05 - v$power)), 5), fpr = round(max(abs(v$fpr05 - v$t1)), 5)))), row.names = FALSE)

## ---- Untested items of anchortest: counted as the weakest evidence instead of left out -------------
cat("\nUNTESTED ITEMS. AUC with untested items as weakest evidence, minus AUC without them\n")
u <- do.call(rbind, lapply(cells$cell[cells$direction != "none"], function(k) do.call(rbind, lapply(c("tree_gated", "anchortest"), function(m) {
  q <- x[ix[[paste(k, m)]], ]; na <- is.na(q$ev); q$ev[na] <- -2; q$flag[na] <- FALSE
  data.frame(cell = k, method = m, un_dif = mean(na[q$pos]), un_clean = mean(na[!q$pos]),
             d = auc1(q[q$pos, ], q[!q$pos, ], 1:300)$a - o$auc[o$cell == k & o$method == m]) }))))
print(do.call(rbind, lapply(split(u, u$method), function(v) data.frame(method = v$method[1], min = round(min(v$d), 4), max = round(max(v$d), 4),
  untested_dif = round(mean(v$un_dif), 3), untested_clean = round(mean(v$un_clean), 3)))), row.names = FALSE)

# Same data as the main analysis, but the known-anchor test is restricted to the items that anchortest tested,
# and once more with untested items as the weakest evidence for methods 8 and 9 (all ten items for both tests)
al2 <- do.call(rbind, lapply(cells$cell[cells$direction == "one-way"], function(k) do.call(rbind, lapply(c("tree_gated", "anchortest"), function(m) {
  q <- x[ix[[paste(k, m)]], ]; r <- x[ix[[paste(k, "cml_oracle")]], ]
  key <- function(v) paste(v$rep, v$item); keep <- r[key(r) %in% key(q[!is.na(q$ev), ]), ]; g <- q[!is.na(q$ev), ]
  f1 <- auc1(g[g$pos, ], g[!g$pos, ], 1:300); f2 <- auc1(keep[keep$pos, ], keep[!keep$pos, ], 1:300)
  q$ev[is.na(q$ev)] <- -2; h1 <- auc1(q[q$pos, ], q[!q$pos, ], 1:300); h2 <- auc1(r[r$pos, ], r[!r$pos, ], 1:300)
  z <- function(a, b) (a$a - b$a) / se(a$ip + a$i0 - b$ip - b$i0)
  data.frame(method = m, d_same = f1$a - f2$a, z_same = z(f1, f2), d_all = h1$a - h2$a, z_all = z(h1, h2)) }))))
cat("Methods 8 and 9 minus method 2, one-way DIF, on the same items (same) and with all items (all)\n")
print(do.call(rbind, lapply(split(al2, al2$method), function(v) data.frame(method = v$method[1], same_max = round(max(v$d_same), 4), same_below2 = sum(v$z_same < -2),
  all_max = round(max(v$d_all), 4), all_below2 = sum(v$z_all < -2), n = nrow(v)))), row.names = FALSE)

## ---- The registered descriptive ROC part of BROCA-DIF ---------------------------------------
cat("\nFocal minus reference AUC for the item response (broca_diagnostics.csv)\n")
bd <- read.csv(file.path(src, "broca_diagnostics.csv"))
for (v in c("auc_diff_dif", "auc_diff_clean")) for (im in c(0, .5)) {
  q <- bd[bd$impact == im & !is.na(bd[[v]]), ]
  cat(sprintf("%-15s impact %.1f: %d conditions, %.4f to %.4f\n", v, im, nrow(q), min(q[[v]]), max(q[[v]]))) }
for (v in c("auc_R_dif", "auc_F_dif", "auc_R_clean", "auc_F_clean")) cat(sprintf("%-12s %.3f to %.3f\n", v, min(bd[[v]], na.rm = TRUE), max(bd[[v]], na.rm = TRUE)))
j <- match(paste(bd$cell), names(tapply(br$auc_diff, br$cell, mean)))
stopifnot(!anyNA(j))
isd <- br$item %in% c("i1", "i5", "i10") & br$cell %in% cells$cell[cells$direction != "none"]
chk <- tapply(br$auc_diff[!isd], br$cell[!isd], mean)[as.character(bd$cell)]
cat("Recomputed from replications_broca.rds, largest difference:", signif(max(abs(chk - bd$auc_diff_clean)), 2), "\n")

## ---- Statements in the text and in the note on the bundle test ---------------------------------
cat("\nSTATEMENTS\n")
z <- function(m, ...) { q <- o[o$method == m, ]; q[order(q$direction, q$n_R, q$n_F, q$items, q$dif, q$impact), c("n_R", "n_F", "items", "direction", "dif", "impact", "auc", "auc_mcse")] }
cat("Bundle test, all 42 conditions\n"); print(z("bundle"), row.names = FALSE, digits = 3)
lb <- merge(o[o$method == "broca", c("cell", "auc")], o[o$method == "lr_purified", c("cell", "auc")], by = "cell")
cat("BROCA-DIF against logistic regression, largest AUC difference:", round(max(abs(lb$auc.x - lb$auc.y)), 4), "\n")
q <- o[o$n_R == 250 & o$n_F == 50 & o$dif == .8 & o$direction == "one-way", ]
cat("250 + 50, one-way DIF of 0.8 (Rasch 0, Rasch 0.5, 2PL 0, 2PL 0.5)\n")
print(reshape(transform(q[, c("no", "method", "auc")], k = paste(q$items, q$impact), auc = round(q$auc, 3)), idvar = c("no", "method"), timevar = "k", direction = "wide"), row.names = FALSE)
cat("Largest MCSE in Figure S2:", round(max(q$auc_mcse[q$items == "Rasch"]), 4), "\n")

## ---- Figure S2 ----------------------------------------------------------------------------------------
ttl <- c("1. Benchmark:\n\u03b8 known", "2. Benchmark:\nknown anchor", "3. MIMIC,\nbaseline", "4. MIMIC, scale\npurification (M-SP)",
         "5. Mantel\u2013Haenszel,\npurified", "6. CML LRT,\npurified", "7. CML LRT,\nrobust anchor", "8. Rasch tree +\nanchortest",
         "9. Anchortest\nalone", "10. Bundle test\u2020", "11. 2PL IRT LRT,\npurified*", "12. Logistic\nregression, purified", "13. BROCA-DIF,\npurified")
# Colours of the style file; methods 1, 7, 9 and 10 are in no other figure and get their own
col13 <- setNames(c("#555555", cols[c(5, 8, 3, 2, 1)], "#4477AA", cols[9], "#CC6677", "#997700", cols[c(4, 6, 7)]), ttl)
fc <- cells$cell[cells$n_R == 250 & cells$n_F == 50 & cells$items == "Rasch" & cells$direction == "one-way" & cells$dif == .8]
stopifnot(length(fc) == 2)
cv <- list(); pt <- list()
for (k in fc) for (m in M) {
  reps <- if (m == "irt2pl_purified") 1:100 else 1:300; q <- get1(k, m, reps)
  P <- q[q$pos, ]; N <- if (m == "bundle") get1(null_of(k), m, reps) else q[!q$pos, ]
  th <- sort(unique(c(P$ev, N$ev)), decreasing = TRUE)
  tp <- c(0, ecdf(-P$ev)(-th)); fp <- c(0, ecdf(-N$ev)(-th))          # share with evidence at least th
  row <- o[o$cell == k & o$method == m, ]
  stopifnot(abs(sum(diff(fp) * (head(tp, -1) + tail(tp, -1)) / 2) - row$auc) < 1e-9)   # area under the drawn curve
  im <- impact_f(cells$impact[cells$cell == k]); t <- factor(ttl[match(m, M)], ttl)
  cv[[length(cv) + 1]] <- data.frame(fp, tp, impact = im, panel = t)
  pt[[length(pt) + 1]] <- data.frame(fp = row$fpr05, tp = row$sens05, auc = row$auc, impact = im, panel = t)
}
cv <- do.call(rbind, cv); pt <- do.call(rbind, pt)
tx <- reshape(pt[, c("panel", "impact", "auc")], idvar = "panel", timevar = "impact", direction = "wide")
tx$label <- paste0("AUC\n", dec(tx$auc.none), " / ", dec(tx$auc.half))
ax <- function(f, n) f(n, limits = c(0, 1), breaks = c(0, .5, 1), labels = c("0", ".5", "1"), expand = expansion(add = .04))
p <- ggplot(cv, aes(fp, tp, colour = panel, linetype = impact)) +
  annotate("segment", x = 0, y = 0, xend = 1, yend = 1, colour = "grey75", linewidth = .35) +
  geom_path(linewidth = .6) +
  geom_point(data = pt, aes(shape = impact), size = 1.9, stroke = .7, fill = "white") +
  geom_text(data = tx, aes(1, .02, label = label), inherit.aes = FALSE, hjust = 1, vjust = 0, size = 8 / .pt, lineheight = .95,
            family = font, colour = "grey10") +
  facet_wrap(~panel, ncol = 5) + ax(scale_x_continuous, "False-positive rate (items without DIF flagged)") +
  ax(scale_y_continuous, "Sensitivity (DIF items flagged)") +
  scale_colour_manual(values = col13, guide = "none") +
  scale_linetype_manual("Impact\n(AUC: none / 0.5 SD)", values = c(none = "solid", half = "22"), labels = impact_lab,
                        guide = guide_legend(override.aes = list(colour = "grey20"))) +
  scale_shape_manual("Impact\n(AUC: none / 0.5 SD)", values = c(none = 16, half = 21), labels = impact_lab) +
  theme_fig + theme(aspect.ratio = 1, strip.text = element_text(size = 8, face = "plain", hjust = 0, vjust = 0),
                    strip.text.x = element_text(size = 8, face = "plain", hjust = 0, vjust = 0, margin = margin(2, 0, 3, 0)),
                    panel.grid.major.y = element_blank(), panel.spacing.x = unit(7, "pt"), panel.spacing.y = unit(8, "pt"),
                    legend.position = "inside", legend.position.inside = c(.82, .13), legend.direction = "vertical",
                    legend.text = element_text(size = 8), legend.title = element_text(size = 8), plot.margin = margin(2, 6, 4, 2))
save_fig(p, "figureS2", 5.3)
cat("\nFigure S2: the area under each of the", nrow(pt), "drawn curves equals its AUC\n"); print(transform(pt, panel = sub("\n", " ", panel)), digits = 3, row.names = FALSE)
