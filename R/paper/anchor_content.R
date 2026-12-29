## DIF items left in the final anchor of purified MH and purified CML LRT.
## Run from the repository root:  Rscript R/paper/anchor_content.R
## Rule: final anchor = items with p >= .05 (an item without a p-value also stays). Exact when the loop
## stopped because the flagged set repeated the one before it. NOT exact when (1) the last pass flagged
## nothing after an earlier pass had flagged items (the statistics then come from the smaller anchor),
## (2) the flagged sets cycle, (3) the 10-pass limit is hit, (4, CML only) fewer than two items are left.
## Those exits were not saved for MH and CML; the script reports how often (1) is possible.
OUT <- "results/paper"; IN <- "results/power_extension"; options(width = 200)
rates <- read.csv(file.path(IN, "summary/rates.csv")); cells <- unique(rates[, c("cell","block","n_R","n_F","items","direction","impact","dif")])
x <- readRDS(file.path(IN, "replications.rds")); x$method <- as.character(x$method); x$item <- as.character(x$item)
info <- read.csv(file.path(IN, "replications_info.csv"))
a4 <- read.csv(file.path(IN, "summary/aim4_pooled.csv"))
ME <- c("mh_purified", "cml_purified"); dc <- cells[cells$direction != "none", ]
se <- function(v) sd(v) / sqrt(length(v))
con <- list(); rep_all <- list()
for (c_ in dc$cell) for (m in ME) {
  d <- x[x$cell == c_ & x$method == m, ]; d$flag <- !is.na(d$p) & d$p < .05; D <- d$true_shift != 0
  nd <- as.vector(tapply(!d$flag & D, d$rep, sum)); nc <- as.vector(tapply(!d$flag & !D, d$rep, sum)); nf <- 10 - nd - nc
  fc <- as.vector(tapply(d$flag & !D, d$rep, sum)); fneg <- as.vector(tapply(d$flag & !D & d$stat < 0, d$rep, sum))
  sh <- ifelse(nd + nc > 0, nd / (nd + nc), NA)
  rep_all[[length(rep_all) + 1]] <- data.frame(cell = c_, method = m, rep = seq_along(nd), nd, nc, nf, fc, fneg, sh)
  con[[length(con) + 1]] <- data.frame(level = "condition", dc[dc$cell == c_, ], method = m, conditions = 1, reps = length(nd),
    dif_items_in_anchor = mean(nd), dif_items_mcse = se(nd), items_without_dif_in_anchor = mean(nc), items_without_dif_mcse = se(nc),
    share_dif_in_anchor = mean(sh, na.rm = TRUE), share_mcse = se(sh[!is.na(sh)]), empty_anchor = sum(is.na(sh)),
    prop_no_final_flag = mean(nf == 0), prop_fewer_than_2_left = mean(nd + nc < 2), missing_p = sum(is.na(d$p)))
}
con <- do.call(rbind, con); R <- do.call(rbind, rep_all)
key <- paste(con$method, con$items, con$direction, con$dif, con$n_R, con$n_F)
grp <- do.call(rbind, lapply(split(con, key), function(z) { k <- nrow(z); g <- z[1, ]; g$level <- "size by direction (mean over impact)"; g$cell <- NA; g$impact <- NA; g$block <- NA; g$conditions <- k
  for (v in c("dif_items_in_anchor","items_without_dif_in_anchor","share_dif_in_anchor","prop_no_final_flag","prop_fewer_than_2_left")) g[[v]] <- mean(z[[v]])
  for (v in c("dif_items_mcse","items_without_dif_mcse","share_mcse")) g[[v]] <- sqrt(sum(z[[v]]^2)) / k
  g$empty_anchor <- sum(z$empty_anchor); g$missing_p <- sum(z$missing_p); g }))
grp <- grp[order(grp$method, grp$items != "Rasch", grp$direction, grp$dif, 2 / (1/grp$n_R + 1/grp$n_F)), ]
out <- rbind(grp, con); i <- vapply(out, is.numeric, TRUE); out[i] <- lapply(out[i], round, 4)
write.csv(out, file.path(OUT, "anchor_content.csv"), row.names = FALSE)
cat("By size and direction\n"); print(grp[, c("method","items","direction","dif","n_R","n_F","dif_items_in_anchor","dif_items_mcse","items_without_dif_in_anchor","share_dif_in_anchor","share_mcse","prop_no_final_flag")], row.names = FALSE, digits = 3)
cat("\nIdentity: mean DIF items in anchor = 3 (1 - power). Largest gap:",
    max(abs(con$dif_items_in_anchor - 3 * (1 - rates$power[match(paste(con$cell, con$method), paste(rates$cell, rates$method))]))), "\n")
cat("Replications with fewer than 2 items left:", sum(con$prop_fewer_than_2_left * con$reps), "; missing p:", sum(con$missing_p), "\n")
## How common is exit (1)? Logistic regression uses the same loop and saved its number of passes.
lr <- x[x$method == "lr_purified", ]; nfl <- aggregate(p ~ cell + rep, lr, function(p) sum(p < .05, na.rm = TRUE), na.action = na.pass)
nfl$passes <- info$lr_passes[match(paste(nfl$cell, nfl$rep), paste(info$cell, info$rep))]; nfl <- merge(nfl, cells, by = "cell"); z <- nfl[nfl$impact == 0 & nfl$direction != "none", ]
cat("Exit (1) in logistic regression, equal means, DIF present: share of replications by size\n")
print(aggregate(cbind(exit1 = p == 0 & passes > 0, no_flag = p == 0, limit = passes >= 10) ~ n_R + n_F + direction, z, mean), digits = 3)
## M-SP: passes were saved. 1 or 2 passes: the anchor is exact. 3 or 4: cycle or limit cannot be told apart.
mi <- merge(info[, c("cell","rep","msp_passes")], cells, by = "cell"); cat("\nM-SP passes, conditions with DIF\n"); print(round(prop.table(table(mi$msp_passes[mi$direction != "none"])), 4))
print(aggregate(cbind(three_or_more = msp_passes >= 3) ~ n_R + n_F + direction, mi[mi$direction != "none", ], mean), digits = 3)
## False positives by the number of DIF items left (Rasch, one-way, 0.8, equal means), and direction of the false flags
fp <- function(z, m0 = 7) { P <- sum(z$fc) / (7 * nrow(z)); c(reps = nrow(z), fpr = P, mcse = if (nrow(z) > 1) sd(z$fc / 7) / sqrt(nrow(z)) else NA, neg = sum(z$fneg) / max(1, sum(z$fc))) }
sel <- dc$cell[dc$items == "Rasch" & dc$direction == "one-way" & dc$impact == 0 & dc$dif == 0.8]; sel <- sel[order(2 / (1/dc$n_R[match(sel, dc$cell)] + 1/dc$n_F[match(sel, dc$cell)]))]
fr <- do.call(rbind, lapply(ME, function(m) do.call(rbind, lapply(sel, function(c_) { z <- R[R$cell == c_ & R$method == m, ]; q <- dc[dc$cell == c_, ]
  do.call(rbind, lapply(c(NA, 0:3), function(k) { w <- if (is.na(k)) z else z[z$nd == k, ]; if (!nrow(w)) return(NULL)
    data.frame(method = m, cell = c_, n_R = q$n_R, n_F = q$n_F, dif_items_left = if (is.na(k)) "all" else as.character(k), t(fp(w))) })) }))))
## Predicted false-positive rate if a clean item is shifted by -0.8 d / a (d = DIF items, a = items in its anchor), with the known-anchor SE
pr <- do.call(rbind, lapply(ME, function(m) do.call(rbind, lapply(sel, function(c_) { z <- R[R$cell == c_ & R$method == m, ]; q <- dc[dc$cell == c_, ]
  s <- a4$mean_model_se[a4$cell == c_ & a4$method == "cml_oracle" & a4$item_group == "clean"]; pw <- function(nc) pnorm(-1.96 + nc) + pnorm(-1.96 - nc)
  ## unflagged clean items: anchor size nd + nc - 1; flagged clean items: nd + nc
  sh <- function(a) ifelse(a > 0, 0.8 * z$nd / a, 0); s1 <- sh(z$nd + z$nc - 1); s2 <- sh(z$nd + z$nc)
  mshift <- mean((z$nc * s1 + (7 - z$nc) * s2) / 7)
  data.frame(method = m, n_R = q$n_R, n_F = q$n_F, mean_shift = -mshift, se_known_anchor = s, shift_over_se = mshift / s,
             predicted = mean((z$nc * pw(s1 / s) + (7 - z$nc) * pw(s2 / s)) / 7), observed = sum(z$fc) / (7 * nrow(z))) }))))
write.csv(transform(fr, fpr = round(fpr, 4), mcse = round(mcse, 4), neg = round(neg, 3)), file.path(OUT, "anchor_content_false_positives.csv"), row.names = FALSE)
write.csv(cbind(pr[1:3], round(pr[4:8], 4)), file.path(OUT, "anchor_content_shift.csv"), row.names = FALSE)
cat("\nFalse positives by DIF items left (neg = share of false flags that favour the reference group)\n"); print(fr, row.names = FALSE, digits = 3); cat("\nShift and predicted rate\n"); print(pr, row.names = FALSE, digits = 3)
