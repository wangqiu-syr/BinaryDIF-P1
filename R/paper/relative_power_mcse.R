## Relative power and its MCSE (method / known-anchor CML LRT, same condition, same data sets).
## Run from the repository root:  Rscript R/paper/relative_power_mcse.R
## Reads results/power_extension/ only. Writes results/paper/relative_power_mcse.csv.
## Delta method on paired replications. With f, m = flags and valid tests per replication:
##   e_r = [(f_r - P m_r) / mean(m) - Q (f0_r - K m0_r) / mean(m0)] / K,  MCSE(Q) = sd(e_r) / sqrt(R).
## When all three DIF items are tested, this is SD(p_r - Q k_r) / (sqrt(R) kbar).
## anchortest leaves one item per replication untested, which is why the general form is used.
## MCSE of a mean over k conditions: sqrt(sum MCSE^2) / k (no two conditions share a data set; checked).
OUT <- "results/paper"; IN <- "results/power_extension"
rates <- read.csv(file.path(IN, "summary/rates.csv")); cells <- unique(rates[, c("cell","block","n_R","n_F","items","direction","impact","dif")])
info <- read.csv(file.path(IN, "replications_info.csv")); ck <- read.csv(file.path(IN, "checksums.csv"))
cat("Seeds: ", nrow(info), "replications,", length(unique(info$seed)), "distinct seeds;",
    nrow(ck), "checksums,", length(unique(ck$md5)), "distinct data sets\n")
x <- readRDS(file.path(IN, "replications.rds")); br <- readRDS(file.path(IN, "replications_broca.rds"))
x$method <- as.character(x$method); x$item <- as.character(x$item)
x$flag <- x$p < .05
ib <- which(x$method == "broca"); kb <- match(paste(x$cell[ib], x$rep[ib], x$item[ib]), paste(br$cell, br$rep, br$item))
x$flag[ib] <- ifelse(br$fail[kb], NA, br$flag_interval[kb])
tg <- x[x$method == "anchortest", ]; root <- info$tree_root_p[match(paste(tg$cell, tg$rep), paste(info$cell, info$rep))]
tg$method <- "tree_gated"; tg$flag <- ifelse(root < .05, tg$flag, FALSE); x <- rbind(x, tg)
x <- x[x$item != "bundle" & x$true_shift != 0, ]
M <- c("mh_purified","mimic_msp","irt2pl_purified","cml_purified","cml_robust5","cml_robust3","tree_gated","anchortest","lr_purified","broca","mimic2011")
x <- x[x$method %in% c(M, "cml_oracle"), ]
ft <- function(d, R) { ok <- !is.na(d$flag); g <- factor(d$rep, seq_len(R))
  cbind(f = as.vector(tapply(d$flag[ok], g[ok], sum, default = 0)), m = as.vector(tapply(rep(1, sum(ok)), g[ok], sum, default = 0))) }
Q <- function(a, b) (sum(a[, 1]) / sum(a[, 2])) / (sum(b[, 1]) / sum(b[, 2]))
sp <- split(x, paste(x$cell, x$method)); B <- 2000; BOOT <- c(1:8, 18, 26, 46, 54, 52, 60); set.seed(20261225)
rows <- list()
for (c_ in cells$cell[cells$direction != "none"]) for (m in M) {
  R <- if (m == "irt2pl_purified") 100 else 300
  a <- ft(sp[[paste(c_, m)]], R); o <- sp[[paste(c_, "cml_oracle")]]; b <- ft(o[o$rep <= R, ], R)
  P <- sum(a[,1]) / sum(a[,2]); K <- sum(b[,1]) / sum(b[,2]); q <- P / K
  e <- ((a[,1] - P * a[,2]) / mean(a[,2]) - q * (b[,1] - K * b[,2]) / mean(b[,2])) / K
  bs <- if (c_ %in% BOOT) sd(vapply(seq_len(B), function(i) { s <- sample.int(R, R, TRUE); Q(a[s, ], b[s, ]) }, 0)) else NA
  K300 <- rates$power[rates$cell == c_ & rates$method == "cml_oracle"]
  rows[[length(rows) + 1]] <- data.frame(level = "condition", cells[cells$cell == c_, ], n_eq = 2 / (1 / cells$n_R[cells$cell == c_] + 1 / cells$n_F[cells$cell == c_]),
    method = m, reps = R, conditions = 1, power = P, power_known_anchor = K, relative_power = q, mcse_delta = sd(e) / sqrt(R), mcse_bootstrap = bs,
    relative_power_300_reps = P / K300, power_in_rates_csv = rates$power[rates$cell == c_ & rates$method == m])
}
d <- do.call(rbind, rows)
cat("Largest |recomputed power - rates.csv|:", max(abs(d$power - d$power_in_rates_csv)), "\n")
ow <- d[d$direction == "one-way", ]
mn <- do.call(rbind, lapply(split(ow, paste(ow$method, ow$items, ow$impact)), function(z) data.frame(level = "mean over conditions", cell = NA, block = NA, n_R = NA, n_F = NA,
  items = z$items[1], direction = "one-way", impact = z$impact[1], dif = NA, n_eq = NA, method = z$method[1], reps = z$reps[1], conditions = nrow(z),
  power = NA, power_known_anchor = NA, relative_power = mean(z$relative_power), mcse_delta = sqrt(sum(z$mcse_delta^2)) / nrow(z), mcse_bootstrap = NA,
  relative_power_300_reps = mean(z$relative_power_300_reps), power_in_rates_csv = NA)))
mn <- mn[order(match(mn$method, M), mn$items != "Rasch", mn$impact), ]
out <- rbind(mn, d); i <- vapply(out, is.numeric, TRUE); out[i] <- lapply(out[i], round, 4)
write.csv(out, file.path(OUT, "relative_power_mcse.csv"), row.names = FALSE)
options(width = 200)
cat("\nMeans over conditions\n"); print(mn[, c("method","items","impact","conditions","relative_power","mcse_delta","relative_power_300_reps")], row.names = FALSE, digits = 3)
b <- d[!is.na(d$mcse_bootstrap), ]; b$ratio <- b$mcse_bootstrap / b$mcse_delta
cat("\nBootstrap / delta MCSE:", length(b$ratio), "checks, range", round(range(b$ratio), 3), "; at 50 per group", round(range(b$ratio[b$n_R == 50]), 3), "\n")
t3 <- d[d$method %in% c("mh_purified","mimic_msp","cml_purified") & d$items == "Rasch" & d$impact == 0, ]
cat("\nThree purified tests, Rasch, equal means\n"); print(t3[order(t3$direction, t3$dif, t3$n_eq), c("direction","dif","n_R","n_F","method","relative_power","mcse_delta")], row.names = FALSE, digits = 3)
cat("\nMixed DIF, three purified tests, by impact:\n"); z <- d[d$direction == "mixed" & d$method %in% c("mh_purified","mimic_msp","cml_purified"), ]
print(aggregate(relative_power ~ impact + dif + n_R, z, function(v) round(range(v), 3)))
print(z[z$relative_power > 1.0 | z$relative_power < .91, c("cell","n_R","impact","dif","method","relative_power","mcse_delta")], digits = 3)
