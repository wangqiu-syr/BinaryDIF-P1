## =============================================================================
## exact_power.R
## Expected power of the DIF tests from the population itself (docs/power.md, sections 2-4).
## With 10 binary items there are only 2^10 = 1,024 response patterns, so each group's pattern
## probabilities can be computed exactly (numerical integration over theta). Fitting a model to
## these probabilities, weighted by the group sizes, gives the pseudo-true parameters; twice the
## gain in expected log-likelihood is the noncentrality of the likelihood-ratio test, and the
## expected information gives the Wald noncentrality. Noncentralities grow in proportion to n.
## =============================================================================

GRID_Z <- seq(-6, 6, by = 0.1)
GRID_W <- dnorm(GRID_Z) / sum(dnorm(GRID_Z))

patterns <- function(k) as.matrix(expand.grid(rep(list(0:1), k)))

## log P(y) for every pattern (rows of Y): Rasch, logit P_i = theta - b_i, theta ~ N(mu, sigma^2)
pattern_logp <- function(Y, b, mu = 0, sigma = 1) {
  th <- mu + sigma * GRID_Z
  lp <- plogis(outer(-b, th, "+"), log.p = TRUE)          # k x Q: log P_i(theta_q)
  lq <- plogis(outer(-b, th, "+"), log.p = TRUE, lower.tail = FALSE)
  L <- Y %*% lp + (1 - Y) %*% lq + matrix(log(GRID_W), nrow(Y), length(th), byrow = TRUE)
  m <- apply(L, 1, max); m + log(rowSums(exp(L - m)))
}

## True pattern distributions of the two groups on the item subset S (difficulties b_R, b_F)
true_dist <- function(S, b_R, b_F, mu_F = 0) {
  Y <- patterns(length(S))
  list(Y = Y, R = exp(pattern_logp(Y, b_R[S])), F = exp(pattern_logp(Y, b_F[S], mu = mu_F)))
}

## Model on subset S: difR's GLMM. Item difficulties common to both groups, a focal mean shift mu
## (free unless fix_mu), a common SD, and a DIF shift delta (+ = easier for the focal group) on
## the items in D (positions within S); with shared = TRUE one common shift for all of D (a bundle).
model_logp <- function(par, Y, D, fix_mu, shared = FALSE) {
  k <- ncol(Y); b <- par[1:k]; i <- k
  mu <- if (fix_mu) 0 else { i <- i + 1; par[i] }
  i <- i + 1; sigma <- exp(par[i])
  dl <- numeric(k)
  if (length(D)) dl[D] <- if (shared) par[i + 1] else par[(i + 1):(i + length(D))]
  list(R = pattern_logp(Y, b, 0, sigma), F = pattern_logp(Y, b - dl, mu, sigma))
}
start_par <- function(k, D, fix_mu, shared = FALSE)
  c(rep(0, k), if (!fix_mu) 0, 0, rep(0, if (shared) min(1, length(D)) else length(D)))

## Expected log-likelihood at the pseudo-true parameters (n_R, n_F examinees)
fit_population <- function(td, D = integer(0), fix_mu = FALSE, n_R = 50, n_F = 50, shared = FALSE) {
  obj <- function(par) { m <- model_logp(par, td$Y, D, fix_mu, shared)
    -(n_R * sum(td$R * m$R) + n_F * sum(td$F * m$F)) }
  o <- optim(start_par(ncol(td$Y), D, fix_mu, shared), obj, method = "BFGS",
             control = list(reltol = 1e-12, maxit = 1000))
  list(loglik = -o$value, par = o$par, conv = o$convergence)
}

## LRT noncentrality of item j (position within S): augmented (delta_j free) vs compact
lrt_ncp <- function(S, j, b_R, b_F, n_R = 50, n_F = 50, compact = NULL) {
  td <- true_dist(S, b_R, b_F)
  if (is.null(compact)) compact <- fit_population(td, n_R = n_R, n_F = n_F)
  aug <- fit_population(td, D = j, n_R = n_R, n_F = n_F)
  list(ncp = 2 * (aug$loglik - compact$loglik),
       delta = aug$par[length(aug$par)])                    # pseudo-true DIF estimate (logits)
}

## A pre-specified bundle: one common DIF shift on the items in D (positions within S), 1 df
bundle_ncp <- function(S, D, b_R, b_F, n_R = 50, n_F = 50) {
  td <- true_dist(S, b_R, b_F)
  comp <- fit_population(td, n_R = n_R, n_F = n_F)
  aug <- fit_population(td, D = D, n_R = n_R, n_F = n_F, shared = TRUE)
  list(ncp = 2 * (aug$loglik - comp$loglik), delta = aug$par[length(aug$par)])
}

## Wald noncentralities under the "no impact" model (mu fixed at 0, all ten deltas free): the
## full-information analogue of the 2011 MIMIC. Expected information at the true parameters.
noimpact_wald <- function(b_R, b_F, n_R = 50, n_F = 50, h = 1e-4) {
  k <- length(b_R); td <- true_dist(seq_len(k), b_R, b_F); D <- seq_len(k)
  par <- c(b_R, 0, b_R - b_F)                                # b, log sigma, delta = b_R - b_F
  base <- model_logp(par, td$Y, D, TRUE)
  G <- lapply(c("R", "F"), function(g) sapply(seq_along(par), function(p) {
    e <- replace(numeric(length(par)), p, h)
    (model_logp(par + e, td$Y, D, TRUE)[[g]] - model_logp(par - e, td$Y, D, TRUE)[[g]]) / (2 * h) }))
  info <- n_R * crossprod(G[[1]] * sqrt(td$R)) + n_F * crossprod(G[[2]] * sqrt(td$F))
  V <- solve(info); idx <- (k + 2):(k + 1 + k)
  list(delta = par[idx], se = sqrt(diag(V)[idx]), z = par[idx] / sqrt(diag(V)[idx]))
}

## Global test (the Rasch tree's first step): common item parameters (impact and separate SDs
## allowed) vs. separate Rasch models in the two groups; df = k - 1.
global_ncp <- function(b_R, b_F, n_R = 50, n_F = 50) {
  k <- length(b_R); td <- true_dist(seq_len(k), b_R, b_F)
  full <- n_R * sum(td$R * log(td$R)) + n_F * sum(td$F * log(td$F))   # the truth is in the full model
  obj <- function(par) { b <- par[1:k]
    -(n_R * sum(td$R * pattern_logp(td$Y, b, 0, exp(par[k + 2]))) +
      n_F * sum(td$F * pattern_logp(td$Y, b, par[k + 1], exp(par[k + 3])))) }
  o <- optim(c(rep(0, k), 0, 0, 0), obj, method = "BFGS", control = list(reltol = 1e-12, maxit = 1000))
  list(ncp = 2 * (full + o$value), df = k - 1)
}

## Benchmarks with closed forms
info_known_theta <- function(b) sum(GRID_W * plogis(GRID_Z - b) * (1 - plogis(GRID_Z - b)))   # E[P(1-P)]
p_marginal <- function(b) sum(GRID_W * plogis(GRID_Z - b))
z_known_theta <- function(bR, bF, n_R = 50, n_F = 50)
  (bR - bF) / sqrt(1 / (n_R * info_known_theta(bR)) + 1 / (n_F * info_known_theta(bF)))
z_marginal <- function(bR, bF, n_R = 50, n_F = 50) {
  pR <- p_marginal(bR); pF <- p_marginal(bF)
  (qlogis(pF) - qlogis(pR)) / sqrt(1 / (n_R * pR * (1 - pR)) + 1 / (n_F * pF * (1 - pF)))
}

## Power from a noncentrality
power_chi1 <- function(ncp, alpha = .05) pchisq(qchisq(1 - alpha, 1), 1, ncp = pmax(ncp, 0), lower.tail = FALSE)
power_z2 <- function(z, alpha = .05) pnorm(z - qnorm(1 - alpha / 2)) + pnorm(-z - qnorm(1 - alpha / 2))
power_chi <- function(ncp, df, alpha = .05) pchisq(qchisq(1 - alpha, df), df, ncp = pmax(ncp, 0), lower.tail = FALSE)
## n per group for a target power, given the noncentrality at n per group = n0
n_for_power <- function(ncp0, n0 = 50, target = .8, df = 1, alpha = .05) {
  need <- uniroot(function(l) power_chi(l, df, alpha) - target, c(1e-6, 200))$root
  ceiling(n0 * need / ncp0)
}
