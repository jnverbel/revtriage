# Development experiment (round 5): a reference simulation of the update that
# keeps every step of the real analysis (DerSimonian-Laird re-estimation of the
# heterogeneity with the new studies), used to decide WHICH generative
# assumptions calibrate before any closed form is derived.
#
# A 2 x 2 grid, declared in advance:
#   heterogeneity prior on the true I2: uniform | Beta(a, b) fitted by marginal
#     likelihood of Cochran's Q on the development baselines (empirical Bayes)
#   prior on the pooled effect: flat | zero-mean normal mixture on the
#     signal-to-noise ratio, fitted to the development baseline z values (the
#     construction of van Zwet, Schwab and Senn, Stat Med 2021, applied to
#     meta-analyses instead of single trials)
# Hyperparameters come from baselines only (never from the outcome).
#
# Run from the repository root:  Rscript analysis/11-reference-simulation.R

set.seed(20261128)
B <- 4000L
fe <- new.env()
invisible(utils::capture.output(suppressWarnings(
  sys.source(file.path("analysis", "05-integrated-formula.R"), envir = fe))))
x <- fe$cases; y <- x$changed; auc <- fe$auc; calib <- fe$calib
stopifnot(all(x$set == "development"))
Z <- stats::qnorm(0.975)
RHO <- (seq_len(400) - 0.5) / 400 * 0.999
sizes <- lapply(strsplit(x$n_new, ";", fixed = TRUE), as.numeric)

# ---- Hyperparameters from the baselines --------------------------------------

lik_q <- vapply(seq_len(nrow(x)), function(i) {
  stats::dchisq(x$q_prev[i] * (1 - RHO), df = x$k_prev[i] - 1L) * (1 - RHO)
}, numeric(length(RHO)))                       # rows: rho, columns: cases
nll <- function(par) {
  pr <- stats::dbeta(RHO, exp(par[1]), exp(par[2]))
  -sum(log(colSums(lik_q * pr) + 1e-300))
}
beta_ab <- exp(stats::optim(c(0, 0), nll)$par)
cat(sprintf("empirical-Bayes prior on I2: Beta(%.2f, %.2f), mean %.2f\n",
            beta_ab[1], beta_ab[2], beta_ab[1] / sum(beta_ab)))

fit_mix <- function(z, J = 3L, iter = 500L) {
  sd <- stats::quantile(abs(z), seq(0.3, 0.95, length.out = J)) * 1.5 + 1
  p <- rep(1 / J, J)
  for (it in seq_len(iter)) {
    dens <- vapply(seq_len(J), function(j) p[j] * stats::dnorm(z, 0, sd[j]), z)
    r <- dens / rowSums(dens)
    p <- colMeans(r)
    sd <- pmax(1.0001, sqrt(colSums(r * z^2) / colSums(r)))
  }
  list(p = p, s2 = sd^2 - 1)
}
z0 <- x$yi_prev / x$se_prev
mix <- fit_mix(z0[is.finite(z0)])
cat("signal-to-noise mixture: proportions", round(mix$p, 2), "SDs",
    round(sqrt(mix$s2), 2), "\n")

# ---- Simulation ---------------------------------------------------------------

simulate <- function(i, het, eff) {
  k <- x$k_prev[i]; y0 <- x$yi_prev[i]; th <- x$tau2_prev[i]; q <- x$q_prev[i]
  n_new <- sizes[[i]]; m <- length(n_new)
  s2 <- max(k * x$se_prev[i]^2 - th, 1e-10)
  v_new <- s2 * (x$n_prev[i] / k) / n_new
  w <- stats::dchisq(q * (1 - RHO), df = k - 1L) * (1 - RHO)
  if (het == "beta") w <- w * stats::dbeta(RHO, beta_ab[1], beta_ab[2])
  r <- sample(RHO, B, replace = TRUE, prob = w)
  tau2 <- s2 * r / (1 - r)
  var0 <- (s2 + tau2) / k
  if (eff == "flat") {
    mu <- stats::rnorm(B, y0, sqrt(var0))
  } else {
    zt <- y0 / sqrt(var0)
    pw <- vapply(seq_along(mix$p), function(j) {
      mix$p[j] * stats::dnorm(zt, 0, sqrt(mix$s2[j] + 1))
    }, zt)
    u <- stats::runif(B) * rowSums(pw)
    comp <- 1L + (u > pw[, 1]) + (u > pw[, 1] + pw[, 2])
    shr <- (mix$s2 / (mix$s2 + 1))[comp]
    mu <- stats::rnorm(B, y0 * shr, sqrt(var0 * shr))
  }
  ynew <- matrix(stats::rnorm(B * m, rep(mu, m),
                              sqrt(rep(tau2, m) + rep(v_new, each = B))), B, m)
  # DerSimonian-Laird on the baseline (k studies of variance s2, Q = q) plus the
  # simulated studies, from sufficient statistics.
  wf <- 1 / v_new; w0 <- k / s2
  sw <- w0 + sum(wf); sw2 <- k / s2^2 + sum(wf^2)
  swy <- w0 * y0 + as.vector(ynew %*% wf)
  swy2 <- q + w0 * y0^2 + as.vector(ynew^2 %*% wf)
  t_upd <- pmax(0, (swy2 - swy^2 / sw - (k + m - 1L)) / (sw - sw2 / sw))
  wb <- k / (s2 + t_upd); wn <- 1 / outer(t_upd, v_new, "+")
  tot <- wb + rowSums(wn)
  mu_upd <- (wb * y0 + rowSums(wn * ynew)) / tot
  mean((abs(mu_upd) > Z / sqrt(tot)) != x$sig_prev[i])
}
run <- function(het, eff) vapply(seq_len(nrow(x)), simulate, numeric(1), het = het, eff = eff)
V <- list(formula_integrated = fe$variants$uniform,
          sim_uniform_flat = run("uniform", "flat"),
          sim_uniform_mix  = run("uniform", "mix"),
          sim_beta_flat    = run("beta", "flat"),
          sim_beta_mix     = run("beta", "mix"))
saveRDS(c(V, list(beta_ab = beta_ab, mix = mix)),
        file.path("analysis", "data", "reference-simulation-development.rds"))

gain <- !x$sig_prev
res <- t(sapply(V, function(p) {
  c(auc = auc(p, y), auc_gain = auc(p[gain], y[gain]), auc_lose = auc(p[!gain], y[!gain]),
    brier = mean((p - y)^2), slope = calib(p, y)[2],
    slope_gain = calib(p[gain], y[gain])[2], slope_lose = calib(p[!gain], y[!gain])[2],
    pred_gain = mean(p[gain]), pred_lose = mean(p[!gain]))
}))
print(round(res, 3))
cat(sprintf("observed: gain %.3f, lose %.3f\n", mean(y[gain]), mean(y[!gain])))
growth <- cut(x$n_new_total / x$n_prev, c(0, 0.1, 0.3, 1, Inf))
i2 <- cut(x$i2_prev, c(-1, 0, 0.3, 0.6, 1))
strata <- function(g, sel, label) {
  cat("\n", label, "\n")
  print(round(cbind(n = table(g[sel]), obs = tapply(y[sel], g[sel], mean),
                    sapply(V, function(p) tapply(p[sel], g[sel], mean))), 3))
}
strata(growth, !gain, "LOSE by growth"); strata(i2, !gain, "LOSE by I2")
strata(growth, gain, "GAIN by growth"); strata(i2, gain, "GAIN by I2")
