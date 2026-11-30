# Development experiment: the closed-form crossing probability averaged over
# the posterior of the heterogeneity (expressed as the true I2), computed by
# one-dimensional quadrature instead of simulation.
#
# Run from the repository root:
#   Rscript analysis/05-integrated-formula.R              # development
#   Rscript analysis/05-integrated-formula.R validation   # check a fixed choice

args <- commandArgs(trailingOnly = TRUE)
set_name <- if (length(args) && args[1] == "validation") "validation" else "development"
cases <- readRDS(file.path("analysis", "data", sprintf("cases-%s.rds", set_name)))
stopifnot(all(cases$set == set_name))
Z <- stats::qnorm(0.975)
RHO <- (seq_len(200) - 0.5) / 200 * 0.999

# Probability that the update changes the significance status, given summaries.
p_change <- function(y0, se0, k, n_prev, tau2_hat, q, n_new, sig0,
                     prior = function(r) rep(1, length(r)), attenuation = 0,
                     integrate = TRUE) {
  s2 <- max(k * se0^2 - tau2_hat, 1e-10)
  v_new <- s2 * (n_prev / k) / n_new
  if (integrate) {
    w <- stats::dchisq(q * (1 - RHO), df = k - 1L) * (1 - RHO) * prior(RHO)
    w <- w / sum(w)
    tau2 <- s2 * RHO / (1 - RHO)
  } else {
    w <- 1; tau2 <- tau2_hat
  }
  var0 <- (s2 + tau2) / k
  w0 <- 1 / var0
  w_new <- rowSums(1 / outer(tau2, v_new, "+"))
  w_tot <- w0 + w_new
  mu_upd <- (w0 * y0 + w_new * y0 * (1 - attenuation)) / w_tot
  sd_upd <- (w_new / w_tot) * sqrt(var0 + 1 / w_new)
  bound <- Z / sqrt(w_tot)
  p_sig <- stats::pnorm(bound, mu_upd, sd_upd, lower.tail = FALSE) +
    stats::pnorm(-bound, mu_upd, sd_upd)
  sum(w * if (sig0) 1 - p_sig else p_sig)
}

run <- function(...) {
  vapply(seq_len(nrow(cases)), function(i) {
    p_change(cases$yi_prev[i], cases$se_prev[i], cases$k_prev[i],
             cases$n_prev[i], cases$tau2_prev[i], cases$q_prev[i],
             as.numeric(strsplit(cases$n_new[i], ";", fixed = TRUE)[[1]]),
             cases$sig_prev[i], ...)
  }, numeric(1))
}
auc <- function(score, y) {
  r <- rank(score); n1 <- sum(y); n0 <- sum(!y)
  (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
calib <- function(p, y) {
  lp <- stats::qlogis(pmin(pmax(p, 1e-4), 1 - 1e-4))
  unname(stats::coef(stats::glm(y ~ lp, family = stats::binomial())))
}
y <- cases$changed
gain <- cases$direction == "gain_exclusion"
one <- cases$k_new == 1L
summarise <- function(p) {
  cc <- calib(p, y); cg <- calib(p[gain], y[gain]); cl <- calib(p[!gain], y[!gain])
  c(auc = auc(p, y), auc_gain = auc(p[gain], y[gain]),
    auc_lose = auc(p[!gain], y[!gain]), auc_one = auc(p[one], y[one]),
    brier = mean((p - y)^2), cal_int = cc[1], cal_slope = cc[2],
    slope_gain = cg[2], slope_lose = cl[2], mean_pred = mean(p))
}

beta_prior <- function(a, b) function(r) stats::dbeta(r, a, b)
variants <- if (set_name == "development") list(
  point_tau2        = run(integrate = FALSE),
  uniform           = run(),
  uniform_att10     = run(attenuation = 0.10),
  uniform_att20     = run(attenuation = 0.20),
  beta_1_2          = run(prior = beta_prior(1, 2)),
  beta_1_3          = run(prior = beta_prior(1, 3)),
  beta_1_2_att10    = run(prior = beta_prior(1, 2), attenuation = 0.10)
) else list(
  point_tau2        = run(integrate = FALSE),
  uniform           = run()
)
cat(sprintf("%s: %d cases, base rate %.3f\n", set_name, length(y), mean(y)))
print(round(t(sapply(variants, summarise)), 3))

p <- variants$uniform
cat("\n'uniform' by decile (predicted vs observed)\n")
dec <- cut(p, unique(stats::quantile(p, 0:10 / 10)), include.lowest = TRUE)
print(round(cbind(n = table(dec), predicted = tapply(p, dec, mean),
                  observed = tapply(y, dec, mean)), 3))
if (set_name == "development") {
  sim <- readRDS(file.path("analysis", "data", "variants-development.rds"))
  cat(sprintf("\nQuadrature vs simulation (sim_post): max abs diff %.3f, mean %.4f\n",
              max(abs(p - sim$sim_post)), mean(abs(p - sim$sim_post))))
}
