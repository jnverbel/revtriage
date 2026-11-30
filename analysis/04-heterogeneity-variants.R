# Development experiment: does accounting for uncertainty in the heterogeneity
# variance repair the calibration of the predictive crossing probability?
#
# Every variant uses only review-level summaries of the baseline (pooled
# estimate, standard error, number of studies, participants, tau2, Cochran's Q)
# and the sample sizes of the new studies. DEVELOPMENT cases only.
#
# Run from the repository root:  Rscript analysis/04-heterogeneity-variants.R

cases <- readRDS(file.path("analysis", "data", "cases-development.rds"))
stopifnot(all(cases$set == "development"))
bench <- readRDS(file.path("analysis", "data", "benchmark-development.rds"))
stopifnot(identical(bench$case_id, cases$case_id))
set.seed(20261128)
Z <- stats::qnorm(0.975)

# Predictive probability of a status change by simulation from summaries.
#   tau2_mode   "fixed": tau2 known and equal to its estimate (current formula)
#               "posterior": I2 drawn from prior x likelihood of Q
#   reestimate  re-estimate tau2 by DerSimonian-Laird in the simulated update
#   prior       density of the true I2 on (0, 1)
predict_change <- function(i, tau2_mode, reestimate, prior = function(r) 1,
                           attenuation = 0, B = 4000L) {
  k <- cases$k_prev[i]; y0 <- cases$yi_prev[i]; se0 <- cases$se_prev[i]
  tau2_hat <- cases$tau2_prev[i]; q <- cases$q_prev[i]
  n_new <- as.numeric(strsplit(cases$n_new[i], ";", fixed = TRUE)[[1]])
  s2 <- max(k * se0^2 - tau2_hat, 1e-10)        # typical within-study variance
  v_new <- s2 * (cases$n_prev[i] / k) / n_new
  if (tau2_mode == "fixed") {
    tau2 <- rep(tau2_hat, B)
  } else {
    rho <- (seq_len(400) - 0.5) / 400 * 0.999
    w <- stats::dchisq(q * (1 - rho), df = k - 1L) * (1 - rho) * prior(rho)
    r <- sample(rho, B, replace = TRUE, prob = w)
    tau2 <- s2 * r / (1 - r)
  }
  mu <- stats::rnorm(B, y0 * (1 - attenuation), sqrt((s2 + tau2) / k))
  m <- length(n_new)
  y <- matrix(stats::rnorm(B * m, rep(mu, m),
                           sqrt(rep(tau2, m) + rep(v_new, each = B))), B, m)
  wf <- 1 / v_new
  if (reestimate) {
    # DerSimonian-Laird on baseline (k studies of variance s2, Cochran's Q = q)
    # plus the simulated new studies, from sufficient statistics.
    w0 <- k / s2
    sw <- w0 + sum(wf); sw2 <- k / s2^2 + sum(wf^2)
    swy <- w0 * y0 + as.vector(y %*% wf)
    swy2 <- q + w0 * y0^2 + as.vector(y^2 %*% wf)
    q_upd <- swy2 - swy^2 / sw
    t_upd <- pmax(0, (q_upd - (k + m - 1L)) / (sw - sw2 / sw))
  } else {
    t_upd <- tau2
  }
  wb <- k / (s2 + t_upd)
  wn <- 1 / (outer(t_upd, v_new, "+"))
  tot <- wb + rowSums(wn)
  mu_upd <- (wb * y0 + rowSums(wn * y)) / tot
  sig_upd <- abs(mu_upd) > Z / sqrt(tot)
  mean(sig_upd != cases$sig_prev[i])
}

run <- function(...) vapply(seq_len(nrow(cases)), predict_change, numeric(1), ...)

variants <- list(
  formula_current     = bench$p_cross,
  sim_fixed           = run(tau2_mode = "fixed", reestimate = FALSE),
  sim_fixed_reest     = run(tau2_mode = "fixed", reestimate = TRUE),
  sim_post            = run(tau2_mode = "posterior", reestimate = FALSE),
  sim_post_reest      = run(tau2_mode = "posterior", reestimate = TRUE),
  sim_post_reest_a25  = run(tau2_mode = "posterior", reestimate = TRUE,
                            attenuation = 0.25),
  sim_post_reest_a50  = run(tau2_mode = "posterior", reestimate = TRUE,
                            attenuation = 0.5),
  simple_model        = bench$simple_model
)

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
res <- t(sapply(variants, function(p) {
  cc <- calib(p, y)
  c(auc = auc(p, y), auc_gain = auc(p[gain], y[gain]),
    auc_lose = auc(p[!gain], y[!gain]), brier = mean((p - y)^2),
    cal_int = cc[1], cal_slope = cc[2], mean_pred = mean(p))
}))
cat(sprintf("Development: %d cases, base rate %.3f\n", length(y), mean(y)))
print(round(res, 3))

best <- variants$sim_post_reest
cat("\nsim_post_reest by decile (predicted vs observed)\n")
dec <- cut(best, unique(stats::quantile(best, 0:10 / 10)), include.lowest = TRUE)
print(round(cbind(n = table(dec), predicted = tapply(best, dec, mean),
                  observed = tapply(y, dec, mean)), 3))
saveRDS(as.data.frame(variants), file.path("analysis", "data",
                                           "variants-development.rds"))
