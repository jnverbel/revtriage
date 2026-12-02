example_meta <- function() {
  list(
    yi = c(-0.42, -0.10, -0.35, 0.05, -0.28),
    sei = c(0.21, 0.18, 0.30, 0.25, 0.16),
    ni = c(180, 240, 90, 130, 310)
  )
}

random_meta <- function() {
  k <- sample(2:9, 1)
  list(
    yi = stats::rnorm(k, stats::rnorm(1, 0, 0.3), stats::runif(1, 0.05, 0.5)),
    sei = stats::runif(k, 0.08, 0.6),
    ni = round(stats::runif(k, 20, 800)),
    n_new = round(stats::runif(sample(1:4, 1), 20, 1500)),
    outcome = sample(c("binary", "other"), 1)
  )
}

# Restricted maximum likelihood by direct maximisation of the restricted
# likelihood (coarse grid, then a one-dimensional search around its best
# point): independent of the solver of the package.
reml_by_search <- function(y, v) {
  restricted <- function(tau2) {
    w <- 1 / (v + tau2); mu <- sum(w * y) / sum(w)
    -(sum(log(v + tau2)) + log(sum(w)) + sum(w * (y - mu)^2)) / 2
  }
  grid <- c(0, exp(seq(log(1e-7), log(1e4), length.out = 80)) * mean(v))
  ll <- vapply(grid, restricted, 0)
  j <- which.max(ll)
  if (j == 1L && ll[1] >= restricted(grid[2] / 100)) return(0)
  stats::optimize(restricted, c(grid[max(j - 1L, 1L)], grid[min(j + 1L, length(grid))]),
                  maximum = TRUE, tol = 1e-10)$maximum
}

# Brute-force simulation of the model stated in the documentation, written
# independently of the numerical integral: every study is drawn and the update
# is re-analysed in full (DerSimonian-Laird or restricted maximum likelihood;
# Wald-type interval, Hartung-Knapp-Sidik-Jonkman interval, or Cochrane's
# decision tree between them).
# `event(estimate, se)` gives the events of one updated analysis; the default
# is the change of threshold-exclusion status.
simulate_status_change <- function(yi, sei, ni, n_new, priors, reps, threshold = 0,
                                   event = NULL, estimator = "DL", interval = "wald",
                                   alpha = 0.05) {
  z <- stats::qnorm(1 - alpha / 2)
  vi <- sei^2; k <- length(yi); m <- length(n_new)
  # Estimate, standard error and critical value of one analysis.
  dl <- function(y, v) {
    n <- length(y)
    w <- 1 / v
    q <- sum(w * (y - sum(w * y) / sum(w))^2)
    tau2 <- max(0, (q - (n - 1)) / (sum(w) - sum(w^2) / sum(w)))
    if (estimator == "REML") tau2 <- reml_by_search(y, v)
    wr <- 1 / (v + tau2)
    est <- sum(wr * y) / sum(wr)
    if (interval == "hksj" || (interval == "cochrane" && tau2 > 0 && n > 2)) {
      return(c(est, sqrt(sum(wr * (y - est)^2) / (n - 1) / sum(wr)), stats::qt(1 - alpha / 2, n - 1)))
    }
    c(est, 1 / sqrt(sum(wr)), z)
  }
  sig <- function(a) abs(a[1] - threshold) > a[3] * a[2]
  sig0 <- sig(dl(yi, vi))
  custom <- !is.null(event)
  w <- 1 / vi; w_sum <- sum(w)
  q <- max(sum(w * (yi - sum(w * yi) / w_sum)^2), 1e-6)
  c0 <- w_sum - sum(w^2) / w_sum
  rho <- (seq_len(2000) - 0.5) / 2000 * 0.999
  tt <- (k - 1) / c0 * rho / (1 - rho)
  qm <- (k - 1) + c0 * tt
  qv <- 2 * (k - 1) + 4 * c0 * tt +
    2 * (sum(w^2) - 2 * sum(w^3) / w_sum + sum(w^2)^2 / w_sum^2) * tt^2
  post <- stats::dgamma(q, shape = qm^2 / qv, rate = qm / qv) *
    stats::dbeta(rho, priors$i2_beta[1], priors$i2_beta[2])
  tau2 <- sample(tt, reps, replace = TRUE, prob = post)
  mix <- priors$snr_mix
  shrink <- mix$s2 / (mix$s2 + 1)
  lu <- log(ni * vi)
  changed <- NULL
  for (b in seq_len(reps)) {
    wt <- 1 / (vi + tau2[b]); var0 <- 1 / sum(wt); y0 <- sum(wt * yi) * var0
    j <- sample(length(shrink), 1,
                prob = mix$p * stats::dnorm(y0 / sqrt(var0), 0, sqrt(mix$s2 + 1)))
    v_new <- exp(stats::median(lu) + stats::mad(lu) / sqrt(m) * stats::rnorm(1)) / n_new
    mu <- stats::rnorm(1, y0 * shrink[j], sqrt(var0 * shrink[j]))
    y_new <- stats::rnorm(m, mu, sqrt(tau2[b] + v_new))
    if (stats::runif(1) < priors$discordant[[1]]) {
      wf <- 1 / v_new
      sd_pooled <- sqrt(var0 * shrink[j] + 1 / sum(wf) +
                          tau2[b] * sum(wf^2) / sum(wf)^2)
      y_new <- y_new - sum(wf * y_new) / sum(wf) + y0 * shrink[j] +
        stats::rnorm(1, 0, priors$discordant[[2]] * sd_pooled)
    }
    upd <- dl(c(yi, y_new), c(vi, v_new))
    ev <- if (custom) event(upd[1], upd[2]) else sig(upd) != sig0
    if (is.null(changed)) changed <- matrix(FALSE, reps, length(ev))
    changed[b, ] <- ev
  }
  colMeans(changed)
}

