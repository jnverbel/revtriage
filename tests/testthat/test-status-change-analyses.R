# p_status_change() under the analyses RevMan offers since 2024: restricted
# maximum likelihood, the Hartung-Knapp-Sidik-Jonkman interval and Cochrane's
# decision tree between that interval and the Wald-type one.

analyses <- expand.grid(estimator = c("DL", "REML"), interval = c("wald", "hksj", "cochrane"),
                        stringsAsFactors = FALSE)

test_that("the default analysis is DerSimonian-Laird with a Wald-type interval", {
  d <- example_meta()
  expect_identical(
    p_status_change(d$yi, d$sei, d$ni, c(400, 150)),
    p_status_change(d$yi, d$sei, d$ni, c(400, 150), estimator = "DL", interval = "wald")
  )
  expect_error(p_status_change(d$yi, d$sei, d$ni, 100, estimator = "ML"), "arg")
  expect_error(p_status_change(d$yi, d$sei, d$ni, 100, interval = "t"), "arg")
})

test_that("the restricted maximum likelihood estimate is the global maximiser", {
  withr::local_seed(20261130)
  restricted <- function(tau2, y, v) {
    w <- 1 / (v + tau2); mu <- sum(w * y) / sum(w)
    -(sum(log(v + tau2)) + log(sum(w)) + sum(w * (y - mu)^2)) / 2
  }
  brute <- function(y, v) {
    grid <- c(0, exp(seq(log(1e-9), log(1e4), length.out = 3000)) * mean(v))
    ll <- vapply(grid, restricted, 0, y = y, v = v)
    j <- which.max(ll)
    if (j == 1L) return(0)
    stats::optimize(restricted, grid[c(j - 1L, min(j + 1L, length(grid)))], y = y, v = v,
                    maximum = TRUE, tol = 1e-13)$maximum
  }
  for (i in 1:60) {
    d <- random_meta()
    v <- d$sei^2
    got <- reml_tau2(d$yi, v)
    expect_gte(got, 0)
    best <- brute(d$yi, v)
    expect_lte(restricted(best, d$yi, v) - restricted(got, d$yi, v), 1e-9)
    expect_lt(abs(got - best), 1e-5 * max(best, mean(v)))
  }
  # Two local maxima: one study far from six that agree closely. Fisher
  # scoring from zero stays at zero; the maximum is far above it.
  y <- c(-0.05, -0.02, 0.02, 4.49, 0, 0.06, 0)
  v <- c(0.131, 0.277, 0.088, 0.674, 0.244, 0.179, 0.06)^2
  expect_gt(reml_tau2(y, v), 1)
  expect_lte(restricted(brute(y, v), y, v) - restricted(reml_tau2(y, v), y, v), 1e-9)
  # Two local maxima again, but the likelihood is highest at zero: the
  # estimate is zero although the score has a root near 0.6.
  y <- c(0.02, 0.04, 0, -0.02, 0.07, 0.07, 2.69)
  v <- c(0.1, 0.07, 0.07, 0.09, 0.05, 0.06, 0.48)^2
  expect_gt(restricted(0, y, v), restricted(0.6, y, v))
  expect_gt(restricted(0.6, y, v), restricted(0.3, y, v))
  expect_identical(reml_tau2(y, v), 0)
  # Identical effects: the estimate is exactly zero, not a small number.
  expect_identical(reml_tau2(rep(0.3, 5), c(0.1, 0.2, 0.05, 0.3, 0.15)), 0)
})

test_that("the baseline analysis follows the estimator and the interval", {
  yi <- c(-0.9, 0.3, -0.5, 0.4); sei <- c(0.2, 0.2, 0.25, 0.15); ni <- c(100, 100, 80, 150)
  k <- length(yi)
  for (est in c("DL", "REML")) {
    wald <- p_status_change(yi, sei, ni, 100, estimator = est)$baseline
    tau2 <- if (est == "REML") reml_tau2(yi, sei^2) else wald$tau2
    expect_gt(tau2, 0)
    expect_equal(wald$tau2, tau2)
    w <- 1 / (sei^2 + tau2); mu <- sum(w * yi) / sum(w)
    expect_equal(wald$estimate, mu)
    expect_equal(wald$se, sqrt(1 / sum(w)))
    expect_identical(wald$interval, "wald")

    hksj <- p_status_change(yi, sei, ni, 100, estimator = est, interval = "hksj")$baseline
    se_hksj <- sqrt(sum(w * (yi - mu)^2) / ((k - 1) * sum(w)))
    expect_equal(hksj$se, se_hksj)
    expect_identical(hksj$interval, "hksj")
    expect_identical(hksj$excludes_threshold, abs(mu) > stats::qt(0.975, k - 1) * se_hksj)

    # Heterogeneity above zero and more than two studies: the tree picks HKSJ.
    expect_identical(p_status_change(yi, sei, ni, 100, estimator = est, interval = "cochrane")$baseline, hksj)
  }
  # No heterogeneity, or two studies: the tree keeps the Wald-type interval.
  d <- example_meta()
  flat <- p_status_change(d$yi, d$sei, d$ni, 100, estimator = "REML", interval = "cochrane")$baseline
  expect_identical(flat$tau2, 0)
  expect_identical(flat$interval, "wald")
  two <- p_status_change(yi[1:2], sei[1:2], ni[1:2], 100, estimator = "REML", interval = "cochrane")$baseline
  expect_gt(two$tau2, 0)
  expect_identical(two$interval, "wald")
  # The significance level reaches the t quantile with k - 1 degrees of
  # freedom: just below and just above the two-sided p-value of the HKSJ test
  # the status differs (with k degrees of freedom the p-value is 1.3% lower).
  ref <- p_status_change(yi, sei, ni, 100, interval = "hksj")$baseline
  p_value <- 2 * stats::pt(-abs(ref$estimate / ref$se), k - 1)
  expect_gt(p_value, 0.05)
  expect_false(ref$excludes_threshold)
  expect_true(p_status_change(yi, sei, ni, 100, alpha = p_value * 1.004,
                              interval = "hksj")$baseline$excludes_threshold)
  expect_false(p_status_change(yi, sei, ni, 100, alpha = p_value * 0.996,
                               interval = "hksj")$baseline$excludes_threshold)
})

test_that("every analysis is symmetric, scale-free and order-free", {
  withr::local_seed(20261130)
  for (i in 1:36) {
    d <- random_meta()
    a <- analyses[(i - 1) %% nrow(analyses) + 1, ]
    thr <- if (i %% 2 == 0) 0 else stats::rnorm(1, 0, 0.1)
    p <- function(yi, sei, ni, n_new, thr) {
      p_status_change(yi, sei, ni, n_new, d$outcome, decision_threshold = thr,
                      estimator = a$estimator, interval = a$interval)
    }
    ref <- p(d$yi, d$sei, d$ni, d$n_new, thr)
    expect_gte(ref$p_change, 0)
    expect_lte(ref$p_change, 1)
    mirror <- p(-d$yi, d$sei, d$ni, d$n_new, -thr)
    expect_equal(mirror$p_change, ref$p_change, tolerance = 1e-8)
    expect_identical(mirror$direction, ref$direction)
    # Far from one in both directions: "heterogeneity above zero" is strict,
    # so no absolute tolerance may decide which interval applies.
    for (f in c(7, 1e-3, 1e3)) {
      scaled <- p(f * d$yi, f * d$sei, d$ni, d$n_new, f * thr)
      expect_equal(scaled$p_change, ref$p_change, tolerance = 1e-8)
      expect_identical(scaled$baseline$interval, ref$baseline$interval)
    }
    o <- sample(length(d$yi))
    shuffled <- p(d$yi[o], d$sei[o], d$ni[o], rev(d$n_new), thr)
    expect_equal(shuffled$p_change, ref$p_change, tolerance = 1e-8)
  }
})

test_that("every analysis agrees with an independent simulation: one new study", {
  # One new study: the calculation is exact up to grid error, so a long
  # simulation pins down the update (the re-estimated heterogeneity, the
  # variance factor and degrees of freedom of the HKSJ interval, the switch
  # of the decision tree).
  withr::local_seed(20261130)
  yi <- c(-0.60, 0.05, -0.45, -0.10, -0.55, 0.10)
  sei <- c(0.16, 0.14, 0.22, 0.12, 0.25, 0.18)
  ni <- c(160, 210, 85, 280, 65, 125)
  pr <- status_change_priors("binary")
  for (j in seq_len(nrow(analyses))[-1]) {
    a <- analyses[j, ]
    exact <- p_status_change(yi, sei, ni, 900, estimator = a$estimator, interval = a$interval)$p_change
    sim <- simulate_status_change(yi, sei, ni, 900, pr, reps = 30000,
                                  estimator = a$estimator, interval = a$interval)
    expect_gt(exact, 0.05)
    expect_lt(abs(exact - sim), 0.012)
  }
})

test_that("every analysis agrees with an independent simulation: several new studies", {
  withr::local_seed(20261130)
  # New studies of equal size: the sums over them are determined by their
  # pooled estimate and internal Q, so the calculation is exact up to grid
  # error and to the gamma approximation of that Q.
  yi <- c(-0.60, 0.05, -0.45, -0.10, -0.55, 0.10)
  sei <- c(0.16, 0.14, 0.22, 0.12, 0.25, 0.18)
  ni <- c(160, 210, 85, 280, 65, 125)
  pr <- status_change_priors("binary")
  for (a in list(c("DL", "hksj"), c("REML", "hksj"), c("REML", "cochrane"), c("REML", "wald"))) {
    exact <- p_status_change(yi, sei, ni, rep(300, 4), estimator = a[1], interval = a[2])$p_change
    sim <- simulate_status_change(yi, sei, ni, rep(300, 4), pr, reps = 30000,
                                  estimator = a[1], interval = a[2])
    expect_lt(abs(exact - sim), 0.015)
  }
  # New studies of unequal size (largest four times the smallest): the sums
  # are approximate. With far more unequal sizes the error grows to a few
  # points under restricted maximum likelihood; see analysis/32.
  d <- example_meta()
  for (a in list(c("DL", "hksj"), c("REML", "cochrane"))) {
    exact <- p_status_change(d$yi, d$sei, d$ni, c(150, 600, 300), "other",
                             estimator = a[1], interval = a[2])$p_change
    sim <- simulate_status_change(d$yi, d$sei, d$ni, c(150, 600, 300), status_change_priors("other"),
                                  reps = 12000, estimator = a[1], interval = a[2])
    expect_lt(abs(exact - sim), 0.03)
  }
})

test_that("the expected deviations of the new studies match their definition", {
  withr::local_seed(20261130)
  v <- c(0.02, 0.30, 0.004, 0.09); tau2 <- 0.05
  dev <- expected_new_deviation(v, tau2)
  w <- 1 / v
  # Weighted by the fixed-effect weights they give the expectation of Q.
  expect_equal(sum(w * dev), (length(v) - 1) + (sum(w) - sum(w^2) / sum(w)) * tau2)
  # And each is the variance of that study around the pooled estimate.
  y <- matrix(stats::rnorm(4e5 * 4), ncol = 4) * rep(sqrt(v + tau2), each = 4e5)
  d <- y - as.vector(y %*% w) / sum(w)
  expect_equal(colMeans(d^2), dev, tolerance = 0.01)
  # Studies of equal variance deviate equally.
  expect_equal(expected_new_deviation(rep(0.1, 3), 0.2), rep(0.3 * 2 / 3, 3))
})

test_that("the decision tree switches interval with the re-estimated heterogeneity", {
  # A baseline without heterogeneity: the tree starts from the Wald-type
  # interval, and the update moves to HKSJ whenever the new study makes the
  # estimated between-study variance positive. The three rules then give
  # clearly different probabilities, and the simulation tells them apart.
  withr::local_seed(20261130)
  d <- example_meta()
  pr <- status_change_priors("binary")
  for (cs in list(list(est = "DL", n_new = 60), list(est = "REML", n_new = 400))) {
    p <- vapply(c("wald", "hksj", "cochrane"), function(it) {
      p_status_change(d$yi, d$sei, d$ni, cs$n_new, estimator = cs$est, interval = it)$p_change
    }, 0)
    expect_gt(min(abs(diff(sort(p)))), 0.02)
    sim <- simulate_status_change(d$yi, d$sei, d$ni, cs$n_new, pr, reps = 30000,
                                  estimator = cs$est, interval = "cochrane")
    expect_lt(abs(p[["cochrane"]] - sim), 0.012)
  }
})

test_that("a baseline of two studies moves from the Wald-type interval to HKSJ", {
  # With two studies the tree keeps the Wald-type interval; the update has
  # three, so HKSJ applies whenever its heterogeneity is above zero, with two
  # degrees of freedom. Most significant baselines then lose their status.
  withr::local_seed(20261130)
  yi <- c(0.3, 0.1); sei <- c(0.1, 0.12); ni <- c(100, 90)
  pr <- status_change_priors("binary")
  tree <- p_status_change(yi, sei, ni, 200, estimator = "REML", interval = "cochrane")
  expect_identical(tree$baseline$interval, "wald")
  expect_true(tree$baseline$excludes_threshold)
  wald <- p_status_change(yi, sei, ni, 200, estimator = "REML")
  expect_gt(tree$p_change, wald$p_change + 0.2)
  sim <- simulate_status_change(yi, sei, ni, 200, pr, reps = 30000,
                                estimator = "REML", interval = "cochrane")
  expect_lt(abs(tree$p_change - sim), 0.012)
})

test_that("events other than the status keep the classic analysis", {
  d <- example_meta()
  s <- status_change_setup(d$yi, d$sei, d$ni, 100, 0, 0.05, status_change_priors("binary"))
  expect_error(
    status_change_integral(
      yi = s$yi, vi = s$vi, ni = s$ni, n_new = s$n_new, q = s$q, c0 = s$c0, w = s$w,
      w_sum = s$w_sum, y_fixed = s$y_fixed, excludes = FALSE, threshold = 0, z_crit = s$z_crit,
      priors = s$priors, event = function(est, se) cbind(est > 0), estimator = "REML"
    ),
    "Wald-type"
  )
})

test_that("the significance level and the threshold reach the updated analysis", {
  withr::local_seed(20261130)
  yi <- c(-0.60, 0.05, -0.45, -0.10, -0.55, 0.10)
  sei <- c(0.16, 0.14, 0.22, 0.12, 0.25, 0.18)
  ni <- c(160, 210, 85, 280, 65, 125)
  pr <- status_change_priors("binary")
  for (a in list(c("DL", "hksj"), c("REML", "hksj"), c("REML", "cochrane"))) {
    p <- function(alpha, thr = 0, n_new = 900) {
      p_status_change(yi, sei, ni, n_new, alpha = alpha, decision_threshold = thr,
                      estimator = a[1], interval = a[2])
    }
    # Not significant at either level: a laxer level can only add updates
    # that become significant, and here it adds many.
    strict <- p(0.05); lax <- p(0.1)
    expect_identical(strict$direction, "gain_exclusion")
    expect_identical(lax$direction, "gain_exclusion")
    expect_gt(lax$p_change, strict$p_change + 0.05)
    # A threshold far from the data is excluded now and after any update,
    # although the estimate is not significantly different from zero.
    far <- p(0.05, thr = 5, n_new = c(300, 900))
    expect_identical(far$direction, "lose_exclusion")
    expect_lt(far$p_change, 1e-6)
  }
  # And both agree with the simulation at another level and threshold.
  for (a in list(c("DL", "hksj"), c("REML", "cochrane"))) {
    exact <- p_status_change(yi, sei, ni, 900, alpha = 0.2, decision_threshold = -0.1,
                             estimator = a[1], interval = a[2])$p_change
    sim <- simulate_status_change(yi, sei, ni, 900, pr, reps = 30000, threshold = -0.1,
                                  estimator = a[1], interval = a[2], alpha = 0.2)
    expect_gt(exact, 0.05)
    expect_lt(exact, 0.95)
    expect_lt(abs(exact - sim), 0.012)
  }
})

test_that("the sums over the new studies use the true between-study variance", {
  # The ratio of expectations that stands in for the sums over the new studies
  # is evaluated at each true between-study variance of the grid, never at
  # zero and never at the re-estimated one.
  d <- example_meta()
  seen <- numeric(0)
  original <- expected_new_deviation
  local_mocked_bindings(expected_new_deviation = function(v_new, tau2) {
    seen <<- c(seen, tau2)
    original(v_new, tau2)
  })
  p_status_change(d$yi, d$sei, d$ni, c(150, 600, 300), estimator = "REML", interval = "cochrane")
  w <- 1 / d$sei^2
  rho <- (seq_len(STATUS_GRID$n_rho) - 0.5) / STATUS_GRID$n_rho * 0.999
  grid <- (length(w) - 1) / (sum(w) - sum(w^2) / sum(w)) * rho / (1 - rho)
  expect_equal(sort(unique(seen)), grid)
})
