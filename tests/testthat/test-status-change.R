test_that("p_status_change returns a probability and the baseline analysis", {
  d <- example_meta()
  res <- p_status_change(d$yi, d$sei, d$ni, n_new = c(400, 150))
  expect_named(res, c("p_change", "direction", "baseline", "k_growth", "n_growth"))
  expect_gt(res$p_change, 0)
  expect_lt(res$p_change, 1)
  expect_equal(res$k_growth, 2 / 5)
  expect_equal(res$n_growth, 550 / 950)

  # DerSimonian-Laird by hand.
  w <- 1 / d$sei^2
  q <- sum(w * (d$yi - sum(w * d$yi) / sum(w))^2)
  tau2 <- max(0, (q - 4) / (sum(w) - sum(w^2) / sum(w)))
  wr <- 1 / (d$sei^2 + tau2)
  expect_equal(res$baseline$q, q)
  expect_equal(res$baseline$tau2, tau2)
  expect_equal(res$baseline$estimate, sum(wr * d$yi) / sum(wr))
  expect_equal(res$baseline$se, sqrt(1 / sum(wr)))
  expect_identical(
    res$baseline$excludes_threshold,
    abs(res$baseline$estimate) > stats::qnorm(0.975) * res$baseline$se
  )
  expect_identical(res$direction,
                   if (res$baseline$excludes_threshold) "lose_exclusion" else "gain_exclusion")

  # Heterogeneous studies: the between-study variance is positive, so its
  # degrees of freedom matter.
  het <- p_status_change(c(-0.9, 0.3, -0.5, 0.4), c(0.2, 0.2, 0.25, 0.15),
                         c(100, 100, 80, 150), n_new = 100)$baseline
  w <- 1 / c(0.2, 0.2, 0.25, 0.15)^2; yh <- c(-0.9, 0.3, -0.5, 0.4)
  qh <- sum(w * (yh - sum(w * yh) / sum(w))^2)
  expect_gt(het$tau2, 0)
  expect_equal(het$tau2, (qh - 3) / (sum(w) - sum(w^2) / sum(w)))
  expect_equal(het$i2, (qh - 3) / qh)

  none <- p_status_change(d$yi, d$sei, d$ni, n_new = numeric(0))
  expect_identical(none$p_change, 0)
  expect_identical(none$baseline, res$baseline)
})

test_that("p_status_change refuses malformed input", {
  d <- example_meta()
  expect_error(p_status_change(d$yi[1], d$sei[1], d$ni[1], 100), "at least two studies")
  expect_error(p_status_change(d$yi, d$sei[-1], d$ni, 100), "same length")
  expect_error(p_status_change(d$yi, c(0, d$sei[-1]), d$ni, 100), "strictly greater than 0")
  expect_error(p_status_change(d$yi, d$sei, d$ni, c(100, 1)), "`n_new` must be at least 2")
  expect_error(p_status_change(c(NA, d$yi[-1]), d$sei, d$ni, 100), "finite values")
  expect_error(p_status_change(d$yi, d$sei, d$ni, 100, alpha = 1), "alpha")
  expect_error(p_status_change(d$yi, d$sei, d$ni, 100, outcome = "ordinal"), "arg")
  bad <- status_change_priors("binary")
  bad$snr_mix$p <- c(0.5, 0.2, 0.2)
  expect_error(p_status_change(d$yi, d$sei, d$ni, 100, priors = bad), "status_change_priors")
})

test_that("p_status_change is symmetric, scale-free and order-free", {
  withr::local_seed(20261129)
  for (i in 1:40) {
    d <- random_meta()
    thr <- if (i %% 2 == 0) 0 else stats::rnorm(1, 0, 0.1)
    ref <- p_status_change(d$yi, d$sei, d$ni, d$n_new, d$outcome, decision_threshold = thr)
    expect_gte(ref$p_change, 0)
    expect_lte(ref$p_change, 1)

    # Mirror image: every effect and the threshold change sign.
    mirror <- p_status_change(-d$yi, d$sei, d$ni, d$n_new, d$outcome,
                              decision_threshold = -thr)
    expect_equal(mirror$p_change, ref$p_change, tolerance = 1e-9)
    expect_identical(mirror$direction, ref$direction)

    # Units of the effect scale do not matter.
    scaled <- p_status_change(7 * d$yi, 7 * d$sei, d$ni, d$n_new, d$outcome,
                              decision_threshold = 7 * thr)
    expect_equal(scaled$p_change, ref$p_change, tolerance = 1e-9)

    # Neither does the order of the studies, existing or new.
    o <- sample(length(d$yi))
    shuffled <- p_status_change(d$yi[o], d$sei[o], d$ni[o], rev(d$n_new), d$outcome,
                                decision_threshold = thr)
    expect_equal(shuffled$p_change, ref$p_change, tolerance = 1e-9)
  }
})

test_that("p_status_change agrees with an independent simulation of its model", {
  withr::local_seed(20261129)
  cases <- list(
    c(example_meta(), list(n_new = 400, outcome = "binary")),            # one new study
    c(example_meta(), list(n_new = c(400, 150, 90), outcome = "other")), # several
    list(yi = c(0.31, 0.48, 0.22, 0.40), sei = c(0.12, 0.15, 0.10, 0.20),
         ni = c(300, 200, 420, 110), n_new = c(250, 250), outcome = "binary")  # significant
  )
  for (cs in cases) {
    pr <- status_change_priors(cs$outcome)
    exact <- p_status_change(cs$yi, cs$sei, cs$ni, cs$n_new, cs$outcome)$p_change
    sim <- simulate_status_change(cs$yi, cs$sei, cs$ni, cs$n_new, pr, reps = 6000)
    # Monte Carlo error is about 0.006; the integral is approximate for
    # several new studies.
    expect_lt(abs(exact - sim), 0.03)
  }
})

test_that("the re-estimated heterogeneity and the threshold enter the update", {
  # One new study: the integral is exact up to grid error, so a long
  # simulation pins down the update itself (degrees of freedom and the
  # between-groups term of the updated Q, and the threshold in the test).
  withr::local_seed(20261129)
  yi <- c(-0.60, 0.05, -0.45, -0.10, -0.55, 0.10)
  sei <- c(0.16, 0.14, 0.22, 0.12, 0.25, 0.18)
  ni <- c(160, 210, 85, 280, 65, 125)
  for (thr in c(0, 0.05)) {
    pr <- status_change_priors("binary")
    exact <- p_status_change(yi, sei, ni, 900, decision_threshold = thr)$p_change
    sim <- simulate_status_change(yi, sei, ni, 900, pr, reps = 30000, threshold = thr)
    expect_gt(exact, 0.05)
    expect_lt(abs(exact - sim), 0.012)
  }
})

test_that("shrunk posterior variance and uncertain new-study variance enter", {
  withr::local_seed(20261129)
  # Strong shrinkage: the posterior variance of the true effect is half the
  # sampling variance, which shows in how often a null result turns significant.
  yi <- c(-0.30, -0.12, -0.36, -0.20, -0.28)
  sei <- c(0.15, 0.13, 0.20, 0.12, 0.18)
  ni <- c(180, 240, 100, 280, 125)
  pr <- status_change_priors("binary")
  pr$snr_mix <- list(p = 1, s2 = 1)
  pr$discordant <- c(0, 1)
  exact <- p_status_change(yi, sei, ni, 2500, priors = pr)$p_change
  sim <- simulate_status_change(yi, sei, ni, 2500, pr, reps = 30000)
  expect_lt(abs(exact - sim), 0.012)

  # Existing studies with very different variance per participant: the
  # precision of a new study of known size is itself uncertain.
  ni_spread <- c(40, 900, 60, 1200, 50)
  exact <- p_status_change(yi, sei, ni_spread, 400)$p_change
  sim <- simulate_status_change(yi, sei, ni_spread, 400,
                                status_change_priors("binary"), reps = 30000)
  expect_lt(abs(exact - sim), 0.012)
})

test_that("more shrinkage and more discordance move the probability as expected", {
  # A clearly significant baseline loses its status more often when future
  # effects are expected to shrink towards the null.
  yi <- c(0.31, 0.48, 0.22, 0.40); sei <- c(0.12, 0.15, 0.10, 0.20)
  ni <- c(300, 200, 420, 110)
  weak <- status_change_priors("binary")
  strong <- weak
  strong$snr_mix <- list(p = 1, s2 = 0.2)
  none <- weak
  none$snr_mix <- list(p = 1, s2 = 1e6)
  p <- function(pr) p_status_change(yi, sei, ni, c(600, 600), priors = pr)$p_change
  expect_gt(p(strong), p(weak))
  expect_gt(p(weak), p(none))

  # Discordant new evidence threatens a strongly significant result: one
  # outlying study inflates the re-estimated heterogeneity and widens the
  # interval. (It cannot create significance, for the same reason.)
  calm <- status_change_priors("other")
  calm$discordant <- c(0, 1)
  wild <- calm
  wild$discordant <- c(0.3, 6)
  y0 <- c(0.52, 0.47, 0.50, 0.55, 0.49); s0 <- rep(0.10, 5); n0 <- rep(200, 5)
  lose_calm <- p_status_change(y0, s0, n0, 300, "other", priors = calm)$p_change
  lose_wild <- p_status_change(y0, s0, n0, 300, "other", priors = wild)$p_change
  expect_gt(lose_wild, lose_calm + 0.01)
  null0 <- c(0.02, -0.03, 0.01, 0.00, 0.02); s1 <- rep(0.15, 5)
  expect_lt(p_status_change(null0, s1, n0, 300, "other", priors = wild)$p_change, 1e-6)
})
