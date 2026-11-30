test_that("p_update_changes returns the status probability and coherent events", {
  withr::local_seed(20261130)
  for (i in 1:40) {
    d <- random_meta()
    res <- p_update_changes(d$yi, d$sei, d$ni, d$n_new, d$outcome)
    p <- res$probabilities
    ref <- p_status_change(d$yi, d$sei, d$ni, d$n_new, d$outcome)
    expect_named(p, c("status", "shift", "outside_interval", "reversal", "any_signal"))
    expect_true(all(p >= 0 & p <= 1))
    expect_equal(p[["status"]], ref$p_change, tolerance = 1e-12)
    expect_identical(res$baseline, ref$baseline)
    expect_identical(res$k_growth, ref$k_growth)
    expect_identical(res$n_growth, ref$n_growth)

    # "Any signal" is the union of status and shift.
    expect_gte(p[["any_signal"]], max(p[["status"]], p[["shift"]]) - 1e-12)
    expect_lte(p[["any_signal"]], p[["status"]] + p[["shift"]] + 1e-12)
    # A change of sign moves the estimate by more than its own size.
    expect_lte(p[["reversal"]], p[["shift"]] + 1e-12)
    full <- p_update_changes(d$yi, d$sei, d$ni, d$n_new, d$outcome, shift = 1)$probabilities
    expect_gte(full[["shift"]], full[["reversal"]] - 1e-12)

    # A stricter definition of shift is less likely; the rest does not move.
    small <- p_update_changes(d$yi, d$sei, d$ni, d$n_new, d$outcome, shift = 0.2)$probabilities
    expect_gte(small[["shift"]], p[["shift"]] - 1e-12)
    expect_equal(small[c("status", "outside_interval", "reversal")],
                 p[c("status", "outside_interval", "reversal")])

    # Mirror image, units of the scale and order of the studies do not matter.
    expect_equal(p_update_changes(-d$yi, d$sei, d$ni, d$n_new, d$outcome)$probabilities,
                 p, tolerance = 1e-9)
    expect_equal(p_update_changes(7 * d$yi, 7 * d$sei, d$ni, d$n_new, d$outcome)$probabilities,
                 p, tolerance = 1e-9)
    o <- sample(length(d$yi))
    expect_equal(p_update_changes(d$yi[o], d$sei[o], d$ni[o], rev(d$n_new), d$outcome)$probabilities,
                 p, tolerance = 1e-9)
  }
})

test_that("p_update_changes handles no new study and malformed input", {
  d <- example_meta()
  none <- p_update_changes(d$yi, d$sei, d$ni, numeric(0))
  expect_identical(unname(none$probabilities), numeric(5))
  expect_error(p_update_changes(d$yi, d$sei, d$ni, 100, shift = 0), "shift")
  expect_error(p_update_changes(d$yi, d$sei, d$ni, 100, shift = c(0.2, 0.5)), "shift")
  expect_error(p_update_changes(d$yi[1], d$sei[1], d$ni[1], 100), "at least two studies")
  expect_error(p_update_changes(d$yi, d$sei, d$ni, 1), "`n_new` must be at least 2")
})

test_that("p_update_changes agrees with an independent simulation of its model", {
  withr::local_seed(20261130)
  z <- stats::qnorm(0.975)
  # One large new study: the integral is exact up to grid error.
  cases <- list(
    list(yi = c(0.10, 0.02, 0.16, -0.05), sei = c(0.24, 0.30, 0.20, 0.40),
         ni = c(75, 50, 105, 28), n_new = 2500, outcome = "other", shift = 0.5),
    list(yi = c(0.10, 0.02, 0.16, -0.05), sei = c(0.12, 0.15, 0.10, 0.20),
         ni = c(300, 200, 420, 110), n_new = 600, outcome = "other", shift = 0.3)
  )
  for (cs in cases) {
    res <- p_update_changes(cs$yi, cs$sei, cs$ni, cs$n_new, cs$outcome, shift = cs$shift)
    est0 <- res$baseline$estimate; se0 <- res$baseline$se
    sig0 <- res$baseline$excludes_threshold
    event <- function(est, se) {
      status <- (abs(est) > z * se) != sig0
      moved <- abs(est - est0) >= cs$shift * abs(est0)
      c(status, moved, est < est0 - z * se0 || est > est0 + z * se0,
        est * est0 < 0, status || moved)
    }
    sim <- simulate_status_change(cs$yi, cs$sei, cs$ni, cs$n_new,
                                  status_change_priors(cs$outcome), reps = 30000,
                                  event = event)
    p <- unname(res$probabilities)
    # Every event must be frequent enough for the comparison to bite.
    expect_true(all(sim[c(1, 2, 4, 5)] > 0.03))
    expect_gt(sim[3], 0.005)
    expect_lt(max(abs(p - sim)), 0.012)
  }
})

test_that("the significance level enters the baseline and the events", {
  d <- example_meta()
  strict <- p_update_changes(d$yi, d$sei, d$ni, 400, alpha = 0.001)
  loose <- p_update_changes(d$yi, d$sei, d$ni, 400, alpha = 0.05)
  z <- abs(strict$baseline$estimate) / strict$baseline$se
  expect_gt(z, stats::qnorm(0.975))
  expect_lt(z, stats::qnorm(0.9995))
  expect_false(strict$baseline$excludes_threshold)
  expect_true(loose$baseline$excludes_threshold)
  expect_true(p_status_change(d$yi, d$sei, d$ni, 400, alpha = 0.001)$direction == "gain_exclusion")
  # A narrower interval is left more often; the shift does not depend on it.
  expect_gt(loose$probabilities[["outside_interval"]],
            strict$probabilities[["outside_interval"]])
  expect_equal(loose$probabilities[["shift"]], strict$probabilities[["shift"]])
})
