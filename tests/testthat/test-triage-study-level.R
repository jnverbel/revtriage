quiet_candidates <- function(n, status = rep("published", length(n))) {
  candidate_evidence(
    data.frame(record_id = paste0("T", seq_along(n)), year = rep(2024, length(n)),
               n_participants = n, status = status),
    new_harm = FALSE, pivotal_discordant = FALSE,
    comparator_obsolete = FALSE, scope_shift = FALSE
  )
}

test_that("baseline_from_studies reproduces the DerSimonian-Laird analysis", {
  set.seed(101)
  for (i in 1:30) {
    m <- random_meta()
    thr <- sample(c(0, 0.1, -0.2), 1)
    alpha <- sample(c(0.05, 0.01), 1)
    b <- baseline_from_studies(m$yi, m$sei, m$ni, measure = "OR",
                               decision_threshold = thr, alpha = alpha)
    ref <- p_status_change(m$yi, m$sei, m$ni, m$n_new, "binary",
                           decision_threshold = thr, alpha = alpha)$baseline
    expect_equal(b$yi, ref$estimate)
    expect_equal(b$se, ref$se)
    expect_equal(b$tau2, ref$tau2)
    expect_identical(b$excludes_threshold, ref$excludes_threshold)
    expect_identical(b$k_prev, length(m$yi))
    expect_equal(b$n_prev, sum(m$ni))
    expect_equal(b$studies$yi, m$yi)
    expect_equal(b$studies$sei, m$sei)
    expect_equal(b$studies$ni, m$ni)
  }
})

test_that("baseline_from_studies derives the outcome from the measure", {
  m <- example_meta()
  outcome_of <- function(measure, ...) {
    baseline_from_studies(m$yi, m$sei, m$ni, measure = measure, ...)$outcome
  }
  expect_identical(outcome_of("OR"), "binary")
  expect_identical(outcome_of("RR"), "binary")
  expect_identical(outcome_of("RD"), "binary")
  expect_identical(outcome_of("SMD"), "other")
  expect_identical(outcome_of("HR"), "other")
  expect_identical(outcome_of("OR", outcome = "other"), "other")
  expect_error(outcome_of("OR", outcome = "continuous"), "outcome")
  expect_error(outcome_of("PROPORTION"), "measure")
  expect_error(baseline_from_studies(m$yi[1], m$sei[1], m$ni[1]), "at least two")
  expect_error(baseline_from_studies(m$yi, m$sei[-1], m$ni), "same length")
})

test_that("triage_review uses p_status_change for a study-level baseline", {
  set.seed(202)
  for (i in 1:15) {
    m <- random_meta()
    measure <- if (m$outcome == "binary") "OR" else "SMD"
    thr <- sample(c(0, 0.15), 1)
    alpha <- sample(c(0.05, 0.01), 1)
    b <- baseline_from_studies(m$yi, m$sei, m$ni, measure = measure,
                               decision_threshold = thr, alpha = alpha)
    extra <- round(stats::runif(1, 50, 900))
    cands <- quiet_candidates(c(m$n_new, extra),
                              c(rep("published", length(m$n_new)),
                                "completed_unreported"))
    tr <- triage_review(b, cands)
    ref <- p_status_change(m$yi, m$sei, m$ni, m$n_new, m$outcome,
                           decision_threshold = thr, alpha = alpha)
    ref_all <- p_status_change(m$yi, m$sei, m$ni, c(m$n_new, extra), m$outcome,
                               decision_threshold = thr, alpha = alpha)
    expect_identical(tr$method, "study_level")
    expect_equal(tr$p_change, ref$p_change)
    expect_equal(tr$p_change_with_unreported, ref_all$p_change)
    expect_equal(tr$p_cross_with_unreported, ref_all$p_change)
    expect_identical(tr$direction, ref$direction)
    expect_equal(tr$k_growth, ref$k_growth)
    expect_equal(tr$n_growth, ref$n_growth)
    expect_true(is.na(tr$p_cross_sceptical))
    expect_equal(triage_review(b, cands, include_unreported = FALSE)$p_change_with_unreported,
                 ref$p_change)
  }
})

test_that("priority under the study-level method follows the thresholds", {
  m <- example_meta()
  b <- baseline_from_studies(m$yi, m$sei, m$ni, measure = "OR")
  cands <- quiet_candidates(c(60, 45))
  tr <- triage_review(b, cands, n_growth_priority = 10)
  p <- tr$p_change
  expect_gt(p, 0.001)
  expect_lt(p, 0.999)
  at <- function(p_priority, p_watch) {
    triage_review(b, cands, p_priority = p_priority, p_watch = p_watch,
                  n_growth_priority = 10)$priority
  }
  expect_identical(at(p * 0.9, p * 0.5), "priority_update")
  expect_identical(at(min(0.9995, p * 1.1 + 1e-4), p * 0.9), "watch")
  expect_identical(at(0.9999, min(0.9998, p * 1.1 + 1e-4)), "defer")
  expect_identical(
    triage_review(b, quiet_candidates(c(60, 45)), n_growth_priority = 0.01)$priority,
    "priority_update"
  )
})

test_that("a summary-level baseline keeps the summary formula", {
  rev <- baseline_from_sof(0.78, 0.63, 0.96, k_prev = 5L, n_prev = 1200,
                           measure = "RR")
  cands <- quiet_candidates(c(500, 650))
  tr <- triage_review(rev, cands)
  expect_identical(tr$method, "summary")
  expect_equal(tr$p_cross_consistent, p_cross_threshold(rev, c(500, 650))$p_cross)
  expect_equal(tr$p_change, max(tr$p_cross_consistent, tr$p_cross_sceptical))
  expect_output(print(tr), "summary-level formula")
  m <- example_meta()
  b <- baseline_from_studies(m$yi, m$sei, m$ni)
  out <- capture.output(print(triage_review(b, cands)))
  expect_false(any(grepl("summary-level formula", out)))
  expect_true(any(grepl("p_change", out)))
  expect_output(print(b), "study-level data kept")
})
