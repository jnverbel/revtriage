test_that("baseline_review and baseline_from_sof enforce contracts", {
  rev <- baseline_from_sof(
    est = 0.75, ci_lo = 0.60, ci_hi = 0.94,
    k_prev = 6L, n_prev = 1800, measure = "RR",
    certainty = "moderate", search_year = 2021, review_id = "CD0001"
  )
  expect_s3_class(rev, "baseline_review")
  expect_true(rev$excludes_threshold)
  expect_equal(rev$yi, log(0.75), tolerance = 1e-12)

  # Malformed interval not containing point estimate (the 14-abstract Cochrane defect)
  expect_error(
    baseline_from_sof(est = 1.07, ci_lo = 1.18, ci_hi = 1.98,
                      k_prev = 3L, n_prev = 400, measure = "RR"),
    "contain its point estimate"
  )

  # Single-group summaries are refused
  expect_error(
    baseline_review(yi = -0.5, se = 0.1, k_prev = 4L, n_prev = 200,
                    measure = "PLO"),
    "single-group summaries are not applicable"
  )

  # Impossible participant count
  expect_error(
    baseline_review(yi = 0, se = 0.1, k_prev = 5L, n_prev = 3, measure = "MD"),
    "cannot be smaller than `k_prev`"
  )
})

test_that("candidate_evidence is non-destructive and distinguishes NA from FALSE", {
  df <- data.frame(
    record_id = c("NCT01", "PMID02"),
    year = c(2023, 2024),
    n_participants = c(300, 500),
    status = c("completed_unreported", "published")
  )
  ce <- candidate_evidence(df, new_harm = FALSE, pivotal_discordant = NA)
  expect_s3_class(ce, "candidate_evidence")
  expect_equal(ce$k_published, 1L)
  expect_equal(ce$k_unreported, 1L)
  expect_false(ce$qualitative$new_harm)
  expect_true(is.na(ce$qualitative$pivotal_discordant))

  # Duplicate record_id is refused rather than silently deduplicated
  dup <- rbind(df, df[1L, ])
  expect_error(candidate_evidence(dup), "duplicate record")

  # Candidate predating baseline_search_year is refused
  expect_error(
    candidate_evidence(df, baseline_search_year = 2024),
    "earlier than `baseline_search_year`"
  )
})

test_that("p_cross_threshold satisfies bidirectional coverage and reflection symmetry", {
  # Property 1: 100% coverage across both significant and non-significant priors,
  # and exact invariance under sign reflection (yi -> -yi, threshold -> -threshold).
  grid <- expand.grid(
    yi = c(-0.60, -0.15, 0.0, 0.15, 0.60),
    se = c(0.08, 0.20),
    tau2 = c(0, 0.04),
    thresh = c(-0.10, 0.0, 0.10),
    atten = c(0, 0.5, 1.0)
  )
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]
    b_pos <- baseline_review(yi = g$yi, se = g$se, k_prev = 6L, n_prev = 1500,
                             measure = "MD", tau2 = g$tau2,
                             decision_threshold = g$thresh)
    b_neg <- baseline_review(yi = -g$yi, se = g$se, k_prev = 6L, n_prev = 1500,
                             measure = "MD", tau2 = g$tau2,
                             decision_threshold = -g$thresh)
    r_pos <- p_cross_threshold(b_pos, n_new = c(400, 700), attenuation = g$atten)
    r_neg <- p_cross_threshold(b_neg, n_new = c(400, 700), attenuation = g$atten)

    expect_true(is.finite(r_pos$p_cross) && r_pos$p_cross >= 0 && r_pos$p_cross <= 1)
    expect_equal(r_pos$p_cross, r_neg$p_cross, tolerance = 1e-13)
    expect_equal(r_pos$direction, r_neg$direction)
  }

  # Property 2: Under random-effects heterogeneity (tau2 > 0), splitting N_new
  # across multiple independent trials yields strictly more precision than a
  # single mega-trial of the same total N_new (Higgins et al., 2009).
  het_rev <- baseline_review(yi = -0.30, se = 0.12, k_prev = 5L, n_prev = 1000,
                             measure = "RR", tau2 = 0.08)
  one_trial  <- p_cross_threshold(het_rev, n_new = 2000)
  five_trials <- p_cross_threshold(het_rev, n_new = rep(400, 5L))
  expect_gt(five_trials$effective_weight_share, one_trial$effective_weight_share)
  expect_lt(five_trials$se_updated, one_trial$se_updated)

  # Property 3: Empty candidate set yields exactly zero crossing probability.
  empty_res <- p_cross_threshold(het_rev, numeric(0))
  expect_identical(empty_res$p_cross, 0)
})

test_that("triage_review integrates qualitative, sceptical, and unreported signals", {
  sig_rev <- baseline_from_sof(0.76, 0.61, 0.95, k_prev = 5L, n_prev = 1200,
                               measure = "RR", search_year = 2020)

  # Qualitative trigger forces immediate_update even with zero new trials
  ce_harm <- candidate_evidence(
    data.frame(record_id = character(0), year = numeric(0), n_participants = numeric(0)),
    new_harm = TRUE, pivotal_discordant = FALSE,
    comparator_obsolete = FALSE, scope_shift = FALSE
  )
  t_harm <- triage_review(sig_rev, ce_harm)
  expect_identical(t_harm$priority, "immediate_update")
  expect_true(t_harm$update_flagged)
  expect_false(t_harm$qualitative_incomplete)

  # Unreported completed registry trial triggers at least 'watch' and flags NA
  ce_unrep <- candidate_evidence(
    data.frame(record_id = "NCT999", year = 2023, n_participants = 600,
               status = "completed_unreported")
  )
  t_unrep <- triage_review(sig_rev, ce_unrep)
  expect_identical(t_unrep$priority, "watch")
  expect_true(t_unrep$qualitative_incomplete)
  expect_gt(t_unrep$p_cross_with_unreported, t_unrep$p_cross_sceptical)
})

test_that("temporal_split_benchmark blocks leakage and preserves .Random.seed", {
  r1 <- baseline_from_sof(0.78, 0.62, 0.98, k_prev = 4L, n_prev = 800,
                          measure = "RR", review_id = "R1", search_year = 2020)
  r2 <- baseline_from_sof(0.96, 0.80, 1.15, k_prev = 6L, n_prev = 1600,
                          measure = "RR", review_id = "R2", search_year = 2020)
  t1 <- triage_review(r1, candidate_evidence(
    data.frame(record_id = "T1", year = 2022, n_participants = 600)
  ))
  t2 <- triage_review(r2, candidate_evidence(
    data.frame(record_id = character(0), year = numeric(0), n_participants = numeric(0))
  ))

  # Temporal leakage (update_year <= calibration_cutoff) is refused
  expect_error(
    temporal_split_benchmark(
      triages = list(t1, t2),
      outcome = c(TRUE, FALSE),
      update_year = c(2024, 2025),
      calibration_cutoff = 2024
    ),
    "Temporal leakage detected"
  )

  # Valid post-cutoff evaluation preserves caller's .Random.seed
  set.seed(12345L)
  seed_before <- .Random.seed
  bm <- temporal_split_benchmark(
    triages = list(t1, t2),
    outcome = c(TRUE, FALSE),
    update_year = c(2025, 2026),
    calibration_cutoff = 2024,
    n_boot = 100L,
    seed = 99L
  )
  expect_identical(.Random.seed, seed_before)
  expect_s3_class(bm, "triage_benchmark")
  expect_equal(bm$estimates[["sensitivity"]], 1)
  expect_equal(bm$estimates[["specificity"]], 1)
  expect_equal(bm$estimates[["youden_j"]], 1)
})

test_that("print methods return invisibly without error", {
  rev <- baseline_from_sof(0.80, 0.65, 0.98, k_prev = 5L, n_prev = 1000,
                           measure = "RR", search_year = 2021)
  ce <- candidate_evidence(data.frame(record_id = "A", year = 2023,
                                      n_participants = 500))
  tr <- triage_review(rev, ce)
  bm <- temporal_split_benchmark(list(tr), outcome = TRUE,
                                 update_year = 2025, calibration_cutoff = 2024,
                                 n_boot = 0L)
  out <- capture.output({
    expect_invisible(print(rev))
    expect_invisible(print(ce))
    expect_invisible(print(tr))
    expect_invisible(print(bm))
  })
  expect_gt(length(out), 10L)
})
