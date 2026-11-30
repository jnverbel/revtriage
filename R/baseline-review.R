#' Construct a Baseline Systematic Review Summary
#'
#' Creates a validated pre-extraction summary of an existing meta-analysis on
#' the analysis scale (`yi` and `se`, where ratio measures such as `"RR"`,
#' `"OR"`, `"HR"`, `"IRR"`, and `"ROM"` are on the natural-log scale and
#' difference measures `"MD"`, `"SMD"`, and `"RD"` are on the identity scale).
#' Analysts starting from a published Summary-of-Findings table on the natural
#' scale can use [baseline_from_sof()].
#'
#' @param yi Single finite numeric pooled effect on the analysis scale.
#' @param se Single strictly positive finite standard error of `yi`.
#' @param k_prev Whole number of studies in the baseline meta-analysis (`>= 1`).
#' @param n_prev Total number of participants across the `k_prev` studies
#'   (`>= 2`).
#' @param measure Comparative effect measure: one of `"RR"`, `"OR"`, `"HR"`,
#'   `"IRR"`, `"ROM"`, `"MD"`, `"SMD"`, or `"RD"`. Single-group summaries are
#'   refused.
#' @param tau2 Non-negative finite between-study heterogeneity variance on the
#'   analysis scale. Defaults to `0`.
#' @param decision_threshold Decision boundary on the analysis scale (`0` by
#'   default, corresponding to `1` on the natural scale for ratio measures, or a
#'   clinically minimally important difference).
#' @param alpha Two-sided significance level in `(0, 1)`. Defaults to `0.05`.
#' @param certainty Optional GRADE certainty tier: one of `"ungraded"`,
#'   `"high"`, `"moderate"`, `"low"`, or `"very_low"`.
#' @param search_year Optional numeric year (or decimal year) of the baseline
#'   review's literature search cutoff.
#' @param review_id Optional non-empty character identifier for the review.
#'
#' @return An object of class `"baseline_review"` containing the validated
#'   fields alongside the baseline confidence bounds (`ci_lo`, `ci_hi`) and
#'   whether the baseline confidence interval already excludes
#'   `decision_threshold` (`excludes_threshold`).
#' @export
#'
#' @examples
#' rev <- baseline_review(
#'   yi = log(0.72),
#'   se = 0.12,
#'   k_prev = 8L,
#'   n_prev = 2400,
#'   measure = "RR",
#'   tau2 = 0.02,
#'   certainty = "moderate",
#'   search_year = 2021
#' )
#' rev
baseline_review <- function(yi,
                            se,
                            k_prev,
                            n_prev,
                            measure = "RR",
                            tau2 = 0,
                            decision_threshold = 0,
                            alpha = 0.05,
                            certainty = "ungraded",
                            search_year = NA_real_,
                            review_id = "review") {
  yi <- check_scalar_number(yi, "yi")
  se <- check_scalar_number(se, "se", lower = 0, strict_lower = TRUE)
  k_prev <- check_whole_number(k_prev, "k_prev", min_val = 1L)
  n_prev <- check_scalar_number(n_prev, "n_prev", lower = 2)
  if (n_prev < k_prev) {
    stop("`n_prev` cannot be smaller than `k_prev`.", call. = FALSE)
  }
  if (!is.character(measure) || length(measure) != 1L || is.na(measure) ||
      !(measure %in% SUPPORTED_MEASURES)) {
    stop(sprintf(
      "`measure` must be a supported comparative measure (%s); single-group summaries are not applicable.",
      paste(SUPPORTED_MEASURES, collapse = ", ")
    ), call. = FALSE)
  }
  tau2 <- check_scalar_number(tau2, "tau2", lower = 0)
  decision_threshold <- check_scalar_number(decision_threshold, "decision_threshold")
  alpha <- check_scalar_number(alpha, "alpha", lower = 0, upper = 1,
                               strict_lower = TRUE, strict_upper = TRUE)
  if (!is.character(certainty) || length(certainty) != 1L || is.na(certainty) ||
      !(certainty %in% CERTAINTY_TIERS)) {
    stop(sprintf("`certainty` must be one of: %s.",
                 paste(CERTAINTY_TIERS, collapse = ", ")), call. = FALSE)
  }
  if (!identical(search_year, NA_real_)) {
    if (!is.numeric(search_year) || length(search_year) != 1L ||
        (!is.na(search_year) && !is.finite(search_year))) {
      stop("`search_year` must be NA or a single finite numeric year.",
           call. = FALSE)
    }
    search_year <- as.double(search_year)
  }
  if (!is.character(review_id) || length(review_id) != 1L ||
      is.na(review_id) || !nzchar(trimws(review_id))) {
    stop("`review_id` must be a single non-empty character string.",
         call. = FALSE)
  }

  z_crit <- stats::qnorm(1 - alpha / 2)
  ci_lo <- yi - z_crit * se
  ci_hi <- yi + z_crit * se
  excludes <- (ci_lo > decision_threshold) || (ci_hi < decision_threshold)

  structure(
    list(
      review_id = trimws(review_id),
      measure = measure,
      yi = yi,
      se = se,
      ci_lo = ci_lo,
      ci_hi = ci_hi,
      k_prev = k_prev,
      n_prev = n_prev,
      tau2 = tau2,
      decision_threshold = decision_threshold,
      alpha = alpha,
      excludes_threshold = excludes,
      certainty = certainty,
      search_year = search_year
    ),
    class = "baseline_review"
  )
}

#' Construct a Baseline Review from Natural Summary-of-Findings Figures
#'
#' Converts a published pooled estimate and confidence interval on the natural
#' scale (for example `RR = 0.75, 95% CI 0.60 to 0.94`) into a validated
#' [baseline_review()] object, refusing malformed intervals that do not bracket
#' their point estimate.
#'
#' @param est Point estimate on the natural scale (strictly positive for ratio
#'   measures).
#' @param ci_lo Lower confidence bound on the natural scale.
#' @param ci_hi Upper confidence bound on the natural scale (`ci_hi > ci_lo`).
#' @param k_prev Whole number of studies (`>= 1`).
#' @param n_prev Total participants (`>= 2`).
#' @param measure Comparative effect measure (`"RR"`, `"OR"`, `"HR"`, `"IRR"`,
#'   `"ROM"`, `"MD"`, `"SMD"`, or `"RD"`).
#' @param ci_level Confidence level of `[ci_lo, ci_hi]` in `(0, 1)`. Defaults to
#'   `0.95`.
#' @param tau2 Non-negative heterogeneity variance on the analysis scale.
#' @param decision_natural Decision boundary on the natural scale. Defaults to
#'   `1` for ratio measures and `0` for difference measures.
#' @param ... Additional arguments passed to [baseline_review()] (`alpha`,
#'   `certainty`, `search_year`, `review_id`).
#'
#' @return An object of class `"baseline_review"`.
#' @export
#'
#' @examples
#' sof <- baseline_from_sof(
#'   est = 0.75, ci_lo = 0.60, ci_hi = 0.94,
#'   k_prev = 6L, n_prev = 1850, measure = "RR",
#'   certainty = "moderate", search_year = 2020
#' )
#' sof
baseline_from_sof <- function(est,
                              ci_lo,
                              ci_hi,
                              k_prev,
                              n_prev,
                              measure = "RR",
                              ci_level = 0.95,
                              tau2 = 0,
                              decision_natural = NULL,
                              ...) {
  if (!is.character(measure) || length(measure) != 1L || is.na(measure) ||
      !(measure %in% SUPPORTED_MEASURES)) {
    stop(sprintf("`measure` must be one of: %s.",
                 paste(SUPPORTED_MEASURES, collapse = ", ")), call. = FALSE)
  }
  est <- check_scalar_number(est, "est")
  ci_lo <- check_scalar_number(ci_lo, "ci_lo")
  ci_hi <- check_scalar_number(ci_hi, "ci_hi")
  ci_level <- check_scalar_number(ci_level, "ci_level", lower = 0, upper = 1,
                                  strict_lower = TRUE, strict_upper = TRUE)
  if (ci_lo >= ci_hi) {
    stop("`ci_lo` must be strictly less than `ci_hi`.", call. = FALSE)
  }
  if (est < ci_lo || est > ci_hi) {
    stop("`est` must lie inside `[ci_lo, ci_hi]`; interval does not contain its point estimate.",
         call. = FALSE)
  }

  z_ci <- stats::qnorm(1 - (1 - ci_level) / 2)
  if (is_ratio_measure(measure)) {
    if (ci_lo <= 0) {
      stop("Ratio measures require strictly positive `est`, `ci_lo`, and `ci_hi`.",
           call. = FALSE)
    }
    if (is.null(decision_natural)) decision_natural <- 1
    decision_natural <- check_scalar_number(decision_natural, "decision_natural",
                                            lower = 0, strict_lower = TRUE)
    yi <- log(est)
    se <- (log(ci_hi) - log(ci_lo)) / (2 * z_ci)
    thresh <- log(decision_natural)
  } else {
    if (is.null(decision_natural)) decision_natural <- 0
    decision_natural <- check_scalar_number(decision_natural, "decision_natural")
    yi <- est
    se <- (ci_hi - ci_lo) / (2 * z_ci)
    thresh <- decision_natural
  }

  baseline_review(
    yi = yi,
    se = se,
    k_prev = k_prev,
    n_prev = n_prev,
    measure = measure,
    tau2 = tau2,
    decision_threshold = thresh,
    ...
  )
}

#' Construct a Baseline Review from Study-Level Data
#'
#' Builds a [baseline_review()] from the studies of the existing meta-analysis
#' (the figures printed in a forest plot) and keeps them, so that
#' [triage_review()] can use [p_status_change()] instead of the summary-level
#' [p_cross_threshold()]. The pooled estimate, its standard error and `tau2`
#' are those of a DerSimonian-Laird random-effects analysis with a Wald
#' interval, the analysis [p_status_change()] was evaluated against.
#'
#' The default priors of [p_status_change()] were estimated on log odds ratios
#' (`outcome = "binary"`) and on standardized mean differences
#' (`outcome = "other"`). By default `outcome` is `"binary"` for `"RR"`, `"OR"`
#' and `"RD"` and `"other"` for the remaining measures; measures other than
#' `"OR"` and `"SMD"` are outside the data the method was evaluated on.
#'
#' @inheritParams p_status_change
#' @inheritParams baseline_review
#' @param outcome `"binary"` or `"other"`; selects the default priors of
#'   [p_status_change()]. `NULL` (default) derives it from `measure`.
#'
#' @return An object of class `"baseline_review"` that additionally carries
#'   `studies` (a data frame with `yi`, `sei` and `ni`) and `outcome`.
#' @export
#'
#' @examples
#' base <- baseline_from_studies(
#'   yi = c(-0.42, -0.10, -0.35, 0.05, -0.28),
#'   sei = c(0.21, 0.18, 0.30, 0.25, 0.16),
#'   ni = c(180, 240, 90, 130, 310),
#'   measure = "OR", search_year = 2021
#' )
#' base
baseline_from_studies <- function(yi,
                                  sei,
                                  ni,
                                  measure = "OR",
                                  outcome = NULL,
                                  decision_threshold = 0,
                                  alpha = 0.05,
                                  certainty = "ungraded",
                                  search_year = NA_real_,
                                  review_id = "review") {
  if (!is.character(measure) || length(measure) != 1L || is.na(measure) ||
      !(measure %in% SUPPORTED_MEASURES)) {
    stop(sprintf("`measure` must be one of: %s.",
                 paste(SUPPORTED_MEASURES, collapse = ", ")), call. = FALSE)
  }
  if (is.null(outcome)) {
    outcome <- if (measure %in% BINARY_MEASURES) "binary" else "other"
  } else if (!is.character(outcome) || length(outcome) != 1L || is.na(outcome) ||
             !(outcome %in% c("binary", "other"))) {
    stop("`outcome` must be NULL, \"binary\" or \"other\".", call. = FALSE)
  }
  s <- status_change_setup(yi, sei, ni, numeric(0), decision_threshold, alpha,
                           status_change_priors(outcome))
  base <- baseline_review(
    yi = s$baseline$estimate,
    se = s$baseline$se,
    k_prev = length(s$yi),
    n_prev = sum(s$ni),
    measure = measure,
    tau2 = s$baseline$tau2,
    decision_threshold = decision_threshold,
    alpha = alpha,
    certainty = certainty,
    search_year = search_year,
    review_id = review_id
  )
  base$studies <- data.frame(yi = s$yi, sei = sqrt(s$vi), ni = s$ni)
  base$outcome <- outcome
  base
}

#' @export
print.baseline_review <- function(x, ...) {
  cat("<baseline_review:", x$review_id, ">\n")
  cat("  measure  :", x$measure, " (GRADE certainty:", x$certainty, ")\n")
  cat("  studies  :", x$k_prev, "studies,", format(x$n_prev), "participants\n")
  cat("  estimate :", sprintf("%.3f [%.3f, %.3f] (analysis scale), tau2 = %.4f\n",
                              x$yi, x$ci_lo, x$ci_hi, x$tau2))
  cat("  status   :",
      if (x$excludes_threshold) "excludes decision threshold"
      else "includes decision threshold",
      sprintf("(threshold = %.3f)\n", x$decision_threshold))
  if (!is.null(x$studies)) {
    cat("  studies  : study-level data kept (outcome:", x$outcome, ")\n")
  }
  invisible(x)
}
