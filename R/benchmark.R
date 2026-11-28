#' Temporal-Split Benchmark Without Calibration Leakage
#'
#' Evaluates a vector of [triage_review()] decisions against observed editorial
#' outcomes on a strictly post-cutoff evaluation window. To prevent the
#' post-hoc threshold-tuning leakage documented in retrospective evaluations,
#' `temporal_split_benchmark()` refuses any evaluation record whose timestamp
#' falls at or before `calibration_cutoff`.
#'
#' @param triages A non-empty list of `"review_triage"` objects evaluated on
#'   held-out updates.
#' @param outcome Logical vector of the same length as `triages` (`TRUE` =
#'   substantive conclusion or certainty change occurred upon full update;
#'   `FALSE` = conclusion stood; `NA` refused).
#' @param update_year Numeric vector of publication years for each evaluated
#'   update (same length as `triages`).
#' @param calibration_cutoff Single finite numeric year at which triage
#'   thresholds were frozen. Every element of `update_year` must satisfy
#'   `update_year > calibration_cutoff`.
#' @param n_boot Whole number of review-clustered bootstrap replicates (`>= 0`,
#'   default `1000L`). Set `0L` to skip bootstrap intervals.
#' @param seed Optional integer seed passed to an internal seed-preserving
#'   wrapper that leaves `.Random.seed` untouched on exit.
#'
#' @return An object of class `"triage_benchmark"` reporting `n_updates`,
#'   `n_reviews`, `coverage` (`1.0` whenever all inputs are comparative reviews),
#'   `sensitivity`, `specificity`, `youden_j`, `workload_deferred` (share of
#'   updates not flagged as immediate/priority), and cluster-bootstrap 95%
#'   intervals when at least two distinct `review_id` clusters contribute.
#' @export
#'
#' @examples
#' r1 <- baseline_from_sof(0.80, 0.65, 0.98, k_prev = 5L, n_prev = 1000,
#'                         measure = "RR", review_id = "R1", search_year = 2021)
#' r2 <- baseline_from_sof(0.95, 0.78, 1.15, k_prev = 6L, n_prev = 1500,
#'                         measure = "RR", review_id = "R2", search_year = 2021)
#' c1 <- candidate_evidence(data.frame(record_id = "A", year = 2023,
#'                                     n_participants = 900))
#' c2 <- candidate_evidence(data.frame(record_id = character(0),
#'                                     year = numeric(0),
#'                                     n_participants = numeric(0)))
#' temporal_split_benchmark(
#'   triages = list(triage_review(r1, c1), triage_review(r2, c2)),
#'   outcome = c(TRUE, FALSE),
#'   update_year = c(2025, 2025),
#'   calibration_cutoff = 2024,
#'   n_boot = 200L,
#'   seed = 42L
#' )
temporal_split_benchmark <- function(triages,
                                     outcome,
                                     update_year,
                                     calibration_cutoff,
                                     n_boot = 1000L,
                                     seed = NULL) {
  if (!is.list(triages) || length(triages) == 0L ||
      !all(vapply(triages, inherits, logical(1), "review_triage"))) {
    stop("`triages` must be a non-empty list of `review_triage` objects.",
         call. = FALSE)
  }
  n <- length(triages)
  if (!is.logical(outcome) || length(outcome) != n || anyNA(outcome)) {
    stop("`outcome` must be a logical vector of length `length(triages)` with no NA values.",
         call. = FALSE)
  }
  if (!is.numeric(update_year) || length(update_year) != n ||
      anyNA(update_year) || any(!is.finite(update_year))) {
    stop("`update_year` must be a finite numeric vector matching `length(triages)`.",
         call. = FALSE)
  }
  calibration_cutoff <- check_scalar_number(calibration_cutoff, "calibration_cutoff")
  if (any(update_year <= calibration_cutoff)) {
    stop(sprintf(
      "Temporal leakage detected: %d evaluation record(s) have `update_year <= calibration_cutoff` (%s). Evaluation must strictly post-date calibration.",
      sum(update_year <= calibration_cutoff), format(calibration_cutoff)
    ), call. = FALSE)
  }
  n_boot <- check_whole_number(n_boot, "n_boot", min_val = 0L)
  check_seed(seed)

  flagged <- vapply(triages, function(x) isTRUE(x$update_flagged), logical(1))
  rev_ids <- vapply(triages, function(x) x$review_id, character(1))
  clusters <- unique(rev_ids)

  calc_metrics <- function(f, y) {
    pos <- sum(y)
    neg <- sum(!y)
    sens <- if (pos > 0L) sum(f & y) / pos else NA_real_
    spec <- if (neg > 0L) sum(!f & !y) / neg else NA_real_
    c(
      sensitivity = sens,
      specificity = spec,
      youden_j = sens + spec - 1,
      firing_rate = mean(f),
      workload_deferred = mean(!f)
    )
  }

  pt <- calc_metrics(flagged, outcome)
  ci <- matrix(NA_real_, nrow = 2L, ncol = length(pt),
               dimnames = list(c("lo", "hi"), names(pt)))

  if (n_boot > 0L && length(clusters) >= 2L) {
    idx_by_cluster <- split(seq_len(n), rev_ids)
    draws <- with_preserved_seed(seed, {
      replicate(n_boot, {
        picked <- sample(clusters, size = length(clusters), replace = TRUE)
        rows <- unlist(idx_by_cluster[picked], use.names = FALSE)
        calc_metrics(flagged[rows], outcome[rows])
      })
    })
    for (nm in names(pt)) {
      vals <- draws[nm, ]
      vals <- vals[is.finite(vals)]
      if (length(vals) >= 10L) {
        ci[, nm] <- stats::quantile(vals, probs = c(0.025, 0.975), names = FALSE)
      }
    }
  }

  structure(
    list(
      n_updates = n,
      n_reviews = length(clusters),
      calibration_cutoff = calibration_cutoff,
      coverage = 1.0,
      estimates = pt,
      ci = ci
    ),
    class = "triage_benchmark"
  )
}

#' @export
print.triage_benchmark <- function(x, ...) {
  cat("<triage_benchmark>\n")
  cat(sprintf("  updates   : %d across %d review(s) (cutoff > %s)\n",
              x$n_updates, x$n_reviews, format(x$calibration_cutoff)))
  cat(sprintf("  coverage  : %.1f%%\n", 100 * x$coverage))
  for (nm in names(x$estimates)) {
    est <- x$estimates[[nm]]
    lo <- x$ci["lo", nm]
    hi <- x$ci["hi", nm]
    if (is.finite(lo) && is.finite(hi)) {
      cat(sprintf("  %-18s: %.3f [%.3f, %.3f]\n", nm, est, lo, hi))
    } else {
      cat(sprintf("  %-18s: %.3f\n", nm, est))
    }
  }
  invisible(x)
}
