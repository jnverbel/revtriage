#' Combine Quantitative Pre-Extraction Signals and Qualitative Triggers
#'
#' Evaluates whether a completed systematic review warrants updating by
#' combining structured qualitative triggers (Ottawa / PUGs), bidirectional
#' predictive threshold-crossing probabilities under both consistent and
#' time-lag-attenuated priors, relative participant/study growth, and completed
#' unreported trial-registry volume.
#'
#' @param baseline A [baseline_review()] object.
#' @param candidates A [candidate_evidence()] object.
#' @param include_unreported Logical scalar (default `TRUE`): whether to compute
#'   an additional horizon crossing probability including completed but
#'   unreported registry trials (`p_cross_with_unreported`), capturing potential
#'   time-lag dissemination risk (Xing et al., 2026).
#' @param p_priority Predictive crossing probability threshold in `(0, 1)` for
#'   flagging `"priority_update"` (default `0.20`).
#' @param n_growth_priority Relative participant-growth threshold (`> 0`) for
#'   flagging `"priority_update"` when substantial new trial evidence has
#'   accumulated (default `0.25`, motivated by empirical Cochrane update data).
#' @param p_watch Predictive crossing probability threshold in `(0, p_priority]`
#'   for flagging `"watch"` (default `0.05`).
#' @param sceptical_attenuation Shrinkage factor in `(0, 1]` used for the
#'   time-lag-sceptical crossing calculation (default `0.50`).
#'
#' @return An object of class `"review_triage"` with `priority` (`"immediate_update"`,
#'   `"priority_update"`, `"watch"`, or `"defer"`), `reasons`,
#'   `qualitative_incomplete` (logical indicating whether any qualitative signal
#'   was left `NA`), and quantitative diagnostics.
#' @export
#'
#' @examples
#' rev <- baseline_from_sof(0.78, 0.63, 0.96, k_prev = 5L, n_prev = 1200,
#'                          measure = "RR", certainty = "low", search_year = 2021)
#' cands <- candidate_evidence(
#'   data.frame(record_id = c("T1", "T2"), year = c(2023, 2025),
#'              n_participants = c(500, 650), status = c("published", "published")),
#'   new_harm = FALSE, pivotal_discordant = FALSE,
#'   comparator_obsolete = FALSE, scope_shift = FALSE
#' )
#' triage_review(rev, cands)
triage_review <- function(baseline,
                          candidates,
                          include_unreported = TRUE,
                          p_priority = 0.20,
                          n_growth_priority = 0.25,
                          p_watch = 0.05,
                          sceptical_attenuation = 0.50) {
  if (!inherits(baseline, "baseline_review")) {
    stop("`baseline` must be a `baseline_review` object.", call. = FALSE)
  }
  if (!inherits(candidates, "candidate_evidence")) {
    stop("`candidates` must be a `candidate_evidence` object.", call. = FALSE)
  }
  if (!is.logical(include_unreported) || length(include_unreported) != 1L ||
      is.na(include_unreported)) {
    stop("`include_unreported` must be TRUE or FALSE.", call. = FALSE)
  }
  p_priority <- check_scalar_number(p_priority, "p_priority",
                                    lower = 0, upper = 1,
                                    strict_lower = TRUE, strict_upper = TRUE)
  n_growth_priority <- check_scalar_number(n_growth_priority, "n_growth_priority",
                                           lower = 0, strict_lower = TRUE)
  p_watch <- check_scalar_number(p_watch, "p_watch",
                                 lower = 0, upper = p_priority,
                                 strict_lower = TRUE)
  sceptical_attenuation <- check_scalar_number(sceptical_attenuation,
                                               "sceptical_attenuation",
                                               lower = 0, upper = 1,
                                               strict_lower = TRUE)

  if (!is.na(baseline$search_year) && nrow(candidates$records) > 0L &&
      any(candidates$records$year < baseline$search_year)) {
    stop("`candidates` contains record(s) predating `baseline$search_year`.",
         call. = FALSE)
  }

  pub_n <- candidates$records$n_participants[candidates$records$status == "published"]
  all_n <- candidates$records$n_participants

  consistent <- p_cross_threshold(baseline, pub_n, attenuation = 0)
  sceptical  <- p_cross_threshold(baseline, pub_n,
                                  attenuation = sceptical_attenuation)
  horizon_all <- if (include_unreported) {
    p_cross_threshold(baseline, all_n, attenuation = sceptical_attenuation)
  } else {
    sceptical
  }

  q_vec <- unlist(candidates$qualitative)
  qual_fired <- names(q_vec)[!is.na(q_vec) & q_vec]
  qual_unchecked <- names(q_vec)[is.na(q_vec)]

  p_max_pub <- max(consistent$p_cross, sceptical$p_cross)
  reasons <- character(0)

  if (length(qual_fired) > 0L) {
    priority <- "immediate_update"
    reasons <- c(reasons, paste0("qualitative trigger(s): ",
                                 paste(qual_fired, collapse = ", ")))
  } else if (p_max_pub >= p_priority || consistent$n_growth >= n_growth_priority) {
    priority <- "priority_update"
    if (p_max_pub >= p_priority) {
      reasons <- c(reasons, sprintf("published crossing probability = %.2f (>= %.2f)",
                                    p_max_pub, p_priority))
    }
    if (consistent$n_growth >= n_growth_priority) {
      reasons <- c(reasons, sprintf("published participant growth = %.1f%% (>= %.1f%%)",
                                    100 * consistent$n_growth,
                                    100 * n_growth_priority))
    }
  } else if (p_max_pub >= p_watch ||
             (include_unreported && horizon_all$p_cross >= p_priority) ||
             candidates$k_unreported > 0L) {
    priority <- "watch"
    if (p_max_pub >= p_watch) {
      reasons <- c(reasons, sprintf("borderline crossing probability = %.2f",
                                    p_max_pub))
    }
    if (candidates$k_unreported > 0L) {
      reasons <- c(reasons, sprintf("%d completed unreported registry trial(s) (horizon p_cross = %.2f)",
                                    candidates$k_unreported, horizon_all$p_cross))
    }
  } else {
    priority <- "defer"
    reasons <- "no qualitative signals and low pre-extraction crossing feasibility"
  }

  structure(
    list(
      review_id = baseline$review_id,
      priority = priority,
      update_flagged = priority %in% c("immediate_update", "priority_update"),
      reasons = reasons,
      qualitative_incomplete = length(qual_unchecked) > 0L,
      qualitative_unchecked = qual_unchecked,
      p_cross_consistent = consistent$p_cross,
      p_cross_sceptical = sceptical$p_cross,
      p_cross_with_unreported = horizon_all$p_cross,
      direction = consistent$direction,
      k_growth = consistent$k_growth,
      n_growth = consistent$n_growth,
      effective_weight_share = consistent$effective_weight_share
    ),
    class = "review_triage"
  )
}

#' @export
print.review_triage <- function(x, ...) {
  cat("<review_triage:", x$review_id, ">\n")
  cat("  priority              :", x$priority, "\n")
  cat("  direction             :", x$direction, "\n")
  cat(sprintf("  p_cross (consistent)  : %.3f\n", x$p_cross_consistent))
  cat(sprintf("  p_cross (sceptical)   : %.3f\n", x$p_cross_sceptical))
  cat(sprintf("  p_cross (+unreported) : %.3f\n", x$p_cross_with_unreported))
  cat(sprintf("  growth                : +%.1f%% studies, +%.1f%% participants\n",
              100 * x$k_growth, 100 * x$n_growth))
  cat("  reasons               :", paste(x$reasons, collapse = "; "), "\n")
  if (x$qualitative_incomplete) {
    cat("  NOTE                  : unchecked qualitative signal(s):",
        paste(x$qualitative_unchecked, collapse = ", "), "\n")
  }
  invisible(x)
}
