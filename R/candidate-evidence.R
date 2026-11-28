#' Validate and Construct Pre-Extraction Candidate Evidence
#'
#' Validates a study-level table of newly identified trials or completed
#' clinical-trial registrations found since a baseline review's search cutoff,
#' alongside structured qualitative updating signals from the Ottawa method
#' (Shojania et al., 2007) and the consensus PUGs checklist (Garner et al.,
#' 2016). No rows are dropped or imputed silently, duplicate `record_id` values
#' are refused, and unchecked qualitative criteria (`NA`) remain distinct from
#' criteria verified to be absent (`FALSE`).
#'
#' @param data A `data.frame` of candidate records (may have 0 rows when an
#'   updated search or registry check found no new studies). Required columns:
#'   `record_id`, `year`, `n_participants`, and optionally `status`
#'   (`"published"` or `"completed_unreported"`).
#' @param new_harm Logical scalar (`TRUE`, `FALSE`, or `NA` if unchecked):
#'   whether newly identified safety or serious adverse-event evidence has
#'   emerged.
#' @param pivotal_discordant Logical scalar (`TRUE`, `FALSE`, or `NA`): whether
#'   a large trial in the same population reports an effect opposing the
#'   baseline conclusion.
#' @param comparator_obsolete Logical scalar (`TRUE`, `FALSE`, or `NA`): whether
#'   the baseline intervention, comparator, or standard of care has been
#'   superseded.
#' @param scope_shift Logical scalar (`TRUE`, `FALSE`, or `NA`): whether new
#'   populations, settings, or critical outcomes alter the review's scope.
#' @param baseline_search_year Optional finite numeric year of the baseline
#'   search cutoff; if supplied, candidate records predating
#'   `baseline_search_year` raise an error.
#'
#' @return An object of class `"candidate_evidence"` containing the validated
#'   `records` data frame, summary counts of published and unreported
#'   registrations, and the four qualitative indicators.
#' @export
#'
#' @examples
#' cands <- data.frame(
#'   record_id = c("NCT04001", "PMID39102"),
#'   year = c(2023, 2024),
#'   n_participants = c(420, 680),
#'   status = c("completed_unreported", "published")
#' )
#' ce <- candidate_evidence(cands, new_harm = FALSE, pivotal_discordant = FALSE)
#' ce
candidate_evidence <- function(data,
                               new_harm = NA,
                               pivotal_discordant = NA,
                               comparator_obsolete = NA,
                               scope_shift = NA,
                               baseline_search_year = NA_real_) {
  if (!is.data.frame(data)) {
    stop("`data` must be a data.frame.", call. = FALSE)
  }
  req_cols <- c("record_id", "year", "n_participants")
  missing_cols <- setdiff(req_cols, names(data))
  if (length(missing_cols) > 0L) {
    stop(sprintf("`data` is missing required column(s): %s.",
                 paste(missing_cols, collapse = ", ")), call. = FALSE)
  }

  n_rows <- nrow(data)
  if (!("status" %in% names(data))) {
    data$status <- rep("published", n_rows)
  }

  if (n_rows > 0L) {
    ids <- as.character(data$record_id)
    if (anyNA(data$record_id) || any(!nzchar(trimws(ids)))) {
      stop("`data$record_id` must not contain NA or empty strings.",
           call. = FALSE)
    }
    ids <- trimws(ids)
    if (anyDuplicated(ids) > 0L) {
      dups <- unique(ids[duplicated(ids)])
      stop(sprintf(
        "`data$record_id` contains duplicate record(s): %s. Deduplicate or aggregate multi-arm records explicitly.",
        paste(dups, collapse = ", ")
      ), call. = FALSE)
    }
    data$record_id <- ids

    if (!is.numeric(data$year) || anyNA(data$year) || any(!is.finite(data$year))) {
      stop("`data$year` must contain finite numeric years with no missing values.",
           call. = FALSE)
    }
    if (!is.na(baseline_search_year)) {
      baseline_search_year <- check_scalar_number(baseline_search_year,
                                                  "baseline_search_year")
      if (any(data$year < baseline_search_year)) {
        stop("`data$year` contains record(s) earlier than `baseline_search_year`.",
             call. = FALSE)
      }
    }

    if (!is.numeric(data$n_participants) || anyNA(data$n_participants) ||
        any(!is.finite(data$n_participants)) || any(data$n_participants < 2)) {
      stop("`data$n_participants` must contain finite sample sizes >= 2 with no missing values.",
           call. = FALSE)
    }

    valid_status <- c("published", "completed_unreported")
    if (!is.character(data$status) || anyNA(data$status) ||
        !all(data$status %in% valid_status)) {
      stop("`data$status` must be 'published' or 'completed_unreported'.",
           call. = FALSE)
    }
  } else {
    data$record_id <- character(0)
    data$year <- numeric(0)
    data$n_participants <- numeric(0)
    data$status <- character(0)
  }

  qual <- list(
    new_harm = check_flag_or_na(new_harm, "new_harm"),
    pivotal_discordant = check_flag_or_na(pivotal_discordant, "pivotal_discordant"),
    comparator_obsolete = check_flag_or_na(comparator_obsolete, "comparator_obsolete"),
    scope_shift = check_flag_or_na(scope_shift, "scope_shift")
  )

  is_pub <- data$status == "published"
  structure(
    list(
      records = data[, c("record_id", "year", "n_participants", "status"), drop = FALSE],
      k_published = sum(is_pub),
      n_published = sum(data$n_participants[is_pub]),
      k_unreported = sum(!is_pub),
      n_unreported = sum(data$n_participants[!is_pub]),
      qualitative = qual
    ),
    class = "candidate_evidence"
  )
}

check_flag_or_na <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L) {
    stop(sprintf("`%s` must be TRUE, FALSE, or NA.", name), call. = FALSE)
  }
  x
}

#' @export
print.candidate_evidence <- function(x, ...) {
  cat("<candidate_evidence>\n")
  cat(sprintf("  published           : %d trial(s), %s participants\n",
              x$k_published, format(x$n_published)))
  cat(sprintf("  completed unreported: %d trial(s), %s participants\n",
              x$k_unreported, format(x$n_unreported)))
  q_vec <- unlist(x$qualitative)
  present <- names(q_vec)[!is.na(q_vec) & q_vec]
  unchecked <- names(q_vec)[is.na(q_vec)]
  cat("  qualitative present :",
      if (length(present)) paste(present, collapse = ", ") else "none", "\n")
  cat("  qualitative uncheck :",
      if (length(unchecked)) paste(unchecked, collapse = ", ") else "none", "\n")
  invisible(x)
}
