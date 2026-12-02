# Third paper: out-of-time evaluation of the status-change probability under
# REML and Cochrane's decision tree. Nothing is withdrawn here: the baseline
# is the meta-analysis as published by November 2019 and the new studies are
# those of the version of the same review published afterwards.
#
# Cases. Those of 23-out-of-time-cases.R, with its matching rules unchanged
# (written before any outcome was seen, for the second paper). The data files
# of the later versions were downloaded by hand and are not redistributed.
# Outcomes, both under REML and the decision tree at baseline and after:
#   as modelled   baseline studies plus the new studies
#   as published  the whole later analysis, with the corrections and removals
#                 the authors made to studies already in the review
# Index method and comparators: as in 38-rule-evaluation.R, the comparators
# fitted on the development cases of the retrospective design and frozen.
#
# Run from the repository root:
#   Rscript analysis/39-rule-out-of-time.R <reviews> [cores] [--open-sealed]
# reviews: development (rehearsal) or sealed: the validation and final-set
# reviews together, on which H5 is decided, and each of the two apart with no
# criterion attached. The sealed reviews are opened once, after protocol 03
# is registered, and only with --open-sealed. The cases of final-set reviews
# must first be rebuilt with
#   Rscript analysis/23-out-of-time-cases.R --open-final
# so that they carry the effects of the new studies.

cli <- commandArgs(trailingOnly = TRUE)
OPEN <- "--open-sealed" %in% cli
cli <- setdiff(cli, "--open-sealed")
SET <- if (length(cli)) cli[1] else "development"
CORES <- if (length(cli) >= 2L) as.integer(cli[2]) else 8L
if (!SET %in% c("development", "sealed")) stop("reviews must be development or sealed", call. = FALSE)
if (SET != "development" && !OPEN) {
  stop("the validation and final-set reviews are opened once, after protocol 03 is registered: add --open-sealed", call. = FALSE)
}
B <- 2000L
SEED <- 20261201L

source(file.path("analysis", "lib-rule-evaluation.R"))
b <- new.env(); sys.source(file.path("analysis", "02-build-cases.R"), envir = b)
frozen <- load_frozen()
dev <- load_development(b$load_studies(), b, CORES)
COMMIT <- run_commit(OPEN)
SPECS <- list(
  c("REML", "cochrane", "REML with Cochrane's decision tree (PRIMARY)"),
  c("REML", "wald", "REML with the Wald-type interval"),
  c("REML", "hk", "REML with the HKSJ interval in every analysis"),
  c("DL", "hk", "DerSimonian-Laird with the HKSJ interval in every analysis")
)
# Every comparator is fitted and checked against the frozen ones before any
# case is read.
fits <- all_comparators(SPECS, dev, SEED)

# ---- cases ------------------------------------------------------------------
# `scores` is the copy of the cases stored by protocol 02 with its scores.
read_cases <- function(file, set, scores) {
  cases <- readRDS(file.path("analysis", "data", "cochrane-updates", file))
  if (!all(c("yi_new", "sei_new", "yi_later", "sei_later") %in% names(cases))) {
    stop("the cases of ", file, " lack the effects of the new studies: rebuild them with 23-out-of-time-cases.R", call. = FALSE)
  }
  cases <- cases[cases$set == set, , drop = FALSE]
  same_as_protocol_02(cases, scores)
  cases
}
parts <- if (SET == "development") {
  list(read_cases("out-of-time-cases.rds", "development", "out-of-time-scores.rds"))
} else {
  list(read_cases("out-of-time-cases.rds", "validation", "out-of-time-scores.rds"),
       read_cases("out-of-time-cases-final.rds", "final", "out-of-time-scores-final.rds"))
}
stopifnot(all(vapply(parts, nrow, 0L) > 0L))
columns <- Reduce(intersect, lapply(parts, names))
cases <- do.call(rbind, lapply(parts, function(part) part[columns]))
stopifnot(all(b$assign_set(cases$review_id) == cases$set), !anyDuplicated(cases$case_id))
tg <- out_of_time_set(cases, b)
if (SET == "development") cat("REHEARSAL on development reviews: their 2019 data were used to design the method.\n")

scored <- out_of_time_score(cases, tg, frozen, CORES)
cases <- scored$cases; tg <- scored$tg; obs <- scored$obs; p_dl <- scored$dl; p_reml <- scored$reml; excluded <- scored$excluded
n <- nrow(cases)
cmps <- out_of_time_predictions(SPECS, fits, tg, obs, p_dl, p_reml)
# H5 is decided on the first group; the others are reported with no criterion.
groups <- if (SET == "development") {
  list("development reviews" = rep(TRUE, n),
       "a subset, to rehearse the groups: reviews with an even hash" =
         b$hash_int(paste0("revtriage-rehearsal:", cases$review_id)) %% 2L == 0L)
} else {
  list("validation and final-set reviews together" = rep(TRUE, n),
       "validation reviews" = cases$set == "validation", "final-set reviews" = cases$set == "final")
}
for (g in names(groups)) {
  cat(sprintf("%s: %d cases from %d reviews\n", g, sum(groups[[g]]), length(unique(cases$review_id[groups[[g]]]))))
}

results <- list()
for (k in seq_along(SPECS)) {
  sp <- SPECS[[k]]; est <- sp[1]; ev <- sp[2]
  p_all <- (if (est == "DL") p_dl else p_reml)[, ev]
  cmp_all <- cmps[[k]]
  for (g in names(groups)) {
    i <- which(groups[[g]])
    p <- p_all[i]; cmp <- cmp_all[i, , drop = FALSE]; review <- cases$review_id[i]
    for (o in names(obs)) {
      y <- obs[[o]][i, paste0(est, ".chg_", ev)] == 1; sig <- obs[[o]][i, paste0(est, ".sig_", ev)] == 1
      res <- out_of_time_report(sprintf("%s; %s; outcome as %s", sp[3], g, o), p, cmp, y, sig, review, B, SEED)
      if (est == "REML" && ev == "cochrane" && o == "modelled" && g == names(groups)[1]) {
        h5 <- res$ci[[1, "diff_logistic"]] > 0 && abs(res$gap[1]) <= 0.03
        cat(sprintf("hypothesis H5 (beats the logistic model, calibration-in-the-large within 3 points): %s\n", h5))
        res$H5 <- h5
      }
      results[[paste(est, ev, o, g, sep = ".")]] <- res
    }
  }
}
cat("\nagreement of the two outcomes (primary analysis, all cases):\n")
print(table(modelled = obs$modelled[, "REML.chg_cochrane"], published = obs$published[, "REML.chg_cochrane"]))
saveRDS(list(set = SET, case_id = cases$case_id, review_id = cases$review_id, group = groups, obs = obs, dl = p_dl,
             reml = p_reml, results = results, excluded = excluded, commit = COMMIT, session = utils::sessionInfo()),
        file.path("analysis", "data", "cochrane-updates", sprintf("out-of-time-rule-%s.rds", SET)))
