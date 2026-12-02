# Third paper: evaluation of the status-change probability under REML and
# Cochrane's decision tree on the cases of 40-version-pair-cases.R, where the
# baseline is a published version of a review and the new studies are those
# of the next one.
#
# Outcomes, index method and comparators: as in 39-rule-out-of-time.R, the
# comparators fitted on the development cases of the retrospective design and
# frozen. No criterion is attached to any figure. With fewer than 20 status
# changes in a group and outcome only the counts and the mean predicted
# probability against the observed frequency are given.
#
# Run from the repository root:
#   Rscript analysis/41-rule-version-pairs.R <cases> [cores] [--open-sealed]
# cases:
#   development   pairs of versions after 2019 of development reviews: the
#                 rehearsal (protocol 03, section 8c)
#   sealed        those of validation and final-set reviews together: ONCE,
#                 after protocol 03 is registered, and only with --open-sealed
#   follow-up-rehearsal, follow-up-1, follow-up-2
#                 the prospective follow-up (section 8e): the primary analysis
#                 only; validation and final-set reviews together are its
#                 result, development reviews are reported apart, and the
#                 second cut-off gives the second year apart as well

cli <- commandArgs(trailingOnly = TRUE)
OPEN <- "--open-sealed" %in% cli
cli <- setdiff(cli, "--open-sealed")
WHAT <- if (length(cli)) cli[1] else "development"
CORES <- if (length(cli) >= 2L) as.integer(cli[2]) else 8L
if (!WHAT %in% c("development", "sealed", "follow-up-rehearsal", "follow-up-1", "follow-up-2")) {
  stop("cases must be development, sealed, follow-up-rehearsal, follow-up-1 or follow-up-2", call. = FALSE)
}
if (WHAT == "sealed" && !OPEN) {
  stop("the validation and final-set reviews are opened once, after protocol 03 is registered: add --open-sealed", call. = FALSE)
}
FOLLOW <- grepl("^follow-up-", WHAT)
B <- 2000L
SEED <- 20261201L
MIN_CHANGES <- 20L

source(file.path("analysis", "lib-rule-evaluation.R"))
b <- new.env(); sys.source(file.path("analysis", "02-build-cases.R"), envir = b)
frozen <- load_frozen()
dev <- load_development(b$load_studies(), b, CORES)
# The sealed pairs and the follow-up are run from committed code only.
COMMIT <- run_commit(WHAT %in% c("sealed", "follow-up-1", "follow-up-2"))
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
root <- file.path("analysis", "data", "cochrane-updates")
saved <- readRDS(file.path(root, if (FOLLOW) sprintf("prospective-cases-%s.rds", sub("follow-up-", "", WHAT))
                                 else sprintf("post-2019-cases-%s.rds", WHAT)))
cases <- saved$cases; pairs <- saved$pairs
stopifnot(saved$what == WHAT, all(b$assign_set(cases$review_id) == cases$set), !anyDuplicated(cases$case_id),
          WHAT != "sealed" || all(cases$set != "development"),
          !WHAT %in% c("development", "follow-up-rehearsal") || all(cases$set == "development"))
if (WHAT %in% c("development", "follow-up-rehearsal")) cat("REHEARSAL on development reviews: their 2019 data were used to design the method.\n")
tg <- out_of_time_set(cases, b)
scored <- out_of_time_score(cases, tg, frozen, CORES)
cases <- scored$cases; tg <- scored$tg; obs <- scored$obs; p_dl <- scored$dl; p_reml <- scored$reml; excluded <- scored$excluded
cmps <- out_of_time_predictions(SPECS, fits, tg, obs, p_dl, p_reml)

# ---- groups -----------------------------------------------------------------
# Each group is a set of pairs; its cases are those of its pairs.
sealed <- pairs$set != "development"
groups <- if (WHAT == "development") {
  list("development reviews" = !sealed)
} else if (WHAT == "sealed") {
  list("validation and final-set reviews together" = sealed)
} else {
  g <- list("validation and final-set reviews together (the result of the follow-up)" = sealed,
            "development reviews, apart" = !sealed)
  if (any(pairs$year == 2L)) {
    g <- c(g, list("second year: validation and final-set reviews together" = sealed & pairs$year == 2L,
                   "second year: development reviews, apart" = !sealed & pairs$year == 2L))
  }
  g
}
if (FOLLOW) SPECS <- SPECS[1]            # the follow-up reports the primary analysis only

results <- list()
for (g in names(groups)) {
  in_group <- pairs[groups[[g]], ]
  i <- which(cases$pair %in% in_group$key)
  cat(sprintf("\n\n########## %s ##########\n", g))
  cat(sprintf("versions: %d, from %d reviews; cases: %d, from %d versions of %d reviews\n", nrow(in_group),
              length(unique(in_group$review_id)), length(i), length(unique(cases$pair[i])), length(unique(cases$review_id[i]))))
  if (nrow(in_group)) { cat("versions, by what became of them:\n"); print(table(in_group$status)) }
  if (!length(i)) { cat("no case\n"); next }
  review <- cases$review_id[i]
  for (k in seq_along(SPECS)) {
    sp <- SPECS[[k]]; est <- sp[1]; ev <- sp[2]
    p <- (if (est == "DL") p_dl else p_reml)[i, ev]; cmp <- cmps[[k]][i, , drop = FALSE]
    for (o in names(obs)) {
      y <- obs[[o]][i, paste0(est, ".chg_", ev)] == 1; sig <- obs[[o]][i, paste0(est, ".sig_", ev)] == 1
      results[[paste(est, ev, o, g, sep = ".")]] <-
        out_of_time_report(sprintf("%s; outcome as %s", sp[3], o), p, cmp, y, sig, review, B, SEED, MIN_CHANGES)
    }
  }
}
saveRDS(list(what = WHAT, case_id = cases$case_id, review_id = cases$review_id, pair = cases$pair, groups = groups, pairs = pairs,
             obs = obs, dl = p_dl, reml = p_reml, results = results, excluded = excluded, commit = COMMIT,
             cases_commit = saved$commit, session = utils::sessionInfo()),
        file.path(root, sprintf("rule-version-pairs-%s.rds", WHAT)))
