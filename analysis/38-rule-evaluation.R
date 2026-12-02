# Third paper: evaluation of the status-change probability under REML and
# Cochrane's decision tree on one set of reviews, with every comparator fitted
# on the development set and frozen.
#
# Index method. p_status_change(estimator = "REML", interval = "cochrane"),
# through its twin in lib-analysis-rule.R (the two agree to 1e-10;
# 31-analysis-rule-feasibility.R checks it), with the hyperparameters frozen
# for the published method. Nothing is fitted to any outcome.
# Comparators, fitted on all development cases to each outcome:
#   logistic     distance to the critical value on both scales, which interval
#                the baseline used, its status, growth of the evidence
#   forest       random forest on everything computable before extraction
#   published    the published method unchanged (DerSimonian-Laird, Wald)
#   closeness    minus the distance to the critical value of the rule
#
# Run from the repository root:
#   Rscript analysis/38-rule-evaluation.R <set> [cores] [--open-sealed]
# set: development (rehearsal only: the fitted comparators are then scored on
# the cases they were fitted to), validation or final. The validation and
# final sets are opened once, after protocol 03 is registered, and only with
# --open-sealed. Needs the scores of 31-analysis-rule-feasibility.R on all
# development cases (run it with n_reml = 0) and the package `ranger`.
#
# The comparators are refitted in every run and must reproduce the checksums
# of analysis/frozen-comparators.csv, which
#   Rscript analysis/38-rule-evaluation.R development [cores] --freeze
# records once, before the protocol is registered.

cli <- commandArgs(trailingOnly = TRUE)
OPEN <- "--open-sealed" %in% cli
FREEZE <- "--freeze" %in% cli
cli <- setdiff(cli, c("--open-sealed", "--freeze"))
SET <- if (length(cli)) cli[1] else "development"
CORES <- if (length(cli) >= 2L) as.integer(cli[2]) else 8L
if (!SET %in% c("development", "validation", "final")) stop("set must be development, validation or final", call. = FALSE)
if (SET != "development" && !OPEN) {
  stop("the validation and final sets are opened once, after protocol 03 is registered: add --open-sealed", call. = FALSE)
}
if (FREEZE && SET != "development") stop("--freeze records the comparators fitted on the development set", call. = FALSE)
options(revtriage.freeze = FREEZE)
B <- 2000L                 # bootstrap resamples of whole reviews
SEED <- 20261201L
MARGIN_PUBLISHED <- 0.05   # H3: the interval of the advantage in AUC over the published method lies above it

source(file.path("analysis", "lib-rule-evaluation.R"))
b <- new.env(); sys.source(file.path("analysis", "02-build-cases.R"), envir = b)
frozen <- load_frozen()
studies <- b$load_studies()
dev <- load_development(studies, b, CORES)
COMMIT <- run_commit(OPEN)
SPECS <- list(
  c("REML", "cochrane", "REML with Cochrane's decision tree (PRIMARY)"),
  c("REML", "wald", "REML with the Wald-type interval"),
  c("REML", "hk", "REML with the HKSJ interval in every analysis"),
  c("DL", "hk", "DerSimonian-Laird with the HKSJ interval in every analysis")
)
# Every comparator is fitted and checked against the frozen ones before any
# case of the set is read.
fits <- all_comparators(SPECS, dev, SEED)
if (SET == "development") {
  tg <- dev; obs <- dev$obs; p_dl <- dev$dl; p_reml <- dev$reml; excluded <- character(0)
  cat("REHEARSAL on the development set: the fitted comparators are scored on the cases they were fitted to.\n")
} else {
  tg <- load_set(SET, studies, b)
  obs <- outcomes(tg$base, CORES)
  t0 <- Sys.time()
  p_dl <- score_set(tg, frozen, "DL", CORES); p_reml <- score_set(tg, frozen, "REML", CORES)
  cat(sprintf("%s set scored in %.1f min\n", SET, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  # A case whose outcome or probability cannot be computed is excluded from
  # every method and counted; nothing is changed to recover it.
  bad <- failed_cases(list(obs), list(p_dl, p_reml))
  excluded <- tg$x$case_id[bad]
  if (length(bad)) {
    cat(sprintf("EXCLUDED: %d of %d cases could not be computed: %s\n", length(bad), nrow(tg$x), paste(excluded, collapse = ", ")))
    tg <- keep_cases(tg, -bad); obs <- obs[-bad, , drop = FALSE]
    p_dl <- p_dl[-bad, , drop = FALSE]; p_reml <- p_reml[-bad, , drop = FALSE]
  }
  stopifnot(all(p_reml[, "sig0.cochrane"] == obs[, "REML.sig_cochrane"]),
            !is.null(tg$x$changed), all(obs[, "DL.chg_wald"] == tg$x$changed))
}
x <- tg$x; n <- nrow(x)
# The predictions of every method, complete, before anything is summarised.
cmps <- lapply(seq_along(SPECS), function(j) {
  est <- SPECS[[j]][1]; ev <- SPECS[[j]][2]
  cmp <- cbind(fits[[j]](tg, obs), published = p_dl[, "wald"], closeness = closeness(obs, est, ev))
  stopifnot(all(is.finite((if (est == "DL") p_dl else p_reml)[, ev])), all(is.finite(as.matrix(cmp))))
  cmp
})
cat(sprintf("%s set: %d cases from %d reviews\n", SET, n, length(unique(x$review_id))))

results <- list()
for (j in seq_along(SPECS)) {
  sp <- SPECS[[j]]; est <- sp[1]; ev <- sp[2]
  y <- obs[, paste0(est, ".chg_", ev)] == 1; sig <- obs[, paste0(est, ".sig_", ev)] == 1
  p <- (if (est == "DL") p_dl else p_reml)[, ev]
  cmp <- cmps[[j]]
  m <- rule_bootstrap(p, cmp, y, sig, x$review_id, B, SEED)
  set.seed(SEED)
  useful <- rbind(calculation = capture(p, y), logistic = capture(cmp$logistic, y), forest = capture(cmp$forest, y),
                  published = capture(cmp$published, y), closeness = capture(cmp$closeness, y),
                  random = SHARES, best = pmin(1, SHARES * n / sum(y)))
  colnames(useful) <- paste0("top_", 100 * SHARES, "%")

  cat(sprintf("\n===== %s =====\n", sp[3]))
  print_measures(m, p, cmp, y, sig)
  cat("share of all status changes captured when only a share of the portfolio is updated:\n")
  print(round(useful, 3))

  res <- list(label = sp[3], point = m$point, ci = m$ci, decile_error = ece(p, y), useful = useful,
              predictions = cbind(calculation = p, cmp),
              deciles = list(gain = deciles(p[!sig], y[!sig]), lose = deciles(p[sig], y[sig])))
  if (ev == "cochrane" && est == "REML") {
    # ---- hypotheses of protocol 03 ----
    h <- c(H1 = m$ci[[1, "diff_logistic"]] > 0,
           H2 = ece(p, y) < 0.03 && abs(m$point[["citl_gain"]]) <= 0.03 && abs(m$point[["citl_lose"]]) <= 0.03,
           H3 = m$ci[[1, "diff_published"]] > MARGIN_PUBLISHED,
           H4 = m$ci[[1, "diff_forest"]] > 0)
    if (SET == "validation") {
      # The hypotheses are decided on the final set alone.
      h <- NULL
      cat("\nvalidation set: reported beside the final set as a replication, with no criterion attached\n")
    } else {
      cat(sprintf("\nhypotheses: H1 (beats the logistic model) %s; H2 (calibration) %s; H3 (beats the published method, interval above %.2f) %s; H4, secondary (beats the forest) %s\n",
                  h[["H1"]], h[["H2"]], MARGIN_PUBLISHED, h[["H3"]], h[["H4"]]))
    }
    cat("\ncalibration by decile, by direction (primary)\n")
    print(cbind(direction = "gain", round(res$deciles$gain, 3)), row.names = FALSE)
    print(cbind(direction = "lose", round(res$deciles$lose, 3)), row.names = FALSE)

    # ---- sensitivity analyses: subsets, nothing refitted ----
    ratio <- vapply(tg$base, function(z) max(z$n_new) / min(z$n_new), 0)
    rct <- vapply(tg$base, function(z) z$all_rct, NA)
    subsets <- list("binary outcomes" = tg$binary, "other outcomes" = !tg$binary,
                    "one new study" = x$k_new == 1, "several new studies" = x$k_new > 1,
                    "several, sizes within a factor of 5" = x$k_new > 1 & ratio <= 5,
                    "several, sizes beyond a factor of 5" = x$k_new > 1 & ratio > 5,
                    "five or more existing studies" = x$k_prev >= 5,
                    "randomised trials only" = rct %in% TRUE)
    tab <- t(vapply(subsets, function(k) {
      c(cases = sum(k), changes = sum(y[k]), auc = auc(p[k], y[k]), auc_logistic = auc(cmp$logistic[k], y[k]),
        auc_forest = auc(cmp$forest[k], y[k]), citl_gain = mean(p[k & !sig]) - mean(y[k & !sig]),
        citl_lose = mean(p[k & sig]) - mean(y[k & sig]))
    }, numeric(7)))
    cat("\nsensitivity analyses (primary analysis; point estimates)\n")
    print(round(tab, 3))
    yt <- obs[, "REML.chg_trunc"] == 1; st <- obs[, "REML.sig_trunc"] == 1
    trunc <- c(changes = sum(yt), same_outcome = mean(yt == y), auc = auc(p, yt),
               citl_gain = mean(p[!st]) - mean(yt[!st]), citl_lose = mean(p[st]) - mean(yt[st]))
    cat("outcome with the HKSJ variance factor truncated at one (the calculation does not truncate):\n")
    print(round(trunc, 3))
    res$hypotheses <- h; res$sensitivity <- tab; res$truncated <- trunc
  }
  results[[paste(est, ev, sep = ".")]] <- res
}

# ---- prediction interval (secondary, descriptive): no comparator ------------
cat("\n===== prediction interval excluding the null: status change (secondary) =====\n")
pi_tab <- t(vapply(c("pi_wald", "pi_hk", "pi_cochrane"), function(ev) {
  y <- obs[, paste0("REML.chg_", ev)] == 1; s0 <- obs[, paste0("REML.sig_", ev)] == 1; p <- p_reml[, ev]
  c(excludes_at_baseline = mean(s0), changes = sum(y), auc = auc(p, y), decile_error = ece(p, y),
    citl_gain = mean(p[!s0]) - mean(y[!s0]), citl_lose = mean(p[s0]) - mean(y[s0]))
}, numeric(6)))
print(round(pi_tab, 3))

saveRDS(list(set = SET, case_id = x$case_id, review_id = x$review_id, obs = obs, dl = p_dl, reml = p_reml,
             results = results, prediction_interval = pi_tab, excluded = excluded,
             commit = COMMIT, session = utils::sessionInfo()),
        file.path("analysis", "data", sprintf("rule-evaluation-%s.rds", SET)))
