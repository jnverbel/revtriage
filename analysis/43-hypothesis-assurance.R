# Third paper, development only: how often would the hypotheses of protocol 03
# hold on a set of the size of the final set, if the final set behaved like the
# development set?
#
# Pseudo-final sets are drawn from the development reviews, with replacement,
# in the number of reviews of the final set, and the criteria of
# 38-rule-evaluation.R are applied to each: H1, H3 and H4 on the 95% interval
# of a bootstrap of whole reviews, H2 on point estimates.
#   plain        the pseudo-set is drawn from the development reviews: the
#                variation of a set of that size around the development values
#   predictive   the development reviews are resampled first and the
#                pseudo-set is drawn from that resample: it adds the
#                uncertainty of the development values themselves
# The calculation is fitted to nothing. The logistic model and the random
# forest are cross-validated by review (five folds, as in
# 31-analysis-rule-feasibility.R and 34-machine-learning-comparator.R), so no
# comparator is scored on a case it was fitted to; in the evaluation they are
# fitted on all development cases.
#
# What it cannot show: a difference between the development reviews and the
# final-set reviews. The hyperparameters of the calculation were chosen on the
# development set for the published method. As a guide to that difference, H2
# is also counted with the "gain" direction moved by what it moved between
# the development and the final set in protocol 02 (published method, outcome
# of protocol 02: predicted minus observed +0.016 and +0.023).
#
# No outcome of a validation or final-set review is read: only the number of
# reviews of the final set.
#
# Run from the repository root:
#   Rscript analysis/43-hypothesis-assurance.R [sets] [resamples] [cores]

cli <- commandArgs(trailingOnly = TRUE)
SETS <- if (length(cli) >= 1L) as.integer(cli[1]) else 1000L       # pseudo-final sets of each kind
B <- if (length(cli) >= 2L) as.integer(cli[2]) else 1000L          # bootstrap resamples within each
CORES <- if (length(cli) >= 3L) as.integer(cli[3]) else 8L
SEED <- 20261201L
MARGIN_PUBLISHED <- 0.05
SHIFT_02 <- 0.007           # "gain", protocol 02: final set minus development

source(file.path("analysis", "lib-rule-evaluation.R"))
b <- new.env(); sys.source(file.path("analysis", "02-build-cases.R"), envir = b)
x <- readRDS(file.path("analysis", "data", "cases-development.rds"))
r <- readRDS(file.path("analysis", "data", "analysis-rule-development.rds"))
ml <- readRDS(file.path("analysis", "data", "machine-learning-development.rds"))
stopifnot(identical(r$case_id, x$case_id), identical(ml$case_id, x$case_id), length(r$reml_cases) == nrow(x))
N_FINAL <- length(unique(readRDS(file.path("analysis", "data", "cases-final.rds"))$review_id))

obs <- r$obs
y <- obs[, "REML.chg_cochrane"] == 1; sig <- obs[, "REML.sig_cochrane"] == 1
p <- r$reml[, "cochrane"]
fold <- b$hash_int(paste0("revtriage-cv:", x$review_id)) %% 5L
frame <- cbind(y = as.numeric(y), logistic_frame(list(x = x), obs, "REML", "cochrane"))
logistic <- numeric(nrow(x))
for (f in 0:4) {
  fit <- suppressWarnings(stats::glm(y ~ (dz + dt) * sig * hk + lgrow + lk + kprev, family = stats::binomial(),
                                     data = frame[fold != f, ]))
  logistic[fold == f] <- suppressWarnings(stats::predict(fit, frame[fold == f, ], type = "response"))
}
forest <- ml$forest[["REML + Cochrane rule"]]
published <- r$dl[, "wald"]
stopifnot(all(is.finite(p)), all(is.finite(logistic)), all(is.finite(forest)), all(is.finite(published)))

by <- split(seq_along(y), x$review_id)
cat(sprintf("development: %d cases from %d reviews, %d status changes; pseudo-final sets of %d reviews\n",
            length(y), length(by), sum(y), N_FINAL))
cat(sprintf("AUC on development: calculation %.3f; logistic (cross-validated) %.3f; forest (cross-validated) %.3f; published %.3f\n",
            auc(p, y), auc(logistic, y), auc(forest, y), auc(published, y)))
cat(sprintf("decile error %.3f; predicted minus observed: gain %+.3f, lose %+.3f\n",
            ece(p, y), mean(p[!sig]) - mean(y[!sig]), mean(p[sig]) - mean(y[sig])))

differences <- function(i) {
  yy <- y[i]; a <- auc(p[i], yy)
  c(logistic = a - auc(logistic[i], yy), published = a - auc(published[i], yy), forest = a - auc(forest[i], yy))
}
# One pseudo-final set: `groups` is a list of case indices, one element per
# review drawn.
one_set <- function(groups) {
  i <- unlist(groups, use.names = FALSE)
  boot <- replicate(B, differences(unlist(groups[sample.int(length(groups), replace = TRUE)], use.names = FALSE)))
  low <- apply(boot, 1, stats::quantile, 0.025, na.rm = TRUE, names = FALSE)
  point <- differences(i)
  c(cases = length(i), changes = sum(y[i]), diff_logistic = point[["logistic"]], diff_published = point[["published"]],
    diff_forest = point[["forest"]], low_logistic = low[["logistic"]], low_published = low[["published"]],
    low_forest = low[["forest"]], decile_error = ece(p[i], y[i]),
    citl_gain = mean(p[i][!sig[i]]) - mean(y[i][!sig[i]]), citl_lose = mean(p[i][sig[i]]) - mean(y[i][sig[i]]))
}
draw <- function(groups, n) groups[sample.int(length(groups), n, replace = TRUE)]
# Each pseudo-set has its own seed, so the result does not depend on the
# number of cores.
simulate <- function(kind) {
  out <- parallel::mclapply(seq_len(SETS), function(s) {
    set.seed(SEED + 1000000L * (kind == "predictive") + s)
    pool <- if (kind == "predictive") draw(by, length(by)) else by
    one_set(draw(pool, N_FINAL))
  }, mc.cores = CORES, mc.set.seed = FALSE)
  stopifnot(all(vapply(out, is.numeric, NA)))
  do.call(rbind, out)
}
summarise <- function(m) {
  h1 <- m[, "low_logistic"] > 0; h3 <- m[, "low_published"] > MARGIN_PUBLISHED; h4 <- m[, "low_forest"] > 0
  ece_ok <- m[, "decile_error"] < 0.03; gain_ok <- abs(m[, "citl_gain"]) <= 0.03; lose_ok <- abs(m[, "citl_lose"]) <= 0.03
  h2 <- ece_ok & gain_ok & lose_ok
  cat(sprintf("  cases per set: median %.0f (%.0f to %.0f); status changes: median %.0f (%.0f to %.0f)\n",
              stats::median(m[, "cases"]), min(m[, "cases"]), max(m[, "cases"]),
              stats::median(m[, "changes"]), min(m[, "changes"]), max(m[, "changes"])))
  cat(sprintf("  share of sets in which each holds: H1 %.3f; H2 %.3f (decile error %.3f, gain %.3f, lose %.3f); H3 %.3f; H4 %.3f\n",
              mean(h1), mean(h2), mean(ece_ok), mean(gain_ok), mean(lose_ok), mean(h3), mean(h4)))
  cat(sprintf("  H1, H2 and H3 together: %.3f; with H4 as well: %.3f\n", mean(h1 & h2 & h3), mean(h1 & h2 & h3 & h4)))
  moved <- ece_ok & lose_ok & abs(m[, "citl_gain"] + SHIFT_02) <= 0.03
  cat(sprintf("  with \"gain\" moved by %+.3f, as between development and final set in protocol 02: H2 %.3f; H1, H2 and H3 together %.3f\n",
              SHIFT_02, mean(moved), mean(h1 & moved & h3)))
  q <- t(apply(m[, c("diff_logistic", "diff_published", "diff_forest", "decile_error", "citl_gain", "citl_lose")], 2,
               stats::quantile, c(0.025, 0.5, 0.975)))
  print(round(q, 3))
  c(H1 = mean(h1), H2 = mean(h2), H3 = mean(h3), H4 = mean(h4), all_primary = mean(h1 & h2 & h3),
    H2_moved = mean(moved), all_primary_moved = mean(h1 & moved & h3))
}

t0 <- Sys.time()
res <- list()
for (kind in c("plain", "predictive")) {
  cat(sprintf("\n===== %s: %d pseudo-final sets, %d resamples each =====\n", kind, SETS, B))
  m <- simulate(kind)
  res[[kind]] <- list(sets = m, share = summarise(m))
}
cat(sprintf("\n%.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
saveRDS(c(res, list(n_final = N_FINAL, sets = SETS, resamples = B, seed = SEED)),
        file.path("analysis", "data", "hypothesis-assurance.rds"))
