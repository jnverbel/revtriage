# Development experiment: the published prediction equation of Takwoingi et al.
# (BMJ 2013;347:f7191, box 1 and web appendix) as an external comparator.
#
#   logit(p) = 0.1207 + 0.4101 * log(weight ratio) + 0.1836 * number of new trials
#
# The weight ratio is the combined weight of the new trials over that of the
# old trials in the updated meta-analysis. Two versions are scored:
#   oracle : weights from the extracted new-study standard errors (information
#            that is not available before extraction; favours the comparator)
#   triage : new-study variances predicted from their sample sizes only, the
#            same information the crossing probability uses
#
# Their equation was fitted to a different outcome (the Cochrane "conclusions
# changed" flag, 40 of 65 reviews), so discrimination is the fair comparison;
# its calibration here is reported for completeness. A refit on our outcome,
# cross-validated by review, shows what the two signals can do at best.
#
# Run from the repository root:
#   Rscript analysis/06-takwoingi-comparator.R              # development
#   Rscript analysis/06-takwoingi-comparator.R validation

args <- commandArgs(trailingOnly = TRUE)
set_name <- if (length(args) && args[1] == "validation") "validation" else "development"

builder <- new.env()
sys.source(file.path("analysis", "02-build-cases.R"), envir = builder)
formula_env <- new.env()
invisible(utils::capture.output(
  suppressWarnings(sys.source(file.path("analysis", "05-integrated-formula.R"),
                              envir = formula_env))
))
cases <- formula_env$cases
stopifnot(all(cases$set == set_name))
auc <- formula_env$auc
calib <- formula_env$calib
y <- cases$changed

d <- builder$load_studies()
d <- d[d$ma %in% cases$case_id, , drop = FALSE]
rows <- split(seq_len(nrow(d)), d$ma)
window <- builder$CFG$window_years

weight_ratio <- function(i) {
  s <- d[rows[[cases$case_id[i]]], , drop = FALSE]
  prev <- s$study.year <= cases$cut_year[i]
  new <- s$study.year > cases$cut_year[i] &
    s$study.year <= cases$cut_year[i] + window
  stopifnot(sum(prev) == cases$k_prev[i], sum(new) == cases$k_new[i])
  # oracle: random-effects weights of the actual updated meta-analysis
  t2 <- cases$tau2_upd[i]
  oracle <- sum(1 / (s$sei[new]^2 + t2)) / sum(1 / (s$sei[prev]^2 + t2))
  # triage: new-study variances from sample sizes, baseline heterogeneity
  t0 <- cases$tau2_prev[i]
  s2 <- max(cases$k_prev[i] * cases$se_prev[i]^2 - t0, 1e-10)
  v_new <- s2 * (cases$n_prev[i] / cases$k_prev[i]) / s$n[new]
  triage <- sum(1 / (v_new + t0)) / sum(1 / (s$sei[prev]^2 + t0))
  c(oracle = oracle, triage = triage)
}
wr <- t(vapply(seq_len(nrow(cases)), weight_ratio, numeric(2)))

takwoingi <- function(w) stats::plogis(0.1207 + 0.4101 * log(w) + 0.1836 * cases$k_new)

# Refit of the same two signals on our outcome, 5-fold by review.
refit_cv <- function(w) {
  ids <- unique(cases$review_id)
  fold <- (builder$hash_int(paste0("revtriage-cv-v1:", ids)) %% 5L)[match(cases$review_id, ids)]
  dat <- data.frame(y = y, lw = log(w), k = cases$k_new)
  p <- numeric(nrow(dat))
  for (f in 0:4) {
    m <- stats::glm(y ~ lw + k, family = stats::binomial(), data = dat[fold != f, ])
    p[fold == f] <- stats::predict(m, dat[fold == f, ], type = "response")
  }
  p
}

scores <- list(
  takwoingi_oracle      = takwoingi(wr[, "oracle"]),
  takwoingi_triage      = takwoingi(wr[, "triage"]),
  refit_oracle_cv       = refit_cv(wr[, "oracle"]),
  refit_triage_cv       = refit_cv(wr[, "triage"]),
  crossing_point_tau2   = formula_env$variants$point_tau2,
  crossing_integrated   = formula_env$variants$uniform
)
gain <- cases$direction == "gain_exclusion"
out <- t(sapply(scores, function(p) {
  cc <- calib(p, y)
  c(auc = auc(p, y), auc_gain = auc(p[gain], y[gain]),
    auc_lose = auc(p[!gain], y[!gain]), brier = mean((p - y)^2),
    cal_int = cc[1], cal_slope = cc[2], mean_pred = mean(p))
}))
cat(sprintf("%s: %d cases, base rate %.3f\n", set_name, length(y), mean(y)))
print(round(out, 3))
