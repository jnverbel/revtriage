# First benchmark of the current p_cross_threshold() on DEVELOPMENT cases only.
#
# Compares the closed-form predictive probability against simple rules that use
# the same pre-extraction information, and reports discrimination (AUC), the
# Brier score and calibration. Nothing here touches the validation or final
# sets.
#
# Run from the repository root:  Rscript analysis/03-benchmark-development.R

for (f in list.files("R", full.names = TRUE)) source(f)

cases <- readRDS(file.path("analysis", "data", "cases-development.rds"))
stopifnot(all(cases$set == "development"))

# ---- Predictors -------------------------------------------------------------

p_cross_case <- function(i, attenuation) {
  b <- baseline_review(
    yi = cases$yi_prev[i], se = cases$se_prev[i], k_prev = cases$k_prev[i],
    n_prev = cases$n_prev[i], measure = "SMD", tau2 = cases$tau2_prev[i]
  )
  n_new <- as.numeric(strsplit(cases$n_new[i], ";", fixed = TRUE)[[1]])
  r <- p_cross_threshold(b, n_new, attenuation = attenuation)
  c(r$p_cross, r$effective_weight_share)
}
pc0 <- vapply(seq_len(nrow(cases)), p_cross_case, numeric(2), attenuation = 0)
pc5 <- vapply(seq_len(nrow(cases)), p_cross_case, numeric(2), attenuation = 0.5)

z_prev <- abs(cases$yi_prev / cases$se_prev)
pred <- data.frame(
  p_cross          = pc0[1, ],
  p_cross_att50    = pc5[1, ],
  weight_share     = pc0[2, ],
  n_growth         = cases$n_new_total / cases$n_prev,
  k_new            = cases$k_new,
  k_growth         = cases$k_new / cases$k_prev,
  near_threshold   = -abs(z_prev - stats::qnorm(0.975))  # closer = higher
)
y <- cases$changed

# ---- Metrics ----------------------------------------------------------------

auc <- function(score, y) {
  r <- rank(score)
  n1 <- sum(y); n0 <- sum(!y)
  (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
brier <- function(p, y) mean((p - y)^2)
calibration <- function(p, y) {
  lp <- stats::qlogis(pmin(pmax(p, 1e-6), 1 - 1e-6))
  fit <- stats::glm(y ~ lp, family = stats::binomial())
  unname(stats::coef(fit))
}

# Review-grouped cross-validated logistic model on the simple features: the
# honest "simple rules combined" comparator.
cv_logistic <- function(formula, data, groups, folds = 10L) {
  ug <- unique(groups)
  fold <- (order(order(vapply(ug, function(g) {
    strtoi(substr(tools::sha256sum(bytes = charToRaw(paste0("cv:", g))), 1, 7), 16L)
  }, integer(1)))) %% folds) + 1L
  names(fold) <- ug
  out <- numeric(nrow(data))
  for (k in seq_len(folds)) {
    test <- fold[groups] == k
    fit <- stats::glm(formula, data = data[!test, ], family = stats::binomial())
    out[test] <- stats::predict(fit, data[test, ], type = "response")
  }
  out
}
feat <- data.frame(
  y = y,
  dist = abs(z_prev - stats::qnorm(0.975)),
  lgrow = log(pred$n_growth),
  lk = log(cases$k_new),
  kprev = log(cases$k_prev),
  sig = cases$sig_prev,
  lp = stats::qlogis(pmin(pmax(pred$p_cross, 1e-6), 1 - 1e-6))
)
pred$simple_model <- cv_logistic(y ~ dist * sig + lgrow + lk + kprev, feat,
                                 cases$review_id)
pred$simple_plus_pcross <- cv_logistic(y ~ dist * sig + lgrow + lk + kprev + lp,
                                       feat, cases$review_id)
pred$pcross_recalibrated <- cv_logistic(y ~ lp, feat, cases$review_id)

# ---- Report -----------------------------------------------------------------

subsets <- list(
  all = rep(TRUE, nrow(cases)),
  gain_exclusion = cases$direction == "gain_exclusion",
  lose_exclusion = cases$direction == "lose_exclusion",
  one_new_study = cases$k_new == 1L,
  efficacy = cases$outcome_group == "efficacy"
)
cat(sprintf("Development cases: %d (%d status changes, %.1f%%)\n\n",
            nrow(cases), sum(y), 100 * mean(y)))
cat("AUC by predictor and subset\n")
tab <- sapply(subsets, function(s) sapply(pred, function(p) auc(p[s], y[s])))
print(round(tab, 3))

probs <- c("p_cross", "p_cross_att50", "pcross_recalibrated", "simple_model",
           "simple_plus_pcross")
cat("\nProbability predictors: Brier score, calibration intercept and slope\n")
cal <- t(sapply(probs, function(nm) {
  c(brier = brier(pred[[nm]], y), calibration(pred[[nm]], y),
    mean_pred = mean(pred[[nm]]))
}))
colnames(cal) <- c("brier", "cal_intercept", "cal_slope", "mean_predicted")
print(round(cal, 3))
cat(sprintf("Reference Brier (always predict the base rate): %.3f\n",
            brier(mean(y), y)))

cat("\np_cross calibration by decile (predicted vs observed)\n")
dec <- cut(pred$p_cross, unique(stats::quantile(pred$p_cross, 0:10 / 10)),
           include.lowest = TRUE)
print(round(cbind(n = table(dec),
                  predicted = tapply(pred$p_cross, dec, mean),
                  observed = tapply(y, dec, mean)), 3))

saveRDS(cbind(cases[, c("case_id", "review_id", "direction", "changed")], pred),
        file.path("analysis", "data", "benchmark-development.rds"))
