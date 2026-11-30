# Confidence intervals for the main comparison, by bootstrap of whole reviews.
#
# Validation set: every score is fixed in advance. The crossing probability has
# no fitted parameter; the simple logistic model is fitted on development only;
# the Takwoingi equation uses its published coefficients (weight ratio from
# sample sizes, the information available before extraction).
#
# Run from the repository root:
#   Rscript analysis/08-intervals.R

B <- 2000L
set.seed(20261128)

formula_env <- new.env()
invisible(utils::capture.output(
  suppressWarnings(sys.source(file.path("analysis", "05-integrated-formula.R"),
                              envir = formula_env))
))
p_change <- formula_env$p_change
auc <- formula_env$auc
calib <- formula_env$calib

read_set <- function(name) {
  x <- readRDS(file.path("analysis", "data", sprintf("cases-%s.rds", name)))
  stopifnot(all(x$set == name))
  sizes <- lapply(strsplit(x$n_new, ";", fixed = TRUE), as.numeric)
  x$p_point <- x$p_int <- x$wr <- NA_real_
  for (i in seq_len(nrow(x))) {
    a <- list(x$yi_prev[i], x$se_prev[i], x$k_prev[i], x$n_prev[i],
              x$tau2_prev[i], x$q_prev[i], sizes[[i]], x$sig_prev[i])
    x$p_int[i] <- do.call(p_change, a)
    x$p_point[i] <- do.call(p_change, c(a, list(integrate = FALSE)))
    s2 <- max(x$k_prev[i] * x$se_prev[i]^2 - x$tau2_prev[i], 1e-10)
    v_new <- s2 * (x$n_prev[i] / x$k_prev[i]) / sizes[[i]]
    x$wr[i] <- sum(1 / (v_new + x$tau2_prev[i])) * x$se_prev[i]^2
  }
  x$dist <- abs(abs(x$yi_prev / x$se_prev) - stats::qnorm(0.975))
  x$lgrow <- log(x$n_new_total / x$n_prev)
  x$lk <- log(x$k_new)
  x$kprev <- log(x$k_prev)
  x
}
dev <- read_set("development")
val <- read_set("validation")
simple <- suppressWarnings(stats::glm(changed ~ dist * sig_prev + lgrow + lk + kprev,
                                      family = stats::binomial(), data = dev))
val$p_simple <- stats::predict(simple, val, type = "response")
val$p_tak <- stats::plogis(0.1207 + 0.4101 * log(val$wr) + 0.1836 * val$k_new)

stat <- function(x) {
  y <- x$changed
  gain <- x$direction == "gain_exclusion"
  a <- c(integrated = auc(x$p_int, y), point = auc(x$p_point, y),
         simple = auc(x$p_simple, y), takwoingi = auc(x$p_tak, y),
         closeness = auc(-x$dist, y))
  c(setNames(a, paste0("auc_", names(a))),
    diff_int_simple = unname(a["integrated"] - a["simple"]),
    diff_int_point = unname(a["integrated"] - a["point"]),
    diff_int_takwoingi = unname(a["integrated"] - a["takwoingi"]),
    diff_int_closeness = unname(a["integrated"] - a["closeness"]),
    auc_int_gain = auc(x$p_int[gain], y[gain]),
    auc_int_lose = auc(x$p_int[!gain], y[!gain]),
    slope_int = calib(x$p_int, y)[2], slope_point = calib(x$p_point, y)[2],
    slope_simple = calib(x$p_simple, y)[2],
    slope_int_gain = calib(x$p_int[gain], y[gain])[2],
    slope_int_lose = calib(x$p_int[!gain], y[!gain])[2],
    brier_int = mean((x$p_int - y)^2), brier_simple = mean((x$p_simple - y)^2),
    diff_brier = mean((x$p_int - y)^2) - mean((x$p_simple - y)^2),
    obs_minus_pred_int = mean(y) - mean(x$p_int))
}
rows <- split(seq_len(nrow(val)), val$review_id)
est <- stat(val)
boot <- suppressWarnings(replicate(B, {
  stat(val[unlist(rows[sample.int(length(rows), replace = TRUE)]), ])
}))
ci <- t(apply(boot, 1, stats::quantile, c(0.025, 0.975)))
cat(sprintf("validation: %d cases, %d reviews, %d changes; %d bootstrap samples of reviews\n",
            nrow(val), length(rows), sum(val$changed), B))
print(round(cbind(estimate = est, ci), 3))
saveRDS(list(estimate = est, ci = ci), file.path("analysis", "data", "intervals-validation.rds"))
