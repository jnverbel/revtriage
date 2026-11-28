#' Bidirectional Predictive Threshold-Crossing Probability (Pre-Extraction)
#'
#' Computes the exact analytical probability that pooling newly identified
#' candidate trials of sample sizes `n_new` with a completed [baseline_review()]
#' will reverse the baseline review's status relative to `decision_threshold` —
#' either moving an inconclusive confidence interval to exclude the threshold,
#' or attenuating/reversing an already-significant confidence interval so that
#' it re-includes (or crosses) the threshold.
#'
#' Unlike Barrowman et al. (2003) and Sutton et al. (2007), which are undefined
#' whenever the baseline meta-analysis is already statistically significant
#' (91% of unselected historical cuts in `staleness`), `p_cross_threshold()` is
#' defined symmetrically on 100% of comparative reviews and requires only
#' pre-extraction trial sample sizes rather than extracted study effect sizes.
#' It incorporates both random-effects predictive uncertainty (`se^2 + tau2`)
#' following Higgins, Thompson and Spiegelhalter (2009) and optional
#' time-dependent dissemination attenuation (`attenuation`) following Xing et al.
#' (2026).
#'
#' @param baseline An object of class `"baseline_review"`.
#' @param n_new Numeric vector of participant sample sizes (`>= 2`) for each
#'   candidate new study. An empty vector (`numeric(0)`) returns a crossing
#'   probability of `0`.
#' @param attenuation Number in `[0, 1]` shrinking the expected effect of future
#'   studies towards `baseline$decision_threshold` to represent classical
#'   time-lag attenuation (`0` = consistent predictive prior centred at
#'   `baseline$yi`; `0.5` = 50% shrinkage towards the threshold; `1` = null/threshold-centred
#'   future trials).
#'
#' @return A list with components:
#'   * `p_cross`: exact predictive probability in `[0, 1]` that the updated
#'     `(1 - alpha)` confidence interval changes threshold-exclusion status.
#'   * `direction`: `"lose_exclusion"` when `baseline$excludes_threshold` is
#'     `TRUE`, or `"gain_exclusion"` when `FALSE`.
#'   * `k_growth`: relative increase in study count `length(n_new) / k_prev`.
#'   * `n_growth`: relative increase in total participants `sum(n_new) / n_prev`.
#'   * `effective_weight_share`: share of updated random-effects inverse-variance
#'     weight contributed by the candidate studies (`W_new / (W_0 + W_new)`).
#'   * `se_updated`: anticipated standard error of the updated pooled estimate.
#' @export
#'
#' @examples
#' # Already-significant baseline review (where Barrowman and Sutton return NA):
#' sig_rev <- baseline_review(yi = log(0.75), se = 0.11, k_prev = 6L,
#'                            n_prev = 1800, measure = "RR", tau2 = 0.01)
#' p_cross_threshold(sig_rev, n_new = c(600, 900), attenuation = 0.5)
p_cross_threshold <- function(baseline, n_new, attenuation = 0) {
  if (!inherits(baseline, "baseline_review")) {
    stop("`baseline` must be a `baseline_review` object.", call. = FALSE)
  }
  attenuation <- check_scalar_number(attenuation, "attenuation",
                                     lower = 0, upper = 1)
  if (length(n_new) == 0L) {
    return(list(
      p_cross = 0,
      direction = if (baseline$excludes_threshold) "lose_exclusion" else "gain_exclusion",
      k_growth = 0,
      n_growth = 0,
      effective_weight_share = 0,
      se_updated = baseline$se
    ))
  }
  if (!is.numeric(n_new) || anyNA(n_new) || any(!is.finite(n_new)) ||
      any(n_new < 2)) {
    stop("`n_new` must be a numeric vector of finite sample sizes >= 2.",
         call. = FALSE)
  }

  w0 <- 1 / (baseline$se^2)
  # Effective baseline per-study sampling variance implied by se, k_prev, tau2:
  v_bar0 <- max(1e-8, baseline$k_prev * (baseline$se^2) - baseline$tau2)
  n_bar0 <- baseline$n_prev / baseline$k_prev
  c_unit <- n_bar0 * v_bar0

  v_new <- c_unit / as.double(n_new)
  w_j <- 1 / (v_new + baseline$tau2)
  w_new <- sum(w_j)
  w_tot <- w0 + w_new
  se_upd <- 1 / sqrt(w_tot)

  theta0 <- baseline$yi
  thresh <- baseline$decision_threshold
  mu_future <- thresh + (1 - attenuation) * (theta0 - thresh)

  # Marginal predictive distribution of updated pooled estimate:
  # Y_bar_new ~ N(mu_future, se_0^2 + 1 / w_new)
  mu_upd <- (w0 * theta0 + w_new * mu_future) / w_tot
  sd_upd <- (w_new / w_tot) * sqrt(baseline$se^2 + 1 / w_new)

  z_crit <- stats::qnorm(1 - baseline$alpha / 2)
  upper_bound <- thresh + z_crit * se_upd
  lower_bound <- thresh - z_crit * se_upd

  if (!baseline$excludes_threshold) {
    direction <- "gain_exclusion"
    p_upper <- stats::pnorm(upper_bound, mean = mu_upd, sd = sd_upd,
                            lower.tail = FALSE)
    p_lower <- stats::pnorm(lower_bound, mean = mu_upd, sd = sd_upd,
                            lower.tail = TRUE)
    p_cross <- p_upper + p_lower
  } else {
    direction <- "lose_exclusion"
    if (theta0 > thresh) {
      # Baseline excludes threshold above; loses exclusion if theta_upd <= upper_bound
      p_cross <- stats::pnorm(upper_bound, mean = mu_upd, sd = sd_upd,
                              lower.tail = TRUE)
    } else {
      # Baseline excludes threshold below; loses exclusion if theta_upd >= lower_bound
      p_cross <- stats::pnorm(lower_bound, mean = mu_upd, sd = sd_upd,
                              lower.tail = FALSE)
    }
  }

  p_cross <- min(1, max(0, as.double(p_cross)))

  list(
    p_cross = p_cross,
    direction = direction,
    k_growth = length(n_new) / baseline$k_prev,
    n_growth = sum(n_new) / baseline$n_prev,
    effective_weight_share = w_new / w_tot,
    se_updated = se_upd
  )
}
