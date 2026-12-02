#' Empirical Priors for the Study-Level Status-Change Probability
#'
#' Returns the hyperparameters used by [p_status_change()]. They were estimated
#' once, on the development half of a review-level split of Cochrane
#' meta-analyses (study-level data of Schwab, Kreiliger and Held, 2021), and
#' are fixed in the package:
#'
#' * `i2_beta`: shape parameters of a Beta prior on the true proportion of
#'   between-study variance (the true I-squared), fitted by marginal likelihood
#'   of Cochran's Q.
#' * `snr_mix`: a zero-mean normal mixture on the signal-to-noise ratio of the
#'   pooled effect (proportions `p` and variances `s2`), the construction of
#'   van Zwet, Schwab and Senn (2021) <doi:10.1002/sim.9173> applied to pooled
#'   estimates instead of single trials. It shrinks the expected effect of
#'   future studies towards the null, more strongly for weak baselines.
#' * `discordant`: share of updates in which the new evidence is discordant,
#'   and the factor by which its predictive standard deviation is inflated.
#'
#' The first two differ between binary outcomes and the rest, as published
#' heterogeneity priors do. Only baseline meta-analyses entered their
#' estimation; `discordant` was fitted to the pooled estimate of the new
#' studies, not to the status change.
#'
#' @param outcome `"binary"` for meta-analyses of binary outcomes (odds, risk
#'   or hazard ratios on the log scale) or `"other"` (continuous and generic
#'   inverse-variance outcomes).
#'
#' @return A list with components `i2_beta`, `snr_mix` and `discordant`.
#' @export
#'
#' @examples
#' status_change_priors("binary")
status_change_priors <- function(outcome = c("binary", "other")) {
  outcome <- match.arg(outcome)
  discordant <- c(share = 0.02028628539, scale = 4.92833513695)
  switch(outcome,
    binary = list(
      i2_beta = c(1.102619556, 3.049364878),
      snr_mix = list(p = c(0.48342309746, 0.46777942357, 0.04879747896),
                     s2 = c(0.4973699389, 6.6303479816, 44.7130776648)),
      discordant = discordant
    ),
    other = list(
      i2_beta = c(1.225823642, 1.178202813),
      snr_mix = list(p = c(0.758111930609, 0.238155202439, 0.003732866952),
                     s2 = c(3.768965958, 18.974195961, 252.082413556)),
      discordant = discordant
    )
  )
}

#' Probability that an Update Changes the Status of a Meta-Analysis
#'
#' Computes, before any data are extracted from the new studies, the
#' probability that adding them to an existing random-effects meta-analysis
#' changes whether its confidence interval excludes `decision_threshold`.
#' The existing meta-analysis enters study by study (the figures of its
#' published forest plot); the new studies enter by sample size only.
#'
#' The calculation follows every step of the updated analysis, including the
#' re-estimation of the between-study variance, without simulation:
#'
#' 1. The true between-study variance is uncertain. Its posterior combines a
#'    Beta prior on the true I-squared with the likelihood of Cochran's Q,
#'    approximated by a gamma distribution matched to its exact mean and
#'    variance (Biggerstaff and Tweedie, 1997).
#' 2. Given that variance, the true pooled effect has a mixture-normal
#'    posterior that shrinks the observed estimate towards the null.
#' 3. The variance of a new study is its sample size scaled by the typical
#'    per-participant variance of the existing studies, with log-normal
#'    uncertainty equal to their own spread.
#' 4. The new studies are collapsed into their fixed-effect pooled estimate.
#'    Given that estimate and their internal Q, the updated Q, the re-estimated
#'    between-study variance, the updated estimate and its interval are
#'    deterministic, so the probability is a low-dimensional numerical
#'    integral. It is exact for one new study up to grid error and approximate
#'    for several.
#'
#' The idea of predicting a change of statistical significance from the sizes
#' of the new studies is due to Sutton et al. (2009)
#' <doi:10.1016/j.jclinepi.2008.04.005>, who computed it by simulation with a
#' fixed heterogeneity variance.
#'
#' @param yi Numeric vector of study effects of the existing meta-analysis on
#'   the analysis scale (log scale for ratio measures). At least two studies.
#' @param sei Numeric vector of their strictly positive standard errors.
#' @param ni Numeric vector of their sample sizes (`>= 2`).
#' @param n_new Numeric vector of sample sizes (`>= 2`) of the new studies. An
#'   empty vector returns a probability of `0`.
#' @param outcome `"binary"` or `"other"`; selects the default priors.
#' @param decision_threshold Decision boundary on the analysis scale. Defaults
#'   to `0`, the null value.
#' @param alpha Two-sided significance level in `(0, 1)`. Defaults to `0.05`.
#' @param priors Hyperparameters as returned by [status_change_priors()].
#' @param estimator Estimator of the between-study variance used by the
#'   existing and the updated analysis: `"DL"` (DerSimonian-Laird, the
#'   default) or `"REML"` (restricted maximum likelihood, the current default
#'   of RevMan).
#' @param interval Confidence interval of the pooled estimate: `"wald"` (the
#'   default), `"hksj"` (Hartung-Knapp-Sidik-Jonkman, untruncated, as RevMan
#'   computes it) or `"cochrane"`, the decision tree of the Cochrane Handbook
#'   (section 10.10.4.4): Hartung-Knapp-Sidik-Jonkman when the estimated
#'   between-study variance is above zero and there are more than two studies,
#'   Wald-type otherwise. The rule is applied to the existing analysis and,
#'   again, to the updated one.
#'
#' @section Other analyses than DerSimonian-Laird with a Wald-type interval:
#' The model of the future studies does not depend on how the meta-analysis
#' is analysed; only the last step does. Restricted maximum likelihood has no
#' explicit form: the estimate is the global maximiser of the restricted
#' likelihood, found numerically at every point of the grid (the likelihood
#' can have two local maxima when one study is far from the rest). It and
#' the Hartung-Knapp-Sidik-Jonkman interval need sums over the
#' new studies with random-effects weights, which their pooled estimate and
#' internal Q do not determine; each is replaced by Q times the ratio of its
#' expectation to that of Q. This is exact for one new study and for new
#' studies of equal size. The priors were estimated once and are the same for
#' every analysis.
#'
#' @return A list with components:
#'   * `p_change`: probability in `[0, 1]` that the updated interval changes
#'     threshold-exclusion status.
#'   * `direction`: `"lose_exclusion"` when the existing interval excludes the
#'     threshold, `"gain_exclusion"` otherwise.
#'   * `baseline`: the existing analysis (`estimate`, `se`, `tau2`, `q`, `i2`,
#'     `excludes_threshold`, and the `interval` it used, `"wald"` or
#'     `"hksj"`). With the Hartung-Knapp-Sidik-Jonkman interval `se` is its
#'     standard error, to be used with a t quantile on `k - 1` degrees of
#'     freedom.
#'   * `k_growth`, `n_growth`: relative increase in studies and participants.
#' @export
#'
#' @examples
#' # Five existing trials (log odds ratios) and two new trials known by size:
#' p_status_change(
#'   yi = c(-0.42, -0.10, -0.35, 0.05, -0.28),
#'   sei = c(0.21, 0.18, 0.30, 0.25, 0.16),
#'   ni = c(180, 240, 90, 130, 310),
#'   n_new = c(400, 150),
#'   outcome = "binary"
#' )
#'
#' # The same update analysed as the Cochrane Handbook now recommends:
#' p_status_change(
#'   yi = c(-0.42, -0.10, -0.35, 0.05, -0.28),
#'   sei = c(0.21, 0.18, 0.30, 0.25, 0.16),
#'   ni = c(180, 240, 90, 130, 310),
#'   n_new = c(400, 150),
#'   outcome = "binary",
#'   estimator = "REML",
#'   interval = "cochrane"
#' )$p_change
p_status_change <- function(yi, sei, ni, n_new,
                            outcome = c("binary", "other"),
                            decision_threshold = 0,
                            alpha = 0.05,
                            priors = status_change_priors(outcome),
                            estimator = c("DL", "REML"),
                            interval = c("wald", "hksj", "cochrane")) {
  outcome <- match.arg(outcome)
  estimator <- match.arg(estimator)
  interval <- match.arg(interval)
  s <- status_change_setup(yi, sei, ni, n_new, decision_threshold, alpha, priors,
                           estimator, interval)
  m <- length(s$n_new)
  if (m == 0L) {
    return(list(p_change = 0, direction = s$direction, baseline = s$baseline,
                k_growth = 0, n_growth = 0))
  }
  p <- status_change_integral(
    yi = s$yi, vi = s$vi, ni = s$ni, n_new = s$n_new, q = s$q, c0 = s$c0,
    w = s$w, w_sum = s$w_sum, y_fixed = s$y_fixed,
    excludes = s$baseline$excludes_threshold, threshold = s$threshold,
    z_crit = s$z_crit, priors = s$priors, estimator = estimator,
    interval = interval, alpha = s$alpha
  )
  list(
    p_change = min(1, max(0, p)),
    direction = s$direction,
    baseline = s$baseline,
    k_growth = m / length(s$yi),
    n_growth = sum(s$n_new) / sum(s$ni)
  )
}

#' Probabilities of Several Changes in an Updated Meta-Analysis
#'
#' [p_status_change()] follows the whole updated analysis, so the joint
#' distribution of the updated estimate and its standard error is available
#' before any data are extracted. This function reads that distribution for
#' changes other than a change of statistical significance. The model, the
#' priors and the numerical integral are those of [p_status_change()]; nothing
#' is fitted to these events.
#'
#' All events refer to the DerSimonian-Laird random-effects estimate and to
#' the null value `0` on the analysis scale. When the existing estimate is
#' exactly `0`, any movement counts as a shift and as a sign reversal.
#'
#' @inheritParams p_status_change
#' @param shift Relative movement of the estimate that counts as a material
#'   shift, as a proportion of its existing size. Defaults to `0.5`, the
#'   quantitative signal of Shojania et al. (2007)
#'   <doi:10.7326/0003-4819-147-4-200708210-00179>.
#'
#' @return A list with components:
#'   * `probabilities`: named numeric vector with the probability that
#'     `status` changes (the value of [p_status_change()]), that the estimate
#'     moves by at least `shift` of its size (`shift`), that the updated
#'     estimate falls outside the existing confidence interval
#'     (`outside_interval`), that it changes sign (`reversal`), and of
#'     `status` or `shift` (`any_signal`).
#'   * `baseline`: the existing analysis, as in [p_status_change()].
#'   * `k_growth`, `n_growth`: relative increase in studies and participants.
#' @export
#'
#' @examples
#' p_update_changes(
#'   yi = c(-0.42, -0.10, -0.35, 0.05, -0.28),
#'   sei = c(0.21, 0.18, 0.30, 0.25, 0.16),
#'   ni = c(180, 240, 90, 130, 310),
#'   n_new = c(400, 150),
#'   outcome = "binary"
#' )
p_update_changes <- function(yi, sei, ni, n_new,
                             outcome = c("binary", "other"),
                             shift = 0.5,
                             alpha = 0.05,
                             priors = status_change_priors(outcome)) {
  outcome <- match.arg(outcome)
  shift <- check_scalar_number(shift, "shift", lower = 0, strict_lower = TRUE)
  s <- status_change_setup(yi, sei, ni, n_new, 0, alpha, priors)
  events <- c("status", "shift", "outside_interval", "reversal", "any_signal")
  m <- length(s$n_new)
  if (m == 0L) {
    return(list(probabilities = stats::setNames(numeric(length(events)), events),
                baseline = s$baseline, k_growth = 0, n_growth = 0))
  }
  est0 <- s$baseline$estimate
  half_width <- s$z_crit * s$baseline$se
  excludes <- s$baseline$excludes_threshold
  event <- function(est, se) {
    status <- (abs(est) > s$z_crit * se) != excludes
    moved <- abs(est - est0) >= shift * abs(est0)
    cbind(status, moved, abs(est - est0) > half_width,
          sign(est) != sign(est0), status | moved)
  }
  p <- status_change_integral(
    yi = s$yi, vi = s$vi, ni = s$ni, n_new = s$n_new, q = s$q, c0 = s$c0,
    w = s$w, w_sum = s$w_sum, y_fixed = s$y_fixed, excludes = excludes,
    threshold = 0, z_crit = s$z_crit, priors = s$priors, event = event
  )
  list(
    probabilities = stats::setNames(pmin(1, pmax(0, p)), events),
    baseline = s$baseline,
    k_growth = m / length(s$yi),
    n_growth = sum(s$n_new) / sum(s$ni)
  )
}

# Input checks and the existing analysis, shared by p_status_change() and
# p_update_changes().
status_change_setup <- function(yi, sei, ni, n_new, decision_threshold, alpha, priors,
                                estimator = "DL", interval = "wald") {
  check_study_vector(yi, "yi")
  check_study_vector(sei, "sei", lower = 0, strict_lower = TRUE)
  check_study_vector(ni, "ni", lower = 2)
  k <- length(yi)
  if (k < 2L) {
    stop("The existing meta-analysis needs at least two studies.", call. = FALSE)
  }
  if (length(sei) != k || length(ni) != k) {
    stop("`yi`, `sei` and `ni` must have the same length.", call. = FALSE)
  }
  decision_threshold <- check_scalar_number(decision_threshold, "decision_threshold")
  alpha <- check_scalar_number(alpha, "alpha", lower = 0, upper = 1,
                               strict_lower = TRUE, strict_upper = TRUE)
  priors <- check_status_priors(priors)
  if (length(n_new) > 0L) check_study_vector(n_new, "n_new", lower = 2)

  yi <- as.double(yi); vi <- as.double(sei)^2; ni <- as.double(ni)
  z_crit <- stats::qnorm(1 - alpha / 2)
  w <- 1 / vi
  w_sum <- sum(w)
  y_fixed <- sum(w * yi) / w_sum
  q <- sum(w * (yi - y_fixed)^2)
  c0 <- w_sum - sum(w^2) / w_sum
  tau2_dl <- max(0, (q - (k - 1)) / c0)
  tau2 <- if (estimator == "REML") reml_tau2(yi, vi) else tau2_dl
  w_re <- 1 / (vi + tau2)
  estimate <- sum(w_re * yi) / sum(w_re)
  se <- sqrt(1 / sum(w_re))
  hksj <- interval == "hksj" ||
    (interval == "cochrane" && k > 2L && tau2 > 0)
  if (hksj) {
    se <- sqrt(sum(w_re * (yi - estimate)^2) / ((k - 1) * sum(w_re)))
    crit <- stats::qt(1 - alpha / 2, k - 1L)
  } else {
    crit <- z_crit
  }
  excludes <- abs(estimate - decision_threshold) > crit * se
  list(
    yi = yi, vi = vi, ni = ni, n_new = as.double(n_new), w = w, w_sum = w_sum,
    y_fixed = y_fixed, q = q, c0 = c0, z_crit = z_crit, alpha = alpha,
    threshold = decision_threshold, priors = priors,
    baseline = list(
      estimate = estimate, se = se, tau2 = tau2, q = q,
      i2 = if (q > 0) max(0, (q - (k - 1)) / q) else 0,
      excludes_threshold = excludes,
      interval = if (hksj) "hksj" else "wald"
    ),
    direction = if (excludes) "lose_exclusion" else "gain_exclusion"
  )
}

REML_MAX_ITER <- 100L
# Between-study variances scanned for stationary points, as multiples of the
# typical within-study variance: zero and four points per decade over eight
# decades.
REML_SCAN <- c(0, 10^seq(-4, 4, by = 0.25))

# Restricted maximum likelihood estimate of the between-study variance, for
# one or several meta-analyses at once: the global maximiser of the
# restricted likelihood over non-negative values.
#
# `parts(tau2, loglik)` returns, at a vector of between-study variances, the
# restricted score and, when `loglik` is `TRUE`, the restricted
# log-likelihood. `scale` is the typical within-study variance.
#
# The restricted likelihood can have two local maxima (typically zero and a
# large value, when one study is far from the rest), and Fisher scoring
# truncated at zero can oscillate without settling or converge very slowly.
# The estimate is therefore defined without reference to an iteration: the
# score is scanned, each change of sign from positive to negative brackets a
# local maximum, each is located inside its bracket by the Illinois variant
# of the method of false position, and the one with the highest likelihood
# is returned; zero is a candidate when the score at zero is not positive.
reml_solve <- function(parts, scale) {
  n <- length(scale)
  scan <- outer(scale, REML_SCAN)
  score <- vapply(seq_along(REML_SCAN), function(j) parts(scan[, j], FALSE)$score, numeric(n))
  if (n == 1L) score <- matrix(score, nrow = 1L)
  # Beyond the scan the score is negative unless the data are extreme.
  last <- ncol(scan)
  for (it in seq_len(60L)) {
    up <- score[, last] > 0
    if (!any(up)) break
    scan <- cbind(scan, ifelse(up, 2 * scan[, last], scan[, last])); last <- last + 1L
    score <- cbind(score, parts(scan[, last], FALSE)$score)
  }
  peak <- score[, -last, drop = FALSE] > 0 & score[, -1L, drop = FALSE] <= 0
  # Root of the score between `a` (score `fa` > 0) and `b` (score `fb` <= 0).
  refine <- function(rows, a, b, fa, fb) {
    root <- b
    open <- fb < 0
    for (it in seq_len(REML_MAX_ITER)) {
      if (!any(open)) break
      x <- ifelse(open, (a * fb - b * fa) / (fb - fa), root)
      at <- rep(0, n); at[rows] <- x
      fx <- parts(at, FALSE)$score[rows]
      same <- fx * fb > 0                    # the root is still between a and x
      a <- ifelse(open & !same, b, a); fa <- ifelse(open & !same, fb, ifelse(open, fa / 2, fa))
      b <- ifelse(open, x, b); fb <- ifelse(open, fx, fb)
      root <- ifelse(open, x, root)
      open <- open & fx != 0 & abs(b - a) > 1e-13 * pmax(abs(b), scale[rows])
    }
    root
  }
  n_peak <- rowSums(peak)
  zero <- score[, 1L] <= 0
  best <- rep(0, n); best_ll <- rep(-Inf, n)
  several <- any(n_peak + zero > 1L)
  if (several) best_ll[zero] <- parts(rep(0, n), TRUE)$loglik[zero]
  for (slot in seq_len(max(n_peak))) {
    rows <- which(n_peak >= slot)
    at <- vapply(rows, function(i) which(peak[i, ])[slot], 1L)
    found <- refine(rows, scan[cbind(rows, at)], scan[cbind(rows, at + 1L)],
                    score[cbind(rows, at)], score[cbind(rows, at + 1L)])
    if (!several) { best[rows] <- found; next }
    cand <- rep(0, n); cand[rows] <- found
    ll <- parts(cand, TRUE)$loglik[rows]
    better <- ll > best_ll[rows]
    best[rows[better]] <- found[better]; best_ll[rows[better]] <- ll[better]
  }
  best
}

# Expected squared deviation of each new study from the fixed-effect pooled
# estimate of the new studies, given their variances and the true
# between-study variance. Weighted by the fixed-effect weights these add up
# to the expectation of their internal Q.
expected_new_deviation <- function(v_new, tau2) {
  wf <- 1 / v_new; wf_sum <- sum(wf)
  s_new <- v_new + tau2
  s_new * (1 - 2 * wf / wf_sum) + sum(wf^2 * s_new) / wf_sum^2
}

# Restricted maximum likelihood estimate of the between-study variance of one
# meta-analysis.
reml_tau2 <- function(yi, vi) {
  parts <- function(tau2, loglik) {
    w <- 1 / (vi + tau2); sw <- sum(w); mu <- sum(w * yi) / sw
    list(score = sum(w^2 * (yi - mu)^2) - (sw - sum(w^2) / sw),
         loglik = if (loglik) -(sum(log(vi + tau2)) + log(sw) + sum(w * (yi - mu)^2)) / 2)
  }
  k <- length(yi); w <- 1 / vi
  reml_solve(parts, (k - 1) / (sum(w) - sum(w^2) / sum(w)))
}

# Grid sizes of the numerical integral. Changing them changes results in the
# third decimal; they are part of the frozen definition of the method.
STATUS_GRID <- list(
  n_rho = 30L,   # true I-squared
  n_centre = 81L, n_tail = 20L,   # pooled estimate of the new studies
  n_q = 5L,      # internal Q of the new studies
  u_node = c(-sqrt(3), 0, sqrt(3)), u_weight = c(1, 4, 1) / 6   # Gauss-Hermite
)

status_change_integral <- function(yi, vi, ni, n_new, q, c0, w, w_sum, y_fixed,
                                   excludes, threshold, z_crit, priors,
                                   event = NULL, estimator = "DL",
                                   interval = "wald", alpha = 0.05) {
  # `event(estimate, se)` returns a logical matrix with one column per event
  # of the updated analysis; by default, the change of status. It is only
  # defined for the DerSimonian-Laird analysis with a Wald-type interval.
  classic <- estimator == "DL" && interval == "wald"
  if (!is.null(event) && !classic) {
    stop("`event` needs the DerSimonian-Laird analysis with a Wald-type interval.",
         call. = FALSE)
  }
  g <- STATUS_GRID
  k <- length(yi); m <- length(n_new)
  rho <- (seq_len(g$n_rho) - 0.5) / g$n_rho * 0.999
  s2_typical <- (k - 1) / c0
  tau2_grid <- s2_typical * rho / (1 - rho)

  # Posterior of the true heterogeneity: Beta prior x gamma likelihood of Q.
  q_mean <- (k - 1) + c0 * tau2_grid
  q_var <- 2 * (k - 1) + 4 * c0 * tau2_grid +
    2 * (sum(w^2) - 2 * sum(w^3) / w_sum + sum(w^2)^2 / w_sum^2) * tau2_grid^2
  # Q is floored: identical effects give Q = 0 and an infinite gamma density.
  w_rho <- stats::dgamma(max(q, 1e-6), shape = q_mean^2 / q_var,
                         rate = q_mean / q_var) *
    stats::dbeta(rho, priors$i2_beta[1], priors$i2_beta[2])
  w_rho <- w_rho / sum(w_rho)

  mix <- priors$snr_mix
  shrink <- mix$s2 / (mix$s2 + 1)
  share <- priors$discordant[[1]]; scale <- priors$discordant[[2]]
  log_unit <- log(ni * vi)                 # per-participant variance
  unit_sd <- stats::mad(log_unit) / sqrt(m)
  if (!is.finite(unit_sd)) unit_sd <- 0
  centre_nodes <- stats::qnorm((seq_len(g$n_centre) - 0.5) / g$n_centre)
  tail_nodes <- (seq_len(g$n_tail) - 0.5) / g$n_tail
  t_crit <- stats::qt(1 - alpha / 2, k + m - 1L)

  total <- 0
  for (a in seq_along(g$u_node)) {
    if (unit_sd == 0 && a != 2L) next
    v_new <- exp(stats::median(log_unit) + unit_sd * g$u_node[a]) / n_new
    wf <- 1 / v_new
    wf_sum <- sum(wf); wf_2 <- sum(wf^2); wf_3 <- sum(wf^3)
    c_new <- wf_sum - wf_2 / wf_sum
    w_all <- w_sum + wf_sum
    c_all <- w_all - (sum(w^2) + wf_2) / w_all
    between <- w_sum * wf_sum / w_all
    for (r in seq_len(g$n_rho)) {
      tau2 <- tau2_grid[r]
      w_true <- 1 / (vi + tau2)
      var0 <- 1 / sum(w_true)
      y0 <- sum(w_true * yi) * var0
      # Posterior of the true effect: mixture, shrunk towards the null.
      pw <- mix$p * stats::dnorm(y0 / sqrt(var0), 0, sqrt(mix$s2 + 1))
      pw <- pw / sum(pw)
      mean_j <- y0 * shrink
      sd_j <- sqrt(var0 * shrink + 1 / wf_sum + tau2 * wf_2 / wf_sum^2)
      # Grid for the pooled estimate of the new studies: fine in the centre,
      # coarse over the discordant tail.
      lo <- min(mean_j - 4 * scale * sd_j); hi <- max(mean_j + 4 * scale * sd_j)
      yb <- sort(c(mean(mean_j) + centre_nodes * max(sd_j),
                   lo + tail_nodes * (hi - lo)))
      n_yb <- length(yb)
      edges <- c(yb[1] - (yb[2] - yb[1]) / 2, (yb[-1] + yb[-n_yb]) / 2,
                 yb[n_yb] + (yb[n_yb] - yb[n_yb - 1]) / 2)
      cdf <- vapply(edges, function(u) {
        sum(pw * ((1 - share) * stats::pnorm(u, mean_j, sd_j) +
                    share * stats::pnorm(u, mean_j, scale * sd_j)))
      }, 0)
      wy <- diff(cdf)
      if (m == 1L) {
        q_new <- 0; wq <- 1
      } else {
        e <- (m - 1) + c_new * tau2
        vv <- 2 * (m - 1) + 4 * c_new * tau2 +
          2 * (wf_2 - 2 * wf_3 / wf_sum + wf_2^2 / wf_sum^2) * tau2^2
        q_new <- stats::qgamma((seq_len(g$n_q) - 0.5) / g$n_q,
                               shape = e^2 / vv, rate = e / vv)
        wq <- rep(1 / g$n_q, g$n_q)
      }
      # The update, deterministic given (yb, q_new).
      q_upd <- as.vector(outer(q + between * (yb - y_fixed)^2, q_new, "+"))
      tau2_upd <- pmax(0, (q_upd - (k + m - 1L)) / c_all)
      weight <- if (unit_sd == 0) 1 else g$u_weight[a]
      if (classic) {
        base_w <- 1 / outer(tau2_upd, vi, "+")
        new_w <- rowSums(1 / outer(tau2_upd, v_new, "+"))
        w_tot <- rowSums(base_w) + new_w
        est_upd <- (as.vector(base_w %*% yi) + new_w * rep(yb, length(q_new))) / w_tot
        if (is.null(event)) {
          changed <- (abs(est_upd - threshold) > z_crit / sqrt(w_tot)) != excludes
          total <- total + weight * w_rho[r] * sum(as.vector(wy %o% wq) * changed)
        } else {
          changed <- event(est_upd, 1 / sqrt(w_tot))
          total <- total + weight * w_rho[r] * colSums(as.vector(wy %o% wq) * changed)
        }
        next
      }
      # Other analyses. Sums over the new studies with random-effects weights
      # are not determined by (yb, q_new): each is q_new times the ratio of
      # its expectation to that of q_new, given the true heterogeneity.
      yb_all <- rep(yb, length(q_new)); q_all <- rep(q_new, each = n_yb)
      if (m == 1L) {
        dev <- 0; dev_sum <- 1
      } else {
        dev <- expected_new_deviation(v_new, tau2)
        dev_sum <- sum(wf * dev)
      }
      yi_all <- matrix(yi, length(yb_all), k, byrow = TRUE)
      if (estimator == "REML") {
        parts <- function(t2, loglik) {
          base_w <- 1 / outer(t2, vi, "+")
          new_each <- 1 / outer(t2, v_new, "+")
          new_w <- rowSums(new_each); new_w2 <- rowSums(new_each^2)
          w_tot <- rowSums(base_w) + new_w
          est <- (as.vector(base_w %*% yi) + new_w * yb_all) / w_tot
          w2 <- rowSums(base_w^2) + new_w2
          dev_base <- (yi_all - est)^2
          list(score = rowSums(base_w^2 * dev_base) +
                 q_all * as.vector(new_each^2 %*% dev) / dev_sum +
                 new_w2 * (yb_all - est)^2 - (w_tot - w2 / w_tot),
               loglik = if (loglik) {
                 (rowSums(log(base_w)) + rowSums(log(new_each)) - log(w_tot) -
                    rowSums(base_w * dev_base) -
                    q_all * as.vector(new_each %*% dev) / dev_sum -
                    new_w * (yb_all - est)^2) / 2
               })
        }
        tau2_upd <- reml_solve(parts, rep((k + m - 1L) / c_all, length(yb_all)))
      }
      base_w <- 1 / outer(tau2_upd, vi, "+")
      new_each <- 1 / outer(tau2_upd, v_new, "+")
      new_w <- rowSums(new_each)
      w_tot <- rowSums(base_w) + new_w
      est_upd <- (as.vector(base_w %*% yi) + new_w * yb_all) / w_tot
      half <- z_crit / sqrt(w_tot)
      if (interval != "wald") {
        ss <- rowSums(base_w * (yi_all - est_upd)^2) +
          q_all * as.vector(new_each %*% dev) / dev_sum +
          new_w * (yb_all - est_upd)^2
        half_hksj <- t_crit * sqrt(ss / ((k + m - 1L) * w_tot))
        half <- if (interval == "hksj") half_hksj else {
          ifelse(tau2_upd > 0, half_hksj, half)
        }
      }
      changed <- (abs(est_upd - threshold) > half) != excludes
      total <- total + weight * w_rho[r] * sum(as.vector(wy %o% wq) * changed)
    }
  }
  total
}

check_study_vector <- function(x, name, lower = -Inf, strict_lower = FALSE) {
  if (!is.numeric(x) || length(x) == 0L || anyNA(x) || any(!is.finite(x))) {
    stop(sprintf("`%s` must be a non-empty numeric vector of finite values.", name),
         call. = FALSE)
  }
  if (strict_lower && any(x <= lower)) {
    stop(sprintf("`%s` must be strictly greater than %s.", name, format(lower)),
         call. = FALSE)
  }
  if (!strict_lower && any(x < lower)) {
    stop(sprintf("`%s` must be at least %s.", name, format(lower)), call. = FALSE)
  }
  invisible(x)
}

check_status_priors <- function(priors) {
  ok <- is.list(priors) &&
    is.numeric(priors$i2_beta) && length(priors$i2_beta) == 2L &&
    all(is.finite(priors$i2_beta)) && all(priors$i2_beta > 0) &&
    is.list(priors$snr_mix) && is.numeric(priors$snr_mix$p) &&
    is.numeric(priors$snr_mix$s2) &&
    length(priors$snr_mix$p) == length(priors$snr_mix$s2) &&
    length(priors$snr_mix$p) >= 1L &&
    all(is.finite(priors$snr_mix$p)) && all(priors$snr_mix$p >= 0) &&
    abs(sum(priors$snr_mix$p) - 1) < 1e-6 &&
    all(is.finite(priors$snr_mix$s2)) && all(priors$snr_mix$s2 > 0) &&
    is.numeric(priors$discordant) && length(priors$discordant) == 2L &&
    all(is.finite(priors$discordant)) &&
    priors$discordant[[1]] >= 0 && priors$discordant[[1]] < 1 &&
    priors$discordant[[2]] >= 1
  if (!ok) {
    stop("`priors` must have the structure returned by `status_change_priors()`.",
         call. = FALSE)
  }
  priors
}
