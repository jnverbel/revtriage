# Feasibility (third paper): the study-level calculation of lib-study-level.R
# with the updated analysis generalised from "DerSimonian-Laird + Wald" to the
# analyses RevMan offers since 2025.
#
#   estimator  "DL" or "REML" for the between-study variance
#   rule       "wald"      Wald-type interval
#              "hk"        Hartung-Knapp-Sidik-Jonkman interval
#              "cochrane"  Cochrane's decision tree: HKSJ when the estimated
#                          between-study variance is above zero and there are
#                          more than two studies, Wald-type otherwise
#
# The generative model (posterior of the true heterogeneity, shrunken true
# effect, variance of the new studies, discordant tail) is unchanged. What
# changes is the deterministic update given the pooled estimate `yb` of the
# new studies and their internal Q:
#
#   - REML has no explicit form: it is the global maximiser of the restricted
#     likelihood, found at every grid point, all points at once, by the solver
#     of the package (reml_solve() in R/status-change.R);
#   - HKSJ and REML need sums over the new studies with random-effects weights
#     (and squared weights). Given only `yb` and Q, those sums are replaced by
#     Q times the ratio of their expectations (exact for one new study and for
#     new studies of equal size).
#
# The same quantities give the prediction interval that RevMan reports
# (Handbook, section 10.10.4.3): estimate +/- multiplier x sqrt(tau2 + SE^2),
# with the multiplier and the standard error of the confidence interval in
# use (standard normal and Wald-type, or t with k - 1 degrees of freedom and
# HKSJ). Its status is whether it excludes zero.
#
# Returns a named vector with the probability of a status change of the
# confidence interval under each rule and of the prediction interval under
# each rule, and the baseline status of each.

source(file.path("analysis", "lib-study-level.R"))
# The REML solver is the one of the package (R/status-change.R).
for (f in c("utils.R", "status-change.R")) source(file.path("R", f))
RULES <- c("wald", "hk", "cochrane")
EVENTS <- c(RULES, paste0("pi_", RULES))

# REML, one row per data set. `Y`: rows x studies; `V`: vector of
# within-study variances or a matrix of the same shape.
reml_rows <- function(Y, V) {
  if (!is.matrix(Y)) Y <- matrix(Y, nrow = 1L)
  if (!is.matrix(V)) V <- matrix(V, nrow(Y), ncol(Y), byrow = TRUE)
  w <- 1 / V; sw <- rowSums(w)
  parts <- function(tau, loglik) {
    w <- 1 / (V + tau); sw <- rowSums(w); mu <- rowSums(w * Y) / sw; w2 <- rowSums(w^2)
    list(score = rowSums(w^2 * (Y - mu)^2) - (sw - w2 / sw),
         loglik = if (loglik) -(rowSums(log(V + tau)) + log(sw) + rowSums(w * (Y - mu)^2)) / 2)
  }
  reml_solve(parts, (ncol(Y) - 1) / (sw - rowSums(w^2) / sw))
}

# Status of the pooled interval relative to zero under each rule, one row per
# data set.
status_rows <- function(Y, V, tau) {
  if (!is.matrix(Y)) Y <- matrix(Y, nrow = 1L)
  if (!is.matrix(V)) V <- matrix(V, nrow(Y), ncol(Y), byrow = TRUE)
  K <- ncol(Y)
  w <- 1 / (V + tau); sw <- rowSums(w); mu <- rowSums(w * Y) / sw
  v_hk <- rowSums(w * (Y - mu)^2) / ((K - 1) * sw)
  t_crit <- stats::qt(0.975, K - 1)
  wald <- abs(mu) > Z / sqrt(sw)
  hk <- abs(mu) > t_crit * sqrt(v_hk)
  pi_wald <- abs(mu) > Z * sqrt(tau + 1 / sw)
  pi_hk <- abs(mu) > t_crit * sqrt(tau + v_hk)
  use_hk <- tau > 0 & K > 2L
  cbind(wald = wald, hk = hk, cochrane = ifelse(use_hk, hk, wald),
        pi_wald = pi_wald, pi_hk = pi_hk, pi_cochrane = ifelse(use_hk, pi_hk, pi_wald),
        z = mu * sqrt(sw), t = mu / sqrt(v_hk), tau = tau)
}
tau_dl <- function(y, v) {
  w <- 1 / v; sw <- sum(w)
  max(0, (sum(w * (y - sum(w * y) / sw)^2) - (length(y) - 1)) / (sw - sum(w^2) / sw))
}
# Distance to the critical value as a predictor of the comparators, capped. A
# baseline whose studies agree exactly has no finite t statistic.
cap_distance <- function(v) ifelse(is.finite(v), pmin(v, 50), 50)
analyse <- function(y, v, estimator) {
  tau <- if (estimator == "DL") tau_dl(y, v) else reml_rows(y, v)
  status_rows(y, v, tau)[1L, ]
}

p_rule <- function(yi, vi, ni, n_new, beta_ab, mix, contam, estimator = c("DL", "REML")) {
  estimator <- match.arg(estimator)
  k <- length(yi); m <- length(n_new); K <- k + m
  w <- 1 / vi; W0 <- sum(w); yfe <- sum(w * yi) / W0
  q <- sum(w * (yi - yfe)^2)
  c0 <- W0 - sum(w^2) / W0
  s2 <- (k - 1) / c0
  sig0 <- analyse(yi, vi, estimator)[EVENTS] == 1
  tt <- s2 * RHO / (1 - RHO)
  eq <- (k - 1) + c0 * tt
  vq <- 2 * (k - 1) + 4 * c0 * tt +
    2 * (sum(w^2) - 2 * sum(w^3) / W0 + sum(w^2)^2 / W0^2) * tt^2
  w_rho <- stats::dgamma(max(q, 1e-6), shape = eq^2 / vq, rate = eq / vq) *
    stats::dbeta(RHO, beta_ab[1], beta_ab[2])
  w_rho <- w_rho / sum(w_rho)
  lu <- log(ni * vi)
  u_sd <- stats::mad(lu) / sqrt(m)
  if (!is.finite(u_sd)) u_sd <- 0
  shr <- mix$s2 / (mix$s2 + 1)
  t_crit <- stats::qt(0.975, K - 1)
  total <- stats::setNames(numeric(length(EVENTS)), EVENTS)
  for (a in seq_along(U_NODE)) {
    if (u_sd == 0 && a != 2L) next
    v <- exp(stats::median(lu) + u_sd * U_NODE[a]) / n_new
    wf <- 1 / v; Wf <- sum(wf); S2 <- sum(wf^2); S3 <- sum(wf^3)
    cq <- Wf - S2 / Wf
    sw <- W0 + Wf; cc <- sw - (sum(w^2) + S2) / sw
    between <- W0 * Wf / sw
    for (r in seq_len(N_RHO)) {
      tau2 <- tt[r]
      wre <- 1 / (vi + tau2); var0 <- 1 / sum(wre); y0 <- sum(wre * yi) * var0
      pw <- mix$p * stats::dnorm(y0 / sqrt(var0), 0, sqrt(mix$s2 + 1)); pw <- pw / sum(pw)
      sd_j <- sqrt(var0 * shr + 1 / Wf + tau2 * S2 / Wf^2); mean_j <- y0 * shr
      span <- 4 * contam[2]
      lo <- min(mean_j - span * sd_j); hi <- max(mean_j + span * sd_j)
      g <- stats::qnorm((seq_len(N_Y) - 0.5) / N_Y)
      yb <- sort(c(mean(mean_j) + g * max(sd_j), lo + (seq_len(20) - 0.5) / 20 * (hi - lo)))
      edges <- c(yb[1] - (yb[2] - yb[1]) / 2, (yb[-1] + yb[-length(yb)]) / 2,
                 yb[length(yb)] + (yb[length(yb)] - yb[length(yb) - 1]) / 2)
      cdf <- vapply(edges, function(u) {
        sum(pw * ((1 - contam[1]) * stats::pnorm(u, mean_j, sd_j) +
                    contam[1] * stats::pnorm(u, mean_j, contam[2] * sd_j)))
      }, 0)
      wy <- diff(cdf)
      if (m == 1L) { qw <- 0; wq <- 1; e_new <- 0; e_sum <- 1 } else {
        e <- (m - 1) + cq * tau2
        vv <- 2 * (m - 1) + 4 * cq * tau2 + 2 * (S2 - 2 * S3 / Wf + S2^2 / Wf^2) * tau2^2
        qw <- stats::qgamma((seq_len(N_Q) - 0.5) / N_Q, shape = e^2 / vv, rate = e / vv)
        wq <- rep(1 / N_Q, N_Q)
        # Expected squared deviation of each new study from their pooled estimate.
        sj <- v + tau2
        e_new <- sj * (1 - 2 * wf / Wf) + sum(wf^2 * sj) / Wf^2
        e_sum <- sum(wf * e_new)
      }
      ybg <- rep(yb, length(qw)); qg <- rep(qw, each = length(yb))
      wt <- as.vector(wy %o% wq)
      # Sums over the new studies at a between-study variance `tau` (vector).
      new_sums <- function(tau) {
        wn <- 1 / outer(tau, v, "+")
        list(w1 = rowSums(wn), w2 = rowSums(wn^2), w3 = rowSums(wn^3),
             ss1 = qg * as.vector(wn %*% e_new) / e_sum,
             ss2 = qg * as.vector(wn^2 %*% e_new) / e_sum)
      }
      t_upd <- pmax(0, (q + between * (ybg - yfe)^2 + qg - (K - 1L)) / cc)
      if (estimator == "REML") {
        yi_all <- matrix(yi, length(ybg), k, byrow = TRUE)
        parts <- function(tau, loglik) {
          bw <- 1 / outer(tau, vi, "+"); n <- new_sums(tau)
          sw_all <- rowSums(bw) + n$w1
          mu <- (as.vector(bw %*% yi) + n$w1 * ybg) / sw_all
          w2 <- rowSums(bw^2) + n$w2
          dev_base <- (yi_all - mu)^2
          list(score = rowSums(bw^2 * dev_base) + n$ss2 + n$w2 * (ybg - mu)^2 - (sw_all - w2 / sw_all),
               loglik = if (loglik) (rowSums(log(bw)) + rowSums(log(1 / outer(tau, v, "+"))) - log(sw_all) -
                                       rowSums(bw * dev_base) - n$ss1 - n$w1 * (ybg - mu)^2) / 2)
        }
        t_upd <- reml_solve(parts, rep((K - 1L) / cc, length(ybg)))
      }
      bw <- 1 / outer(t_upd, vi, "+"); n <- new_sums(t_upd)
      sw_all <- rowSums(bw) + n$w1
      mu <- (as.vector(bw %*% yi) + n$w1 * ybg) / sw_all
      ss <- rowSums(bw * (matrix(yi, length(mu), k, byrow = TRUE) - mu)^2) + n$ss1 + n$w1 * (ybg - mu)^2
      v_hk <- ss / ((K - 1) * sw_all)
      use_hk <- t_upd > 0
      wald <- abs(mu) > Z / sqrt(sw_all)
      hk <- abs(mu) > t_crit * sqrt(v_hk)
      pi_wald <- abs(mu) > Z * sqrt(t_upd + 1 / sw_all)
      pi_hk <- abs(mu) > t_crit * sqrt(t_upd + v_hk)
      status <- cbind(wald, hk, ifelse(use_hk, hk, wald), pi_wald, pi_hk, ifelse(use_hk, pi_hk, pi_wald))
      weight <- (if (u_sd == 0) 1 else U_W[a]) * w_rho[r]
      total <- total + weight * colSums(wt * (status != matrix(sig0, nrow(status), length(EVENTS), byrow = TRUE)))
    }
  }
  c(total, sig0 = sig0)
}

# The commit a run is made from. A sealed set is opened only from a checkout
# of that commit without uncommitted changes to tracked files, so that the
# output can be tied to the registered code.
run_commit <- function(sealed) {
  git <- function(args) tryCatch(suppressWarnings(system2("git", args, stdout = TRUE, stderr = FALSE)), error = function(e) NA_character_)
  commit <- git(c("rev-parse", "HEAD")); changed <- git(c("status", "--porcelain", "--untracked-files=no"))
  known <- length(commit) == 1L && !is.na(commit) && !anyNA(changed)
  if (sealed && (!known || length(changed))) {
    stop("the sealed sets are opened from the registered commit, with no uncommitted change: commit or discard the changes first", call. = FALSE)
  }
  cat(sprintf("commit %s%s\n", if (known) commit else "unknown", if (known && length(changed)) ", with uncommitted changes" else ""))
  if (known) commit else NA_character_
}
