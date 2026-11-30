# Study-level crossing probability (candidate of round 7). Sourced by
# 13-study-level-formula.R and 14-validation-pass.R; see the first for the
# description of the model.
#
#   yi, vi, ni  effects, variances and sample sizes of the baseline studies
#   n_new       sample sizes of the new studies
#   beta_ab     Beta prior on the true I2
#   mix         zero-mean normal mixture on the signal-to-noise ratio (p, s2)
#   contam      share and scale of discordant new evidence
# Returns c(p = probability of a status change, sig0 = baseline status).

Z <- stats::qnorm(0.975)
N_RHO <- 30L; N_Y <- 81L; N_Q <- 5L
RHO <- (seq_len(N_RHO) - 0.5) / N_RHO * 0.999
U_NODE <- c(-sqrt(3), 0, sqrt(3)); U_W <- c(1, 4, 1) / 6   # 3-point Gauss-Hermite

p_study <- function(yi, vi, ni, n_new, beta_ab, mix, contam, u_spread = TRUE) {
  k <- length(yi); m <- length(n_new)
  w <- 1 / vi; W0 <- sum(w); yfe <- sum(w * yi) / W0
  q <- sum(w * (yi - yfe)^2)
  c0 <- W0 - sum(w^2) / W0
  s2 <- (k - 1) / c0                                   # typical within-study variance
  tau2_dl <- max(0, (q - (k - 1)) / c0)
  wr <- 1 / (vi + tau2_dl)
  sig0 <- abs(sum(wr * yi) / sum(wr)) > Z / sqrt(sum(wr))
  tt <- s2 * RHO / (1 - RHO)
  eq <- (k - 1) + c0 * tt
  vq <- 2 * (k - 1) + 4 * c0 * tt +
    2 * (sum(w^2) - 2 * sum(w^3) / W0 + sum(w^2)^2 / W0^2) * tt^2
  # (Q floored: identical baseline effects give Q = 0 and an infinite density)
  w_rho <- stats::dgamma(max(q, 1e-6), shape = eq^2 / vq, rate = eq / vq) *
    stats::dbeta(RHO, beta_ab[1], beta_ab[2])
  w_rho <- w_rho / sum(w_rho)
  lu <- log(ni * vi)
  u_sd <- if (u_spread) stats::mad(lu) / sqrt(m) else 0
  if (!is.finite(u_sd)) u_sd <- 0
  shr <- mix$s2 / (mix$s2 + 1)
  total <- 0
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
      # finer grid near the centre, where almost all the mass is
      g <- stats::qnorm((seq_len(N_Y) - 0.5) / N_Y)
      yb <- sort(c(mean(mean_j) + g * max(sd_j), lo + (seq_len(20) - 0.5) / 20 * (hi - lo)))
      edges <- c(yb[1] - (yb[2] - yb[1]) / 2, (yb[-1] + yb[-length(yb)]) / 2,
                 yb[length(yb)] + (yb[length(yb)] - yb[length(yb) - 1]) / 2)
      cdf <- vapply(edges, function(u) {
        sum(pw * ((1 - contam[1]) * stats::pnorm(u, mean_j, sd_j) +
                    contam[1] * stats::pnorm(u, mean_j, contam[2] * sd_j)))
      }, 0)
      wy <- diff(cdf)
      if (m == 1L) { qw <- 0; wq <- 1 } else {
        e <- (m - 1) + cq * tau2
        vv <- 2 * (m - 1) + 4 * cq * tau2 + 2 * (S2 - 2 * S3 / Wf + S2^2 / Wf^2) * tau2^2
        qw <- stats::qgamma((seq_len(N_Q) - 0.5) / N_Q, shape = e^2 / vv, rate = e / vv)
        wq <- rep(1 / N_Q, N_Q)
      }
      q_upd <- as.vector(outer(q + between * (yb - yfe)^2, qw, "+"))
      t_upd <- pmax(0, (q_upd - (k + m - 1L)) / cc)
      base_w <- 1 / outer(t_upd, vi, "+")
      new_w <- rowSums(1 / outer(t_upd, v, "+"))
      tot <- rowSums(base_w) + new_w
      mu_upd <- (as.vector(base_w %*% yi) + new_w * rep(yb, length(qw))) / tot
      changed <- (abs(mu_upd) > Z / sqrt(tot)) != sig0
      total <- total + (if (u_sd == 0) 1 else U_W[a]) * w_rho[r] *
        sum(as.vector(wy %o% wq) * changed)
    }
  }
  c(p = total, sig0 = sig0)
}
