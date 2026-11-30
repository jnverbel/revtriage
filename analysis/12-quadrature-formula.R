# Development experiment (round 6): a simulation-free version of the reference
# model of 11-reference-simulation.R (Beta prior on the true I2, normal-mixture
# prior on the signal-to-noise ratio, DerSimonian-Laird re-estimation of the
# heterogeneity in the update).
#
# Idea. Conditional on the true heterogeneity, collapse the new studies into
# their fixed-effect pooled estimate ybar. The updated Cochran's Q is then
#   Q_upd = Q_prev + Q_within_new + (ybar - y0)^2 * w0 * Wf / (w0 + Wf)
# so the re-estimated heterogeneity, the updated estimate and its interval are
# deterministic given (ybar, Q_within_new). ybar is a normal mixture; the
# within-new Q is approximated by a gamma matched to its exact mean and
# variance (Biggerstaff and Tweedie, Stat Med 1997, equations 5 and 7). The
# probability is a low-dimensional numerical integral: exact for one new study
# up to grid error, approximate for several (new studies enter the updated
# estimate through ybar with their total random-effects weight).
#
# Run from the repository root:  Rscript analysis/12-quadrature-formula.R

ref <- readRDS(file.path("analysis", "data", "reference-simulation-development.rds"))
x <- readRDS(file.path("analysis", "data", "cases-development.rds"))
stopifnot(all(x$set == "development"), length(ref$sim_beta_mix) == nrow(x))
y <- x$changed
Z <- stats::qnorm(0.975)
N_RHO <- 60L; N_Y <- 161L; N_Q <- 9L
RHO <- (seq_len(N_RHO) - 0.5) / N_RHO * 0.999
sizes <- lapply(strsplit(x$n_new, ";", fixed = TRUE), as.numeric)

p_quad <- function(y0, se0, k, n_prev, tau2_hat, q, n_new, sig0,
                   beta_ab = ref$beta_ab, mix = ref$mix, contam = c(0, 1)) {
  # contam = c(share, scale): with probability `share` the new pooled estimate
  # is discordant, its predictive standard deviation multiplied by `scale`.
  m <- length(n_new)
  s2 <- max(k * se0^2 - tau2_hat, 1e-10)
  v <- s2 * (n_prev / k) / n_new
  wf <- 1 / v; Wf <- sum(wf); w0 <- k / s2
  S1 <- Wf; S2 <- sum(wf^2); S3 <- sum(wf^3)
  cq <- S1 - S2 / S1                         # 0 when m == 1
  sw <- w0 + Wf; cc <- sw - (k / s2^2 + S2) / sw
  between <- w0 * Wf / sw
  w_rho <- stats::dchisq(q * (1 - RHO), df = k - 1L) * (1 - RHO) *
    stats::dbeta(RHO, beta_ab[1], beta_ab[2])
  w_rho <- w_rho / sum(w_rho)
  total <- 0
  for (r in seq_len(N_RHO)) {
    tau2 <- s2 * RHO[r] / (1 - RHO[r])
    var0 <- (s2 + tau2) / k
    shr <- mix$s2 / (mix$s2 + 1)
    pw <- mix$p * stats::dnorm(y0 / sqrt(var0), 0, sqrt(mix$s2 + 1)); pw <- pw / sum(pw)
    noise <- 1 / Wf + tau2 * S2 / S1^2       # var(ybar | mu)
    sd_j <- sqrt(var0 * shr + noise); mean_j <- y0 * shr
    span <- if (contam[1] > 0) 4 * contam[2] else 5
    lo <- min(mean_j - span * sd_j); hi <- max(mean_j + span * sd_j)
    yb <- lo + (seq_len(N_Y) - 0.5) / N_Y * (hi - lo)
    wy <- vapply(yb, function(u) {
      sum(pw * ((1 - contam[1]) * stats::dnorm(u, mean_j, sd_j) +
                  contam[1] * stats::dnorm(u, mean_j, contam[2] * sd_j)))
    }, 0)
    wy <- wy / sum(wy)
    if (m == 1L) {
      qw <- 0; wq <- 1
    } else {
      eq <- (m - 1) + cq * tau2
      vq <- 2 * (m - 1) + 4 * cq * tau2 + 2 * (S2 - 2 * S3 / S1 + S2^2 / S1^2) * tau2^2
      qw <- stats::qgamma((seq_len(N_Q) - 0.5) / N_Q, shape = eq^2 / vq, rate = eq / vq)
      wq <- rep(1 / N_Q, N_Q)
    }
    q_upd <- outer(q + between * (yb - y0)^2, qw, "+")       # N_Y x N_Q
    t_upd <- pmax(0, (q_upd - (k + m - 1L)) / cc)
    wb <- k / (s2 + t_upd)
    wn <- matrix(rowSums(1 / outer(as.vector(t_upd), v, "+")), nrow = N_Y)
    tot <- wb + wn
    sig <- abs((wb * y0 + wn * yb) / tot) > Z / sqrt(tot)
    total <- total + w_rho[r] * sum((wy %o% wq) * (sig != sig0))
  }
  total
}
run <- function(...) vapply(seq_len(nrow(x)), function(i) {
  p_quad(x$yi_prev[i], x$se_prev[i], x$k_prev[i], x$n_prev[i], x$tau2_prev[i],
         x$q_prev[i], sizes[[i]], x$sig_prev[i], ...)
}, numeric(1))

# ---- Discordant new evidence: share and scale by maximum likelihood ---------
# Fitted to the observed pooled estimate of the new studies (not to the status
# change): the predictive density of that estimate under the model, with a
# contaminated-normal tail.

builder <- new.env()
sys.source(file.path("analysis", "02-build-cases.R"), envir = builder)
d <- builder$load_studies()
d <- d[d$ma %in% x$case_id, , drop = FALSE]
rows <- split(seq_len(nrow(d)), d$ma)
ybar_new <- vapply(seq_len(nrow(x)), function(i) {
  s <- d[rows[[x$case_id[i]]], , drop = FALSE]
  new <- s$study.year > x$cut_year[i] &
    s$study.year <= x$cut_year[i] + builder$CFG$window_years
  sum(s$yi[new] / s$sei[new]^2) / sum(1 / s$sei[new]^2)
}, numeric(1))
components <- function(i) {
  k <- x$k_prev[i]; y0 <- x$yi_prev[i]; n_new <- sizes[[i]]
  s2 <- max(k * x$se_prev[i]^2 - x$tau2_prev[i], 1e-10)
  wf <- 1 / (s2 * (x$n_prev[i] / k) / n_new)
  w_rho <- stats::dchisq(x$q_prev[i] * (1 - RHO), df = k - 1L) * (1 - RHO) *
    stats::dbeta(RHO, ref$beta_ab[1], ref$beta_ab[2])
  w_rho <- w_rho / sum(w_rho)
  tau2 <- s2 * RHO / (1 - RHO); var0 <- (s2 + tau2) / k
  shr <- ref$mix$s2 / (ref$mix$s2 + 1)
  pw <- vapply(seq_along(shr), function(j) {
    ref$mix$p[j] * stats::dnorm(y0 / sqrt(var0), 0, sqrt(ref$mix$s2[j] + 1))
  }, var0)
  pw <- pw / rowSums(pw)
  noise <- 1 / sum(wf) + tau2 * sum(wf^2) / sum(wf)^2
  list(w = as.vector(w_rho * pw), mean = rep(y0 * shr, each = N_RHO),
       sd = as.vector(sqrt(outer(var0, shr) + noise)), y = ybar_new[i])
}
comp <- lapply(seq_len(nrow(x)), components)
nll <- function(par) {
  share <- stats::plogis(par[1]); scale <- 1 + exp(par[2])
  -sum(vapply(comp, function(cc) {
    log(sum(cc$w * ((1 - share) * stats::dnorm(cc$y, cc$mean, cc$sd) +
                      share * stats::dnorm(cc$y, cc$mean, scale * cc$sd))) + 1e-300)
  }, numeric(1)))
}
fit <- stats::optim(c(-2, 1), nll)
contam <- c(stats::plogis(fit$par[1]), 1 + exp(fit$par[2]))
cat(sprintf("discordant new evidence: share %.3f, scale %.2f; log-likelihood gain %.1f\n",
            contam[1], contam[2], nll(c(-30, 0)) - fit$value))

p <- run()
p_heavy <- run(contam = contam)
saveRDS(list(quadrature = p, quadrature_heavy = p_heavy, contam = contam),
        file.path("analysis", "data", "quadrature-development.rds"))

auc <- function(score, y) {
  r <- rank(score); n1 <- sum(y); n0 <- sum(!y)
  (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
# Calibration error by deciles: mean absolute gap between predicted and
# observed frequency. Unlike the logistic slope it does not depend on how
# near-zero probabilities are clipped.
ece <- function(p, y) {
  d <- cut(rank(p, ties.method = "first"), 10)
  mean(abs(tapply(p, d, mean) - tapply(y, d, mean)))
}
one <- x$k_new == 1L; gain <- !x$sig_prev
sim <- ref$sim_beta_mix
cat(sprintf("quadrature vs simulation: correlation %.4f; mean abs diff %.4f (one new study %.4f, several %.4f); max %.3f\n",
            stats::cor(p, sim), mean(abs(p - sim)), mean(abs(p - sim)[one]),
            mean(abs(p - sim)[!one]), max(abs(p - sim))))
V <- list(formula_integrated = ref$formula_integrated, simulation = sim,
          quadrature = p, quadrature_heavy = p_heavy)
print(round(t(sapply(V, function(s) {
  c(auc = auc(s, y), auc_gain = auc(s[gain], y[gain]), auc_lose = auc(s[!gain], y[!gain]),
    brier = mean((s - y)^2), ece = ece(s, y), ece_gain = ece(s[gain], y[gain]),
    ece_lose = ece(s[!gain], y[!gain]), pred_gain = mean(s[gain]), pred_lose = mean(s[!gain]),
    below_0.001 = mean(s < 1e-3), obs_there = mean(y[s < 1e-3]))
})), 4))
cat(sprintf("observed: gain %.3f, lose %.3f\n", mean(y[gain]), mean(y[!gain])))
cat("\ndeciles, predicted / observed\n")
for (nm in c("formula_integrated", "quadrature_heavy")) for (g in list(gain, !gain)) {
  s <- V[[nm]][g]; dd <- cut(rank(s, ties.method = "first"), 10)
  cat(sprintf("%-19s %s: %s\n", nm, if (identical(g, gain)) "gain" else "lose",
              paste(sprintf("%.3f/%.3f", tapply(s, dd, mean), tapply(y[g], dd, mean)), collapse = " ")))
}
