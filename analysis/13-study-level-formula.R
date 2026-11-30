# Development experiment (round 7): the simulation-free model of
# 12-quadrature-formula.R with the baseline entered study by study.
#
# Rounds 5 and 6 summarised the baseline review as "k studies of equal
# variance". That makes the re-estimated heterogeneity too rigid: cases the
# model called impossible changed status because one new study moved the
# DerSimonian-Laird estimate more than equal variances allow. The study-level
# results of the existing review are published in its forest plot, so using
# them is still pre-extraction triage (new studies enter by sample size only).
#
# Differences from round 6:
#   - Cochran's Q, the re-estimated heterogeneity and the updated estimate use
#     the actual baseline effects and variances (exact given the new pooled
#     estimate and the within-new Q)
#   - the likelihood of Q given the true heterogeneity is the gamma
#     approximation of Biggerstaff and Tweedie (1997)
#   - the variance of a new study is n-scaled from the baseline median of
#     n_i * v_i, with log-normal uncertainty whose spread is the baseline's own
#     spread of log(n_i * v_i)
# Hyperparameters. `shared`: reused from rounds 5-6 (fitted with the summary
# model, all outcomes together). `by_type`: Beta prior on the true I2 and
# signal-to-noise mixture refitted with the study-level likelihood, separately
# for binary outcomes and for the rest, as the published heterogeneity priors
# are (Turner 2012, Rhodes 2015). They use baselines only, never the outcome.
# The discordance tail is reused from round 6 in both.
#
# Run from the repository root:  Rscript analysis/13-study-level-formula.R

ref <- readRDS(file.path("analysis", "data", "reference-simulation-development.rds"))
quad <- readRDS(file.path("analysis", "data", "quadrature-development.rds"))
x <- readRDS(file.path("analysis", "data", "cases-development.rds"))
stopifnot(all(x$set == "development"))
y <- x$changed
source(file.path("analysis", "lib-study-level.R"))

builder <- new.env()
sys.source(file.path("analysis", "02-build-cases.R"), envir = builder)
d <- builder$load_studies()
d <- d[d$ma %in% x$case_id, , drop = FALSE]
rows <- split(seq_len(nrow(d)), d$ma)

base <- lapply(seq_len(nrow(x)), function(i) {
  s <- d[rows[[x$case_id[i]]], , drop = FALSE]
  prev <- s$study.year <= x$cut_year[i]
  new <- s$study.year > x$cut_year[i] &
    s$study.year <= x$cut_year[i] + builder$CFG$window_years
  list(yi = s$yi[prev], vi = s$sei[prev]^2, ni = s$n[prev],
       n_new = s$n[new][order(s$study.year[new])])
})
binary <- x$outcome_flag %in% c("DICH", "IPD")

# ---- Hyperparameters by outcome type -----------------------------------------

q_lik <- vapply(base, function(b) {              # rows: rho, columns: cases
  w <- 1 / b$vi; W0 <- sum(w); k <- length(w)
  q <- max(sum(w * (b$yi - sum(w * b$yi) / W0)^2), 1e-6)
  c0 <- W0 - sum(w^2) / W0
  tt <- (k - 1) / c0 * RHO / (1 - RHO)
  eq <- (k - 1) + c0 * tt
  vq <- 2 * (k - 1) + 4 * c0 * tt +
    2 * (sum(w^2) - 2 * sum(w^3) / W0 + sum(w^2)^2 / W0^2) * tt^2
  stats::dgamma(q, shape = eq^2 / vq, rate = eq / vq)
}, numeric(N_RHO))
fit_beta <- function(sel) {
  nll <- function(par) {
    -sum(log(colSums(q_lik[, sel, drop = FALSE] *
                       stats::dbeta(RHO, exp(par[1]), exp(par[2]))) + 1e-300))
  }
  exp(stats::optim(c(0, 0), nll)$par)
}
fit_mix <- function(z, J = 3L, iter = 500L) {
  sd <- stats::quantile(abs(z), seq(0.3, 0.95, length.out = J)) * 1.5 + 1
  p <- rep(1 / J, J)
  for (it in seq_len(iter)) {
    dens <- vapply(seq_len(J), function(j) p[j] * stats::dnorm(z, 0, sd[j]), z)
    r <- dens / rowSums(dens)
    p <- colMeans(r)
    sd <- pmax(1.0001, sqrt(colSums(r * z^2) / colSums(r)))
  }
  list(p = p, s2 = sd^2 - 1)
}
z0 <- x$yi_prev / x$se_prev
hyper <- lapply(list(binary = binary, other = !binary), function(sel) {
  list(beta_ab = fit_beta(sel), mix = fit_mix(z0[sel & is.finite(z0)]))
})
for (nm in names(hyper)) {
  h <- hyper[[nm]]
  cat(sprintf("%-6s: Beta(%.2f, %.2f) on I2 (mean %.2f); mixture proportions %s, SNR SDs %s\n",
              nm, h$beta_ab[1], h$beta_ab[2], h$beta_ab[1] / sum(h$beta_ab),
              paste(round(h$mix$p, 2), collapse = " "),
              paste(round(sqrt(h$mix$s2), 2), collapse = " ")))
}

run <- function(by_type, ...) t(vapply(seq_len(nrow(x)), function(i) {
  b <- base[[i]]
  h <- if (by_type) hyper[[if (binary[i]) "binary" else "other"]] else
    list(beta_ab = ref$beta_ab, mix = ref$mix)
  p_study(b$yi, b$vi, b$ni, b$n_new, beta_ab = h$beta_ab, mix = h$mix,
          contam = quad$contam, ...)
}, numeric(2)))
res <- run(by_type = FALSE)
stopifnot(all(res[, "sig0"] == x$sig_prev))      # same baseline status as the cases file
res_type <- run(by_type = TRUE)
saveRDS(list(study_level = res[, "p"], study_level_by_type = res_type[, "p"],
             hyper = hyper, contam = quad$contam),
        file.path("analysis", "data", "study-level-development.rds"))

auc <- function(score, y) {
  r <- rank(score); n1 <- sum(y); n0 <- sum(!y)
  (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
ece <- function(p, y) {
  dd <- cut(rank(p, ties.method = "first"), 10)
  mean(abs(tapply(p, dd, mean) - tapply(y, dd, mean)))
}
gain <- !x$sig_prev
bench <- readRDS(file.path("analysis", "data", "benchmark-development.rds"))
stopifnot(identical(bench$case_id, x$case_id), !anyNA(res[, "p"]))
V <- list(simple_model_cv = bench$simple_model,
          formula_integrated = ref$formula_integrated, summary_level = quad$quadrature_heavy,
          study_level = res[, "p"], study_level_by_type = res_type[, "p"])
print(round(t(sapply(V, function(s) {
  c(auc = auc(s, y), auc_gain = auc(s[gain], y[gain]), auc_lose = auc(s[!gain], y[!gain]),
    brier = mean((s - y)^2), ece = ece(s, y), ece_gain = ece(s[gain], y[gain]),
    ece_lose = ece(s[!gain], y[!gain]), pred_gain = mean(s[gain]), pred_lose = mean(s[!gain]),
    below_0.001 = mean(s < 1e-3), obs_there = mean(y[s < 1e-3]))
})), 4))
cat(sprintf("observed: gain %.3f, lose %.3f\n", mean(y[gain]), mean(y[!gain])))
cat("\ndeciles, predicted / observed\n")
for (g in list(gain, !gain)) {
  s <- V$study_level_by_type[g]; dd <- cut(rank(s, ties.method = "first"), 10)
  cat(sprintf("by_type %s: %s\n", if (identical(g, gain)) "gain" else "lose",
              paste(sprintf("%.3f/%.3f", tapply(s, dd, mean), tapply(y[g], dd, mean)), collapse = " ")))
}
cat("\nby outcome type, predicted / observed (shared -> by_type)\n")
for (g in list(gain, !gain)) for (b in c(TRUE, FALSE)) {
  sel <- g & binary == b
  cat(sprintf("%s %s: observed %.3f, shared %.3f, by_type %.3f\n",
              if (identical(g, gain)) "gain" else "lose", if (b) "binary" else "other",
              mean(y[sel]), mean(V$study_level[sel]), mean(V$study_level_by_type[sel])))
}
