# Simulation study of p_status_change() (ADEMP layout, Morris et al. 2019).
#
# Aims. (1) Check that the probability is calibrated when the data follow its
# own model. (2) Measure how it degrades under violations a reviewer would
# raise, and whether the fixed-heterogeneity calculation (the closed form of
# the approach of Sutton et al. 2009, `p_cross_threshold()`) degrades more.
#
# Data-generating mechanisms. A baseline of k studies and m new studies:
#   sizes      n_i log-normal (median 150, log-SD 0.8), at least 20
#   variance   v_i = 4 * u_i / n_i, u_i log-normal(0, unit_sd)
#   effects    y_i ~ N(theta_i, v_i), theta_i = mu + sqrt(tau2) * e_i
#   tau2       from the true I2 against the typical within-study variance
#   mu         signal-to-noise ratio of the baseline drawn from `snr`
# Scenarios vary one factor at a time around a base case and are crossed with
# k in {3, 6, 15}, true I2 in {0, 0.3, 0.6} and m in {1, 3}:
#   base        the model of the method: normal random effects, new studies
#               exchangeable with the old ones, mu from the "other" mixture
#   heavy       random effects with t3 tails (scaled to the same variance)
#   drift       the new studies are centred at 0.6 * mu (effects fade)
#   reversal    in 10% of updates the new studies are centred at -mu
#   strong      large true effects: signal-to-noise SD 6, no mass near zero
#   null        mu = 0 exactly
#   noisy_var   per-participant variance much more variable (unit_sd 0.8)
#   bigger      new studies four times larger
#   pub_bias    the existing studies are a selected sample: a non-significant
#               study is published with probability 0.3; the new ones are not
#               selected
#   rare_events binary data with a control risk of 5%: effects are log odds
#               ratios computed from 2x2 tables (0.5 added when a cell is
#               zero, studies without events redrawn), so the normal
#               approximation of the study effects fails; binary priors
# The base mechanism is also run with 6 and 10 new studies.
# Estimand. For each simulated update, whether the significance status of the
# DerSimonian-Laird Wald analysis changes.
# Methods. p_status_change() with its fixed "other" priors, and
# p_cross_threshold() fed with the baseline summary.
# Performance. Mean predicted minus observed frequency (with Monte Carlo
# standard error), decile error, AUC and Brier score, per scenario.
#
# Run from the repository root:
#   Rscript analysis/17-simulation-study.R [replicates per scenario, default 2000] [cores]

cli <- as.integer(commandArgs(trailingOnly = TRUE))
N_REP <- if (length(cli) >= 1L) cli[1] else 2000L
CORES <- if (length(cli) >= 2L) cli[2] else max(1L, parallel::detectCores() - 2L)
for (f in c("utils.R", "baseline-review.R", "predictive-crossing.R", "status-change.R")) {
  source(file.path("R", f))
}
Z <- stats::qnorm(0.975)
PRI <- status_change_priors("other")

dl <- function(y, v) {
  w <- 1 / v
  q <- sum(w * (y - sum(w * y) / sum(w))^2)
  tau2 <- max(0, (q - (length(y) - 1)) / (sum(w) - sum(w^2) / sum(w)))
  wr <- 1 / (v + tau2)
  list(mu = sum(wr * y) / sum(wr), se = sqrt(1 / sum(wr)), tau2 = tau2)
}

PRI_BIN <- status_change_priors("binary")
# One study with rare events: returns its log odds ratio and variance.
rare_study <- function(n, theta) {
  repeat {
    half <- max(10, round(n / 2))
    a <- stats::rbinom(1, half, stats::plogis(stats::qlogis(0.05) + theta))
    cc <- stats::rbinom(1, half, 0.05)
    if (a + cc > 0 && a + cc < 2 * half) break
  }
  adj <- if (a == 0 || cc == 0 || a == half || cc == half) 0.5 else 0
  c(log((a + adj) * (half - cc + adj) / ((half - a + adj) * (cc + adj))),
    1 / (a + adj) + 1 / (half - a + adj) + 1 / (cc + adj) + 1 / (half - cc + adj))
}
one_new_kind <- function(k, i2, m, kind) {
  size <- function(n) pmax(20, round(exp(stats::rnorm(n, log(150), 0.8))))
  rare <- kind == "rare_events"
  pri <- if (rare) PRI_BIN else PRI
  var_of <- function(n) if (rare) 4 / (n * 0.05 * 0.95) else 4 * exp(stats::rnorm(length(n), 0, 0.25)) / n
  n_ref <- size(k); v_ref <- var_of(n_ref); w <- 1 / v_ref
  tau2 <- (k - 1) / (sum(w) - sum(w^2) / sum(w)) * i2 / (1 - i2)
  mu <- stats::rnorm(1, 0, sqrt(sample(pri$snr_mix$s2, 1, prob = pri$snr_mix$p))) *
    sqrt(1 / sum(1 / (v_ref + tau2)))
  draw <- function(n) {
    theta <- mu + sqrt(tau2) * stats::rnorm(1)
    if (rare) return(rare_study(n, theta))
    v <- var_of(n)
    c(stats::rnorm(1, theta, sqrt(v)), v)
  }
  n0 <- numeric(0); y0 <- numeric(0); v0 <- numeric(0)
  while (length(y0) < k) {
    n <- size(1); r <- draw(n)
    if (kind == "pub_bias" && abs(r[1]) <= Z * sqrt(r[2]) && stats::runif(1) > 0.3) next
    n0 <- c(n0, n); y0 <- c(y0, r[1]); v0 <- c(v0, r[2])
  }
  n1 <- size(m); new <- vapply(n1, draw, numeric(2))
  b <- dl(y0, v0); u <- dl(c(y0, new[1, ]), c(v0, new[2, ]))
  sig0 <- abs(b$mu) > Z * b$se
  base <- baseline_review(yi = b$mu, se = b$se, k_prev = k, n_prev = sum(n0),
                          measure = if (rare) "OR" else "SMD", tau2 = b$tau2)
  c(changed = (abs(u$mu) > Z * u$se) != sig0, sig0 = sig0,
    p_new = p_status_change(y0, sqrt(v0), n0, n1, if (rare) "binary" else "other")$p_change,
    p_fixed = p_cross_threshold(base, n1)$p_cross)
}

one <- function(k, i2, m, kind) {
  if (kind %in% c("pub_bias", "rare_events")) return(one_new_kind(k, i2, m, kind))
  unit_sd <- if (kind == "noisy_var") 0.8 else 0.25
  size <- function(n, mult = 1) pmax(20, round(mult * exp(stats::rnorm(n, log(150), 0.8))))
  n0 <- size(k); n1 <- size(m, if (kind == "bigger") 4 else 1)
  v0 <- 4 * exp(stats::rnorm(k, 0, unit_sd)) / n0
  v1 <- 4 * exp(stats::rnorm(m, 0, unit_sd)) / n1
  w <- 1 / v0
  s2 <- (k - 1) / (sum(w) - sum(w^2) / sum(w))
  tau2 <- s2 * i2 / (1 - i2)
  se_true <- sqrt(1 / sum(1 / (v0 + tau2)))
  snr <- switch(kind,
    null = 0,
    strong = stats::rnorm(1, 0, 6),
    stats::rnorm(1, 0, sqrt(sample(PRI$snr_mix$s2, 1, prob = PRI$snr_mix$p)))
  )
  mu <- snr * se_true
  re <- function(n) if (kind == "heavy") stats::rt(n, 3) / sqrt(3) else stats::rnorm(n)
  mu_new <- switch(kind,
    drift = 0.6 * mu,
    reversal = if (stats::runif(1) < 0.1) -mu else mu,
    mu
  )
  y0 <- mu + sqrt(tau2) * re(k) + stats::rnorm(k, 0, sqrt(v0))
  y1 <- mu_new + sqrt(tau2) * re(m) + stats::rnorm(m, 0, sqrt(v1))
  b <- dl(y0, v0); u <- dl(c(y0, y1), c(v0, v1))
  sig0 <- abs(b$mu) > Z * b$se
  p_new <- p_status_change(y0, sqrt(v0), n0, n1, "other")$p_change
  base <- baseline_review(yi = b$mu, se = b$se, k_prev = k, n_prev = sum(n0),
                          measure = "SMD", tau2 = b$tau2)
  c(changed = (abs(u$mu) > Z * u$se) != sig0, sig0 = sig0, p_new = p_new,
    p_fixed = p_cross_threshold(base, n1)$p_cross)
}

auc <- function(score, y) {
  if (!any(y) || all(y)) return(NA_real_)
  r <- rank(score); n1 <- sum(y); n0 <- sum(!y)
  (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
ece <- function(p, y) {
  dd <- cut(rank(p, ties.method = "first"), 10)
  mean(abs(tapply(p, dd, mean) - tapply(y, dd, mean)))
}
grid <- expand.grid(
  kind = c("base", "heavy", "drift", "reversal", "strong", "null", "noisy_var", "bigger"),
  k = c(3L, 6L, 15L), i2 = c(0, 0.3, 0.6), m = c(1L, 3L),
  stringsAsFactors = FALSE
)
# Added after the first 144 scenarios; appended so that those keep their seeds.
grid <- rbind(
  grid,
  expand.grid(kind = c("pub_bias", "rare_events"), k = c(3L, 6L, 15L), i2 = c(0, 0.3, 0.6),
              m = c(1L, 3L), stringsAsFactors = FALSE),
  expand.grid(kind = "base", k = c(3L, 6L, 15L), i2 = c(0, 0.3, 0.6), m = c(6L, 10L),
              stringsAsFactors = FALSE)
)
scenario <- function(j) {
  g <- grid[j, ]
  set.seed(20261129L + j)
  r <- t(replicate(N_REP, one(g$k, g$i2, g$m, g$kind)))
  y <- r[, "changed"] == 1
  out <- function(p, tag) {
    stats::setNames(c(mean(p) - mean(y), ece(p, y), auc(p, y), mean((p - y)^2)),
                    paste0(c("gap_", "decile_", "auc_", "brier_"), tag))
  }
  c(observed = mean(y), mcse = sqrt(mean(y) * (1 - mean(y)) / N_REP),
    out(r[, "p_new"], "new"), out(r[, "p_fixed"], "fixed"))
}
started <- Sys.time()
res <- parallel::mclapply(seq_len(nrow(grid)), scenario, mc.cores = CORES)
ok <- vapply(res, is.numeric, logical(1))
if (!all(ok)) stop("scenarios failed: ", paste(which(!ok), collapse = ", "), call. = FALSE)
res <- cbind(grid, do.call(rbind, res))
saveRDS(res, file.path("analysis", "data", "simulation-study.rds"))
cat(sprintf("%d scenarios x %d replicates on %d cores in %.1f minutes\n", nrow(grid),
            N_REP, CORES, as.numeric(difftime(Sys.time(), started, units = "mins"))))

summarise <- function(d) {
  c(scenarios = nrow(d), observed = mean(d$observed),
    gap_new = mean(d$gap_new), worst_gap_new = d$gap_new[which.max(abs(d$gap_new))],
    decile_new = mean(d$decile_new), auc_new = mean(d$auc_new, na.rm = TRUE),
    gap_fixed = mean(d$gap_fixed), worst_gap_fixed = d$gap_fixed[which.max(abs(d$gap_fixed))],
    decile_fixed = mean(d$decile_fixed), auc_fixed = mean(d$auc_fixed, na.rm = TRUE))
}
cat("\nby mechanism (mean over k, I2 and m)\n")
print(round(t(sapply(split(res[res$m <= 3, ], res$kind[res$m <= 3]), summarise)), 3))
cat("\nbase mechanism with many new studies\n")
many <- res[res$kind == "base" & res$m >= 6, ]
print(round(t(sapply(split(many, many$m), summarise)), 3))
cat("\nselected or rare-event baselines by number of existing studies\n")
for (kd in c("pub_bias", "rare_events")) { cat(kd, "\n"); d <- res[res$kind == kd, ]; print(round(t(sapply(split(d, d$k), summarise)), 3)) }
base <- res[res$kind == "base" & res$m <= 3, ]
cat("\nbase mechanism by number of existing studies, true I2 and number of new studies\n")
for (v in c("k", "i2", "m")) print(round(t(sapply(split(base, base[[v]]), summarise)), 3))
cat(sprintf("\nlargest Monte Carlo standard error of an observed frequency: %.4f\n", max(res$mcse)))
