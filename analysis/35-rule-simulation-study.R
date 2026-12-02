# Third paper, development: simulation study of the generalised calculation
# (lib-analysis-rule.R) under REML and the intervals RevMan offers. Same
# layout, data-generating mechanisms, scenarios and seeds as
# 17-simulation-study.R (ADEMP, Morris et al. 2019); read its header for the
# mechanisms.
#
# Estimands. For each simulated update, analysed by REML: whether the status
# of the confidence interval changes under the Wald-type interval, under the
# Hartung-Knapp-Sidik-Jonkman interval and under Cochrane's decision tree, and
# whether the status of the prediction interval changes under each.
# Methods. p_rule() with the frozen priors; and the published method
# (DerSimonian-Laird, Wald), scored against the outcome of the decision tree,
# to show what using it unchanged would cost.
# Performance. Mean predicted minus observed frequency, decile error, AUC and
# Brier score, per scenario and event.
#
# Run from the repository root:
#   Rscript analysis/35-rule-simulation-study.R [replicates per scenario, default 1000] [cores]

cli <- as.integer(commandArgs(trailingOnly = TRUE))
N_REP <- if (length(cli) >= 1L) cli[1] else 1000L
CORES <- if (length(cli) >= 2L) cli[2] else 8L
source(file.path("analysis", "lib-analysis-rule.R"))
frozen <- readRDS(file.path("analysis", "data", "study-level-development.rds"))
if (is.null(frozen$contam)) frozen$contam <- readRDS(file.path("analysis", "data", "quadrature-development.rds"))$contam
PRI <- frozen$hyper$other; PRI_BIN <- frozen$hyper$binary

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
# Scores one simulated update: baseline (y0, v0, n0), new studies (y1, v1, n1).
score <- function(y0, v0, n0, y1, v1, n1, pri) {
  a0 <- analyse(y0, v0, "REML"); a1 <- analyse(c(y0, y1), c(v0, v1), "REML")
  p <- p_rule(y0, v0, n0, n1, pri$beta_ab, pri$mix, frozen$contam, "REML")[EVENTS]
  published <- p_rule(y0, v0, n0, n1, pri$beta_ab, pri$mix, frozen$contam, "DL")[["wald"]]
  c(stats::setNames(a0[EVENTS] != a1[EVENTS], paste0("chg_", EVENTS)), stats::setNames(p, paste0("p_", EVENTS)),
    published = published, hk_used = a0[["tau"]] > 0)
}

one_new_kind <- function(k, i2, m, kind) {
  size <- function(n) pmax(20, round(exp(stats::rnorm(n, log(150), 0.8))))
  rare <- kind == "rare_events"
  pri <- if (rare) PRI_BIN else PRI
  var_of <- function(n) if (rare) 4 / (n * 0.05 * 0.95) else 4 * exp(stats::rnorm(length(n), 0, 0.25)) / n
  n_ref <- size(k); v_ref <- var_of(n_ref); w <- 1 / v_ref
  tau2 <- (k - 1) / (sum(w) - sum(w^2) / sum(w)) * i2 / (1 - i2)
  mu <- stats::rnorm(1, 0, sqrt(sample(pri$mix$s2, 1, prob = pri$mix$p))) *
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
  score(y0, v0, n0, new[1, ], new[2, ], n1, pri)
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
    stats::rnorm(1, 0, sqrt(sample(PRI$mix$s2, 1, prob = PRI$mix$p)))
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
  score(y0, v0, n0, y1, v1, n1, PRI)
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
  out <- NULL
  for (ev in EVENTS) {
    y <- r[, paste0("chg_", ev)] == 1; p <- r[, paste0("p_", ev)]
    out <- c(out, stats::setNames(c(mean(y), mean(p) - mean(y), ece(p, y), auc(p, y), mean((p - y)^2)),
                                  paste0(c("observed_", "gap_", "decile_", "auc_", "brier_"), ev)))
  }
  y <- r[, "chg_cochrane"] == 1; p <- r[, "published"]
  c(out, gap_published = mean(p) - mean(y), auc_published = auc(p, y), brier_published = mean((p - y)^2),
    hk_used = mean(r[, "hk_used"]))
}
started <- Sys.time()
res <- parallel::mclapply(seq_len(nrow(grid)), scenario, mc.cores = CORES)
ok <- vapply(res, is.numeric, logical(1))
if (!all(ok)) stop("scenarios failed: ", paste(which(!ok), collapse = ", "), " | ", utils::head(unlist(res[!ok]), 1), call. = FALSE)
res <- cbind(grid, do.call(rbind, res))
saveRDS(res, file.path("analysis", "data", sprintf("rule-simulation-study-%d.rds", N_REP)))
cat(sprintf("%d scenarios x %d replicates on %d cores in %.1f minutes\n", nrow(grid),
            N_REP, CORES, as.numeric(difftime(Sys.time(), started, units = "mins"))))

summarise <- function(d, ev) {
  g <- function(v) d[[paste0(v, "_", ev)]]
  c(scenarios = nrow(d), observed = mean(g("observed")), gap = mean(g("gap")),
    worst_gap = g("gap")[which.max(abs(g("gap")))], decile = mean(g("decile")), auc = mean(g("auc"), na.rm = TRUE))
}
few <- res$m <= 3
for (ev in c("cochrane", "hk", "wald", "pi_cochrane")) {
  cat(sprintf("\n== event: %s. By mechanism (mean over k, I2 and m)\n", ev))
  print(round(t(sapply(split(res[few, ], res$kind[few]), summarise, ev = ev)), 3))
}
cat("\n== decision tree: base mechanism by number of existing studies, true I2 and number of new studies\n")
base <- res[res$kind == "base" & few, ]
for (v in c("k", "i2", "m")) print(round(t(sapply(split(base, base[[v]]), summarise, ev = "cochrane")), 3))
cat("\n== decision tree: base mechanism with many new studies\n")
many <- res[res$kind == "base" & !few, ]
print(round(t(sapply(split(many, many$m), summarise, ev = "cochrane")), 3))
cat("\n== decision tree: the published method scored against it, by mechanism (gap, AUC), next to the generalised calculation\n")
print(round(t(sapply(split(res[few, ], res$kind[few]), function(d) c(gap_published = mean(d$gap_published), auc_published = mean(d$auc_published, na.rm = TRUE),
  gap = mean(d$gap_cochrane), auc = mean(d$auc_cochrane, na.rm = TRUE), brier_published = mean(d$brier_published), brier = mean(d$brier_cochrane)))), 3))
cat(sprintf("\nscenarios where the generalised calculation has the better Brier score against the decision tree: %d of %d\n",
            sum(res$brier_cochrane < res$brier_published), nrow(res)))
cat(sprintf("largest Monte Carlo standard error of an observed frequency: %.4f\n", max(sqrt(res$observed_cochrane * (1 - res$observed_cochrane) / N_REP))))
