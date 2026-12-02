# Third paper, development: a machine-learning comparator for each analysis
# rule. A random forest (probability forest, `ranger`) fitted to the status
# change itself, cross-validated by review, with everything a reviewer could
# compute before extraction: the baseline meta-analysis (size, estimate,
# heterogeneity, distance to the critical value on both scales, which interval
# applies) and the new studies by size only.
#
# The calculation of lib-analysis-rule.R is fitted to nothing here; its scores
# are read from analysis-rule-development.rds (31-analysis-rule-feasibility.R,
# run on all development cases: n_reml = 0).
#
# Run from the repository root:  Rscript analysis/34-machine-learning-comparator.R

source(file.path("analysis", "lib-analysis-rule.R"))
b <- new.env(); sys.source(file.path("analysis", "02-build-cases.R"), envir = b)
x <- readRDS(file.path("analysis", "data", "cases-development.rds"))
r <- readRDS(file.path("analysis", "data", "analysis-rule-development.rds"))
stopifnot(identical(r$case_id, x$case_id), length(r$reml_cases) == nrow(x))
obs <- r$obs
d <- b$load_studies(); d <- d[d$ma %in% x$case_id, , drop = FALSE]; rows <- split(seq_len(nrow(d)), d$ma)

feat <- do.call(rbind, lapply(seq_len(nrow(x)), function(i) {
  s <- d[rows[[x$case_id[i]]], , drop = FALSE]
  prev <- s$study.year <= x$cut_year[i]
  new <- s$study.year > x$cut_year[i] & s$study.year <= x$cut_year[i] + b$CFG$window_years
  y <- s$yi[prev]; v <- s$sei[prev]^2; n <- s$n[prev]; nn <- s$n[new]
  unit <- stats::median(n * v)                       # per-participant variance
  w_new <- sum(nn) / unit; w_old <- sum(1 / v)
  c(k_prev = length(y), n_prev = sum(n), k_new = length(nn), n_new = sum(nn),
    growth = sum(nn) / sum(n), k_growth = length(nn) / length(y),
    largest_new = max(nn) / stats::median(n), smallest_new = min(nn) / stats::median(n),
    weight_ratio = w_new / w_old, spread_n = stats::mad(log(n)), spread_y = stats::sd(y),
    spread_unit = stats::mad(log(n * v)))
}))
build <- function(est) {
  cap <- cap_distance
  data.frame(feat, dist_z = cap(obs[, paste0(est, ".dist_z")]), dist_t = cap(obs[, paste0(est, ".dist_t")]),
             hk = obs[, paste0(est, ".hk_used")], sig_wald = obs[, paste0(est, ".sig_wald")],
             sig_hk = obs[, paste0(est, ".sig_hk")], sig_rule = obs[, paste0(est, ".sig_cochrane")],
             z_prev = x$yi_prev / x$se_prev, i2 = x$i2_prev, tau_rel = x$tau2_prev / (x$se_prev^2 * x$k_prev),
             binary = as.numeric(x$outcome_flag %in% c("DICH", "IPD")))
}
fold <- b$hash_int(paste0("revtriage-cv:", x$review_id)) %% 5L
auc <- function(s, y) { r <- rank(s); n1 <- sum(y); n0 <- sum(!y); (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
ece <- function(p, y) { dd <- cut(rank(p, ties.method = "first"), 10); mean(abs(tapply(p, dd, mean) - tapply(y, dd, mean))) }
forest_cv <- function(y, X) {
  p <- numeric(length(y)); dat <- data.frame(y = factor(y, levels = c(FALSE, TRUE)), X)
  for (f in 0:4) {
    fit <- ranger::ranger(y ~ ., data = dat[fold != f, ], num.trees = 1000, probability = TRUE,
                          min.node.size = 20, seed = 20261130 + f, num.threads = 8)
    p[fold == f] <- stats::predict(fit, dat[fold == f, ], num.threads = 8)$predictions[, "TRUE"]
  }
  p
}
B <- 1000L
by <- split(seq_len(nrow(x)), x$review_id); ur <- names(by)
specs <- list(c("DL", "wald", "DL + Wald (published method)"), c("DL", "hk", "DL + HKSJ always"),
              c("REML", "wald", "REML + Wald"), c("REML", "hk", "REML + HKSJ always"),
              c("REML", "cochrane", "REML + Cochrane rule"))
out <- list()
for (sp in specs) {
  y <- obs[, paste0(sp[1], ".chg_", sp[2])] == 1
  p <- if (sp[1] == "DL") r$dl[, sp[2]] else r$reml[, sp[2]]
  pf <- forest_cv(y, build(sp[1]))
  set.seed(20261130)
  bt <- replicate(B, { i <- unlist(by[sample(ur, replace = TRUE)], use.names = FALSE); auc(p[i], y[i]) - auc(pf[i], y[i]) })
  sig <- obs[, paste0(sp[1], ".sig_", sp[2])] == 1
  cat(sprintf("\n%s: %d changes in %d cases\n", sp[3], sum(y), length(y)))
  cat(sprintf("  calculation: AUC %.3f, Brier %.4f, decile error %.3f\n", auc(p, y), mean((p - y)^2), ece(p, y)))
  cat(sprintf("  random forest (cross-validated by review): AUC %.3f, Brier %.4f, decile error %.3f\n", auc(pf, y), mean((pf - y)^2), ece(pf, y)))
  cat(sprintf("  difference in AUC %.3f (%.3f to %.3f); gain %.3f against %.3f; lose %.3f against %.3f\n", auc(p, y) - auc(pf, y),
              stats::quantile(bt, 0.025), stats::quantile(bt, 0.975), auc(p[!sig], y[!sig]), auc(pf[!sig], y[!sig]), auc(p[sig], y[sig]), auc(pf[sig], y[sig])))
  out[[sp[3]]] <- pf
}
saveRDS(list(case_id = x$case_id, forest = out), file.path("analysis", "data", "machine-learning-development.rds"))
