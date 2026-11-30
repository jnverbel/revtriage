# Out-of-time check, step 2: the cases of 23-out-of-time-cases.R are scored
# once. The baseline is the meta-analysis as published by November 2019; the
# new studies are those of the version published afterwards. Nothing is
# fitted here: p_status_change() and p_update_changes() as in the package, the
# simple logistic model fitted on the development cases of the retrospective
# design, the equation of Takwoingi et al. (2013), and closeness to the
# threshold. Intervals by bootstrap of whole reviews.
#
# Run from the repository root:  Rscript analysis/24-out-of-time-score.R
# With --open-final it scores the cases of the final-set reviews (protocol,
# section 8d).

FINAL <- if ("--open-final" %in% commandArgs(trailingOnly = TRUE)) "-final" else ""

B <- 2000L
set.seed(20261129)
source(file.path("R", "utils.R")); source(file.path("R", "status-change.R"))
x <- readRDS(file.path("analysis", "data", "cochrane-updates", paste0("out-of-time-cases", FINAL, ".rds")))
Z <- stats::qnorm(0.975)
vec <- function(s) as.numeric(strsplit(s, ";", fixed = TRUE)[[1]])
ev <- t(vapply(seq_len(nrow(x)), function(i) {
  p_update_changes(vec(x$yi[i]), vec(x$sei[i]), vec(x$ni[i]), vec(x$n_new[i]), x$outcome[i])$probabilities
}, numeric(5)))
x$p <- ev[, "status"]
x$sig_prev <- abs(x$est_prev) > Z * x$se_prev
obs_of <- function(est, se) {
  status <- (abs(est) > Z * se) != x$sig_prev
  shift <- abs(est - x$est_prev) >= 0.5 * abs(x$est_prev)
  cbind(status = status, shift = shift, outside_interval = abs(est - x$est_prev) > Z * x$se_prev,
        reversal = sign(est) != sign(x$est_prev), any_signal = status | shift)
}
obs <- list(modelled = obs_of(x$est_modelled, x$se_modelled),
            published = obs_of(x$est_published, x$se_published))

# Comparators.
x$n_prev <- vapply(x$ni, function(s) sum(vec(s)), 0); x$n_new_total <- vapply(x$n_new, function(s) sum(vec(s)), 0)
x$dist <- abs(abs(x$est_prev / x$se_prev) - Z)
x$lgrow <- log(x$n_new_total / x$n_prev); x$lk <- log(x$k_new); x$kprev <- log(x$k_prev)
dev <- readRDS(file.path("analysis", "data", "cases-development.rds"))
dev$dist <- abs(abs(dev$yi_prev / dev$se_prev) - Z)
dev$lgrow <- log(dev$n_new_total / dev$n_prev); dev$lk <- log(dev$k_new); dev$kprev <- log(dev$k_prev)
simple <- suppressWarnings(stats::glm(changed ~ dist * sig_prev + lgrow + lk + kprev,
                                      family = stats::binomial(), data = dev))
x$p_simple <- stats::predict(simple, x, type = "response")
x$takwoingi <- vapply(seq_len(nrow(x)), function(i) {
  y <- vec(x$yi[i]); s <- vec(x$sei[i]); w <- 1 / s^2
  q <- sum(w * (y - sum(w * y) / sum(w))^2)
  tau2 <- max(0, (q - (length(y) - 1)) / (sum(w) - sum(w^2) / sum(w)))
  s2 <- max(x$k_prev[i] * x$se_prev[i]^2 - tau2, 1e-10)
  v_new <- s2 * (x$n_prev[i] / x$k_prev[i]) / vec(x$n_new[i])
  0.1207 + 0.4101 * log(sum(1 / (v_new + tau2)) * x$se_prev[i]^2) + 0.1836 * x$k_new[i]
}, 0)
x$closeness <- -x$dist
saveRDS(list(cases = x, p_events = ev, observed = obs),
        file.path("analysis", "data", "cochrane-updates", paste0("out-of-time-scores", FINAL, ".rds")))

auc <- function(s, y) {
  if (!any(y) || all(y)) return(NA_real_)
  r <- rank(s); n1 <- sum(y); n0 <- sum(!y)
  (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
ece <- function(p, y, g = 10) {
  dd <- cut(rank(p, ties.method = "first"), g)
  mean(abs(tapply(p, dd, mean) - tapply(y, dd, mean)))
}
measures <- function(d, y) {
  c(n = nrow(d), reviews = length(unique(d$review_id)), observed = mean(y), predicted = mean(d$p),
    auc = auc(d$p, y), auc_simple = auc(d$p_simple, y), auc_takwoingi = auc(d$takwoingi, y),
    auc_closeness = auc(d$closeness, y), diff_simple = auc(d$p, y) - auc(d$p_simple, y),
    diff_takwoingi = auc(d$p, y) - auc(d$takwoingi, y), brier = mean((d$p - y)^2),
    decile_error = ece(d$p, y), gap = mean(d$p) - mean(y))
}
report <- function(keep, y, label) {
  d <- x[keep, ]; y <- y[keep]
  est <- measures(d, y)
  groups <- split(seq_len(nrow(d)), d$review_id)
  boot <- replicate(B, { i <- unlist(groups[sample.int(length(groups), replace = TRUE)]); measures(d[i, ], y[i]) })
  ci <- apply(boot, 1, stats::quantile, c(0.025, 0.975), na.rm = TRUE)
  cat(sprintf("\n%s: %d cases, %d reviews\n", label, est[["n"]], est[["reviews"]]))
  print(round(rbind(estimate = est, ci)[, -(1:2)], 3))
  invisible(est)
}
# The files arrived in two batches; the first was scored before the second was
# downloaded, so the second is also reported on its own.
batch_file <- file.path("analysis", "data", "cochrane-updates", "batch2-ids.txt")
second <- if (file.exists(batch_file) && !nzchar(FINAL)) x$review_id %in% readLines(batch_file) else rep(FALSE, nrow(x))
for (o in names(obs)) {
  y <- obs[[o]][, "status"]
  cat(sprintf("\n===== change of significance status, outcome %s =====", o))
  report(rep(TRUE, nrow(x)), y, "all")
  if (!nzchar(FINAL)) {
    report(x$set == "validation", y, "validation reviews only")
    report(x$set == "development", y, "development reviews only")
  }
  if (any(second)) {
    report(!second, y, "first batch of files")
    report(second, y, "second batch of files")
    report(second & x$set == "validation", y, "second batch, validation reviews only")
  }
  report(!x$sig_prev, y, "gain (baseline not significant)")
  report(x$sig_prev, y, "lose (baseline significant)")
  dd <- cut(rank(x$p, ties.method = "first"), 5)
  cat("fifths, predicted/observed: ", paste(sprintf("%.2f/%.2f", tapply(x$p, dd, mean), tapply(y, dd, mean)), collapse = " "), "\n")
}
cat("\n===== other changes (p_update_changes), outcome as modelled and as published =====\n")
for (o in names(obs)) {
  out <- t(sapply(colnames(ev), function(e) {
    y <- obs[[o]][, e]
    c(observed = mean(y), predicted = mean(ev[, e]), auc = auc(ev[, e], y), decile_error = ece(ev[, e], y))
  }))
  cat(o, "\n"); print(round(out, 3))
}
cat("\nagreement of the two outcomes (status change):\n")
print(table(modelled = obs$modelled[, "status"], published = obs$published[, "status"]))
