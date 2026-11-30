# Development experiment: the same integral for changes other than a change of
# significance status.
#
# p_status_change() follows the whole updated analysis, so the joint
# distribution of the updated estimate and its standard error is available.
# p_update_changes() reads it for several events:
#   status     change of significance status (must reproduce p_status_change)
#   shift50    the estimate moves by at least 50% of its size
#   outside_ci the updated estimate falls outside the original 95% interval
#   reversal   the estimate changes sign
#   signal     status or shift50 (a quantitative signal in the manner of
#              Shojania et al. 2007)
#
# Run from the repository root:  Rscript analysis/20-material-change.R [cores]

cli <- as.integer(commandArgs(trailingOnly = TRUE))
CORES <- if (length(cli)) cli[1] else max(1L, parallel::detectCores() - 2L)
source(file.path("R", "utils.R")); source(file.path("R", "status-change.R"))
EVENTS <- c("status", "shift50", "outside_ci", "reversal", "signal")

p_events <- function(yi, sei, ni, n_new, outcome) {
  stats::setNames(p_update_changes(yi, sei, ni, n_new, outcome)$probabilities, EVENTS)
}

b <- new.env()
sys.source(file.path("analysis", "02-build-cases.R"), envir = b)
x <- readRDS(file.path("analysis", "data", "cases-development.rds"))
d <- b$load_studies()
d <- d[d$ma %in% x$case_id, , drop = FALSE]
rows <- split(seq_len(nrow(d)), d$ma)
z <- stats::qnorm(0.975)
obs <- cbind(
  status = x$changed,
  shift50 = abs(x$yi_upd - x$yi_prev) >= 0.5 * abs(x$yi_prev),
  outside_ci = abs(x$yi_upd - x$yi_prev) > z * x$se_prev,
  reversal = sign(x$yi_upd) != sign(x$yi_prev)
)
obs <- cbind(obs, signal = obs[, "status"] | obs[, "shift50"])

one <- function(i) {
  s <- d[rows[[x$case_id[i]]], , drop = FALSE]
  prev <- s$study.year <= x$cut_year[i]
  new <- s$study.year > x$cut_year[i] & s$study.year <= x$cut_year[i] + 5
  outcome <- if (as.character(s$outcome.flag[1]) %in% c("DICH", "IPD")) "binary" else "other"
  p_events(s$yi[prev], s$sei[prev], s$n[prev], s$n[new], outcome)
}
# The status event must give the value of p_status_change().
for (i in 1:5) {
  s <- d[rows[[x$case_id[i]]], , drop = FALSE]
  prev <- s$study.year <= x$cut_year[i]
  new <- s$study.year > x$cut_year[i] & s$study.year <= x$cut_year[i] + 5
  outcome <- if (as.character(s$outcome.flag[1]) %in% c("DICH", "IPD")) "binary" else "other"
  stopifnot(abs(one(i)[["status"]] -
                  p_status_change(s$yi[prev], s$sei[prev], s$n[prev], s$n[new], outcome)$p_change) < 1e-12)
}
started <- Sys.time()
res <- parallel::mclapply(seq_len(nrow(x)), one, mc.cores = CORES)
stopifnot(all(vapply(res, is.numeric, logical(1))))
p <- do.call(rbind, res)
saveRDS(list(case_id = x$case_id, review_id = x$review_id, p = p, obs = obs),
        file.path("analysis", "data", "material-change-development.rds"))
cat(sprintf("%d cases in %.1f minutes\n", nrow(x), as.numeric(difftime(Sys.time(), started, units = "mins"))))

auc <- function(score, y) {
  y <- as.logical(y); r <- rank(score); n1 <- sum(y); n0 <- sum(!y)
  (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
ece <- function(p, y) {
  dd <- cut(rank(p, ties.method = "first"), 10)
  mean(abs(tapply(p, dd, mean) - tapply(y, dd, mean)))
}
growth <- x$n_new_total / x$n_prev
closeness <- -abs(abs(x$yi_prev / x$se_prev) - z)
# Fair reference: the simple logistic model of the protocol with two features
# added for events that depend on the size of the effect rather than on its
# distance from the threshold (log(1 + |z|) and I-squared), refitted to each
# event and cross-validated by review.
x$dist <- abs(abs(x$yi_prev / x$se_prev) - z)
x$lz <- log1p(abs(x$yi_prev / x$se_prev))
x$i2 <- ifelse(x$q_prev > 0, pmax(0, (x$q_prev - (x$k_prev - 1)) / x$q_prev), 0)
x$lgrow <- log(growth); x$lk <- log(x$k_new); x$kprev <- log(x$k_prev)
ids <- unique(x$review_id)
fold <- (b$hash_int(paste0("revtriage-cv-v1:", ids)) %% 5L)[match(x$review_id, ids)]
fitted_model <- sapply(EVENTS, function(e) {
  x$y <- obs[, e]; pr <- numeric(nrow(x))
  for (v in 0:4) {
    m <- suppressWarnings(stats::glm(y ~ dist * sig_prev + lz + i2 + lgrow + lk + kprev,
                                     family = stats::binomial(), data = x[fold != v, ]))
    pr[fold == v] <- stats::predict(m, x[fold == v, ], type = "response")
  }
  pr
})
out <- t(sapply(EVENTS, function(e) {
  c(observed = mean(obs[, e]), predicted = mean(p[, e]), decile_error = ece(p[, e], obs[, e]),
    auc = auc(p[, e], obs[, e]), auc_fitted_model = auc(fitted_model[, e], obs[, e]),
    auc_status_prob = auc(p[, "status"], obs[, e]),
    auc_growth = auc(growth, obs[, e]), auc_closeness = auc(closeness, obs[, e]))
}))
print(round(out, 3))
for (e in EVENTS) {
  dd <- cut(rank(p[, e], ties.method = "first"), 10)
  cat(sprintf("%-10s deciles predicted/observed: %s\n", e,
              paste(sprintf("%.2f/%.2f", tapply(p[, e], dd, mean), tapply(obs[, e], dd, mean)), collapse = " ")))
}
