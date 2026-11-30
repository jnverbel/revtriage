# Evaluation of the frozen method on one set of reviews, as written in
# protocol/PROTOCOL-02-FINAL-SET-EVALUATION.md, sections 7 to 11 (shelf life,
# section 8b, is in 26-shelf-life-evaluation.R).
#
# Nothing is fitted on the evaluated set. p_status_change() and
# p_update_changes() are those of the package. The simple logistic model, the
# per-event logistic models of section 8c and nothing else are fitted, on the
# development cases, here and every time, from the same formula.
#
# Run from the repository root:
#   Rscript analysis/25-final-evaluation.R validation   # rehearsal, already seen
#   Rscript analysis/25-final-evaluation.R final        # ONCE, after
#     registration and after `Rscript analysis/02-build-cases.R --open-final`

cli <- commandArgs(trailingOnly = TRUE)
SET <- if (length(cli)) cli[1] else "validation"
stopifnot(SET %in% c("validation", "final"))
B <- 2000L
CORES <- max(1L, parallel::detectCores() - 2L)
Z <- stats::qnorm(0.975)
EVENTS <- c("status", "shift", "outside_interval", "reversal", "any_signal")
source(file.path("R", "utils.R")); source(file.path("R", "status-change.R"))
b <- new.env(); sys.source(file.path("analysis", "02-build-cases.R"), envir = b)
fe <- new.env()
invisible(utils::capture.output(suppressWarnings(
  sys.source(file.path("analysis", "05-integrated-formula.R"), envir = fe))))
studies <- b$load_studies()

auc <- function(s, y) {
  y <- as.logical(y)
  if (!any(y) || all(y)) return(NA_real_)
  r <- rank(s); n1 <- sum(y); n0 <- sum(!y)
  (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
ece <- function(p, y) {
  dd <- cut(rank(p, ties.method = "first"), 10)
  mean(abs(tapply(p, dd, mean) - tapply(y, dd, mean)))
}
slope <- function(p, y, floor) {
  lp <- stats::qlogis(pmin(pmax(p, floor), 1 - floor))
  unname(stats::coef(suppressWarnings(stats::glm(y ~ lp, family = stats::binomial())))[2])
}
features <- function(x) {
  x$dist <- abs(abs(x$yi_prev / x$se_prev) - Z)
  x$lz <- log1p(abs(x$yi_prev / x$se_prev))
  x$i2 <- ifelse(x$q_prev > 0, pmax(0, (x$q_prev - (x$k_prev - 1)) / x$q_prev), 0)
  x$lgrow <- log(x$n_new_total / x$n_prev); x$lk <- log(x$k_new); x$kprev <- log(x$k_prev)
  x$closeness <- -x$dist
  x
}
observed <- function(x, changed = x$changed) {
  o <- cbind(status = changed,
             shift = abs(x$yi_upd - x$yi_prev) >= 0.5 * abs(x$yi_prev),
             outside_interval = abs(x$yi_upd - x$yi_prev) > Z * x$se_prev,
             reversal = sign(x$yi_upd) != sign(x$yi_prev))
  cbind(o, any_signal = o[, "status"] | o[, "shift"])
}

# Models fitted on development and frozen (sections 7 and 8c).
dev <- features(readRDS(file.path("analysis", "data", "cases-development.rds")))
stopifnot(all(dev$set == "development"))
dev_obs <- observed(dev)
simple <- suppressWarnings(stats::glm(changed ~ dist * sig_prev + lgrow + lk + kprev,
                                      family = stats::binomial(), data = dev))
event_models <- lapply(stats::setNames(EVENTS, EVENTS), function(e) {
  dev$y <- dev_obs[, e]
  suppressWarnings(stats::glm(y ~ dist * sig_prev + lz + i2 + lgrow + lk + kprev,
                              family = stats::binomial(), data = dev))
})

# Scores of every method for a set of cases built with a given update window.
score <- function(x, window) {
  x <- features(x)
  d <- studies[studies$ma %in% x$case_id, , drop = FALSE]
  rows <- split(seq_len(nrow(d)), d$ma)
  one <- function(i) {
    s <- d[rows[[x$case_id[i]]], , drop = FALSE]
    prev <- s$study.year <= x$cut_year[i]
    new <- s$study.year > x$cut_year[i] & s$study.year <= x$cut_year[i] + window
    n_new <- s$n[new][order(s$study.year[new])]
    outcome <- if (x$outcome_flag[i] %in% c("DICH", "IPD")) "binary" else "other"
    r <- p_update_changes(s$yi[prev], s$sei[prev], s$n[prev], n_new, outcome)
    stopifnot(r$baseline$excludes_threshold == x$sig_prev[i])
    s2 <- max(x$k_prev[i] * x$se_prev[i]^2 - x$tau2_prev[i], 1e-10)
    v_new <- s2 * (x$n_prev[i] / x$k_prev[i]) / n_new
    c(r$probabilities,
      integrated = fe$p_change(x$yi_prev[i], x$se_prev[i], x$k_prev[i], x$n_prev[i],
                               x$tau2_prev[i], x$q_prev[i], n_new, x$sig_prev[i]),
      wr = sum(1 / (v_new + x$tau2_prev[i])) * x$se_prev[i]^2,
      all_rct = all(s$RCT[prev | new] == "yes"))
  }
  res <- parallel::mclapply(seq_len(nrow(x)), one, mc.cores = CORES)
  stopifnot(all(vapply(res, function(r) is.numeric(r) && length(r) == 8L, logical(1))))
  res <- do.call(rbind, res)
  x$p <- res[, "status"]
  x$p_integrated <- res[, "integrated"]
  x$p_simple <- stats::predict(simple, x, type = "response")
  x$takwoingi <- 0.1207 + 0.4101 * log(res[, "wr"]) + 0.1836 * x$k_new
  x$all_rct <- res[, "all_rct"] == 1
  stopifnot(!anyNA(x$p), stats::sd(x$p) > 0)
  list(x = x, p_events = res[, EVENTS, drop = FALSE],
       p_fitted = sapply(EVENTS, function(e) stats::predict(event_models[[e]], x, type = "response")))
}

# Measures of section 8 for the status change.
measures <- function(x, y) {
  g <- !x$sig_prev
  c(observed = mean(y), predicted = mean(x$p),
    auc = auc(x$p, y), auc_gain = auc(x$p[g], y[g]), auc_lose = auc(x$p[!g], y[!g]),
    auc_simple = auc(x$p_simple, y), auc_takwoingi = auc(x$takwoingi, y),
    auc_integrated = auc(x$p_integrated, y), auc_closeness = auc(x$closeness, y),
    diff_simple = auc(x$p, y) - auc(x$p_simple, y),
    diff_takwoingi = auc(x$p, y) - auc(x$takwoingi, y),
    diff_integrated = auc(x$p, y) - auc(x$p_integrated, y),
    brier = mean((x$p - y)^2), brier_simple = mean((x$p_simple - y)^2),
    decile_error = ece(x$p, y), decile_error_simple = ece(x$p_simple, y),
    gap_gain = mean(x$p[g]) - mean(y[g]), gap_lose = mean(x$p[!g]) - mean(y[!g]))
}
with_ci <- function(x, y, keep = rep(TRUE, nrow(x))) {
  x <- x[keep, , drop = FALSE]; y <- y[keep]
  groups <- split(seq_len(nrow(x)), x$review_id)
  boot <- replicate(B, {
    i <- unlist(groups[sample.int(length(groups), replace = TRUE)]); measures(x[i, ], y[i])
  })
  out <- rbind(estimate = measures(x, y),
               apply(boot, 1, stats::quantile, c(0.025, 0.975), na.rm = TRUE))
  attr(out, "n") <- c(cases = nrow(x), reviews = length(groups), changes = sum(y))
  out
}
show <- function(label, m, cols = NULL) {
  n <- attr(m, "n")
  cat(sprintf("\n%s: %d cases, %d reviews, %d changes\n", label, n[["cases"]], n[["reviews"]], n[["changes"]]))
  print(round(t(if (is.null(cols)) m else m[, cols, drop = FALSE]), 3))
}

set.seed(20261130)
cases <- readRDS(file.path("analysis", "data", sprintf("cases-%s.rds", SET)))
stopifnot(all(cases$set == SET), b$CFG$window_years == 5L)
main <- score(cases, 5L)
x <- main$x; y <- x$changed
results <- list(set = SET)

cat(sprintf("===== %s set: primary analysis (sections 8 to 10) =====", SET))
results$primary <- with_ci(x, y)
show("all cases", results$primary)
for (g in c(TRUE, FALSE)) {
  k <- x$sig_prev != g; dd <- cut(rank(x$p[k], ties.method = "first"), 10)
  cat(sprintf("deciles %s, predicted/observed: %s\n", if (g) "gain" else "lose",
              paste(sprintf("%.3f/%.3f", tapply(x$p[k], dd, mean), tapply(y[k], dd, mean)), collapse = " ")))
}
cat(sprintf("calibration slope, for completeness: %.2f with a floor of 1e-4, %.2f with 1e-2\n",
            slope(x$p, y, 1e-4), slope(x$p, y, 1e-2)))
m <- results$primary
verdict <- c(
  H1 = m["2.5%", "diff_simple"] > 0,
  H2 = m["estimate", "decile_error"] < 0.03 && abs(m["estimate", "gap_gain"]) <= 0.03 &&
    abs(m["estimate", "gap_lose"]) <= 0.03,
  H3 = m["estimate", "diff_takwoingi"] >= 0.15)
results$verdict <- verdict
cat("\nhypotheses of section 10:\n"); print(verdict)

cat("\n===== usefulness: share of all status changes captured (section 8) =====\n")
shares <- c(0.10, 0.20, 0.30)
capture <- function(s) vapply(shares, function(a) {
  top <- order(-s, stats::runif(length(s)))[seq_len(round(a * length(s)))]
  sum(y[top]) / sum(y)
}, numeric(1))
use <- t(sapply(list(index = x$p, simple_model = x$p_simple, takwoingi = x$takwoingi,
                     summary_formula = x$p_integrated, closeness = x$closeness), capture))
use <- rbind(use, best_possible = pmin(1, shares * length(y) / sum(y)), random = shares)
colnames(use) <- sprintf("top %d%%", round(100 * shares))
results$usefulness <- use
print(round(use, 3))

cat("\n===== changes other than significance (section 8c) =====\n")
obs <- observed(x)
ev_measures <- function(i) {
  sapply(EVENTS, function(e) {
    yy <- obs[i, e]
    c(observed = mean(yy), predicted = mean(main$p_events[i, e]),
      auc = auc(main$p_events[i, e], yy), auc_fitted = auc(main$p_fitted[i, e], yy),
      diff = auc(main$p_events[i, e], yy) - auc(main$p_fitted[i, e], yy),
      decile_error = ece(main$p_events[i, e], yy))
  })
}
groups <- split(seq_len(nrow(x)), x$review_id)
ev_boot <- replicate(B, ev_measures(unlist(groups[sample.int(length(groups), replace = TRUE)])))
results$events <- list(estimate = ev_measures(seq_len(nrow(x))),
                       lower = apply(ev_boot, 1:2, stats::quantile, 0.025, na.rm = TRUE),
                       upper = apply(ev_boot, 1:2, stats::quantile, 0.975, na.rm = TRUE))
for (part in names(results$events)) { cat(part, "\n"); print(round(t(results$events[[part]]), 3)) }

cat("\n===== sensitivity analyses (section 11) =====")
brief <- c("observed", "predicted", "auc", "auc_simple", "diff_simple", "diff_takwoingi",
           "decile_error", "gap_gain", "gap_lose")
binary <- x$outcome_flag %in% c("DICH", "IPD")
sens <- list(
  "1. outcome with the Hartung-Knapp-Sidik-Jonkman interval" = with_ci(x, x$changed_hk),
  "3. at least 5 existing studies" = with_ci(x, y, x$k_prev >= 5),
  "4. binary outcomes" = with_ci(x, y, binary),
  "4. other outcomes" = with_ci(x, y, !binary),
  "4. one new study" = with_ci(x, y, x$k_new == 1),
  "4. several new studies" = with_ci(x, y, x$k_new > 1),
  "5. randomised trials only (every study of the case)" = with_ci(x, y, x$all_rct))
for (w in c(3L, 10L)) {
  cfg <- b$CFG; cfg$window_years <- w
  xw <- b$build_cases(studies, SET, cfg)
  sw <- score(xw[xw$set == SET, , drop = FALSE], w)$x
  sens[[sprintf("2. update window of %d years", w)]] <- with_ci(sw, sw$changed)
}
results$sensitivity <- sens
for (s in sort(names(sens))) show(s, sens[[s]], brief)

saveRDS(c(results, list(scores = x, p_events = main$p_events, p_fitted = main$p_fitted)),
        file.path("analysis", "data", sprintf("evaluation-%s.rds", SET)))
