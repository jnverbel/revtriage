# Third paper: pieces shared by the evaluations of the calculation under REML
# and Cochrane's decision tree (38-rule-evaluation.R on the retrospective
# cases, 39-rule-out-of-time.R on later published versions).
#
# A set of cases is a list with
#   x       one row per case: review_id, k_prev, k_new, n_prev, n_new_total,
#           yi_prev, se_prev, tau2_prev, i2_prev (DerSimonian-Laird baseline)
#   base    one element per case: yi, vi, ni (existing studies), n_new, y_new,
#           v_new (new studies)
#   binary  whether the outcome is binary (selects the frozen hyperparameters)

source(file.path("analysis", "lib-analysis-rule.R"))

# Hyperparameters frozen for the published method; nothing is refitted.
load_frozen <- function() {
  frozen <- readRDS(file.path("analysis", "data", "study-level-development.rds"))
  if (is.null(frozen$contam)) {
    frozen$contam <- readRDS(file.path("analysis", "data", "quadrature-development.rds"))$contam
  }
  stopifnot(length(frozen$contam) == 2L, all(is.finite(frozen$contam)))
  frozen
}

# Status under REML and the decision tree with the HKSJ variance factor
# truncated at one (a variant some software offers; RevMan does not truncate).
tree_truncated <- function(y, v) {
  k <- length(y); tau <- reml_rows(y, v)
  w <- 1 / (v + tau); mu <- sum(w * y) / sum(w)
  if (tau > 0 && k > 2L) {
    abs(mu) > stats::qt(0.975, k - 1) * sqrt(max(1, sum(w * (y - mu)^2) / (k - 1)) / sum(w))
  } else {
    abs(mu) > Z / sqrt(sum(w))
  }
}

# Baseline analysis and observed status change of every case, under each
# estimator and rule. Same columns as 31-analysis-rule-feasibility.R, plus the
# truncated variant. `updated(z)` gives the studies of the updated analysis as
# list(y, v); by default the existing studies plus the new ones.
outcomes <- function(base, cores, updated = function(z) list(y = c(z$yi, z$y_new), v = c(z$vi, z$v_new))) {
  # Errors are caught case by case: an error left to mclapply() would take
  # with it every case scheduled on the same core.
  r <- parallel::mclapply(base, function(z) tryCatch({
    u <- updated(z)
    out <- NULL
    for (est in c("DL", "REML")) {
      a0 <- analyse(z$yi, z$vi, est); a1 <- analyse(u$y, u$v, est)
      o <- c(a0[EVENTS] != a1[EVENTS], a0[EVENTS],
             abs(abs(a0[["z"]]) - Z), abs(abs(a0[["t"]]) - stats::qt(0.975, length(z$yi) - 1)), a0[["tau"]] > 0)
      names(o) <- paste(est, c(paste0("chg_", EVENTS), paste0("sig_", EVENTS), "dist_z", "dist_t", "hk_used"), sep = ".")
      out <- c(out, o)
    }
    s0 <- tree_truncated(z$yi, z$vi)
    c(out, REML.chg_trunc = tree_truncated(u$y, u$v) != s0, REML.sig_trunc = s0)
  }, error = function(e) conditionMessage(e)), mc.cores = cores)
  bind_cases(r, "outcomes")
}
# One row per case. A case whose computation raised an error (caught above as
# its message) gets a row of missing values and is listed in the attribute
# "failed": the scripts exclude it from every method and count it (protocol
# 03, section 9). Anything else that is not a numeric vector of the expected
# length, such as the empty results of a worker that died, is not a failed
# case: the run stops and nothing is excluded.
bind_cases <- function(r, what, width = NULL) {
  bad <- vapply(r, function(v) is.character(v) && length(v) == 1L && !inherits(v, "try-error"), NA)
  good <- vapply(r, function(v) is.numeric(v) && (is.null(width) || length(v) == width), NA)
  if (any(!bad & !good)) {
    stop(what, ": ", sum(!bad & !good), " cases came back without a result (a worker died?); nothing is excluded, run again", call. = FALSE)
  }
  if (all(bad)) stop(what, " failed for every case: ", utils::head(unlist(r[bad]), 1))
  if (any(bad)) {
    cat(sprintf("%s failed for %d cases; first message: %s\n", what, sum(bad), utils::head(unlist(r[bad]), 1)))
    good <- r[[which(!bad)[1]]]
    r[bad] <- list(stats::setNames(rep(NA_real_, length(good)), names(good)))
  }
  out <- do.call(rbind, r)
  attr(out, "failed") <- which(bad)
  out
}
# Cases to exclude: a failed outcome or probability, a status or a change of
# status that is missing, or a probability that is not finite. `obs` and
# `prob` are lists of matrices with one row per case.
failed_cases <- function(obs, prob) {
  status <- function(o) which(!stats::complete.cases(o[, grepl("\\.(chg|sig)_", colnames(o)), drop = FALSE]))
  sort(unique(c(unlist(lapply(c(obs, prob), attr, "failed")), unlist(lapply(obs, status)),
                unlist(lapply(prob, function(p) which(!is.finite(rowSums(p))))))))
}
keep_cases <- function(s, i) list(x = s$x[i, , drop = FALSE], base = s$base[i], binary = s$binary[i])

# Probabilities of the calculation for every case: six events and the
# baseline status of each.
score_set <- function(s, frozen, estimator, cores) {
  r <- parallel::mclapply(seq_along(s$base), function(i) tryCatch({
    z <- s$base[[i]]; h <- frozen$hyper[[if (s$binary[i]) "binary" else "other"]]
    p_rule(z$yi, z$vi, z$ni, z$n_new, h$beta_ab, h$mix, frozen$contam, estimator)
  }, error = function(e) conditionMessage(e)), mc.cores = cores)
  bind_cases(r, "scoring", 2L * length(EVENTS))
}

# ---- comparators ------------------------------------------------------------
# Everything a reviewer could compute before extraction (as in
# 34-machine-learning-comparator.R).
features <- function(s, obs, est) {
  x <- s$x
  feat <- t(vapply(s$base, function(z) {
    unit <- stats::median(z$ni * z$vi)                 # per-participant variance
    c(k_prev = length(z$yi), n_prev = sum(z$ni), k_new = length(z$n_new), n_new = sum(z$n_new),
      growth = sum(z$n_new) / sum(z$ni), k_growth = length(z$n_new) / length(z$yi),
      largest_new = max(z$n_new) / stats::median(z$ni), smallest_new = min(z$n_new) / stats::median(z$ni),
      weight_ratio = (sum(z$n_new) / unit) / sum(1 / z$vi), spread_n = stats::mad(log(z$ni)),
      spread_y = stats::sd(z$yi), spread_unit = stats::mad(log(z$ni * z$vi)))
  }, numeric(12)))
  data.frame(feat, dist_z = cap_distance(obs[, paste0(est, ".dist_z")]),
             dist_t = cap_distance(obs[, paste0(est, ".dist_t")]),
             hk = obs[, paste0(est, ".hk_used")], sig_wald = obs[, paste0(est, ".sig_wald")],
             sig_hk = obs[, paste0(est, ".sig_hk")], sig_rule = obs[, paste0(est, ".sig_cochrane")],
             z_prev = x$yi_prev / x$se_prev, i2 = x$i2_prev, tau_rel = x$tau2_prev / (x$se_prev^2 * x$k_prev),
             binary = as.numeric(s$binary))
}
logistic_frame <- function(s, obs, est, ev) {
  x <- s$x
  data.frame(dz = cap_distance(obs[, paste0(est, ".dist_z")]), dt = cap_distance(obs[, paste0(est, ".dist_t")]),
             hk = obs[, paste0(est, ".hk_used")] == 1, sig = obs[, paste0(est, ".sig_", ev)] == 1,
             lgrow = log(x$n_new_total / x$n_prev), lk = log(x$k_new), kprev = log(x$k_prev))
}
# Logistic model and random forest fitted to one outcome on the development
# cases. Returns a function that scores another set of cases, once the fit
# has been checked against the frozen one.
frozen_comparators <- function(dev, obs_dev, est, ev, seed) {
  chg <- paste0(est, ".chg_", ev)
  dev_log <- cbind(y = obs_dev[, chg], logistic_frame(dev, obs_dev, est, ev))
  fit_log <- suppressWarnings(stats::glm(y ~ (dz + dt) * sig * hk + lgrow + lk + kprev,
                                         family = stats::binomial(), data = dev_log))
  dev_for <- data.frame(y = factor(obs_dev[, chg] == 1, levels = c(FALSE, TRUE)), features(dev, obs_dev, est))
  fit_for <- ranger::ranger(y ~ ., data = dev_for, num.trees = 1000, probability = TRUE,
                            min.node.size = 20, seed = seed, num.threads = 8)
  score <- function(s, obs) {
    out <- data.frame(
      logistic = suppressWarnings(stats::predict(fit_log, logistic_frame(s, obs, est, ev), type = "response")),
      forest = stats::predict(fit_for, features(s, obs, est), num.threads = 8)$predictions[, "TRUE"])
    stopifnot(all(is.finite(out$logistic)), all(is.finite(out$forest)))
    out
  }
  check_frozen(est, ev, score(dev, obs_dev))
  score
}
# The comparators are refitted in every run, so "frozen" is enforced rather
# than assumed: two checksums of their predictions on the development cases
# (sums weighted by a cosine and a sine of the position of the case; a plain
# sum would only repeat the number of events for the logistic model) are
# recorded once (38-rule-evaluation.R development --freeze), committed with
# the protocol, and every later fit must reproduce them. The scripts fit and
# check every comparator before any case is evaluated.
FROZEN_FILE <- file.path("analysis", "frozen-comparators.csv")
check_frozen <- function(est, ev, pred) {
  now <- data.frame(
    estimator = est, event = ev, comparator = rep(names(pred), each = 2L), check = c("cosine", "sine"),
    value = unlist(lapply(pred, function(p) c(sum(p * cos(seq_along(p))), sum(p * sin(seq_along(p))))), use.names = FALSE),
    cases = nrow(pred), r = R.version.string, ranger = as.character(utils::packageVersion("ranger")),
    stringsAsFactors = FALSE)
  saved <- if (file.exists(FROZEN_FILE)) utils::read.csv(FROZEN_FILE, stringsAsFactors = FALSE) else now[0, ]
  mine <- saved$estimator == est & saved$event == ev
  if (isTRUE(getOption("revtriage.freeze"))) {
    out <- rbind(saved[!mine, ], now)
    out$value <- format(out$value, digits = 15, trim = TRUE)
    utils::write.csv(out, FROZEN_FILE, row.names = FALSE)
    return(invisible(TRUE))
  }
  saved <- saved[mine, ]
  if (!nrow(saved)) {
    stop("the comparators are not frozen: run 38-rule-evaluation.R development --freeze and commit ", FROZEN_FILE, call. = FALSE)
  }
  same <- identical(saved$comparator, now$comparator) && identical(saved$check, now$check) &&
    all(saved$cases == now$cases) && all(abs(saved$value - now$value) < 1e-6)
  if (!same) {
    stop(sprintf("the comparators fitted now (%s, ranger %s) differ from the frozen ones (%s, ranger %s)",
                 now$r[1], now$ranger[1], saved$r[1], saved$ranger[1]), call. = FALSE)
  }
  invisible(TRUE)
}
# The comparators of every analysis in `specs`, fitted and checked.
all_comparators <- function(specs, dev, seed) {
  lapply(specs, function(sp) frozen_comparators(dev, dev$obs, sp[1], sp[2], seed))
}
# The out-of-time cases about to be evaluated are those protocol 02 evaluated:
# the copy stored with its scores (24-out-of-time-score.R) holds the same
# cases, in the same order, with the same values in every column they share.
same_as_protocol_02 <- function(cases, file) {
  old <- readRDS(file.path("analysis", "data", "cochrane-updates", file))$cases
  old <- old[old$set %in% unique(cases$set), , drop = FALSE]
  shared <- intersect(names(old), names(cases))
  needed <- c("case_id", "review_id", "set", "later_analysis", "k_prev", "k_new", "yi", "sei", "ni", "n_new",
              "est_prev", "se_prev", "est_modelled", "se_modelled", "est_published", "se_published")
  if (!(all(needed %in% shared) && identical(old$case_id, cases$case_id) &&
        isTRUE(all.equal(old[shared], cases[shared], check.attributes = FALSE)))) {
    stop("the out-of-time cases differ from those of protocol 02 stored in ", file, call. = FALSE)
  }
  invisible(TRUE)
}
# Minus the distance of the baseline to the critical value of the rule.
closeness <- function(obs, est, ev) {
  dz <- obs[, paste0(est, ".dist_z")]; dt <- obs[, paste0(est, ".dist_t")]
  -cap_distance(switch(ev, wald = dz, hk = dt, cochrane = ifelse(obs[, paste0(est, ".hk_used")] == 1, dt, dz)))
}
# The development cases of the retrospective design, their outcomes
# (recomputed and checked against the stored ones) and their stored scores.
load_development <- function(studies, env, cores) {
  dev <- load_set("development", studies, env)
  saved <- readRDS(file.path("analysis", "data", "analysis-rule-development.rds"))
  stopifnot(identical(saved$case_id, dev$x$case_id), length(saved$reml_cases) == nrow(dev$x))
  obs <- outcomes(dev$base, cores)
  same <- intersect(colnames(saved$obs), colnames(obs))
  stopifnot(length(same) == ncol(saved$obs),
            isTRUE(all.equal(obs[, same], saved$obs[, same], check.attributes = FALSE)))
  c(dev, list(obs = obs, dl = saved$dl, reml = saved$reml))
}
# The retrospective cases of one set of reviews. `env` is 02-build-cases.R.
load_set <- function(set, studies, env) {
  x <- readRDS(file.path("analysis", "data", sprintf("cases-%s.rds", set)))
  stopifnot(all(x$set == set))
  d <- studies[studies$ma %in% x$case_id, , drop = FALSE]
  rows <- split(seq_len(nrow(d)), d$ma)
  base <- lapply(seq_len(nrow(x)), function(i) {
    s <- d[rows[[x$case_id[i]]], , drop = FALSE]
    prev <- s$study.year <= x$cut_year[i]
    new <- s$study.year > x$cut_year[i] & s$study.year <= x$cut_year[i] + env$CFG$window_years
    o <- order(s$study.year[new])
    list(yi = s$yi[prev], vi = s$sei[prev]^2, ni = s$n[prev], n_new = s$n[new][o],
         y_new = s$yi[new][o], v_new = s$sei[new][o]^2, all_rct = all(s$RCT[prev | new] == "yes"))
  })
  list(x = x, base = base, binary = x$outcome_flag %in% c("DICH", "IPD"))
}

# ---- measures ---------------------------------------------------------------
auc <- function(s, y) {
  if (!any(y) || all(y)) return(NA_real_)
  r <- rank(s); n1 <- sum(y); n0 <- sum(!y)
  (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
ece <- function(p, y, groups = 10) {
  g <- cut(rank(p, ties.method = "first"), groups)
  mean(abs(tapply(p, g, mean) - tapply(y, g, mean)))
}
# Logistic calibration slope, reported for completeness as in protocol 02:
# probabilities are floored (and capped) before the logit.
cal_slope <- function(p, y, floor = 1e-4) {
  if (!any(y) || all(y)) return(NA_real_)
  lp <- stats::qlogis(pmin(pmax(p, floor), 1 - floor))
  unname(stats::coef(suppressWarnings(stats::glm(y ~ lp, family = stats::binomial())))[2])
}
deciles <- function(p, y) {
  g <- cut(rank(p, ties.method = "first"), 10, labels = FALSE)
  data.frame(decile = 1:10, n = as.vector(table(g)), predicted = as.vector(tapply(p, g, mean)),
             observed = as.vector(tapply(y, g, mean)))
}
# Share of all status changes captured when only a share of the portfolio is
# updated, ranking by `s` (ties broken at random).
SHARES <- c(0.1, 0.2, 0.3)
capture <- function(s, y) vapply(SHARES, function(a) {
  top <- order(-s, stats::runif(length(s)))[seq_len(round(a * length(s)))]
  sum(y[top]) / sum(y)
}, 0)
interval <- function(v) stats::quantile(v, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
fmt <- function(est, ci, digits = 3) {
  sprintf(paste0("%.", digits, "f (%.", digits, "f to %.", digits, "f)"), est, ci[1], ci[2])
}
# Measures of the calculation `p` and its comparators (data frame `cmp` with
# logistic, forest, published, closeness) against the outcome `y`, for the
# cases `i`; `sig` is the baseline status.
rule_measures <- function(i, p, cmp, y, sig) {
  yy <- y[i]; ss <- sig[i]; pp <- p[i]; a <- auc(pp, yy)
  c(auc = a, auc_logistic = auc(cmp$logistic[i], yy), auc_forest = auc(cmp$forest[i], yy),
    auc_published = auc(cmp$published[i], yy), auc_closeness = auc(cmp$closeness[i], yy),
    diff_logistic = a - auc(cmp$logistic[i], yy), diff_forest = a - auc(cmp$forest[i], yy),
    diff_published = a - auc(cmp$published[i], yy),
    auc_gain = auc(pp[!ss], yy[!ss]), auc_lose = auc(pp[ss], yy[ss]),
    brier = mean((pp - yy)^2), brier_logistic = mean((cmp$logistic[i] - yy)^2),
    brier_forest = mean((cmp$forest[i] - yy)^2),
    citl_gain = mean(pp[!ss]) - mean(yy[!ss]), citl_lose = mean(pp[ss]) - mean(yy[ss]))
}
# Point estimates and intervals by bootstrap of whole reviews.
rule_bootstrap <- function(p, cmp, y, sig, review_id, resamples, seed) {
  by <- split(seq_along(review_id), review_id); reviews <- names(by)
  point <- rule_measures(seq_along(y), p, cmp, y, sig)
  set.seed(seed)
  boot <- replicate(resamples, rule_measures(unlist(by[sample(reviews, replace = TRUE)], use.names = FALSE), p, cmp, y, sig))
  list(point = point, ci = apply(boot, 1, interval))
}
print_measures <- function(m, p, cmp, y, sig) {
  point <- m$point; ci <- m$ci
  cat(sprintf("%d cases, %d status changes (%.1f%%); baseline excludes the null in %d (%.1f%%)\n",
              length(y), sum(y), 100 * mean(y), sum(sig), 100 * mean(sig)))
  cat(sprintf("AUC: calculation %s; logistic %.3f; forest %.3f; published method %.3f; closeness %.3f\n",
              fmt(point[["auc"]], ci[, "auc"]), point[["auc_logistic"]], point[["auc_forest"]],
              point[["auc_published"]], point[["auc_closeness"]]))
  cat(sprintf("difference in AUC: against logistic %s; against forest %s; against published %s\n",
              fmt(point[["diff_logistic"]], ci[, "diff_logistic"]), fmt(point[["diff_forest"]], ci[, "diff_forest"]),
              fmt(point[["diff_published"]], ci[, "diff_published"])))
  cat(sprintf("AUC by direction: gain %s; lose %s\n", fmt(point[["auc_gain"]], ci[, "auc_gain"]),
              fmt(point[["auc_lose"]], ci[, "auc_lose"])))
  cat(sprintf("Brier: calculation %.4f; logistic %.4f; forest %.4f\n", point[["brier"]],
              point[["brier_logistic"]], point[["brier_forest"]]))
  cat(sprintf("decile error: calculation %.3f; logistic %.3f; forest %.3f\n", ece(p, y), ece(cmp$logistic, y), ece(cmp$forest, y)))
  cat(sprintf("predicted minus observed: gain %s (n %d); lose %s (n %d)\n",
              fmt(point[["citl_gain"]], ci[, "citl_gain"]), sum(!sig), fmt(point[["citl_lose"]], ci[, "citl_lose"]), sum(sig)))
  cat(sprintf("calibration slope, for completeness (floor 1e-4): gain %.2f; lose %.2f\n",
              cal_slope(p[!sig], y[!sig]), cal_slope(p[sig], y[sig])))
}

# ---- out-of-time cases --------------------------------------------------------
# Shared by the out-of-time evaluations: 39-rule-out-of-time.R (the 2019
# analysis against the later version), 41-rule-version-pairs.R (pairs of
# versions after 2019 and the prospective follow-up).

# The cases of 23-out-of-time-cases.R or 40-version-pair-cases.R as a set of
# baselines. The effects stored with each case must reproduce the pooled
# estimates stored with it. `b` is 02-build-cases.R.
out_of_time_set <- function(cases, b) {
  vec <- function(s) as.numeric(strsplit(s, ";", fixed = TRUE)[[1]])
  base <- lapply(seq_len(nrow(cases)), function(i) {
    list(yi = vec(cases$yi[i]), vi = vec(cases$sei[i])^2, ni = vec(cases$ni[i]), n_new = vec(cases$n_new[i]),
         y_new = vec(cases$yi_new[i]), v_new = vec(cases$sei_new[i])^2,
         y_later = vec(cases$yi_later[i]), v_later = vec(cases$sei_later[i])^2)
  })
  pooled <- lapply(base, function(z) b$pool_dl(z$yi, sqrt(z$vi)))
  get <- function(name) vapply(pooled, function(p) p[[name]], 0)
  stopifnot(isTRUE(all.equal(get("mu"), cases$est_prev)), isTRUE(all.equal(get("se"), cases$se_prev)))
  # The effects of the new studies and of the later analysis reproduce the
  # updated analyses stored with the case (for the cases of 23, those that
  # same_as_protocol_02() checks to be the ones protocol 02 evaluated).
  again <- function(y, v, name) vapply(seq_along(base), function(i) b$pool_dl(base[[i]][[y]], sqrt(base[[i]][[v]]))[[name]], 0)
  modelled <- lapply(base, function(z) b$pool_dl(c(z$yi, z$y_new), sqrt(c(z$vi, z$v_new))))
  stopifnot(isTRUE(all.equal(vapply(modelled, function(p) p$mu, 0), cases$est_modelled)),
            isTRUE(all.equal(vapply(modelled, function(p) p$se, 0), cases$se_modelled)),
            isTRUE(all.equal(again("y_later", "v_later", "mu"), cases$est_published)),
            isTRUE(all.equal(again("y_later", "v_later", "se"), cases$se_published)))
  list(
    x = data.frame(review_id = cases$review_id, k_prev = cases$k_prev, k_new = cases$k_new,
                   n_prev = vapply(base, function(z) sum(z$ni), 0), n_new_total = vapply(base, function(z) sum(z$n_new), 0),
                   yi_prev = get("mu"), se_prev = get("se"), tau2_prev = get("tau2"), i2_prev = get("i2")),
    base = base, binary = cases$outcome == "binary")
}
# Outcomes as modelled and as published, and the probabilities of the frozen
# method. A case whose outcome or probability cannot be computed is excluded
# from every method and counted; nothing is changed to recover it.
out_of_time_score <- function(cases, tg, frozen, CORES) {
  base <- tg$base
  obs <- list(modelled = outcomes(base, CORES),
              published = outcomes(base, CORES, updated = function(z) list(y = z$y_later, v = z$v_later)))
  p_dl <- score_set(tg, frozen, "DL", CORES); p_reml <- score_set(tg, frozen, "REML", CORES)
  bad <- failed_cases(obs, list(p_dl, p_reml))
  excluded <- cases$case_id[bad]
  if (length(bad)) {
    cat(sprintf("EXCLUDED: %d of %d cases could not be computed: %s\n", length(bad), nrow(cases), paste(excluded, collapse = ", ")))
    cases <- cases[-bad, , drop = FALSE]; tg <- keep_cases(tg, -bad)
    obs <- lapply(obs, function(o) o[-bad, , drop = FALSE])
    p_dl <- p_dl[-bad, , drop = FALSE]; p_reml <- p_reml[-bad, , drop = FALSE]
  }
  stopifnot(all(p_reml[, "sig0.cochrane"] == obs$modelled[, "REML.sig_cochrane"]))
  list(cases = cases, tg = tg, obs = obs, dl = p_dl, reml = p_reml, excluded = excluded)
}
# The predictions of every method, complete, before anything is summarised.
# The comparators see the baseline only, which is the same for both outcomes.
out_of_time_predictions <- function(SPECS, fits, tg, obs, p_dl, p_reml) {
  lapply(seq_along(SPECS), function(j) {
    est <- SPECS[[j]][1]; ev <- SPECS[[j]][2]
    cmp <- cbind(fits[[j]](tg, obs$modelled), published = p_dl[, "wald"], closeness = closeness(obs$modelled, est, ev))
    stopifnot(all(is.finite((if (est == "DL") p_dl else p_reml)[, ev])), all(is.finite(as.matrix(cmp))))
    cmp
  })
}
# The measures of one analysis on one group of cases and one outcome, printed
# and returned. With fewer than `min_changes` status changes only the counts
# and the mean predicted against observed are given (protocol 03, sections 8c
# and 8e): no AUC, no comparison, no fifths.
out_of_time_report <- function(title, p, cmp, y, sig, review, B, SEED, min_changes = 0L) {
  by <- split(seq_along(review), review)
  full <- sum(y) >= min_changes
  if (full) m <- rule_bootstrap(p, cmp, y, sig, review, B, SEED)
  set.seed(SEED)
  gap <- replicate(B, { j <- unlist(by[sample(names(by), replace = TRUE)], use.names = FALSE); mean(p[j]) - mean(y[j]) })
  cat(sprintf("\n===== %s =====\n", title))
  if (full) print_measures(m, p, cmp, y, sig) else {
    cat(sprintf("%d cases, %d status changes (%.1f%%); baseline excludes the null in %d (%.1f%%)\n",
                length(y), sum(y), 100 * mean(y), sum(sig), 100 * mean(sig)))
    cat(sprintf("fewer than %d status changes: no AUC, no comparison\n", min_changes))
  }
  cat(sprintf("predicted minus observed, all cases: %s\n", fmt(mean(p) - mean(y), interval(gap))))
  if (full) {
    fifth <- cut(rank(p, ties.method = "first"), 5)
    cat("fifths, predicted/observed: ", paste(sprintf("%.2f/%.2f", tapply(p, fifth, mean), tapply(y, fifth, mean)), collapse = " "), "\n")
  }
  c(if (full) list(point = m$point, ci = m$ci),
    list(gap = c(mean(p) - mean(y), interval(gap)), cases = length(y), changes = sum(y), mean_predicted = mean(p)))
}
