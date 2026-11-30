# Validation pass of the study-level candidate (round 7), frozen beforehand:
# model in lib-study-level.R; hyperparameters by outcome type and discordance
# tail estimated on development only (study-level-development.rds). Comparators
# as in 08-intervals.R: integrated summary formula (no fitted parameter),
# simple logistic model fitted on development, Takwoingi's published equation.
# Confidence intervals by bootstrap of whole reviews.
#
# Run from the repository root:  Rscript analysis/14-validation-pass.R

B <- 2000L
set.seed(20261128)
source(file.path("analysis", "lib-study-level.R"))
frozen <- readRDS(file.path("analysis", "data", "study-level-development.rds"))
if (is.null(frozen$contam)) {
  frozen$contam <- readRDS(file.path("analysis", "data", "quadrature-development.rds"))$contam
}
stopifnot(length(frozen$contam) == 2L, all(is.finite(frozen$contam)),
          all(vapply(frozen$hyper, function(h) all(is.finite(h$beta_ab)), logical(1))))
fe <- new.env()
invisible(utils::capture.output(suppressWarnings(
  sys.source(file.path("analysis", "05-integrated-formula.R"), envir = fe))))
p_change <- fe$p_change
builder <- new.env()
sys.source(file.path("analysis", "02-build-cases.R"), envir = builder)
studies <- builder$load_studies()

score_set <- function(name) {
  x <- readRDS(file.path("analysis", "data", sprintf("cases-%s.rds", name)))
  stopifnot(all(x$set == name))
  d <- studies[studies$ma %in% x$case_id, , drop = FALSE]
  rows <- split(seq_len(nrow(d)), d$ma)
  sizes <- lapply(strsplit(x$n_new, ";", fixed = TRUE), as.numeric)
  x$p_int <- x$p_study <- x$wr <- NA_real_
  for (i in seq_len(nrow(x))) {
    x$p_int[i] <- p_change(x$yi_prev[i], x$se_prev[i], x$k_prev[i], x$n_prev[i],
                           x$tau2_prev[i], x$q_prev[i], sizes[[i]], x$sig_prev[i])
    s2 <- max(x$k_prev[i] * x$se_prev[i]^2 - x$tau2_prev[i], 1e-10)
    v_new <- s2 * (x$n_prev[i] / x$k_prev[i]) / sizes[[i]]
    x$wr[i] <- sum(1 / (v_new + x$tau2_prev[i])) * x$se_prev[i]^2
    if (name == "validation") {
      s <- d[rows[[x$case_id[i]]], , drop = FALSE]
      prev <- s$study.year <= x$cut_year[i]
      new <- s$study.year > x$cut_year[i] &
        s$study.year <= x$cut_year[i] + builder$CFG$window_years
      h <- frozen$hyper[[if (x$outcome_flag[i] %in% c("DICH", "IPD")) "binary" else "other"]]
      r <- p_study(s$yi[prev], s$sei[prev]^2, s$n[prev], s$n[new][order(s$study.year[new])],
                   beta_ab = h$beta_ab, mix = h$mix, contam = frozen$contam)
      stopifnot(r["sig0"] == x$sig_prev[i])
      x$p_study[i] <- r["p"]
    }
  }
  x$dist <- abs(abs(x$yi_prev / x$se_prev) - Z)
  x$lgrow <- log(x$n_new_total / x$n_prev); x$lk <- log(x$k_new); x$kprev <- log(x$k_prev)
  x
}
dev <- score_set("development")
val <- score_set("validation")
simple <- suppressWarnings(stats::glm(changed ~ dist * sig_prev + lgrow + lk + kprev,
                                      family = stats::binomial(), data = dev))
val$p_simple <- stats::predict(simple, val, type = "response")
val$p_tak <- stats::plogis(0.1207 + 0.4101 * log(val$wr) + 0.1836 * val$k_new)
stopifnot(!anyNA(val$p_study), stats::sd(val$p_study) > 0)
saveRDS(val, file.path("analysis", "data", "validation-scores.rds"))

auc <- fe$auc
ece <- function(p, y) {
  dd <- cut(rank(p, ties.method = "first"), 10)
  mean(abs(tapply(p, dd, mean) - tapply(y, dd, mean)))
}
stat <- function(x) {
  y <- x$changed; g <- !x$sig_prev
  a <- c(study = auc(x$p_study, y), integrated = auc(x$p_int, y),
         simple = auc(x$p_simple, y), takwoingi = auc(x$p_tak, y))
  c(setNames(a, paste0("auc_", names(a))),
    diff_study_integrated = unname(a["study"] - a["integrated"]),
    diff_study_simple = unname(a["study"] - a["simple"]),
    diff_study_takwoingi = unname(a["study"] - a["takwoingi"]),
    auc_study_gain = auc(x$p_study[g], y[g]), auc_study_lose = auc(x$p_study[!g], y[!g]),
    auc_simple_gain = auc(x$p_simple[g], y[g]), auc_simple_lose = auc(x$p_simple[!g], y[!g]),
    brier_study = mean((x$p_study - y)^2), brier_integrated = mean((x$p_int - y)^2),
    brier_simple = mean((x$p_simple - y)^2),
    diff_brier_study_simple = mean((x$p_study - y)^2) - mean((x$p_simple - y)^2),
    ece_study = ece(x$p_study, y), ece_integrated = ece(x$p_int, y), ece_simple = ece(x$p_simple, y),
    gap_study_gain = mean(x$p_study[g]) - mean(y[g]),
    gap_study_lose = mean(x$p_study[!g]) - mean(y[!g]),
    gap_simple_gain = mean(x$p_simple[g]) - mean(y[g]),
    gap_simple_lose = mean(x$p_simple[!g]) - mean(y[!g]))
}
rows <- split(seq_len(nrow(val)), val$review_id)
est <- stat(val)
boot <- replicate(B, stat(val[unlist(rows[sample.int(length(rows), replace = TRUE)]), ]))
ci <- t(apply(boot, 1, stats::quantile, c(0.025, 0.975)))
cat(sprintf("validation: %d cases, %d reviews, %d changes; %d bootstrap samples of reviews\n",
            nrow(val), length(rows), sum(val$changed), B))
print(round(cbind(estimate = est, ci), 3))
y <- val$changed
for (g in list(!val$sig_prev, val$sig_prev)) {
  s <- val$p_study[g]; dd <- cut(rank(s, ties.method = "first"), 10)
  cat(sprintf("deciles %s: %s\n", if (!val$sig_prev[which(g)[1]]) "gain" else "lose",
              paste(sprintf("%.3f/%.3f", tapply(s, dd, mean), tapply(y[g], dd, mean)), collapse = " ")))
}
saveRDS(list(estimate = est, ci = ci), file.path("analysis", "data", "intervals-validation-study.rds"))
