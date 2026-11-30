# Development experiment (feasibility): can the arrival of new studies be
# predicted from the history of a meta-analysis alone, i.e. without a search?
# If so, the crossing probability can be turned into a "shelf life": the
# probability that the significance status changes within a horizon, known at
# the time the review is published.
#
# Cases here differ from 02-build-cases.R: the cut is any calendar year (not
# only years with a study) and meta-analyses that received NO new study in the
# window are kept. The data carry no search date, so the latest study year
# anywhere in the review is used as a proxy for the end of observation, and a
# window must close on or before it. This conditions on the review having some
# later study in some meta-analysis; treat absolute rates as optimistic.
#
# Development reviews only. Run from the repository root:
#   Rscript analysis/07-arrival-feasibility.R [horizon in years, default 5] [proxy]

cli <- commandArgs(trailingOnly = TRUE)
HORIZON <- if (any(grepl("^[0-9]+$", cli))) as.integer(cli[grepl("^[0-9]+$", cli)][1]) else 5L
K_MIN <- 3L

builder <- new.env()
sys.source(file.path("analysis", "02-build-cases.R"), envir = builder)
formula_env <- new.env()
invisible(utils::capture.output(
  suppressWarnings(sys.source(file.path("analysis", "05-integrated-formula.R"),
                              envir = formula_env))
))
p_change <- formula_env$p_change
auc <- formula_env$auc
calib <- formula_env$calib
pool_dl <- builder$pool_dl
hash_int <- builder$hash_int

d <- builder$load_studies()
d <- d[builder$assign_set(d$id) == "development", , drop = FALSE]
last_study <- tapply(d$study.year, d$id, max)
if ("proxy" %in% commandArgs(trailingOnly = TRUE)) {
  review_end <- last_study
} else {
  # Observation ends the year before the snapshot version was published (the
  # search precedes publication). Reviews whose date is a placeholder or
  # earlier than their own latest study are dropped.
  rd <- utils::read.csv(file.path("analysis", "data", "review-dates.csv"))
  rd <- rd[!rd$placeholder_date & rd$review_id %in% names(last_study), ]
  pub_year <- as.integer(substr(rd$published, 1L, 4L))
  ok <- pub_year >= last_study[rd$review_id]
  cat(sprintf("review dates: %d usable, %d dropped (published before latest study); median years from latest study to publication: %g\n",
              sum(ok), sum(!ok), stats::median(pub_year[ok] - last_study[rd$review_id][ok])))
  review_end <- stats::setNames(pub_year[ok] - 1L, rd$review_id[ok])
  d <- d[d$id %in% names(review_end), , drop = FALSE]
}
review_studies <- lapply(split(d[, c("study.name", "study.year")], d$id),
                         function(x) x[!duplicated(x$study.name), ])

build <- function(s) {
  if (nrow(s) < K_MIN || anyDuplicated(s$study.name) > 0L) return(NULL)
  yrs <- sort(s$study.year)
  first_ok <- yrs[K_MIN]
  last_ok <- review_end[[s$id[1L]]] - HORIZON
  if (first_ok > last_ok) return(NULL)
  cuts <- seq(first_ok, last_ok)
  cut <- cuts[hash_int(paste0("revtriage-shelf-v1:", s$ma[1L])) %% length(cuts) + 1L]
  prev <- s$study.year <= cut
  new <- s$study.year > cut & s$study.year <= cut + HORIZON
  b <- pool_dl(s$yi[prev], s$sei[prev])
  u <- if (any(new)) pool_dl(s$yi[prev | new], s$sei[prev | new]) else b
  rs <- review_studies[[s$id[1L]]]
  data.frame(
    case_id = s$ma[1L], review_id = s$id[1L], cut_year = cut,
    k_prev = sum(prev), n_prev = sum(s$n[prev]),
    yi_prev = b$mu, se_prev = b$se, tau2_prev = b$tau2, q_prev = b$q,
    sig_prev = b$sig,
    rate5 = sum(s$study.year > cut - 5L & prev),
    rate10 = sum(s$study.year > cut - 10L & prev),
    gap = cut - max(s$study.year[prev]),
    age = cut - min(s$study.year),
    med_n = stats::median(s$n[prev]),
    rev_rate5 = sum(rs$study.year > cut - 5L & rs$study.year <= cut),
    k_new = sum(new), n_new_total = sum(s$n[new]),
    med_n_new = if (any(new)) stats::median(s$n[new]) else NA_real_,
    n_new = paste(s$n[new], collapse = ";"),
    changed = b$sig != u$sig,
    stringsAsFactors = FALSE
  )
}
groups <- split(seq_len(nrow(d)), d$ma)
cases <- do.call(rbind, lapply(groups, function(ix) build(d[ix, , drop = FALSE])))
rownames(cases) <- NULL

cases$any_new <- cases$k_new > 0L
any_new <- cases$any_new
cat(sprintf("%d cases, %d reviews; any new study in %d years: %.1f%%; status change: %.1f%%\n",
            nrow(cases), length(unique(cases$review_id)), HORIZON,
            100 * mean(any_new), 100 * mean(cases$changed)))
cat("new studies per case: "); print(round(prop.table(table(pmin(cases$k_new, 5L))), 3))

# ---- 1. Is arrival predictable? (5-fold by review) ---------------------------

ids <- unique(cases$review_id)
fold <- (hash_int(paste0("revtriage-cv-v1:", ids)) %% 5L)[match(cases$review_id, ids)]
cv <- function(formula, family, data = cases) {
  p <- numeric(nrow(data))
  for (f in 0:4) {
    m <- suppressWarnings(stats::glm(formula, family = family, data = data[fold != f, ]))
    p[fold == f] <- stats::predict(m, data[fold == f, ], type = "response")
  }
  p
}
feat <- ~ log1p(rate5) + log1p(rate10) + log1p(gap) + log(k_prev) +
  log1p(rev_rate5) + log(age + 1) + cut_year
p_any <- cv(update(feat, any_new ~ .), stats::binomial())
lambda <- cv(update(feat, k_new ~ .), stats::poisson())
lambda_naive <- pmax(cases$rate5, 0.05)  # "the last five years repeat"

cat("\n-- any new study within the horizon (AUC) --\n")
print(round(c(model_cv = auc(p_any, any_new),
              recent_rate_only = auc(cases$rate5, any_new),
              years_since_last = auc(-cases$gap, any_new),
              review_activity = auc(cases$rev_rate5, any_new)), 3))
cc <- calib(p_any, any_new)
cat(sprintf("model_cv calibration: intercept %.2f, slope %.2f\n", cc[1], cc[2]))
cat("\n-- number of new studies --\n")
print(round(c(spearman_model = stats::cor(lambda, cases$k_new, method = "spearman"),
              spearman_naive = stats::cor(lambda_naive, cases$k_new, method = "spearman"),
              mean_pred = mean(lambda), mean_obs = mean(cases$k_new),
              mae_model = mean(abs(lambda - cases$k_new)),
              mae_naive = mean(abs(lambda_naive - cases$k_new))), 3))
dec <- cut(lambda, unique(stats::quantile(lambda, 0:5 / 5)), include.lowest = TRUE)
print(round(cbind(n = table(dec), predicted = tapply(lambda, dec, mean),
                  observed = tapply(cases$k_new, dec, mean)), 2))
cat("\n-- size of new studies (cases with any) --\n")
cat(sprintf("Spearman, median new size vs median previous size: %.3f; median ratio new/previous: %.2f\n",
            stats::cor(cases$med_n[any_new], cases$med_n_new[any_new], method = "spearman"),
            stats::median(cases$med_n_new[any_new] / cases$med_n[any_new])))

# ---- 2. End to end: status change within the horizon, without a search ------

shelf <- function(i, lam) {
  kmax <- max(1L, stats::qpois(0.999, lam))
  w <- stats::dpois(seq_len(kmax), lam)
  pc <- vapply(seq_len(kmax), function(k) {
    p_change(cases$yi_prev[i], cases$se_prev[i], cases$k_prev[i], cases$n_prev[i],
             cases$tau2_prev[i], cases$q_prev[i], rep(cases$med_n[i], k),
             cases$sig_prev[i])
  }, numeric(1))
  sum(w * pc)
}
oracle <- function(i) {
  if (cases$k_new[i] == 0L) return(0)
  p_change(cases$yi_prev[i], cases$se_prev[i], cases$k_prev[i], cases$n_prev[i],
           cases$tau2_prev[i], cases$q_prev[i],
           as.numeric(strsplit(cases$n_new[i], ";", fixed = TRUE)[[1]]),
           cases$sig_prev[i])
}
idx <- seq_len(nrow(cases))
y <- cases$changed
cases$closeness <- -abs(abs(cases$yi_prev / cases$se_prev) - stats::qnorm(0.975))
saveRDS(cases, file.path("analysis", "data", sprintf("shelf-development-%dy.rds", HORIZON)))
scores <- list(
  shelf_model      = vapply(idx, function(i) shelf(i, lambda[i]), numeric(1)),
  shelf_naive_rate = vapply(idx, function(i) shelf(i, lambda_naive[i]), numeric(1)),
  closeness_only   = cases$closeness,
  arrival_only     = p_any,
  logistic_cv      = cv(update(feat, y ~ . + closeness + sig_prev), stats::binomial(),
                        data = cbind(cases, y = y)),
  with_search      = vapply(idx, oracle, numeric(1))
)
cat("\n-- status change within the horizon, all cases --\n")
out <- t(sapply(scores, function(p) {
  prob <- all(p >= 0 & p <= 1)
  cc <- if (prob) calib(p, y) else c(NA, NA)
  c(auc = auc(p, y), brier = if (prob) mean((p - y)^2) else NA,
    cal_int = cc[1], cal_slope = cc[2], mean_pred = if (prob) mean(p) else NA)
}))
print(round(out, 3))
cat(sprintf("observed rate %.3f\n", mean(y)))
