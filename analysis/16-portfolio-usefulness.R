# Development analysis: usefulness for a portfolio. If only a share of the
# meta-analyses can be updated, how many of the status changes are captured
# when they are ranked by each method?
#
# Run from the repository root:  Rscript analysis/16-portfolio-usefulness.R

x <- readRDS(file.path("analysis", "data", "cases-development.rds"))
study <- readRDS(file.path("analysis", "data", "study-level-development.rds"))
bench <- readRDS(file.path("analysis", "data", "benchmark-development.rds"))
ref <- readRDS(file.path("analysis", "data", "reference-simulation-development.rds"))
stopifnot(identical(bench$case_id, x$case_id), length(study$study_level_by_type) == nrow(x))
y <- x$changed
z <- abs(x$yi_prev / x$se_prev)
scores <- list(
  study_level = study$study_level_by_type,
  simple_model_cv = bench$simple_model,
  summary_formula = ref$formula_integrated,
  closeness = -abs(z - stats::qnorm(0.975)),
  participant_growth = x$n_new_total / x$n_prev,
  number_of_new_studies = x$k_new
)
shares <- c(0.10, 0.20, 0.30)
capture <- function(s) vapply(shares, function(a) {
  top <- order(-s, stats::runif(length(s)))[seq_len(round(a * length(s)))]
  sum(y[top]) / sum(y)
}, numeric(1))
set.seed(20261129)
out <- t(sapply(scores, capture))
out <- rbind(out, best_possible = pmin(1, shares * length(y) / sum(y)), random = shares)
colnames(out) <- sprintf("top %d%%", round(100 * shares))
cat(sprintf("development: %d meta-analyses, %d status changes (%.1f%%)\n",
            length(y), sum(y), 100 * mean(y)))
cat("share of all status changes captured\n")
print(round(out, 3))
# Workload to capture a given share of the changes.
need <- function(s, target) {
  o <- order(-s, stats::runif(length(s)))
  which(cumsum(y[o]) >= target * sum(y))[1] / length(y)
}
cat("\nshare of the portfolio that must be updated to capture 80% and 90% of the changes\n")
print(round(t(sapply(scores, function(s) c(`80%` = need(s, 0.8), `90%` = need(s, 0.9)))), 3))
