# Development analysis: an update policy built on the shelf life.
#
# A fixed rule revisits every meta-analysis after the same number of years.
# The alternative revisits only the share with the highest probability of a
# status change within that horizon, given at publication, without any search.
# For each horizon: the status changes captured for a given workload, the
# workload needed to capture a given share, and the number of meta-analyses
# revisited per change found. Intervals by bootstrap of whole reviews.
#
# Rankings compared (all known at the cut, none needs a search):
#   shelf_life        p_shelf of 15-shelf-life.R
#   closeness         negative distance of |z| from the critical value
#   recent_studies    studies of the meta-analysis in the last 5 years
#   review_activity   studies of the whole review in the last 5 years
# and, as the ceiling that does need a search, p_status_change() with the true
# sizes of the new studies (with_search).
#
# Run from the repository root:  Rscript analysis/21-update-policy.R

B <- 2000L
shares <- c(0.10, 0.20, 0.30, 0.50)
targets <- c(0.50, 0.80)
capture <- function(s, y, a) {
  top <- order(-s)[seq_len(round(a * length(s)))]
  sum(y[top]) / sum(y)
}
need <- function(s, y, target) which(cumsum(y[order(-s)]) >= target * sum(y))[1] / length(y)
per_change <- function(s, y, a) {
  top <- order(-s)[seq_len(round(a * length(s)))]
  length(top) / sum(y[top])
}
stats_of <- function(x) {
  set <- list(shelf_life = x$p_shelf, closeness = x$closeness, recent_studies = x$rate5,
              review_activity = x$rev_rate5, with_search = x$p_search)
  jit <- stats::runif(nrow(x)) * 1e-9
  unlist(lapply(set, function(s) {
    s <- s + jit
    c(vapply(shares, function(a) capture(s, x$changed, a), 0),
      vapply(targets, function(t) need(s, x$changed, t), 0),
      per_change(s, x$changed, 0.20))
  }))
}
labels <- c(sprintf("captured at %d%%", round(100 * shares)),
            sprintf("workload for %d%%", round(100 * targets)), "revisited per change, top 20%")
out <- list()
for (h in c(2L, 5L, 10L)) {
  x <- readRDS(file.path("analysis", "data", sprintf("shelf-scores-development-%dy.rds", h)))
  set.seed(20261129L + h)
  est <- stats_of(x)
  by_review <- split(seq_len(nrow(x)), x$review_id)
  boot <- replicate(B, stats_of(x[unlist(by_review[sample.int(length(by_review), replace = TRUE)]), ]))
  ci <- apply(boot, 1, stats::quantile, c(0.025, 0.975), na.rm = TRUE)
  # joint bootstrap of the difference in captured share at 20% against each rule
  i20 <- which(shares == 0.20)
  d_ci <- sapply(c("closeness", "recent_studies", "review_activity"), function(r) {
    stats::quantile(boot[paste0("shelf_life", i20), ] - boot[paste0(r, i20), ], c(0.025, 0.975))
  })
  tab <- matrix(est, ncol = length(labels), byrow = TRUE,
                dimnames = list(c("shelf_life", "closeness", "recent_studies",
                                  "review_activity", "with_search"), labels))
  cat(sprintf("\nhorizon %d years: %d meta-analyses of %d reviews, %d status changes (%.1f%%); revisiting all: %.0f per change\n",
              h, nrow(x), length(by_review), sum(x$changed), 100 * mean(x$changed), 1 / mean(x$changed)))
  print(round(tab, 3))
  cat("shelf life, 95% intervals:\n")
  print(round(ci[, 1:length(labels)], 3))
  cat("difference in share captured at 20% (shelf life minus rule), 95% intervals:\n")
  print(round(d_ci, 3))
  out[[as.character(h)]] <- list(estimate = tab, ci = ci, difference_ci = d_ci)
}
saveRDS(out, file.path("analysis", "data", "update-policy-development.rds"))
