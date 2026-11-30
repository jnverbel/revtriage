# Post hoc analyses of the saved final-set scores, written after the final set
# was opened and after a round of review comments. Not in the registered
# protocol; nothing is rescored and nothing of the method is changed.
#   (a) Why the probabilities do not carry over to the
#       Hartung-Knapp-Sidik-Jonkman interval.
#   (b) Aggregation to the review: a review is flagged by the highest
#       probability among its meta-analyses, and the outcome is whether any of
#       them changed status.
#
# Run from the repository root:  Rscript analysis/29-post-hoc-final.R

B <- 2000L
set.seed(20261201)
e <- readRDS(file.path("analysis", "data", "evaluation-final.rds"))
x <- e$scores
auc <- function(s, y) { y <- as.logical(y); r <- rank(s); n1 <- sum(y); n0 <- sum(!y); (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0) }

cat("===== (a) Hartung-Knapp-Sidik-Jonkman outcome =====\n")
cat(sprintf("significant at baseline: Wald %.1f%%, HKSJ %.1f%%\n", 100 * mean(x$sig_prev), 100 * mean(x$sig_prev_hk)))
cat("baseline status, Wald (rows) against HKSJ (columns):\n"); print(table(wald = x$sig_prev, hksj = x$sig_prev_hk))
cat("status change, Wald (rows) against HKSJ (columns):\n"); print(table(wald = x$changed, hksj = x$changed_hk))
agree <- x$sig_prev == x$sig_prev_hk
grp <- interaction(ifelse(x$sig_prev, "Wald significant", "Wald not significant"),
                   ifelse(x$sig_prev_hk, "HKSJ significant", "HKSJ not significant"), sep = " / ")
print(round(t(sapply(split(x, grp), function(d) c(
  n = nrow(d), median_k = stats::median(d$k_prev), predicted = mean(d$p),
  changed_wald = mean(d$changed), changed_hksj = mean(d$changed_hk)))), 3))
cat("by number of existing studies (critical value of t with k - 1 degrees of freedom):\n")
kk <- cut(x$k_prev, c(2, 3, 4, 6, 10, Inf), labels = c("3", "4", "5-6", "7-10", "11+"))
print(round(t(sapply(split(x, kk), function(d) c(
  n = nrow(d), t_crit = stats::qt(0.975, stats::median(d$k_prev) - 1), sig_wald = mean(d$sig_prev), sig_hksj = mean(d$sig_prev_hk),
  changed_wald = mean(d$changed), changed_hksj = mean(d$changed_hk), predicted = mean(d$p),
  auc_wald = auc(d$p, d$changed), auc_hksj = auc(d$p, d$changed_hk)))), 3))
cat(sprintf("cases where both baselines agree (%d): AUC against the HKSJ change %.3f; predicted %.3f, HKSJ change %.3f\n",
            sum(agree), auc(x$p[agree], x$changed_hk[agree]), mean(x$p[agree]), mean(x$changed_hk[agree])))

cat("\n===== (b) review level =====\n")
rev <- function(d) {
  s <- split(seq_len(nrow(d)), d$review_id)
  data.frame(n_ma = lengths(s), any = vapply(s, function(i) any(d$changed[i]), NA),
             p_max = vapply(s, function(i) max(d$p[i]), 0),
             p_any = vapply(s, function(i) 1 - prod(1 - d$p[i]), 0),
             simple_max = vapply(s, function(i) max(d$p_simple[i]), 0),
             simple_any = vapply(s, function(i) 1 - prod(1 - d$p_simple[i]), 0),
             close_max = vapply(s, function(i) max(d$closeness[i]), 0),
             tak_max = vapply(s, function(i) max(d$takwoingi[i]), 0))
}
r <- rev(x)
stat <- function(r) {
  top <- function(s, a) { o <- order(-s, stats::runif(nrow(r)))[seq_len(round(a * nrow(r)))]; sum(r$any[o]) / sum(r$any) }
  c(reviews = nrow(r), any_change = mean(r$any), mean_p_any = mean(r$p_any),
    auc_max = auc(r$p_max, r$any), auc_p_any = auc(r$p_any, r$any), auc_simple_max = auc(r$simple_max, r$any), auc_simple_any = auc(r$simple_any, r$any),
    auc_closeness_max = auc(r$close_max, r$any), auc_takwoingi_max = auc(r$tak_max, r$any),
    auc_count = auc(r$n_ma, r$any),
    diff_p_any_simple = auc(r$p_any, r$any) - auc(r$simple_any, r$any),
    diff_p_any_count = auc(r$p_any, r$any) - auc(r$n_ma, r$any),
    top20_p_any = top(r$p_any, 0.2), top20_simple = top(r$simple_any, 0.2), top20_count = top(r$n_ma, 0.2))
}
boot <- replicate(B, stat(r[sample.int(nrow(r), replace = TRUE), ]))
print(round(cbind(estimate = stat(r), t(apply(boot, 1, stats::quantile, c(0.025, 0.975)))), 3))
cat("meta-analyses per review: "); print(stats::quantile(r$n_ma, c(0, .25, .5, .75, .9, 1)))
dd <- cut(rank(r$p_any, ties.method = "first"), 5)
cat("fifths of reviews, predicted probability of any change / observed: ",
    paste(sprintf("%.2f/%.2f", tapply(r$p_any, dd, mean), tapply(r$any, dd, mean)), collapse = " "), "\n")
