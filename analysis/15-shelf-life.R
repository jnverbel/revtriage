# Development experiment: shelf life with the study-level formula.
#
# Same cases and arrival features as 07-arrival-feasibility.R, with two changes:
#   - the number of new studies follows a negative binomial model (the Poisson
#     model of 07 under-predicted "no new study"), cross-validated by review
#   - the status-change probability is the package's p_status_change(), summed
#     over the predicted number of new studies
#   - the sizes of those studies are the quantiles of the existing sizes times
#     a growth factor (new studies are larger than earlier ones: the median
#     ratio of medians is about 1.2 to 1.3); a first version used the median
#     size for all of them and under-predicted at 10 years
#
# Run from the repository root:
#   Rscript analysis/15-shelf-life.R [horizon in years, default 5]

cli <- commandArgs(trailingOnly = TRUE)
HORIZON <- if (length(cli)) as.integer(cli[1]) else 5L
K_MAX <- 8L
source(file.path("R", "utils.R")); source(file.path("R", "status-change.R"))
builder <- new.env()
sys.source(file.path("analysis", "02-build-cases.R"), envir = builder)
x <- readRDS(file.path("analysis", "data", sprintf("shelf-development-%dy.rds", HORIZON)))
d <- builder$load_studies()
d <- d[d$ma %in% x$case_id, , drop = FALSE]
rows <- split(seq_len(nrow(d)), d$ma)
flag <- vapply(rows[x$case_id], function(ix) as.character(d$outcome.flag[ix[1]]), "")
x$outcome <- ifelse(flag %in% c("DICH", "IPD"), "binary", "other")

ids <- unique(x$review_id)
fold <- (builder$hash_int(paste0("revtriage-cv-v1:", ids)) %% 5L)[match(x$review_id, ids)]
f <- k_new ~ log1p(rate5) + log1p(rate10) + log1p(gap) + log(k_prev) +
  log1p(rev_rate5) + log(age + 1) + cut_year
x$mu <- x$theta <- x$growth <- NA_real_
for (v in 0:4) {
  m <- suppressWarnings(MASS::glm.nb(f, data = x[fold != v, ]))
  x$mu[fold == v] <- stats::predict(m, x[fold == v, ], type = "response")
  x$theta[fold == v] <- m$theta
  tr <- x[fold != v & x$k_new > 0, ]
  x$growth[fold == v] <- stats::median(tr$med_n_new / tr$med_n)
}
cat(sprintf("growth factor of new-study size: %s\n", paste(round(unique(x$growth), 3), collapse = " ")))
cat(sprintf("%d cases; no new study: observed %.3f, negative binomial %.3f, Poisson would give %.3f\n",
            nrow(x), mean(x$k_new == 0), mean(stats::dnbinom(0, mu = x$mu, size = x$theta)),
            mean(stats::dpois(0, x$mu))))

score <- function(i) {
  s <- d[rows[[x$case_id[i]]], , drop = FALSE]
  prev <- s$study.year <= x$cut_year[i]
  new <- s$study.year > x$cut_year[i] & s$study.year <= x$cut_year[i] + HORIZON
  pk <- stats::dnbinom(seq_len(K_MAX), mu = x$mu[i], size = x$theta[i])
  pk[K_MAX] <- pk[K_MAX] + stats::pnbinom(K_MAX, mu = x$mu[i], size = x$theta[i],
                                          lower.tail = FALSE)
  sizes <- function(k) {
    pmax(2, x$growth[i] * unname(stats::quantile(s$n[prev], (seq_len(k) - 0.5) / k)))
  }
  pc <- vapply(seq_len(K_MAX), function(k) {
    if (pk[k] < 1e-4) return(0)
    p_status_change(s$yi[prev], s$sei[prev], s$n[prev], sizes(k), x$outcome[i])$p_change
  }, numeric(1))
  with_search <- if (any(new)) {
    p_status_change(s$yi[prev], s$sei[prev], s$n[prev], s$n[new], x$outcome[i])$p_change
  } else 0
  c(shelf = sum(pk * pc), with_search = with_search)
}
res <- t(vapply(seq_len(nrow(x)), function(i) {
  if (i %% 1000L == 0L) message(sprintf("%s  %d of %d cases", format(Sys.time(), "%H:%M"), i, nrow(x)))
  score(i)
}, numeric(2)))
x$p_shelf <- res[, "shelf"]; x$p_search <- res[, "with_search"]
saveRDS(x, file.path("analysis", "data", sprintf("shelf-scores-development-%dy.rds", HORIZON)))

auc <- function(score, y) {
  r <- rank(score); n1 <- sum(y); n0 <- sum(!y)
  (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
ece <- function(p, y) {
  dd <- cut(rank(p, ties.method = "first"), 10)
  mean(abs(tapply(p, dd, mean) - tapply(y, dd, mean)))
}
y <- x$changed
out <- rbind(
  shelf_life = c(auc(x$p_shelf, y), mean((x$p_shelf - y)^2), ece(x$p_shelf, y), mean(x$p_shelf)),
  closeness_only = c(auc(x$closeness, y), NA, NA, NA),
  with_search = c(auc(x$p_search, y), mean((x$p_search - y)^2), ece(x$p_search, y), mean(x$p_search))
)
colnames(out) <- c("auc", "brier", "decile_error", "mean_pred")
cat(sprintf("horizon %d years; observed rate %.3f\n", HORIZON, mean(y)))
print(round(out, 3))
dd <- cut(rank(x$p_shelf, ties.method = "first"), 10)
cat("shelf life deciles, predicted / observed:\n",
    paste(sprintf("%.3f/%.3f", tapply(x$p_shelf, dd, mean), tapply(y, dd, mean)), collapse = " "), "\n")
