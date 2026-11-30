# Shelf life on one set of reviews, as written in
# protocol/PROTOCOL-02-FINAL-SET-EVALUATION.md, section 8b.
#
# Cases are built as in 07-arrival-feasibility.R (the cut is any calendar year
# and meta-analyses with no new study are kept). The arrival model (negative
# binomial) and the growth factor of the size of new studies are fitted on all
# development cases and applied unchanged to the evaluated set; in
# 15-shelf-life.R they were cross-validated inside development.
#
# Run from the repository root:
#   Rscript analysis/26-shelf-life-evaluation.R validation [horizon]   # rehearsal
#   Rscript analysis/26-shelf-life-evaluation.R final [horizon]        # ONCE per
#     horizon (2, 5 and 10), after registration

cli <- commandArgs(trailingOnly = TRUE)
SET <- if (length(cli)) cli[1] else "validation"
HORIZON <- if (length(cli) > 1L) as.integer(cli[2]) else 5L
stopifnot(SET %in% c("validation", "final"), HORIZON %in% c(2L, 5L, 10L))
B <- 2000L; K_MIN <- 3L; K_MAX <- 8L
CORES <- max(1L, parallel::detectCores() - 2L)
source(file.path("R", "utils.R")); source(file.path("R", "status-change.R"))
b <- new.env(); sys.source(file.path("analysis", "02-build-cases.R"), envir = b)
all_studies <- b$load_studies()
rd <- utils::read.csv(file.path("analysis", "data", "review-dates.csv"))

build_set <- function(set) {
  d <- all_studies[b$assign_set(all_studies$id) == set, , drop = FALSE]
  last_study <- tapply(d$study.year, d$id, max)
  r <- rd[!rd$placeholder_date & rd$review_id %in% names(last_study), ]
  pub_year <- as.integer(substr(r$published, 1L, 4L))
  ok <- pub_year >= last_study[r$review_id]
  review_end <- stats::setNames(pub_year[ok] - 1L, r$review_id[ok])
  d <- d[d$id %in% names(review_end), , drop = FALSE]
  review_studies <- lapply(split(d[, c("study.name", "study.year")], d$id),
                           function(x) x[!duplicated(x$study.name), ])
  build <- function(s) {
    if (nrow(s) < K_MIN || anyDuplicated(s$study.name) > 0L) return(NULL)
    first_ok <- sort(s$study.year)[K_MIN]
    last_ok <- review_end[[s$id[1L]]] - HORIZON
    if (first_ok > last_ok) return(NULL)
    cuts <- seq(first_ok, last_ok)
    cut <- cuts[b$hash_int(paste0("revtriage-shelf-v1:", s$ma[1L])) %% length(cuts) + 1L]
    prev <- s$study.year <= cut
    new <- s$study.year > cut & s$study.year <= cut + HORIZON
    p0 <- b$pool_dl(s$yi[prev], s$sei[prev])
    p1 <- if (any(new)) b$pool_dl(s$yi[prev | new], s$sei[prev | new]) else p0
    rs <- review_studies[[s$id[1L]]]
    data.frame(
      case_id = s$ma[1L], review_id = s$id[1L], cut_year = cut,
      k_prev = sum(prev), yi_prev = p0$mu, se_prev = p0$se, sig_prev = p0$sig,
      rate5 = sum(s$study.year > cut - 5L & prev),
      rate10 = sum(s$study.year > cut - 10L & prev),
      gap = cut - max(s$study.year[prev]), age = cut - min(s$study.year),
      med_n = stats::median(s$n[prev]),
      rev_rate5 = sum(rs$study.year > cut - 5L & rs$study.year <= cut),
      k_new = sum(new),
      med_n_new = if (any(new)) stats::median(s$n[new]) else NA_real_,
      changed = p0$sig != p1$sig,
      outcome = if (as.character(s$outcome.flag[1L]) %in% c("DICH", "IPD")) "binary" else "other",
      stringsAsFactors = FALSE
    )
  }
  groups <- split(seq_len(nrow(d)), d$ma)
  cases <- do.call(rbind, parallel::mclapply(groups, function(ix) build(d[ix, , drop = FALSE]),
                                             mc.cores = CORES))
  rownames(cases) <- NULL
  list(cases = cases, studies = d)
}

dev <- build_set("development")$cases
ref_file <- file.path("analysis", "data", sprintf("shelf-development-%dy.rds", HORIZON))
if (file.exists(ref_file)) {   # same cases as the development experiment
  ref <- readRDS(ref_file)
  stopifnot(identical(dev$case_id, ref$case_id), identical(dev$cut_year, ref$cut_year),
            identical(dev$k_new, ref$k_new), identical(dev$changed, ref$changed))
}
arrival <- suppressWarnings(MASS::glm.nb(
  k_new ~ log1p(rate5) + log1p(rate10) + log1p(gap) + log(k_prev) + log1p(rev_rate5) +
    log(age + 1) + cut_year, data = dev))
growth <- with(dev[dev$k_new > 0, ], stats::median(med_n_new / med_n))
cat(sprintf("development: %d cases; growth factor of new-study size %.3f; theta %.3f\n",
            nrow(dev), growth, arrival$theta))

built <- build_set(SET)
x <- built$cases; d <- built$studies
rows <- split(seq_len(nrow(d)), d$ma)
x$mu <- stats::predict(arrival, x, type = "response")
score <- function(i) {
  s <- d[rows[[x$case_id[i]]], , drop = FALSE]
  prev <- s$study.year <= x$cut_year[i]
  new <- s$study.year > x$cut_year[i] & s$study.year <= x$cut_year[i] + HORIZON
  pk <- stats::dnbinom(seq_len(K_MAX), mu = x$mu[i], size = arrival$theta)
  pk[K_MAX] <- pk[K_MAX] + stats::pnbinom(K_MAX, mu = x$mu[i], size = arrival$theta, lower.tail = FALSE)
  pc <- vapply(seq_len(K_MAX), function(k) {
    if (pk[k] < 1e-4) return(0)
    sizes <- pmax(2, growth * unname(stats::quantile(s$n[prev], (seq_len(k) - 0.5) / k)))
    p_status_change(s$yi[prev], s$sei[prev], s$n[prev], sizes, x$outcome[i])$p_change
  }, numeric(1))
  c(shelf = sum(pk * pc),
    with_search = if (any(new)) {
      p_status_change(s$yi[prev], s$sei[prev], s$n[prev], s$n[new], x$outcome[i])$p_change
    } else 0)
}
res <- parallel::mclapply(seq_len(nrow(x)), score, mc.cores = CORES)
stopifnot(all(vapply(res, function(r) is.numeric(r) && length(r) == 2L, logical(1))))
res <- do.call(rbind, res)
x$p_shelf <- res[, "shelf"]; x$p_search <- res[, "with_search"]
x$closeness <- -abs(abs(x$yi_prev / x$se_prev) - stats::qnorm(0.975))

auc <- function(s, y) { r <- rank(s); n1 <- sum(y); n0 <- sum(!y); (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
ece <- function(p, y) {
  dd <- cut(rank(p, ties.method = "first"), 10)
  mean(abs(tapply(p, dd, mean) - tapply(y, dd, mean)))
}
measures <- function(x) {
  y <- x$changed
  c(observed = mean(y), predicted = mean(x$p_shelf), auc = auc(x$p_shelf, y),
    auc_closeness = auc(x$closeness, y), auc_with_search = auc(x$p_search, y),
    diff_closeness = auc(x$p_shelf, y) - auc(x$closeness, y),
    brier = mean((x$p_shelf - y)^2), decile_error = ece(x$p_shelf, y),
    gap = mean(x$p_shelf) - mean(y),
    no_new_study = mean(x$k_new == 0),
    no_new_study_predicted = mean(stats::dnbinom(0, mu = x$mu, size = arrival$theta)))
}
set.seed(20261130)
groups <- split(seq_len(nrow(x)), x$review_id)
boot <- replicate(B, measures(x[unlist(groups[sample.int(length(groups), replace = TRUE)]), ]))
out <- rbind(estimate = measures(x), apply(boot, 1, stats::quantile, c(0.025, 0.975), na.rm = TRUE))
cat(sprintf("\n===== %s set, shelf life at %d years: %d cases, %d reviews, %d changes =====\n",
            SET, HORIZON, nrow(x), length(groups), sum(x$changed)))
print(round(t(out), 3))
dd <- cut(rank(x$p_shelf, ties.method = "first"), 10)
cat("deciles, predicted/observed: ",
    paste(sprintf("%.3f/%.3f", tapply(x$p_shelf, dd, mean), tapply(x$changed, dd, mean)), collapse = " "), "\n")
saveRDS(list(set = SET, horizon = HORIZON, measures = out, scores = x),
        file.path("analysis", "data", sprintf("shelf-evaluation-%s-%dy.rds", SET, HORIZON)))
