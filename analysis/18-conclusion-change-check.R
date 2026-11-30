# Exploratory external check: does the probability of a change in statistical
# significance anticipate recorded changes of conclusions?
#
# Bashir, Dunn and Surian (2021) list 256 Cochrane reviews with the search date
# of two consecutive versions (pub2, pub3) and whether the update was flagged
# "conclusions changed". Their table is public
# (https://github.com/dsurian/rules_cochranereviews, no licence stated, so it
# is downloaded here and not redistributed). Each review is linked by its
# Cochrane number to the study-level data; studies up to the pub2 search year
# are the existing review and studies up to the pub3 search year the update.
#
# Reviews of the sealed final set are dropped before anything is computed.
#
# Run from the repository root:  Rscript analysis/18-conclusion-change-check.R

source(file.path("R", "utils.R")); source(file.path("R", "status-change.R"))
b <- new.env()
sys.source(file.path("analysis", "02-build-cases.R"), envir = b)
path <- file.path("analysis", "data", "bashir-extracted-info.txt")
if (!file.exists(path)) {
  utils::download.file(paste0("https://raw.githubusercontent.com/dsurian/rules_cochranereviews/",
                              "master/Results/extracted_info.txt"), path, quiet = TRUE)
}
bz <- utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
names(bz) <- c("doi", "k2", "n2", "search2", "k3", "n3", "search3", "conclusion")
bz$id <- toupper(sub(".*\\.(CD[0-9]+).*", "\\1", bz$doi))
year <- function(s) as.integer(sub(".*([12][0-9]{3})\\s*$", "\\1", s))
bz$y2 <- year(bz$search2); bz$y3 <- year(bz$search3)
bz$set <- b$assign_set(bz$id)
cat(sprintf("%d reviews listed, %d conclusion changes; by set: %s\n", nrow(bz), sum(bz$conclusion),
            paste(names(table(bz$set)), table(bz$set), collapse = ", ")))
bz <- bz[bz$set != "final", ]

d <- b$load_studies()
d <- d[d$id %in% bz$id, , drop = FALSE]
dates <- utils::read.csv(file.path("analysis", "data", "review-dates.csv"))
bz$version <- dates$version[match(bz$id, dates$review_id)]
bz$linked <- bz$id %in% d$id
cat(sprintf("not in the final set: %d; with study-level data: %d; version of those data: %s\n",
            nrow(bz), sum(bz$linked), paste(names(table(bz$version)), table(bz$version), collapse = ", ")))

one_review <- function(r) {
  s <- d[d$id == r$id, , drop = FALSE]
  res <- lapply(split(s, s$ma), function(m) {
    if (anyDuplicated(m$study.name)) return(NULL)
    prev <- m$study.year <= r$y2
    new <- m$study.year > r$y2 & m$study.year <= r$y3
    if (sum(prev) < 3L) return(NULL)
    binary <- as.character(m$outcome.flag[1]) %in% c("DICH", "IPD")
    p <- if (any(new)) {
      p_status_change(m$yi[prev], m$sei[prev], m$n[prev], m$n[new],
                      if (binary) "binary" else "other")$p_change
    } else 0
    before <- b$pool_dl(m$yi[prev], m$sei[prev]); after <- b$pool_dl(m$yi[prev | new], m$sei[prev | new])
    z0 <- abs(before$mu / before$se)
    c(p = p, changed = (abs(after$mu / after$se) > stats::qnorm(0.975)) != (z0 > stats::qnorm(0.975)),
      k_new = sum(new), order = m$comparison.nr[1] * 1000 + m$outcome.nr[1])
  })
  res <- do.call(rbind, res)
  if (is.null(res)) return(NULL)
  first <- which.min(res[, "order"])
  data.frame(id = r$id, conclusion = r$conclusion, set = r$set, n_ma = nrow(res),
             p_max = max(res[, "p"]), p_first = res[first, "p"],
             p_any = 1 - prod(1 - res[, "p"]), expected_changes = sum(res[, "p"]),
             any_status_change = any(res[, "changed"] == 1), share_changed = mean(res[, "changed"]),
             new_in_data = sum(res[, "k_new"]) > 0,
             trials_ratio = r$k3 / max(r$k2, 1), participants_ratio = r$n3 / max(r$n2, 1),
             gap_years = r$y3 - r$y2)
}
stopifnot(is.function(b$pool_dl), all(c("mu", "se") %in% names(b$pool_dl(c(0.1, 0.2, 0.3), c(0.1, 0.1, 0.1)))))
out <- do.call(rbind, lapply(seq_len(nrow(bz)), function(i) if (bz$linked[i]) one_review(bz[i, ])))
saveRDS(out, file.path("analysis", "data", "conclusion-change-check.rds"))

auc <- function(score, y) {
  y <- y == 1
  r <- rank(score); n1 <- sum(y); n0 <- sum(!y)
  (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
report <- function(o, label) {
  cat(sprintf("\n%s: %d reviews, %d conclusion changes (%.0f%%)\n", label, nrow(o),
              sum(o$conclusion), 100 * mean(o$conclusion)))
  set.seed(20261129)
  cols <- c("p_max", "p_any", "expected_changes", "p_first", "any_status_change",
            "share_changed", "participants_ratio", "trials_ratio", "gap_years")
  tab <- t(sapply(cols, function(v) {
    boot <- replicate(2000, { i <- sample(nrow(o), replace = TRUE)
      if (length(unique(o$conclusion[i])) < 2) NA else auc(as.numeric(o[[v]][i]), o$conclusion[i]) })
    c(auc = auc(as.numeric(o[[v]]), o$conclusion), stats::quantile(boot, c(0.025, 0.975), na.rm = TRUE))
  }))
  print(round(tab, 3))
  cat(sprintf("conclusion change when a significance status changed: %.0f%% (%d reviews); when none did: %.0f%% (%d)\n",
              100 * mean(o$conclusion[o$any_status_change]), sum(o$any_status_change),
              100 * mean(o$conclusion[!o$any_status_change]), sum(!o$any_status_change)))
}
report(out, "all linked reviews outside the final set")
report(out[out$new_in_data, ], "reviews whose data contain studies after the pub2 search year")
