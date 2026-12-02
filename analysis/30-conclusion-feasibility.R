# Feasibility for a third paper: does the probability of a change in
# statistical significance, with what else is known before an update,
# anticipate a change in the authors' conclusions?
#
# DEVELOPMENT REVIEWS ONLY. Validation and final-set reviews are counted and
# never read: they are the untouched test material for this outcome.
#
# Link. A Cochrane review as it stood at the cut of the study-level data (11
# November 2019) and its next published version, from the version pairs of the
# `staleness` corpus (Europe PMC abstracts; not redistributed).
# Outcome, computed and not judged: Cochrane's controlled vocabulary in the
# authors' conclusions (certainty tier moved, "insufficient evidence" or
# "little or no difference" appeared or disappeared), as in the post hoc
# analysis P3 of the staleness paper.
# Predictors, for reviews whose later data file was downloaded: the scores of
# 24-out-of-time-score.R, aggregated over the meta-analyses of a review.
#
# Run from the repository root:  Rscript analysis/30-conclusion-feasibility.R

CUT <- "2019-11-11"
B <- 2000L
set.seed(20261130)
corpus <- file.path("..", "Staleness", "corpus", "data")
b <- new.env(); sys.source(file.path("analysis", "02-build-cases.R"), envir = b)

# ---- pairs across the cut ---------------------------------------------------
p <- jsonlite::stream_in(file(file.path(corpus, "screened.jsonl")), verbose = FALSE)
p <- jsonlite::flatten(p)
dates <- utils::read.csv(file.path("analysis", "data", "review-dates.csv"), stringsAsFactors = FALSE)
studies <- b$load_studies()
k_ma <- table(studies$ma)
schwab <- unique(studies$id)
three <- unique(sub("[|].*", "", names(k_ma)[k_ma >= 3]))
p$base_version <- dates$version[match(p$review_id, dates$review_id)]
p <- p[p$from_date <= CUT & p$to_date > CUT & !is.na(p$base_version) & p$from_version == p$base_version, ]
p$set <- b$assign_set(p$review_id)
p$in_schwab <- p$review_id %in% schwab
p$three <- p$review_id %in% three
cat(sprintf("pairs across the cut with conclusions at both ends: %d\n", nrow(p)))
cat(sprintf("  in the study-level data: %d; with a meta-analysis of 3+ studies: %d\n", sum(p$in_schwab), sum(p$three)))
cat("  by set (3+ studies): "); print(table(p$set[p$three]))

files <- unique(sub("^(CD[0-9]{6}).*", "\\1", list.files(file.path("analysis", "data", "cochrane-updates", "raw"))))
p$file <- p$review_id %in% files
x <- p[p$set == "development" & p$three, ]
rm(p)
cat(sprintf("\nDEVELOPMENT: %d pairs, %d with the later data file\n", nrow(x), sum(x$file)))

# ---- outcome ----------------------------------------------------------------
x$y_vocab <- x$screen.certainty_moved | x$screen.no_evidence_flipped | x$screen.no_difference_flipped
x$y_hedge <- x$screen.hedge_moved
x$y_any <- x$y_vocab | x$y_hedge
outcomes <- c(vocab = "y_vocab", hedge = "y_hedge", any = "y_any")
cat("\nprevalence of each computed outcome (development):\n")
print(round(sapply(c(certainty_moved = "screen.certainty_moved", no_evidence = "screen.no_evidence_flipped",
                     no_difference = "screen.no_difference_flipped", outcomes),
                   function(v) c(n = sum(x[[v]]), share = mean(x[[v]]))), 3))
cat(sprintf("certainty tier readable in the conclusions at both ends: %d of %d\n",
            sum(!is.na(x$screen.certainty_from) & !is.na(x$screen.certainty_to)), nrow(x)))

# ---- coverage of certainty wording in the main results ----------------------
v <- jsonlite::stream_in(file(file.path(corpus, "versions.jsonl")), verbose = FALSE)
v <- v[!v$is_protocol & v$review_id %in% x$review_id, c("review_id", "version", "abstract")]
main <- function(a) {
  hit <- grepl("(?is)<h4>\\s*(Main results|Synthesis of results)\\s*</h4>", a, perl = TRUE)
  out <- sub("(?is).*?<h4>\\s*(?:Main results|Synthesis of results)\\s*</h4>(.*?)(?:<h4>.*|$)", "\\1", a, perl = TRUE)
  out[!hit] <- NA
  out
}
graded <- function(txt) {
  # Parenthetical results that carry a pooled effect and a GRADE certainty.
  m <- regmatches(txt, gregexpr("\\([^()]*\\)", txt))
  vapply(m, function(s) sum(grepl("95% ?CI", s) & grepl("(?i)(very low|low|moderate|high)[- ](certainty|quality)", s, perl = TRUE)), 0L)
}
key <- paste(v$review_id, v$version)
x$main_from <- main(v$abstract[match(paste(x$review_id, x$from_version), key)])
x$main_to <- main(v$abstract[match(paste(x$review_id, x$to_version), key)])
x$graded_from <- graded(ifelse(is.na(x$main_from), "", x$main_from))
x$graded_to <- graded(ifelse(is.na(x$main_to), "", x$main_to))
cat(sprintf("\nmain results present at both ends: %d of %d\n", sum(!is.na(x$main_from) & !is.na(x$main_to)), nrow(x)))
cat(sprintf("results with an effect, an interval and a GRADE certainty: at least one in the earlier version %d, in the later %d, in both %d\n",
            sum(x$graded_from > 0), sum(x$graded_to > 0), sum(x$graded_from > 0 & x$graded_to > 0)))
cat("  by year of the earlier version (share with at least one):\n")
yr <- cut(as.integer(substr(x$from_date, 1, 4)), c(0, 2010, 2013, 2016, 2019))
print(round(tapply(x$graded_from > 0, yr, mean), 2)); print(table(yr))
x$main_from <- x$main_to <- NULL

# ---- predictors from the later data files -----------------------------------
s <- readRDS(file.path("analysis", "data", "cochrane-updates", "out-of-time-scores.rds"))
cs <- s$cases; cs$changed <- s$observed$published[, "status"]; cs$changed_m <- s$observed$modelled[, "status"]
cs$signal <- s$observed$published[, "any_signal"]; cs$p_signal <- 1 - (1 - s$p_events[, 1]) * (1 - s$p_events[, 2])
agg <- do.call(rbind, lapply(split(cs, cs$review_id), function(d) data.frame(
  review_id = d$review_id[1], n_cases = nrow(d), p_any = 1 - prod(1 - d$p), p_max = max(d$p),
  expected = sum(d$p), p_simple_any = 1 - prod(1 - d$p_simple), status_changed = any(d$changed),
  share_changed = mean(d$changed), signal = any(d$signal), k_new_max = max(d$k_new),
  growth_max = max(d$n_new_total / d$n_prev), closeness = max(d$closeness))))
later <- readRDS(file.path("analysis", "data", "cochrane-updates", "later-rows.rds"))$rows
norm <- function(z) gsub("[^a-z0-9]", "", tolower(iconv(z, to = "ASCII//TRANSLIT")))
base_names <- split(norm(studies$study.name), studies$id)
later_names <- split(norm(later$study), later$review_id)
x$read <- x$review_id %in% names(later_names)
x$new_studies <- vapply(x$review_id, function(id) {
  if (is.null(later_names[[id]])) return(NA_real_)
  length(setdiff(unique(later_names[[id]]), unique(base_names[[id]])))
}, 0)
x <- merge(x, agg, by = "review_id", all.x = TRUE)
f <- x[x$read, ]
no_case <- is.na(f$n_cases)
for (cn in c("p_any", "p_max", "expected", "p_simple_any", "share_changed", "k_new_max", "growth_max")) f[[cn]][no_case] <- 0
f$status_changed[no_case] <- FALSE; f$signal[no_case] <- FALSE; f$closeness[no_case] <- min(f$closeness, na.rm = TRUE)
cat(sprintf("\nDEVELOPMENT with the later file read: %d reviews; %d with at least one matched meta-analysis that gained studies\n",
            nrow(f), sum(!no_case)))
cat(sprintf("  reviews with no study new by name: %d\n", sum(f$new_studies == 0)))

auc <- function(score, y) {
  if (!any(y) || all(y)) return(NA_real_)
  r <- rank(score); n1 <- sum(y); n0 <- sum(!y)
  (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
cols <- c("p_any", "p_max", "expected", "p_simple_any", "status_changed", "share_changed", "signal",
          "new_studies", "k_new_max", "growth_max", "screen.similarity")
for (o in names(outcomes)) {
  y <- f[[outcomes[[o]]]]
  cat(sprintf("\n== outcome '%s': %d of %d reviews (%.0f%%)\n", o, sum(y), length(y), 100 * mean(y)))
  tab <- t(sapply(cols, function(cn) {
    sc <- as.numeric(f[[cn]]); if (cn == "screen.similarity") sc <- -sc
    boot <- replicate(B, { i <- sample(length(y), replace = TRUE); auc(sc[i], y[i]) })
    c(auc = auc(sc, y), stats::quantile(boot, c(0.025, 0.975), na.rm = TRUE))
  }))
  print(round(tab, 3))
  cat("decomposition (rows: a significance status changed in a matched meta-analysis; columns: outcome):\n")
  print(table(status_changed = f$status_changed, outcome = y))
  cat(sprintf("outcome when a status changed: %.0f%% (%d); when none did: %.0f%% (%d); when no study was new: %.0f%% (%d)\n",
              100 * mean(y[f$status_changed]), sum(f$status_changed), 100 * mean(y[!f$status_changed]),
              sum(!f$status_changed), 100 * mean(y[f$new_studies == 0]), sum(f$new_studies == 0)))
  cat(sprintf("share of the outcome events with no status change: %.0f%%; with no new study by name: %.0f%%\n",
              100 * mean(!f$status_changed[y]), 100 * mean(f$new_studies[y] == 0)))
}
saveRDS(list(pairs = x[, !grepl("conclusions_|title|effect_|counts_", names(x))], with_file = f[, !grepl("conclusions_|title|effect_|counts_", names(f))]),
        file.path("analysis", "data", "conclusion-feasibility-development.rds"))
