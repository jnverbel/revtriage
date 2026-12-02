# Third paper: cases from pairs of consecutive versions of a review, the
# earlier one as the baseline and the new studies of the later one as the
# update. No prediction and no outcome summary is computed here.
#
# Two designs use it:
#   pairs of versions both published after 2019 (protocol 03, section 8c):
#     analysis/post-2019-pairs.csv; both versions are read from their files
#   the prospective follow-up (section 8e): the list drawn by
#     42-prospective-versions.R; the baseline is the version immediately
#     before, from the 2019 data when it is the one in those data
# Files. Downloaded by hand into analysis/data/cochrane-updates/ and not
#   redistributed; which file is which version is settled by version_files()
#   of lib-out-of-time.R, from dates only. Only files of the reviews of the
#   pairs to be read are opened.
# Rules. Those of 23-out-of-time-cases.R (lib-out-of-time.R), written for
#   protocol 02 before any outcome was seen, with the earlier version of the
#   pair in place of the 2019 analysis: effects of both versions recomputed
#   with one recipe; each meta-analysis of the earlier version with three or
#   more studies, none listed twice and all with a known size, matched by
#   study name to the analysis of the later version of the same data type
#   that retains most of its studies (at least 80%, a single best candidate,
#   each later analysis used once); a case is a matched pair with at least
#   one new study.
#
# Run from the repository root:
#   Rscript analysis/40-version-pair-cases.R                   pairs after 2019, development reviews: the rehearsal
#   Rscript analysis/40-version-pair-cases.R --open-sealed     pairs after 2019, validation and final-set reviews:
#                                                              ONCE, after protocol 03 is registered
#   Rscript analysis/40-version-pair-cases.R --follow-up rehearsal
#   Rscript analysis/40-version-pair-cases.R --follow-up <1|2> the follow-up, from the committed list of the cut-off

cli <- commandArgs(trailingOnly = TRUE)
OPEN <- "--open-sealed" %in% cli
FOLLOW <- if ("--follow-up" %in% cli) cli[match("--follow-up", cli) + 1L] else NA
if ("--follow-up" %in% cli && (OPEN || !FOLLOW %in% c("rehearsal", "1", "2"))) stop("--follow-up takes rehearsal, 1 or 2, and no other flag", call. = FALSE)
source(file.path("analysis", "lib-out-of-time.R"))
source(file.path("analysis", "lib-analysis-rule.R"))
b <- new.env(); sys.source(file.path("analysis", "02-build-cases.R"), envir = b)
root <- file.path("analysis", "data", "cochrane-updates")
# The sealed pairs and the follow-up are run from committed code only.
COMMIT <- run_commit(OPEN || FOLLOW %in% c("1", "2"))

if (is.na(FOLLOW)) {
  pairs <- utils::read.csv(file.path("analysis", "post-2019-pairs.csv"), stringsAsFactors = FALSE)
  versions <- utils::read.csv(file.path("analysis", "post-2019-versions.csv"), stringsAsFactors = FALSE)
  pairs <- pairs[if (OPEN) pairs$set != "development" else pairs$set == "development", ]
  pairs$baseline <- rep("file", nrow(pairs)); pairs$year <- rep(NA_integer_, nrow(pairs))
  what <- if (OPEN) "sealed" else "development"
  out <- file.path(root, sprintf("post-2019-cases-%s.rds", what))
  cat(sprintf("pairs of versions after 2019, %s: ", if (OPEN) "validation and final-set reviews" else "REHEARSAL on development reviews"))
} else {
  folder <- if (FOLLOW == "rehearsal") root else "analysis"
  list_file <- file.path(folder, sprintf("prospective-versions-%s.csv", FOLLOW))
  records_file <- file.path(folder, sprintf("prospective-records-%s.csv", FOLLOW))
  if (FOLLOW != "rehearsal") {
    # The list is committed before any file of the window is read.
    tracked <- suppressWarnings(system2("git", c("ls-files", "--error-unmatch", list_file, records_file), stdout = FALSE, stderr = FALSE))
    if (!identical(tracked, 0L)) stop("commit the list of versions and its records before reading any file", call. = FALSE)
  }
  pairs <- utils::read.csv(list_file, stringsAsFactors = FALSE)
  versions <- utils::read.csv(records_file, stringsAsFactors = FALSE)
  if (FOLLOW == "rehearsal") stopifnot(all(pairs$set == "development"))
  # The follow-up needs no --open-sealed because every version it reads was
  # published after the protocol: a list that reaches further back is refused.
  if (FOLLOW != "rehearsal" && !all(as.Date(pairs$registered) >= PROTOCOL_03_DATE & as.Date(pairs$to_date) > PROTOCOL_03_DATE)) {
    stop(sprintf("the list holds versions published on or before the protocol (%s)", format(PROTOCOL_03_DATE)), call. = FALSE)
  }
  what <- paste0("follow-up-", FOLLOW)
  out <- file.path(root, sprintf("prospective-cases-%s.rds", FOLLOW))
  cat(sprintf("prospective follow-up, %s: ", if (FOLLOW == "rehearsal") "REHEARSAL on development reviews" else paste("cut-off", FOLLOW)))
}
stopifnot(all(b$assign_set(pairs$review_id) == pairs$set), !anyDuplicated(versions[c("review_id", "version")]))
cat(sprintf("%d pairs from %d reviews\n", nrow(pairs), length(unique(pairs$review_id))))
pairs$key <- sprintf("%s:%s>%d", pairs$review_id, pairs$from_version, pairs$to_version)
stopifnot(!anyDuplicated(pairs$key))

# ---- which file is which version ---------------------------------------------
on_disk <- version_files(pairs$review_id, versions, root)
print_file_counts(on_disk$counts)
file_of <- function(review, version) on_disk$files$path[match(paste(review, version), paste(on_disk$files$review_id, on_disk$files$version))]
pairs$to_file <- file_of(pairs$review_id, pairs$to_version)
pairs$from_file <- ifelse(pairs$baseline %in% "file", file_of(pairs$review_id, pairs$from_version), NA)

# ---- cases --------------------------------------------------------------------
from_2019 <- pairs$baseline %in% "2019 data" & !is.na(pairs$to_file)
snapshot <- if (any(from_2019)) snapshot_rows(unique(pairs$review_id[from_2019])) else NULL
built <- pair_cases(pairs, b$assign_set, snapshot)
pairs$status <- built$status
x <- built$cases
cat("\npairs, by what became of them:\n"); print(table(pairs$status, pairs$baseline, useNA = "ifany"))
if (is.null(x)) stop("no case", call. = FALSE)
cat("\nexcluded meta-analyses of the earlier version, by reason:\n"); print(built$why)
stopifnot(all(b$assign_set(x$review_id) == x$set), !OPEN || all(x$set != "development"),
          OPEN || FOLLOW %in% c("1", "2") || all(x$set == "development"))
x$year <- pairs$year[match(x$pair, pairs$key)]

if (FOLLOW %in% "rehearsal") {
  # Where the later version is the one protocol 02 read, the cases must be
  # the ones it stored (23-out-of-time-cases.R): the same baselines from the
  # 2019 data, the same file, the same rules.
  stored <- readRDS(file.path(root, "out-of-time-cases.rds"))
  sample <- utils::read.csv(file.path("analysis", "out-of-time-sample.csv"), stringsAsFactors = FALSE)
  same_pair <- x$baseline == "2019 data" & x$to_version == sample$later_version[match(x$review_id, sample$review_id)] &
    grepl(paste0(.Platform$file.sep, "raw", .Platform$file.sep), pairs$to_file[match(x$pair, pairs$key)], fixed = TRUE)
  again <- x[same_pair %in% TRUE, ]
  again$case_id <- sub("^[^|]*", "", again$case_id); again$case_id <- paste0(again$review_id, again$case_id)
  stored <- stored[stored$review_id %in% again$review_id, ]
  shared <- setdiff(intersect(names(stored), names(again)), c("later_analysis"))
  o <- match(stored$case_id, again$case_id)
  ok <- nrow(stored) == nrow(again) && !anyNA(o) && isTRUE(all.equal(stored[shared], again[o, shared], check.attributes = FALSE))
  cat(sprintf("\ncases whose later version is the one protocol 02 read: %d from %d reviews; identical to the cases it stored: %s\n",
              nrow(again), length(unique(again$review_id)), ok))
  stopifnot(ok)
}
saveRDS(list(what = what, cases = x, why = built$why, commit = COMMIT,
             pairs = pairs[c("key", "review_id", "set", "from_version", "to_version", "to_date", "baseline", "year", "status")]), out)

cat(sprintf("\ncases: %d from %d pairs of %d reviews\n", nrow(x), length(unique(x$pair)), length(unique(x$review_id))))
cat("by set: "); print(table(x$set))
cat("by baseline: "); print(table(x$baseline))
cat("by data type: "); print(table(x$type))
cat(sprintf("matched with the same comparison and outcome numbers: %.3f\n", mean(x$same_numbers)))
cat(sprintf("studies of the earlier version retained: all in %.3f of cases; mean %.3f\n", mean(x$retained == 1), mean(x$retained)))
cat(sprintf("cases with at least one retained study whose effect was edited: %.3f\n", mean(x$edited > 0)))
cat("new studies per case: "); print(quantile(x$k_new, c(0, .25, .5, .75, .9, 1)))
cat("existing studies per case: "); print(quantile(x$k_prev, c(0, .25, .5, .75, .9, 1)))
cat("cases per review: "); print(quantile(table(x$review_id), c(0, .25, .5, .75, .9, 1)))
