# Out-of-time check, step 1: cases. No prediction and no outcome summary is
# computed here; the rules below were written before any outcome was seen.
#
# Baseline. The meta-analyses of the 2019 snapshot (CDSR.RData) of the reviews
# read by 22-read-cochrane-files.R, as they stood: all their studies, at least
# three, none listed twice. Development and validation reviews only, and the
# script stops if a final-set review appears; with --open-final, final-set
# reviews only.
# Later version. The analyses of the later published version of the same
# review, pooled over subgroups, none with a study listed twice. Effects are
# recomputed from the raw data with the recipe that reproduces the snapshot
# (log odds ratio with 0.5 added when a cell is zero, studies without events
# or without non-events in both arms dropped; Hedges g with the exact
# correction), so both versions are on the same scale whatever the review
# reports. The recipe is checked against the snapshot below.
# Match. A baseline meta-analysis is matched to the later analysis of the same
# data type that contains most of its studies, by study name; a study absent
# by name but present with identical data counts as renamed. Required: at
# least 80% of the baseline studies retained, a single best candidate (ties
# broken by equal comparison and outcome numbers, otherwise dropped), and each
# later analysis used once (kept for the baseline with the highest retention).
# Generic inverse-variance and O-E analyses also need retained studies with
# unchanged effects (median absolute difference below 0.001), since their
# scale cannot be recomputed.
# Case. A matched pair with at least one new study (in the later analysis, not
# in the baseline) and effect and size known for every new study.
# Outcomes, both computed, not judged, with the DerSimonian-Laird Wald test:
#   as modelled   baseline studies plus the new studies
#   as published  the whole later analysis, with its edits and removals
#
# Run from the repository root:  Rscript analysis/23-out-of-time-cases.R
# With --open-final it builds the cases of the final-set reviews instead (ONCE,
# after the protocol is registered; protocol, section 8d).

FINAL <- if ("--open-final" %in% commandArgs(trailingOnly = TRUE)) "-final" else ""

source(file.path("analysis", "lib-out-of-time.R"))
b <- new.env(); sys.source(file.path("analysis", "02-build-cases.R"), envir = b)
if (nzchar(FINAL)) {
  # The final-set reviews are opened from committed code only.
  changed <- suppressWarnings(system2("git", c("status", "--porcelain", "--untracked-files=no"), stdout = TRUE, stderr = FALSE))
  if (length(changed)) stop("uncommitted changes: commit or discard them before --open-final", call. = FALSE)
}
later <- readRDS(file.path("analysis", "data", "cochrane-updates", paste0("later-rows", FINAL, ".rds")))$rows
reviews <- unique(later$review_id)
stopifnot(if (nzchar(FINAL)) all(b$assign_set(reviews) == "final") else !any(b$assign_set(reviews) == "final"))
# Baseline rows, and the check of the recipe against the snapshot.
base <- snapshot_rows(reviews)
re <- effects(base$type, base$events1, base$total1, base$events2, base$total2,
              base$mean1, base$sd1, base$mean2, base$sd2, base$yi, base$sei)
for (t in c("DICH", "CONT")) {
  i <- base$type == t
  cat(sprintf("recipe against the snapshot, %s: %d rows, effect within 1e-6 in %.4f, standard error in %.4f\n",
              t, sum(i), mean(abs(re$y[i] - base$yi[i]) < 1e-6, na.rm = TRUE),
              mean(abs(re$s[i] - base$sei[i]) < 1e-6, na.rm = TRUE)))
}
base$ma <- paste(base$id, base$comparison.nr, base$outcome.nr, sep = "|")

later <- later_rows(later)

n0 <- c(length(unique(base$ma)), length(unique(later$an)))
base <- drop_dup(base, "ma"); later <- drop_dup(later, "an")
base <- base[base$ma %in% names(which(table(base$ma) >= 3)), ]
cat(sprintf("baseline meta-analyses: %d, of which %d with 3+ studies and no repeated study\n", n0[1], length(unique(base$ma))))
cat(sprintf("later analyses: %d, of which %d with no repeated study\n", n0[2], length(unique(later$an))))

built <- build_cases(base, later, b$assign_set)
x <- built$cases; why <- built$why
# A rebuild must reproduce the cases already stored (those protocol 02
# evaluated): the same cases and, in every column they have, the same values.
# Columns may only be added.
stored <- file.path("analysis", "data", "cochrane-updates", paste0("out-of-time-cases", FINAL, ".rds"))
if (file.exists(stored)) {
  old <- readRDS(stored)
  stopifnot(identical(old$case_id, x$case_id), all(names(old) %in% names(x)),
            isTRUE(all.equal(old, x[names(old)], check.attributes = FALSE)))
  cat(sprintf("the %d stored cases are reproduced; columns added: %s\n", nrow(old),
              paste(setdiff(names(x), names(old)), collapse = ", ")))
}
saveRDS(x, stored)
cat("\nexcluded baseline meta-analyses, by reason:\n"); print(why)
cat(sprintf("\ncases: %d from %d reviews (development %d, validation %d)\n", nrow(x), length(unique(x$review_id)),
            sum(x$set == "development"), sum(x$set == "validation")))
cat("by data type: "); print(table(x$type))
cat(sprintf("matched with the same comparison and outcome numbers: %.3f\n", mean(x$same_numbers)))
cat(sprintf("baseline studies retained: all in %.3f of cases; mean %.3f\n", mean(x$retained == 1), mean(x$retained)))
cat(sprintf("cases with at least one retained study whose effect was edited: %.3f\n", mean(x$edited > 0)))
cat("new studies per case: "); print(quantile(x$k_new, c(0, .25, .5, .75, .9, 1)))
cat("existing studies per case: "); print(quantile(x$k_prev, c(0, .25, .5, .75, .9, 1)))
cat("cases per review: "); print(quantile(table(x$review_id), c(0, .25, .5, .75, .9, 1)))
