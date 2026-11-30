# Out-of-time check, step 1: cases. No prediction and no outcome summary is
# computed here; the rules below were written before any outcome was seen.
#
# Baseline. The meta-analyses of the 2019 snapshot (CDSR.RData) of the reviews
# read by 22-read-cochrane-files.R, as they stood: all their studies, at least
# three, none listed twice. Development and validation reviews only; the
# script stops if a final-set review appears.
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

b <- new.env(); sys.source(file.path("analysis", "02-build-cases.R"), envir = b)
later <- readRDS(file.path("analysis", "data", "cochrane-updates", paste0("later-rows", FINAL, ".rds")))$rows
reviews <- unique(later$review_id)
stopifnot(if (nzchar(FINAL)) all(b$assign_set(reviews) == "final") else !any(b$assign_set(reviews) == "final"))
norm <- function(x) gsub("[^a-z0-9]", "", tolower(iconv(x, to = "ASCII//TRANSLIT")))

effects <- function(type, e1, n1, e2, n2, m1, sd1, m2, sd2, est, se) {
  y <- s <- rep(NA_real_, length(type))
  i <- which(type == "DICH")
  a <- e1[i]; bb <- n1[i] - e1[i]; cc <- e2[i]; dd <- n2[i] - e2[i]
  adj <- ifelse(a == 0 | bb == 0 | cc == 0 | dd == 0, 0.5, 0)
  none <- (a == 0 & cc == 0) | (bb == 0 & dd == 0)
  y[i] <- ifelse(none, NA, log((a + adj) * (dd + adj) / ((bb + adj) * (cc + adj))))
  s[i] <- sqrt(1 / (a + adj) + 1 / (bb + adj) + 1 / (cc + adj) + 1 / (dd + adj))
  i <- which(type == "CONT")
  df <- n1[i] + n2[i] - 2
  sp <- sqrt(((n1[i] - 1) * sd1[i]^2 + (n2[i] - 1) * sd2[i]^2) / df)
  j <- suppressWarnings(exp(lgamma(df / 2) - log(sqrt(df / 2)) - lgamma((df - 1) / 2)))
  y[i] <- j * (m1[i] - m2[i]) / sp
  s[i] <- sqrt((n1[i] + n2[i]) / (n1[i] * n2[i]) + y[i]^2 / (2 * (n1[i] + n2[i])))
  i <- which(type %in% c("IV", "IPD"))
  y[i] <- est[i]; s[i] <- se[i]
  bad <- !is.finite(y) | !is.finite(s) | s <= 0
  y[bad] <- NA; s[bad] <- NA
  list(y = y, s = s)
}

# Baseline rows, and the check of the recipe against the snapshot.
e <- new.env(); load(file.path("analysis", "data", "CDSR.RData"), envir = e)
base <- as.data.frame(unclass(e$data), stringsAsFactors = FALSE)
base$id <- as.character(base$id)
base <- base[base$id %in% reviews, ]
base$yi <- base$effect.t * base$effect.se; base$sei <- base$effect.se; base$n <- base$effect.N
base$type <- as.character(base$outcome.flag)
base <- base[is.finite(base$yi) & is.finite(base$sei) & base$sei > 0 & is.finite(base$n) & base$n >= 2, ]
re <- effects(base$type, base$events1, base$total1, base$events2, base$total2,
              base$mean1, base$sd1, base$mean2, base$sd2, base$yi, base$sei)
for (t in c("DICH", "CONT")) {
  i <- base$type == t
  cat(sprintf("recipe against the snapshot, %s: %d rows, effect within 1e-6 in %.4f, standard error in %.4f\n",
              t, sum(i), mean(abs(re$y[i] - base$yi[i]) < 1e-6, na.rm = TRUE),
              mean(abs(re$s[i] - base$sei[i]) < 1e-6, na.rm = TRUE)))
}
base$key <- norm(base$study.name)
base$ma <- paste(base$id, base$comparison.nr, base$outcome.nr, sep = "|")

le <- effects(later$type, later$e1, later$n1, later$e2, later$n2, later$m1, later$sd1, later$m2, later$sd2,
              later$est, later$se)
later$yi <- le$y; later$sei <- le$s; later$n <- later$n1 + later$n2
later$key <- norm(later$study)
later <- later[!is.na(later$type) & !is.na(later$yi), ]
later$an <- paste(later$review_id, later$type, later$comparison, later$outcome, sep = "|")

drop_dup <- function(d, unit) {
  dup <- unique(d[[unit]][duplicated(d[, c(unit, "key")])])
  d[!d[[unit]] %in% dup, ]
}
n0 <- c(length(unique(base$ma)), length(unique(later$an)))
base <- drop_dup(base, "ma"); later <- drop_dup(later, "an")
base <- base[base$ma %in% names(which(table(base$ma) >= 3)), ]
cat(sprintf("baseline meta-analyses: %d, of which %d with 3+ studies and no repeated study\n", n0[1], length(unique(base$ma))))
cat(sprintf("later analyses: %d, of which %d with no repeated study\n", n0[2], length(unique(later$an))))

lat_by_review <- split(later, later$review_id)
same <- function(x, y) abs(x - y) < 1e-6
match_one <- function(bm) {
  cand <- lat_by_review[[bm$id[1]]]
  cand <- cand[cand$type == bm$type[1], ]
  if (is.null(cand) || !nrow(cand)) return(NULL)
  best <- NULL
  for (an in unique(cand$an)) {
    la <- cand[cand$an == an, ]
    hit <- match(bm$key, la$key)
    # A baseline study missing by name but present with identical data.
    free <- setdiff(seq_len(nrow(la)), hit)
    for (r in which(is.na(hit))) {
      j <- free[same(la$yi[free], bm$yi[r]) & same(la$sei[free], bm$sei[r]) & la$n[free] == bm$n[r]]
      if (length(j) == 1L) { hit[r] <- j; free <- setdiff(free, j) }
    }
    kept <- sum(!is.na(hit))
    numbers <- la$comparison[1] == bm$comparison.nr[1] && la$outcome[1] == bm$outcome.nr[1]
    if (is.null(best) || kept > best$kept || (kept == best$kept && numbers && !best$numbers)) {
      best <- list(an = an, kept = kept, numbers = numbers, hit = hit, tie = FALSE)
    } else if (kept == best$kept && numbers == best$numbers) best$tie <- TRUE
  }
  best
}
dl <- function(y, s) {
  w <- 1 / s^2; q <- sum(w * (y - sum(w * y) / sum(w))^2)
  tau2 <- max(0, (q - (length(y) - 1)) / (sum(w) - sum(w^2) / sum(w)))
  wr <- 1 / (s^2 + tau2)
  c(est = sum(wr * y) / sum(wr), se = sqrt(1 / sum(wr)))
}
Z <- stats::qnorm(0.975)
cases <- list(); why <- c(no_candidate = 0L, low_retention = 0L, tie = 0L, scale_changed = 0L,
                          no_new_study = 0L, new_study_unusable = 0L, later_used_twice = 0L)
for (ma in unique(base$ma)) {
  bm <- base[base$ma == ma, ]
  m <- match_one(bm)
  if (is.null(m)) { why["no_candidate"] <- why["no_candidate"] + 1L; next }
  if (m$kept / nrow(bm) < 0.8) { why["low_retention"] <- why["low_retention"] + 1L; next }
  if (m$tie) { why["tie"] <- why["tie"] + 1L; next }
  la <- later[later$an == m$an, ]
  kept <- !is.na(m$hit)
  dy <- abs(la$yi[m$hit[kept]] - bm$yi[kept])
  if (bm$type[1] %in% c("IV", "IPD") && stats::median(dy) >= 1e-3) { why["scale_changed"] <- why["scale_changed"] + 1L; next }
  new <- la[setdiff(seq_len(nrow(la)), m$hit[kept]), ]
  if (!nrow(new)) { why["no_new_study"] <- why["no_new_study"] + 1L; next }
  if (any(!is.finite(new$n) | new$n < 2)) { why["new_study_unusable"] <- why["new_study_unusable"] + 1L; next }
  b0 <- dl(bm$yi, bm$sei); u1 <- dl(c(bm$yi, new$yi), c(bm$sei, new$sei)); u2 <- dl(la$yi, la$sei)
  cases[[ma]] <- data.frame(
    case_id = ma, review_id = bm$id[1], set = b$assign_set(bm$id[1]), later_analysis = m$an,
    type = bm$type[1], outcome = if (bm$type[1] %in% c("DICH", "IPD")) "binary" else "other",
    k_prev = nrow(bm), retained = m$kept / nrow(bm), same_numbers = m$numbers,
    edited = mean(dy >= 1e-6), k_new = nrow(new),
    yi = paste(bm$yi, collapse = ";"), sei = paste(bm$sei, collapse = ";"), ni = paste(bm$n, collapse = ";"),
    n_new = paste(new$n, collapse = ";"),
    est_prev = b0[["est"]], se_prev = b0[["se"]],
    est_modelled = u1[["est"]], se_modelled = u1[["se"]],
    est_published = u2[["est"]], se_published = u2[["se"]], stringsAsFactors = FALSE)
}
x <- do.call(rbind, cases)
# Each later analysis is used once.
o <- order(x$later_analysis, -x$retained, -x$same_numbers)
twice <- duplicated(x$later_analysis[o])
why["later_used_twice"] <- sum(twice)
x <- x[sort(o[!twice]), ]
rownames(x) <- NULL
saveRDS(x, file.path("analysis", "data", "cochrane-updates", paste0("out-of-time-cases", FINAL, ".rds")))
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
