# Reviews with a version published after the cut of the data (11 November
# 2019), in a fixed pseudo-random order, for the out-of-time evaluation.
#
# Without arguments it rebuilds analysis/out-of-time-sample.csv (development
# and validation reviews; the first version after the cut) and checks it
# against the committed file. With --open-final it writes
# analysis/out-of-time-sample-final.csv for the final-set reviews with the
# latest version, as the registered protocol states (section 8d). Only review
# identifiers and publication records are read: no study data.
#
# Run from the repository root:
#   Rscript analysis/27-out-of-time-sample.R [--open-final] [path/to/versions.jsonl]

cli <- commandArgs(trailingOnly = TRUE)
FINAL <- "--open-final" %in% cli
path <- setdiff(cli, "--open-final")
path <- if (length(path)) path[1] else file.path("..", "Staleness", "corpus", "data", "versions.jsonl")
CUT <- "2019-11-11"
b <- new.env(); sys.source(file.path("analysis", "02-build-cases.R"), envir = b)
d <- b$load_studies()
k <- table(d$ma)
with_three <- unique(sub("[|].*", "", names(k)[k >= 3]))
dates <- utils::read.csv(file.path("analysis", "data", "review-dates.csv"), stringsAsFactors = FALSE)
dates <- dates[dates$review_id %in% with_three, ]
dates$set <- b$assign_set(dates$review_id)
dates <- dates[if (FINAL) dates$set == "final" else dates$set != "final", ]
v <- jsonlite::stream_in(file(path), verbose = FALSE)
v <- v[!v$is_protocol & v$date > CUT, c("review_id", "version", "date", "doi", "title")]
rows <- lapply(seq_len(nrow(dates)), function(i) {
  later <- v[v$review_id == dates$review_id[i] & v$version > dates$version[i], ]
  if (!nrow(later)) return(NULL)
  later <- later[order(later$date, decreasing = FINAL), ][1, ]
  data.frame(review_id = dates$review_id[i], set = dates$set[i], base_version = dates$version[i],
             later_version = later$version, later_date = later$date, doi = later$doi,
             url = sprintf("https://www.cochranelibrary.com/cdsr/doi/%s/full", sub(".cd", ".CD", later$doi, fixed = TRUE)),
             title = later$title, stringsAsFactors = FALSE)
})
out <- do.call(rbind, rows)
out <- out[order(b$hash_int(paste0("revtriage-out-of-time-v1:", out$review_id))), ]
out <- cbind(order = seq_len(nrow(out)), out)
rownames(out) <- NULL
if (FINAL) {
  stopifnot(all(out$set == "final"))
  utils::write.csv(out, file.path("analysis", "out-of-time-sample-final.csv"), row.names = FALSE)
  cat(sprintf("final-set reviews with a later version: %d\n", nrow(out)))
} else {
  old <- utils::read.csv(file.path("analysis", "out-of-time-sample.csv"), stringsAsFactors = FALSE)
  same <- nrow(old) == nrow(out) && identical(old$review_id, out$review_id) &&
    identical(as.integer(old$later_version), as.integer(out$later_version)) && identical(old$doi, out$doi)
  cat(sprintf("%d reviews; identical to the committed sample: %s\n", nrow(out), same))
  stopifnot(same)
}
