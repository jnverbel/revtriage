# Third paper, prospective follow-up (protocol 03, section 8e): the versions
# of Cochrane reviews published inside a window that starts the day after the
# registration, each with the version immediately before it, which is its
# baseline. Only publication records are read here, and the dates stamped in
# the files already on disk: no study data.
#
# Eligible. Every version of a review that is in the 2019 data, published
# inside the window. Protocols and withdrawn reviews are not versions.
# Baseline. The version immediately before: "2019 data" when it is the one in
# those data (rules of section 8b), "file" otherwise (rules of section 8c).
#
# Run from the repository root, no earlier than 60 days after the cut-off and
# with the publication records refreshed after that day:
#   Rscript analysis/42-prospective-versions.R <date of registration> <cut-off: 1 or 2> [path/to/versions.jsonl]
# It writes analysis/prospective-versions-<cut-off>.csv (the list, with the
# day it was drawn) and analysis/prospective-records-<cut-off>.csv (every
# version of those reviews, with its date), to be committed before any file
# of the window is read; and, in the ignored data folder, the files still to
# download and a page to tick them off. Once the list exists it is not drawn
# again: a second run only refreshes what is still to download.
#
# Rehearsal, on development reviews only and on the years already past:
#   Rscript analysis/42-prospective-versions.R --rehearsal [path/to/versions.jsonl]

cli <- commandArgs(trailingOnly = TRUE)
REHEARSAL <- "--rehearsal" %in% cli
cli <- setdiff(cli, "--rehearsal")
source(file.path("analysis", "lib-out-of-time.R"))
b <- new.env(); sys.source(file.path("analysis", "02-build-cases.R"), envir = b)
root <- file.path("analysis", "data", "cochrane-updates")
months_after <- function(day, months) seq(day, by = sprintf("%d months", months), length.out = 2L)[2L]
if (REHEARSAL) {
  # The window of the out-of-time designs, as if it had two years: the first
  # up to the end of 2022.
  label <- "rehearsal"; registered <- as.Date("2019-11-11"); from <- registered + 1
  first_year <- as.Date("2022-12-31"); to <- Sys.Date()
  path <- if (length(cli)) cli[1] else file.path("..", "Staleness", "corpus", "data", "versions.jsonl")
  out <- root
} else {
  if (length(cli) < 2L || is.na(as.Date(cli[1], optional = TRUE)) || !cli[2] %in% c("1", "2")) {
    stop("give the date of registration (YYYY-MM-DD) and the cut-off (1 or 2)", call. = FALSE)
  }
  label <- cli[2]; registered <- as.Date(cli[1]); from <- registered + 1
  # A window cannot start before the protocol existed: its versions would not
  # be prospective, and those of validation and final-set reviews are sealed.
  if (registered < PROTOCOL_03_DATE) {
    stop(sprintf("the date of registration cannot be earlier than the protocol (%s)", format(PROTOCOL_03_DATE)), call. = FALSE)
  }
  first_year <- months_after(registered, 12L); to <- months_after(registered, 12L * as.integer(label))
  path <- if (length(cli) >= 3L) cli[3] else file.path("..", "Staleness", "corpus", "data", "versions.jsonl")
  out <- "analysis"
}
list_file <- file.path(out, sprintf("prospective-versions-%s.csv", label))
records_file <- file.path(out, sprintf("prospective-records-%s.csv", label))

if (!REHEARSAL && file.exists(list_file)) {
  cat(sprintf("%s exists: the list is not drawn again\n", list_file))
  pairs <- utils::read.csv(list_file, stringsAsFactors = FALSE)
  every <- utils::read.csv(records_file, stringsAsFactors = FALSE)
  stopifnot(all(pairs$registered == format(registered)), all(pairs$window_to == format(to)))
} else {
  if (!REHEARSAL) {
    if (Sys.Date() < to + 60) stop(sprintf("the list of cut-off %s is drawn from %s on (60 days after %s)", label, format(to + 60), format(to)), call. = FALSE)
    if (as.Date(file.mtime(path)) < to + 60) stop("refresh the publication records first: they were last written before the 60 days had passed", call. = FALSE)
  }
  v <- jsonlite::stream_in(file(path), verbose = FALSE)
  v <- v[!v$is_protocol & !is.na(v$date) & !grepl("^\\s*withdrawn", v$title, ignore.case = TRUE),
         c("review_id", "version", "date", "doi", "title")]
  v <- v[order(v$review_id, v$date, v$version), ]
  v <- v[!duplicated(v[c("review_id", "version")]), ]
  v$doi <- tolower(v$doi)
  n <- nrow(v)
  prev <- c(FALSE, v$review_id[-1] == v$review_id[-n])            # the row above is the version before
  before <- function(x) c(NA, x[-n])
  pairs <- data.frame(review_id = v$review_id, from_version = ifelse(prev, before(v$version), NA),
                      to_version = v$version, from_date = ifelse(prev, before(v$date), NA), to_date = v$date,
                      from_doi = ifelse(prev, before(v$doi), NA), to_doi = v$doi, title = v$title, stringsAsFactors = FALSE)
  dates <- utils::read.csv(file.path("analysis", "data", "review-dates.csv"), stringsAsFactors = FALSE)
  pairs <- pairs[pairs$to_date >= format(from) & pairs$to_date <= format(to) & pairs$review_id %in% dates$review_id, ]
  pairs$baseline <- ifelse(is.na(pairs$from_version), NA,
                           ifelse(pairs$from_version == dates$version[match(pairs$review_id, dates$review_id)], "2019 data", "file"))
  pairs$year <- ifelse(pairs$to_date <= format(first_year), 1L, 2L)
  pairs$set <- b$assign_set(pairs$review_id)
  if (REHEARSAL) pairs <- pairs[pairs$set == "development", ]
  pairs <- pairs[order(b$hash_int(paste0("revtriage-prospective-v1:", pairs$review_id)), pairs$to_date), ]
  pairs <- cbind(order = seq_len(nrow(pairs)), pairs, registered = format(registered), window_from = format(from),
                 window_to = format(to), drawn = format(Sys.Date()), stringsAsFactors = FALSE)
  rownames(pairs) <- NULL
  every <- v[v$review_id %in% pairs$review_id, c("review_id", "version", "date", "doi")]
  utils::write.csv(pairs, list_file, row.names = FALSE)
  utils::write.csv(every, records_file, row.names = FALSE)
  cat(sprintf("written: %s and %s\n", list_file, records_file))
}
cat(sprintf("%s: versions published from %s to %s: %d, from %d reviews\n", if (REHEARSAL) "REHEARSAL on development reviews" else paste("cut-off", label),
            format(from), format(to), nrow(pairs), length(unique(pairs$review_id))))
cat("by set of the review: "); print(table(pairs$set))
cat("by year of the window: "); print(table(pairs$year))
cat("by baseline: "); print(table(pairs$baseline, useNA = "ifany"))

# ---- which files are still to download ----------------------------------------
on_disk <- version_files(pairs$review_id, every, root)
print_file_counts(on_disk$counts)
have <- paste(on_disk$files$review_id, on_disk$files$version)
file_base <- pairs$baseline %in% "file"
need <- unique(rbind(
  data.frame(doi = pairs$to_doi, review_id = pairs$review_id, version = pairs$to_version, date = pairs$to_date,
             title = pairs$title, order = pairs$order, stringsAsFactors = FALSE),
  data.frame(doi = pairs$from_doi, review_id = pairs$review_id, version = pairs$from_version, date = pairs$from_date,
             title = pairs$title, order = pairs$order, stringsAsFactors = FALSE)[file_base, ]))
need <- need[!duplicated(need$doi), ]
miss <- need[!paste(need$review_id, need$version) %in% have, ]
miss <- miss[order(miss$order, miss$date), ]
cat(sprintf("files needed: %d; already on disk: %d; to download: %d\n", nrow(need), nrow(need) - nrow(miss), nrow(miss)))
utils::write.csv(miss[, c("doi", "review_id", "date")], file.path(root, sprintf("prospective-missing-%s.csv", label)), row.names = FALSE)
if (nrow(miss)) {
  miss$group <- rep("Archivos por descargar", nrow(miss))
  download_page(miss, file.path(root, sprintf("lista-seguimiento-%s.html", label)),
                sprintf("Seguimiento prospectivo, %s", if (REHEARSAL) "ensayo" else paste("corte", label)))
}
