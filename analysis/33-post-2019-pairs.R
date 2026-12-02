# Third paper, confirmation in time: pairs of consecutive versions of a
# Cochrane review that were both published after the cut of the study-level
# data (11 November 2019). Neither version is in those data, so both data
# files have to be downloaded by hand from the Cochrane Library.
#
# Writes analysis/post-2019-pairs.csv (the pairs, in a fixed pseudo-random
# order), analysis/post-2019-versions.csv (every published version of those
# reviews, with its date) and, in the ignored data folder, the list of files
# still missing and a page to tick them off. Only publication records and the
# dates stamped inside each file already downloaded are read: no study data.
#
# Run from the repository root:
#   Rscript analysis/33-post-2019-pairs.R [path/to/versions.jsonl]

cli <- commandArgs(trailingOnly = TRUE)
path <- if (length(cli)) cli[1] else file.path("..", "Staleness", "corpus", "data", "versions.jsonl")
CUT <- "2019-11-11"
source(file.path("analysis", "lib-out-of-time.R"))
b <- new.env(); sys.source(file.path("analysis", "02-build-cases.R"), envir = b)
v <- jsonlite::stream_in(file(path), verbose = FALSE)
every <- v[!v$is_protocol & !is.na(v$date), c("review_id", "version", "date", "doi")]
# The rule that tells the version of a downloaded file, against the files of
# development reviews whose version is known. A wrong version stops the run.
rule <- version_rule_check(every[!duplicated(every[c("review_id", "version")]), ])
cat(sprintf("rule for the version of a file, on %d files of development reviews whose version is known: right in %d, undetermined in %d, wrong in %d\n",
            rule[["files"]] - rule[["unlisted"]], rule[["right"]], rule[["undetermined"]], rule[["wrong"]]))
if (rule[["wrong"]] > 0 || rule[["right"]] == 0) stop("the rule gives a wrong version for a file whose version is known", call. = FALSE)
v <- v[!v$is_protocol & !is.na(v$date) & v$date > CUT, c("review_id", "version", "date", "doi", "title")]
v <- v[order(v$review_id, v$date, v$version), ]
n <- nrow(v)
same <- v$review_id[-1] == v$review_id[-n]
pairs <- data.frame(review_id = v$review_id[-n][same], from_version = v$version[-n][same],
                    to_version = v$version[-1][same], from_date = v$date[-n][same], to_date = v$date[-1][same],
                    from_doi = v$doi[-n][same], to_doi = v$doi[-1][same], title = v$title[-1][same],
                    stringsAsFactors = FALSE)
dates <- utils::read.csv(file.path("analysis", "data", "review-dates.csv"), stringsAsFactors = FALSE)
pairs$in_2019_data <- pairs$review_id %in% dates$review_id
pairs$set <- b$assign_set(pairs$review_id)
pairs <- pairs[order(b$hash_int(paste0("revtriage-post-2019-v1:", pairs$review_id)), pairs$from_date), ]
pairs <- cbind(order = seq_len(nrow(pairs)), pairs)
rownames(pairs) <- NULL
utils::write.csv(pairs, file.path("analysis", "post-2019-pairs.csv"), row.names = FALSE)
# Every version of those reviews: a downloaded file is recognised by its dates.
every <- every[every$review_id %in% pairs$review_id, ]
every <- every[order(every$review_id, every$date, every$version), ]
every <- every[!duplicated(every[c("review_id", "version")]), ]
every$doi <- tolower(every$doi)
utils::write.csv(every, file.path("analysis", "post-2019-versions.csv"), row.names = FALSE)
cat(sprintf("pairs with both versions after %s: %d, from %d reviews (%d reviews already in the 2019 data)\n",
            CUT, nrow(pairs), length(unique(pairs$review_id)), length(unique(pairs$review_id[pairs$in_2019_data]))))
cat("pairs by set of the review: "); print(table(pairs$set))
cat("pairs by year of the later version: "); print(table(substr(pairs$to_date, 1, 4)))

# ---- which versions are already on disk -------------------------------------
root <- file.path("analysis", "data", "cochrane-updates")
on_disk <- version_files(pairs$review_id, every, root)
print_file_counts(on_disk$counts)
have <- every$doi[match(paste(on_disk$files$review_id, on_disk$files$version), paste(every$review_id, every$version))]
need <- unique(rbind(
  data.frame(doi = pairs$from_doi, review_id = pairs$review_id, date = pairs$from_date, title = pairs$title, order = pairs$order),
  data.frame(doi = pairs$to_doi, review_id = pairs$review_id, date = pairs$to_date, title = pairs$title, order = pairs$order)))
need <- need[!duplicated(need$doi), ]
need$have <- tolower(need$doi) %in% have
cat(sprintf("versions needed: %d; already on disk: %d; to download: %d\n", nrow(need), sum(need$have), sum(!need$have)))
miss <- need[!need$have, ]
# Development reviews first: the reading and matching of the pairs are
# rehearsed on them before any other pair is read (protocol 03).
miss$rehearsal <- b$assign_set(miss$review_id) == "development"
miss <- miss[order(!miss$rehearsal, miss$order, miss$date), ]
cat(sprintf("to download: %d files of development reviews (rehearsal), then %d of the other reviews\n",
            sum(miss$rehearsal), sum(!miss$rehearsal)))
utils::write.csv(miss[, c("doi", "review_id", "date")], file.path(root, "post-2019-missing.csv"), row.names = FALSE)

miss$group <- ifelse(miss$rehearsal, "Primero: revisiones de ensayo", "Después: el resto")
download_page(miss, file.path(root, "lista-pares.html"), "Pares de versiones posteriores a 2019")
