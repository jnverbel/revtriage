# Publication date of the review version that each Schwab review corresponds to.
#
# The Schwab data carry no search or publication date. The dates come from the
# `staleness` corpus of Cochrane review versions (PubMed / Europe PMC metadata;
# spot-checked against Crossref). The snapshot version of a review is taken as
# its latest non-protocol version published on or before SNAPSHOT.
#
# SNAPSHOT is the date on which the reviews were selected from the CDSR, as
# reported by Schwab, Kreiliger and Held (BMJ Open 2021, PMC8442042): 11
# November 2019.
#
# Run from the repository root:
#   Rscript analysis/01b-review-dates.R [path/to/versions.jsonl]

SNAPSHOT <- as.Date("2019-11-11")
args <- commandArgs(trailingOnly = TRUE)
path <- if (length(args)) args[1] else
  file.path("..", "Staleness", "corpus", "data", "versions.jsonl")
if (!file.exists(path)) stop("Missing ", path, call. = FALSE)

v <- jsonlite::stream_in(file(path), verbose = FALSE)
v <- v[!v$is_protocol, c("review_id", "version", "doi", "date")]
v$date <- as.Date(v$date)
v <- v[!is.na(v$date) & v$date <= SNAPSHOT, ]
v <- v[order(v$review_id, v$date), ]
last <- v[!duplicated(v$review_id, fromLast = TRUE), ]
# Versions indexed retrospectively carry a placeholder date.
last$placeholder_date <- format(last$date, "%m-%d") == "01-01" &
  format(last$date, "%Y") == "2000"
names(last)[names(last) == "date"] <- "published"
utils::write.csv(last, file.path("analysis", "data", "review-dates.csv"),
                 row.names = FALSE)
cat(sprintf("%d reviews with a version on or before %s; %d placeholder dates\n",
            nrow(last), SNAPSHOT, sum(last$placeholder_date)))
