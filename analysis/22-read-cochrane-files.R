# Reads the data files of later review versions, downloaded by hand from the
# Cochrane Library (one per review of analysis/out-of-time-sample.csv), into
# one table of study rows. Two formats: RevMan 5 "StatsDataOnly" XML (.rm5)
# and the data package (.zip) of reviews published from 2023.
#
# The files are not redistributed: they stay outside the repository or in the
# ignored analysis/data/. Only this local program reads them.
#
# Run from the repository root:
#   Rscript analysis/22-read-cochrane-files.R <folder with the downloaded files>
#   Rscript analysis/22-read-cochrane-files.R <folder> --open-final   # final-set
#     reviews, ONCE, after the protocol is registered (protocol, section 8d)

cli <- commandArgs(trailingOnly = TRUE)
if (!length(cli) || !dir.exists(cli[1])) stop("Give the folder with the downloaded files.", call. = FALSE)
DIR <- cli[1]
FINAL <- if ("--open-final" %in% cli) "-final" else ""
source(file.path("analysis", "lib-out-of-time.R"))

files <- list.files(DIR, pattern = "\\.(rm5|zip)$", full.names = TRUE)
files <- files[!grepl(" \\(\\d+\\)\\.", files)]          # browser duplicates
id <- regmatches(basename(files), regexpr("^CD[0-9]{6}", basename(files)))
stopifnot(length(id) == length(files), !anyDuplicated(id))
sample <- utils::read.csv(file.path("analysis", paste0("out-of-time-sample", FINAL, ".csv")), stringsAsFactors = FALSE)
if (!all(id %in% sample$review_id)) stop("files outside the sample: ", paste(setdiff(id, sample$review_id), collapse = " "))
all_rows <- list(); log <- data.frame(review_id = id, format = NA, rows = 0L)
for (i in seq_along(files)) {
  rm5 <- grepl("\\.rm5$", files[i])
  x <- tryCatch(if (rm5) read_rm5(files[i]) else read_zip(files[i]), error = function(e) e)
  log$format[i] <- if (rm5) "rm5" else "zip"
  if (inherits(x, "error")) { message(id[i], ": ", conditionMessage(x)); next }
  if (is.null(x)) next
  log$rows[i] <- nrow(x)
  all_rows[[i]] <- cbind(review_id = id[i], format = log$format[i], x)[, COLS]
}
rows <- do.call(rbind, all_rows)
saveRDS(list(rows = rows, log = log), file.path("analysis", "data", "cochrane-updates", paste0("later-rows", FINAL, ".rds")))
cat(sprintf("%d files (%d rm5, %d zip); %d without readable analysis rows\n", nrow(log),
            sum(log$format == "rm5"), sum(log$format == "zip"), sum(log$rows == 0)))
cat(sprintf("%d study rows; by type:\n", nrow(rows))); print(table(rows$type, rows$format, useNA = "ifany"))
cat(sprintf("rows without study name: %d; without year: %d\n", sum(is.na(rows$study) | rows$study == ""), sum(is.na(rows$year))))
if (any(log$rows == 0)) cat("no rows:", paste(log$review_id[log$rows == 0], collapse = " "), "\n")
