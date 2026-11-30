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
num <- function(x) suppressWarnings(as.numeric(x))
COLS <- c("review_id", "format", "comparison", "outcome", "type", "subgroup", "study", "year",
          "e1", "n1", "e2", "n2", "m1", "sd1", "m2", "sd2", "est", "se")

read_rm5 <- function(path) {
  doc <- xml2::read_xml(path)
  st <- xml2::xml_find_all(doc, "//STUDY")
  study <- stats::setNames(xml2::xml_attr(st, "NAME"), xml2::xml_attr(st, "ID"))
  year <- stats::setNames(num(xml2::xml_attr(st, "YEAR")), xml2::xml_attr(st, "ID"))
  out <- list()
  for (type in c("DICH", "CONT", "IV", "IPD")) {
    rows <- xml2::xml_find_all(doc, sprintf("//%s_DATA", type))
    if (!length(rows)) next
    a <- function(name) xml2::xml_attr(rows, name)
    up <- function(axis, attr) num(xml2::xml_attr(xml2::xml_find_first(rows, axis), attr))
    sub <- up(sprintf("parent::%s_SUBGROUP", type), "NO")
    id <- a("STUDY_ID")
    est <- se <- rep(NA_real_, length(rows))
    if (type == "IV") { est <- num(a("ESTIMATE")); se <- num(a("SE")) }
    if (type == "IPD") { v <- num(a("VAR")); est <- num(a("O_E")) / v; se <- 1 / sqrt(v) }
    out[[type]] <- data.frame(
      comparison = up("ancestor::COMPARISON", "NO"),
      outcome = up(sprintf("ancestor::%s_OUTCOME", type), "NO"), type = type,
      subgroup = ifelse(is.na(sub), 0, sub),
      study = unname(study[id]), year = unname(year[id]),
      e1 = num(a("EVENTS_1")), n1 = num(a("TOTAL_1")), e2 = num(a("EVENTS_2")), n2 = num(a("TOTAL_2")),
      m1 = num(a("MEAN_1")), sd1 = num(a("SD_1")), m2 = num(a("MEAN_2")), sd2 = num(a("SD_2")),
      est = est, se = se, stringsAsFactors = FALSE)
  }
  x <- do.call(rbind, out)
  if (is.null(x)) return(NULL)
  x
}

read_zip <- function(path) {
  files <- utils::unzip(path, list = TRUE)$Name
  get <- function(suffix) {
    f <- grep(paste0(suffix, "$"), files, value = TRUE)
    if (length(f) != 1L) return(NULL)
    utils::read.csv(unz(path, f), check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM",
                    colClasses = "character")
  }
  rows <- get("-data-rows\\.csv"); set <- get("-overall-estimates-and-settings\\.csv")
  if (is.null(rows) || is.null(set) || !nrow(rows)) return(NULL)
  key <- function(d) paste(d[["Analysis group"]], d[["Analysis number"]])
  type <- c(Dichotomous = "DICH", Continuous = "CONT", `Contrast level` = "IV",
            `O-E and Variance` = "IPD")[set[["Data type"]][match(key(rows), key(set))]]
  v <- num(rows[["Variance"]])
  ipd <- !is.na(type) & type == "IPD"
  sub <- rows[["Subgroup"]]
  data.frame(
    comparison = num(rows[["Analysis group"]]), outcome = num(rows[["Analysis number"]]),
    type = unname(type), subgroup = ifelse(is.na(sub) | sub == "", 0, as.integer(factor(sub))),
    study = rows[["Study"]], year = num(rows[["Study year"]]),
    e1 = num(rows[["Experimental cases"]]), n1 = num(rows[["Experimental N"]]),
    e2 = num(rows[["Control cases"]]), n2 = num(rows[["Control N"]]),
    m1 = num(rows[["Experimental mean"]]), sd1 = num(rows[["Experimental SD"]]),
    m2 = num(rows[["Control mean"]]), sd2 = num(rows[["Control SD"]]),
    est = ifelse(ipd, num(rows[["O-E"]]) / v, num(rows[["GIV Mean"]])),
    se = ifelse(ipd, 1 / sqrt(v), num(rows[["GIV SE"]])), stringsAsFactors = FALSE)
}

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
