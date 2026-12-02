# Pieces shared by the out-of-time designs: reading the data files downloaded
# by hand from the Cochrane Library (22-read-cochrane-files.R), the recipe for
# the effects, and the matching of a baseline meta-analysis to an analysis of
# a later version of the same review (23-out-of-time-cases.R: the 2019
# analysis against the later version; 40-version-pair-cases.R: pairs of
# consecutive versions). The rules were written for protocol 02 before
# any outcome was seen and are unchanged; the stored cases of that protocol
# are reproduced by 23 from this file.

# ---- reading the files --------------------------------------------------------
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

# ---- effects and matching -----------------------------------------------------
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

# Effects, sizes and keys of the study rows of later versions, as read above;
# one analysis (`an`) is a data type, comparison and outcome of a review.
later_rows <- function(later) {
  le <- effects(later$type, later$e1, later$n1, later$e2, later$n2, later$m1, later$sd1, later$m2, later$sd2,
                later$est, later$se)
  later$yi <- le$y; later$sei <- le$s; later$n <- later$n1 + later$n2
  later$key <- norm(later$study)
  later <- later[!is.na(later$type) & !is.na(later$yi), ]
  later$an <- paste(later$review_id, later$type, later$comparison, later$outcome, sep = "|")
  later
}

drop_dup <- function(d, unit) {
  dup <- unique(d[[unit]][duplicated(d[, c(unit, "key")])])
  d[!d[[unit]] %in% dup, ]
}
same <- function(x, y) abs(x - y) < 1e-6
match_one <- function(bm, cand) {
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

# Cases from baseline meta-analyses (`base`: one row per study, with id, ma,
# type, comparison.nr, outcome.nr, key, yi, sei, n) and the analyses of the
# later version (`later`, from later_rows(); its `review_id` is matched to the
# `id` of the baseline). `set_of(id)` gives the set of a review. Returns the
# cases, the number of baseline meta-analyses excluded, by reason, and what
# became of each one (`fate`: "case" or the reason).
build_cases <- function(base, later, set_of) {
  lat_by_review <- split(later, later$review_id)
  cases <- list(); why <- c(no_candidate = 0L, low_retention = 0L, tie = 0L, scale_changed = 0L,
                            no_new_study = 0L, new_study_unusable = 0L, later_used_twice = 0L)
  fate <- stats::setNames(rep("case", length(unique(base$ma))), unique(base$ma))
  skip <- function(ma, reason) { why[reason] <<- why[reason] + 1L; fate[ma] <<- reason }
  for (ma in unique(base$ma)) {
    bm <- base[base$ma == ma, ]
    m <- match_one(bm, lat_by_review[[bm$id[1]]])
    if (is.null(m)) { skip(ma, "no_candidate"); next }
    if (m$kept / nrow(bm) < 0.8) { skip(ma, "low_retention"); next }
    if (m$tie) { skip(ma, "tie"); next }
    la <- later[later$an == m$an, ]
    kept <- !is.na(m$hit)
    dy <- abs(la$yi[m$hit[kept]] - bm$yi[kept])
    if (bm$type[1] %in% c("IV", "IPD") && stats::median(dy) >= 1e-3) { skip(ma, "scale_changed"); next }
    new <- la[setdiff(seq_len(nrow(la)), m$hit[kept]), ]
    if (!nrow(new)) { skip(ma, "no_new_study"); next }
    if (any(!is.finite(new$n) | new$n < 2)) { skip(ma, "new_study_unusable"); next }
    b0 <- dl(bm$yi, bm$sei); u1 <- dl(c(bm$yi, new$yi), c(bm$sei, new$sei)); u2 <- dl(la$yi, la$sei)
    cases[[ma]] <- data.frame(
      case_id = ma, review_id = bm$id[1], set = set_of(bm$id[1]), later_analysis = m$an,
      type = bm$type[1], outcome = if (bm$type[1] %in% c("DICH", "IPD")) "binary" else "other",
      k_prev = nrow(bm), retained = m$kept / nrow(bm), same_numbers = m$numbers,
      edited = mean(dy >= 1e-6), k_new = nrow(new),
      yi = paste(bm$yi, collapse = ";"), sei = paste(bm$sei, collapse = ";"), ni = paste(bm$n, collapse = ";"),
      n_new = paste(new$n, collapse = ";"),
      # Effects of the new studies and of the whole later analysis, so that the
      # outcome can also be computed under other analyses (39-rule-out-of-time.R).
      yi_new = paste(new$yi, collapse = ";"), sei_new = paste(new$sei, collapse = ";"),
      yi_later = paste(la$yi, collapse = ";"), sei_later = paste(la$sei, collapse = ";"),
      est_prev = b0[["est"]], se_prev = b0[["se"]],
      est_modelled = u1[["est"]], se_modelled = u1[["se"]],
      est_published = u2[["est"]], se_published = u2[["se"]], stringsAsFactors = FALSE)
  }
  x <- do.call(rbind, cases)
  if (is.null(x)) return(list(cases = NULL, why = why, fate = fate))
  # Each later analysis is used once.
  o <- order(x$later_analysis, -x$retained, -x$same_numbers)
  twice <- duplicated(x$later_analysis[o])
  why["later_used_twice"] <- sum(twice)
  fate[x$case_id[o[twice]]] <- "later_used_twice"
  x <- x[sort(o[!twice]), ]
  rownames(x) <- NULL
  list(cases = x, why = why, fate = fate)
}

# ---- which version a downloaded file is ---------------------------------------
# The files do not state their version reliably: data packages of the older
# specification carry no DOI, and the DOI of a RevMan 5 file is sometimes that
# of the version before. They do carry dates. The stamp of a file is the
# latest date of the entries of a data package; the latest MODIFIED date
# anywhere in a RevMan 5 file; or, where there is none, the month of the issue
# the file says it should be cited with. Written and checked on files of
# development reviews only (version_rule_check(), run by
# 33-post-2019-pairs.R). The date of a data package is the calendar day
# written in it, whatever the time zone of the machine that reads it.
file_stamp <- function(path) {
  if (grepl("\\.zip$", path)) {
    return(list(date = format(max(utils::unzip(path, list = TRUE)$Date), "%Y-%m-%d"), how = "package"))
  }
  txt <- paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = " ")
  m <- regmatches(txt, gregexpr('MODIFIED="[0-9]{4}-[0-9]{2}-[0-9]{2}', txt, useBytes = TRUE))[[1]]
  if (length(m)) return(list(date = max(sub('MODIFIED="', "", m)), how = "modified"))
  m <- regmatches(txt, regexpr("Systematic Reviews [0-9]{4}, Issue [0-9]+", txt, useBytes = TRUE))
  if (!length(m)) return(list(date = NA_character_, how = "none"))
  list(date = sprintf("%04d-%02d", as.integer(sub(".*Reviews ([0-9]{4}).*", "\\1", m)), as.integer(sub(".*Issue ", "", m))),
       how = "issue")
}
# The version of a file, from its stamp and the publication dates of the
# versions of its review (`published`, named by version number):
#   issue     the only version published in that month;
#   a date    the version published nearest to it, if within 30 days (files
#             are finalised days before publication, or stamped on the day);
#             otherwise the version in force on that date (a file amended
#             after publication), unless the next version came out 31 to
#             180 days later, when the file could be either: undetermined.
# NA when undetermined.
file_version <- function(stamp, published) {
  if (is.na(stamp$date) || !length(published)) return(NA_integer_)
  version <- as.integer(names(published))
  if (stamp$how == "issue") {
    hit <- version[substr(published, 1, 7) == stamp$date]
    return(if (length(hit) == 1L) hit else NA_integer_)
  }
  lag <- as.numeric(as.Date(published) - as.Date(stamp$date))      # positive: published after the stamp
  if (min(abs(lag)) <= 30) return(version[which.min(abs(lag))])
  before <- lag <= 0
  if (!any(before)) return(NA_integer_)
  if (any(lag > 30 & lag <= 180)) return(NA_integer_)
  version[before][which.max(lag[before])]
}

# The rule against the files whose version is known: those downloaded for
# protocol 02, one per review, each the version listed for it when it was
# downloaded. Development reviews only; only dates are read. `versions` has
# every published version of those reviews (review_id, version, date, doi).
version_rule_check <- function(versions, root = file.path("analysis", "data", "cochrane-updates")) {
  listed <- utils::read.csv(file.path("analysis", "out-of-time-sample.csv"), stringsAsFactors = FALSE)
  listed <- listed[listed$set == "development", ]
  f <- list.files(file.path(root, "raw"), pattern = "\\.(rm5|zip)$", full.names = TRUE)
  f <- f[!grepl(" \\(\\d+\\)\\.", f) & review_of(f) %in% listed$review_id]
  doi <- tolower(listed$doi[match(review_of(f), listed$review_id)])
  known <- versions$version[match(paste(review_of(f), doi), paste(versions$review_id, tolower(versions$doi)))]
  got <- vapply(f, function(p) {
    v <- versions[versions$review_id == review_of(p), ]
    file_version(file_stamp(p), stats::setNames(v$date, v$version))
  }, NA_integer_)
  c(files = length(f), right = sum(got == known, na.rm = TRUE), undetermined = sum(is.na(got) & !is.na(known)),
    wrong = sum(got != known, na.rm = TRUE), unlisted = sum(is.na(known)))
}

# The day protocol 03 was written. No window of the prospective follow-up may
# start before it: a version published earlier is not prospective, and for
# validation and final-set reviews it belongs to the sealed designs of
# sections 8b and 8c.
PROTOCOL_03_DATE <- as.Date("2026-12-01")

# ---- the 2019 data as a baseline ----------------------------------------------
# The study rows of the 2019 data (CDSR.RData) of the given reviews, with the
# effect, standard error and size known.
snapshot_rows <- function(reviews) {
  e <- new.env(); load(file.path("analysis", "data", "CDSR.RData"), envir = e)
  base <- as.data.frame(unclass(e$data), stringsAsFactors = FALSE)
  base$id <- as.character(base$id)
  base <- base[base$id %in% reviews, ]
  base$yi <- base$effect.t * base$effect.se; base$sei <- base$effect.se; base$n <- base$effect.N
  base$type <- as.character(base$outcome.flag)
  base <- base[is.finite(base$yi) & is.finite(base$sei) & base$sei > 0 & is.finite(base$n) & base$n >= 2, ]
  base$key <- norm(base$study.name)
  base
}

# ---- the files on disk, by version --------------------------------------------
review_of <- function(f) sub("^(CD[0-9]{6}).*", "\\1", basename(f))
# The data file of each version on disk, for the given reviews only: no file
# of another review is opened, and only dates are read here. `versions` has
# one row per published version (review_id, version, date, doi).
#   raw/, raw-final/   one file per review, downloaded for protocol 02: the
#                      version listed for the review when it was downloaded
#   raw-pairs/         recognised by the dates stamped in the file
#                      (file_version()); a version that already has a file
#                      of protocol 02 keeps that file; exact copies count once, and two
#                      different files recognised as one version are left out
version_files <- function(reviews, versions, root = file.path("analysis", "data", "cochrane-updates")) {
  listed <- rbind(utils::read.csv(file.path("analysis", "out-of-time-sample.csv"), stringsAsFactors = FALSE)[, c("review_id", "doi")],
                  utils::read.csv(file.path("analysis", "out-of-time-sample-final.csv"), stringsAsFactors = FALSE)[, c("review_id", "doi")])
  find <- function(folder) {
    f <- list.files(file.path(root, folder), pattern = "\\.(rm5|zip)$", full.names = TRUE)
    f[review_of(f) %in% reviews]
  }
  old <- unlist(lapply(c("raw", "raw-final"), find))
  old <- old[!grepl(" \\(\\d+\\)\\.", old)]             # browser duplicates, as in 22
  files <- data.frame(path = old, review_id = review_of(old), stringsAsFactors = FALSE)
  doi <- tolower(listed$doi[match(files$review_id, listed$review_id)])
  files$version <- versions$version[match(paste(files$review_id, doi), paste(versions$review_id, tolower(versions$doi)))]
  files$how <- rep("listed", nrow(files))
  new <- find("raw-pairs")
  copies <- duplicated(tools::md5sum(new))
  new <- new[!copies]
  stamped <- do.call(rbind, lapply(new, function(f) {
    s <- file_stamp(f); v <- versions[versions$review_id == review_of(f), ]
    data.frame(path = f, review_id = review_of(f), version = file_version(s, stats::setNames(v$date, v$version)),
               how = s$how, stringsAsFactors = FALSE)
  }))
  clash <- paste(stamped$review_id, stamped$version)
  clash <- !is.na(stamped$version) & clash %in% clash[duplicated(clash)]
  counts <- c(listed = nrow(files), stamped = length(new), copies = sum(copies),
              recognised = sum(!is.na(stamped$version) & !clash), undetermined = sum(is.na(stamped$version)), clash = sum(clash))
  if (length(new)) { stamped$version[clash] <- NA; files <- rbind(files, stamped) }
  unknown <- files[is.na(files$version), c("path", "review_id", "how")]
  files <- files[!is.na(files$version), ]
  files <- files[!duplicated(files[c("review_id", "version")]), ]
  list(files = files, counts = counts, unknown = unknown)
}
print_file_counts <- function(counts) {
  cat(sprintf("files of these reviews: %d downloaded for protocol 02, %d others (%d exact copies left out)\n",
              counts[["listed"]], counts[["stamped"]], counts[["copies"]]))
  cat(sprintf("of the others: version recognised in %d, undetermined in %d, two files for one version in %d\n",
              counts[["recognised"]], counts[["undetermined"]], counts[["clash"]]))
}

# ---- cases from pairs of versions ---------------------------------------------
# `pairs`: one row per pair of consecutive versions, with key (unique),
# review_id, baseline ("2019 data" or "file"), from_file (when the baseline
# is a file) and to_file. The rules are those of 23-out-of-time-cases.R with
# the earlier version in place of the 2019 analysis; when the earlier version
# is the one in the 2019 data, the baseline is those data (`snapshot`, from
# snapshot_rows()), as in 23. Returns the cases, the meta-analyses excluded by
# reason, and what became of each pair.
BASE_COLS <- c("id", "ma", "type", "comparison.nr", "outcome.nr", "key", "yi", "sei", "n")
LATER_COLS <- c("review_id", "an", "type", "comparison", "outcome", "key", "yi", "sei", "n")
pair_cases <- function(pairs, set_of, snapshot = NULL) {
  read_file <- function(path) tryCatch(if (grepl("\\.rm5$", path)) read_rm5(path) else read_zip(path), error = function(e) e)
  empty <- function(x) is.null(x) || !nrow(x)
  status <- rep(NA_character_, nrow(pairs)); base <- later <- vector("list", nrow(pairs))
  for (i in seq_len(nrow(pairs))) {
    key <- pairs$key[i]; from_file <- pairs$baseline[i] %in% "file"
    if (is.na(pairs$baseline[i])) { status[i] <- "no earlier version in the records"; next }
    if (is.na(pairs$to_file[i]) || (from_file && is.na(pairs$from_file[i]))) { status[i] <- "file not obtained or not recognised"; next }
    to <- read_file(pairs$to_file[i]); from <- if (from_file) read_file(pairs$from_file[i]) else NULL
    if (inherits(to, "error") || inherits(from, "error")) { status[i] <- "file unreadable"; next }
    if (from_file && !empty(from)) {
      from <- later_rows(cbind(review_id = key, from))
      from <- from[is.finite(from$yi) & is.finite(from$sei) & from$sei > 0 & is.finite(from$n) & from$n >= 2, ]
      from$id <- from$review_id; from$comparison.nr <- from$comparison; from$outcome.nr <- from$outcome; from$ma <- from$an
    } else if (!from_file) {
      from <- snapshot[snapshot$id == pairs$review_id[i], ]
      from$ma <- paste(rep(key, nrow(from)), from$comparison.nr, from$outcome.nr, sep = "|"); from$id <- rep(key, nrow(from))
    }
    if (empty(to) || empty(from)) { status[i] <- "a version without meta-analyses of interventions"; next }
    base[[i]] <- from[BASE_COLS]; later[[i]] <- later_rows(cbind(review_id = key, to))[LATER_COLS]
    status[i] <- "read"
  }
  base <- do.call(rbind, base); later <- do.call(rbind, later)
  if (is.null(base)) return(list(cases = NULL, why = NULL, status = status))
  n0 <- c(length(unique(base$ma)), length(unique(later$an)))
  base <- drop_dup(base, "ma"); later <- drop_dup(later, "an")
  base <- base[base$ma %in% names(which(table(base$ma) >= 3)), ]
  cat(sprintf("meta-analyses of the earlier versions: %d, of which %d with 3+ studies and no repeated study\n", n0[1], length(unique(base$ma))))
  cat(sprintf("analyses of the later versions: %d, of which %d with no repeated study\n", n0[2], length(unique(later$an))))
  built <- build_cases(base, later, function(key) set_of(substr(key, 1, 8)))
  # What became of each pair that was read.
  pair_of <- sub("[|].*", "", names(built$fate))
  with_case <- unique(pair_of[built$fate == "case"])
  matched <- unique(pair_of[built$fate %in% c("no_new_study", "new_study_unusable", "later_used_twice")])
  read <- status %in% "read"
  status[read] <- ifelse(pairs$key[read] %in% with_case, "cases",
                         ifelse(pairs$key[read] %in% matched, "analyses matched, none with a usable new study", "no analysis matched"))
  x <- built$cases
  if (!is.null(x)) {
    x$pair <- x$review_id; x$review_id <- substr(x$pair, 1, 8)
    j <- match(x$pair, pairs$key)
    x$baseline <- pairs$baseline[j]; x$from_version <- pairs$from_version[j]; x$to_version <- pairs$to_version[j]; x$to_date <- pairs$to_date[j]
    stopifnot(!anyDuplicated(x$case_id))
  }
  list(cases = x, why = built$why, status = status)
}

# ---- page to tick the downloads off -------------------------------------------
# `miss`: doi, review_id, date, title and `group` (the heading it goes under).
download_page <- function(miss, path, heading) {
  esc <- function(s) gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", s, fixed = TRUE), fixed = TRUE), fixed = TRUE)
  ver <- ifelse(grepl("pub[0-9]+$", miss$doi), sub(".*\\.(pub[0-9]+)$", "\\1", miss$doi), "pub1")
  url <- sprintf("https://www.cochranelibrary.com/cdsr/doi/%s/full", sub("\\.cd", ".CD", miss$doi))
  items <- sprintf('<li><label><input type="checkbox" data-k="p-%s"> <b>%d.</b> %s, versión %s</label> — <a href="%s" target="_blank" rel="noopener">%s</a> (%s)</li>',
                   gsub("[^a-z0-9]", "", miss$doi), seq_len(nrow(miss)), miss$review_id, sub("pub", "", ver), url, esc(miss$title), substr(miss$date, 1, 4))
  sections <- unlist(lapply(unique(miss$group), function(g) {
    c(sprintf("<h2>%s (%d archivos)</h2><ul>", esc(g), sum(miss$group == g)), items[miss$group == g], "</ul>")
  }))
  page <- c(sprintf('<!doctype html><html lang="es"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Lista de descarga: %s</title>', esc(heading)),
    '<style>:root{color-scheme:light dark}body{font:17px/1.5 system-ui;margin:0 auto;max-width:860px;padding:16px}li{margin:10px 0;list-style:none}ul{padding:0}input{width:20px;height:20px;vertical-align:middle}p{margin:8px 0}</style>',
    sprintf("<h1>%s</h1>", esc(heading)),
    '<p>En orden, de arriba hacia abajo. En cada una: abrir el enlace, pulsar «Download statistical data», aceptar las condiciones y guardar el archivo en la carpeta <b>raw-pairs</b>. Una misma revisión puede aparecer dos veces, con versiones distintas: se descargan las dos, y si el navegador le añade «(1)» al nombre no importa, porque cada archivo se reconoce por sus fechas internas. Si una no ofrece la descarga, se salta. Las casillas se recuerdan en este navegador.</p>',
    '<p id="n"></p>', sections,
    '<script>const b=[...document.querySelectorAll("input")];const s=()=>{let c=0;b.forEach(x=>{try{localStorage.setItem("d-"+x.dataset.k,x.checked?1:"")}catch(e){};c+=x.checked});document.getElementById("n").textContent="Marcadas: "+c+" de "+b.length};b.forEach(x=>{try{x.checked=!!localStorage.getItem("d-"+x.dataset.k)}catch(e){};x.onchange=s});s()</script></html>')
  writeLines(page, path, useBytes = TRUE)
  cat(sprintf("page written: %s\n", path))
}
