# Build cumulative-update cases from the Schwab CDSR study-level data.
#
# One case = one meta-analysis frozen at a cut year ("baseline review") plus the
# studies of the same meta-analysis published in the following window ("the
# update"). The outcome is computed, not judged: did the pooled confidence
# interval change status relative to the null once the new studies were added?
#
# Reviews are assigned to development / validation / final sets by a hash of
# the review identifier, so every meta-analysis of a review lands in the same
# set. The final set is sealed: its cases are only built with --open-final.
#
# Run from the repository root:
#   Rscript analysis/02-build-cases.R              # development + validation
#   Rscript analysis/02-build-cases.R --selftest   # checks only, no output
#   Rscript analysis/02-build-cases.R --open-final # ONCE, after the protocol
#                                                  # is registered
#
# Requires R >= 4.5 (tools::sha256sum(bytes = )). Base R only; `metafor` is
# used by --selftest to cross-check the estimators.

# ---- Settings (development choices; frozen by the registered protocol) ------

CFG <- list(
  k_min_prev   = 3L,   # studies required in the baseline meta-analysis
  window_years = 5L,   # update = studies published in (cut, cut + window]
  alpha        = 0.05,
  split        = c(development = 50, validation = 20, final = 30)  # % reviews
)

# ---- Helpers ----------------------------------------------------------------

hash_int <- function(x) {
  # Deterministic integer in [0, 2^28) from a string.
  vapply(x, function(s) {
    strtoi(substr(tools::sha256sum(bytes = charToRaw(s)), 1L, 7L), base = 16L)
  }, integer(1), USE.NAMES = FALSE)
}

assign_set <- function(review_id, split = CFG$split) {
  bucket <- hash_int(paste0("revtriage-split-v1:", review_id)) %% 100L
  breaks <- cumsum(split)
  names(split)[findInterval(bucket, breaks) + 1L]
}

# DerSimonian-Laird random-effects pooling with a Wald interval (the RevMan 5
# default, i.e. what the review would have reported) and, alongside it, the
# Hartung-Knapp-Sidik-Jonkman interval for sensitivity analyses.
pool_dl <- function(yi, sei, alpha = CFG$alpha) {
  k <- length(yi)
  vi <- sei^2
  w <- 1 / vi
  mu_fe <- sum(w * yi) / sum(w)
  q <- sum(w * (yi - mu_fe)^2)
  tau2 <- if (k > 1L) {
    max(0, (q - (k - 1L)) / (sum(w) - sum(w^2) / sum(w)))
  } else {
    0
  }
  ws <- 1 / (vi + tau2)
  mu <- sum(ws * yi) / sum(ws)
  se <- sqrt(1 / sum(ws))
  z <- stats::qnorm(1 - alpha / 2)
  se_hk <- if (k > 1L) {
    sqrt(sum(ws * (yi - mu)^2) / ((k - 1L) * sum(ws)))
  } else {
    NA_real_
  }
  t_crit <- if (k > 1L) stats::qt(1 - alpha / 2, df = k - 1L) else NA_real_
  list(
    mu = mu, se = se, tau2 = tau2, q = q,
    i2 = if (k > 1L && q > 0) max(0, (q - (k - 1L)) / q) else 0,
    sig = abs(mu) > z * se,
    sig_hk = if (k > 1L) abs(mu) > t_crit * se_hk else NA
  )
}

load_studies <- function(path = file.path("analysis", "data", "CDSR.RData")) {
  if (!file.exists(path)) {
    stop("Missing ", path, "; run analysis/01-download.R first.", call. = FALSE)
  }
  e <- new.env()
  load(path, envir = e)
  d <- as.data.frame(unclass(e$data), stringsAsFactors = FALSE)
  # `effect.es` is on the natural scale for binary outcomes (odds ratio) and
  # `effect.t` is the z statistic on the analysis scale, so the analysis-scale
  # estimate (log odds ratio, standardised mean difference, or the generic
  # inverse-variance estimate) is recovered as z * se for every outcome type.
  d$yi <- d$effect.t * d$effect.se
  d$sei <- d$effect.se
  d$n <- d$effect.N
  d$id <- as.character(d$id)
  d$ma <- paste(d$id, d$comparison.nr, d$outcome.nr, sep = "|")
  ok <- is.finite(d$yi) & is.finite(d$sei) & d$sei > 0 &
    is.finite(d$study.year) & is.finite(d$n) & d$n >= 2
  d[ok, c("id", "ma", "study.name", "study.year", "yi", "sei", "n",
          "comparison.nr", "outcome.nr", "outcome.flag", "outcome.group",
          "specialty", "RCT")]
}

# Eligible cut years of one meta-analysis: enough baseline studies at the cut
# and at least one new study inside the update window.
eligible_cuts <- function(year, cfg = CFG) {
  yrs <- sort(unique(year))
  keep <- vapply(yrs, function(cy) {
    sum(year <= cy) >= cfg$k_min_prev &&
      any(year > cy & year <= cy + cfg$window_years)
  }, logical(1))
  yrs[keep]
}

build_case <- function(s, cfg = CFG) {
  # `s`: rows of one meta-analysis. Returns a one-row data frame or NULL.
  if (anyDuplicated(s$study.name) > 0L) return(NULL)  # subgroups / multi-arm
  cuts <- eligible_cuts(s$study.year, cfg)
  if (length(cuts) == 0L) return(NULL)
  ma <- s$ma[1L]
  cut <- cuts[hash_int(paste0("revtriage-cut-v1:", ma)) %% length(cuts) + 1L]
  prev <- s$study.year <= cut
  new <- s$study.year > cut & s$study.year <= cut + cfg$window_years
  b <- pool_dl(s$yi[prev], s$sei[prev], cfg$alpha)
  u <- pool_dl(s$yi[prev | new], s$sei[prev | new], cfg$alpha)
  data.frame(
    case_id = ma,
    review_id = s$id[1L],
    comparison_nr = s$comparison.nr[1L],
    outcome_nr = s$outcome.nr[1L],
    outcome_flag = as.character(s$outcome.flag[1L]),
    outcome_group = as.character(s$outcome.group[1L]),
    specialty = as.character(s$specialty[1L]),
    cut_year = cut,
    k_prev = sum(prev),
    n_prev = sum(s$n[prev]),
    yi_prev = b$mu,
    se_prev = b$se,
    tau2_prev = b$tau2,
    q_prev = b$q,
    i2_prev = b$i2,
    sig_prev = b$sig,
    sig_prev_hk = b$sig_hk,
    last_year_prev = max(s$study.year[prev]),
    k_new = sum(new),
    n_new_total = sum(s$n[new]),
    n_new = paste(s$n[new][order(s$study.year[new])], collapse = ";"),
    yi_upd = u$mu,
    se_upd = u$se,
    tau2_upd = u$tau2,
    sig_upd = u$sig,
    sig_upd_hk = u$sig_hk,
    changed = b$sig != u$sig,
    changed_hk = b$sig_hk != u$sig_hk,
    direction = if (b$sig) "lose_exclusion" else "gain_exclusion",
    stringsAsFactors = FALSE
  )
}

build_cases <- function(d, sets, cfg = CFG) {
  d$set <- assign_set(d$id, cfg$split)
  d <- d[d$set %in% sets, , drop = FALSE]
  groups <- split(seq_len(nrow(d)), d$ma)
  groups <- groups[lengths(groups) >= cfg$k_min_prev + 1L]
  out <- lapply(groups, function(ix) build_case(d[ix, , drop = FALSE], cfg))
  out <- do.call(rbind, out)
  out$set <- assign_set(out$review_id, cfg$split)
  rownames(out) <- NULL
  out
}

# ---- Self-test --------------------------------------------------------------

selftest <- function() {
  set.seed(20261128)
  # 1. The pooling code agrees with metafor.
  for (i in 1:200) {
    k <- sample(2:15, 1)
    yi <- stats::rnorm(k, 0.2, 0.4)
    sei <- stats::runif(k, 0.05, 0.6)
    a <- pool_dl(yi, sei)
    m <- metafor::rma(yi, sei = sei, method = "DL")
    h <- metafor::rma(yi, sei = sei, method = "DL", test = "knha")
    stopifnot(
      abs(a$mu - m$beta[1]) < 1e-8, abs(a$se - m$se) < 1e-8,
      abs(a$tau2 - m$tau2) < 1e-8,
      identical(a$sig, unname(m$pval < 0.05)),
      identical(a$sig_hk, unname(h$pval < 0.05))
    )
  }
  # 2. The split is deterministic, review-level, and near its target shares.
  ids <- sprintf("CD%06d", 1:6000)
  s1 <- assign_set(ids)
  stopifnot(identical(s1, assign_set(rev(ids))[6000:1]))
  share <- prop.table(table(s1))[names(CFG$split)] * 100
  stopifnot(all(abs(share - CFG$split) < 2.5))
  # 3. Cases respect the temporal order and the eligibility rules.
  toy <- data.frame(
    id = "CD000001", ma = "CD000001|1|1",
    study.name = paste("S", 1:6), study.year = c(1990, 1992, 1995, 1997, 2001, 2010),
    yi = c(-0.2, -0.4, -0.1, -0.3, 0.2, 0.0), sei = c(0.2, 0.3, 0.25, 0.2, 0.1, 0.1),
    n = c(100, 60, 80, 120, 400, 500), comparison.nr = 1L, outcome.nr = 1L,
    outcome.flag = "DICH", outcome.group = "efficacy", specialty = "x",
    RCT = "yes", stringsAsFactors = FALSE
  )
  cuts <- eligible_cuts(toy$study.year)
  stopifnot(identical(cuts, c(1995, 1997)))  # 2001 has no study within 5 years
  cs <- build_case(toy)
  stopifnot(
    cs$cut_year %in% cuts, cs$k_prev >= CFG$k_min_prev, cs$k_new >= 1L,
    # baseline and update never share a study
    identical(c(cs$k_prev, cs$k_new), if (cs$cut_year == 1995) c(3L, 1L) else c(4L, 1L)),
    identical(cs$changed, cs$sig_prev != cs$sig_upd),
    identical(build_case(toy), cs)  # deterministic
  )
  dup <- toy
  dup$study.name[2] <- dup$study.name[1]
  stopifnot(is.null(build_case(dup)))
  # 4. The analysis scale: loaded binary rows reproduce their log odds ratio.
  if (file.exists(file.path("analysis", "data", "CDSR.RData"))) {
    e <- new.env()
    load(file.path("analysis", "data", "CDSR.RData"), envir = e)
    raw <- as.data.frame(unclass(e$data))[1:50, ]
    raw <- raw[raw$outcome.flag == "DICH" & raw$events1 > 0 & raw$events2 > 0 &
                 raw$events1 < raw$total1 & raw$events2 < raw$total2, ]
    lor <- log((raw$events1 / (raw$total1 - raw$events1)) /
                 (raw$events2 / (raw$total2 - raw$events2)))
    d <- load_studies()
    got <- d$yi[match(rownames(raw), rownames(d))]
    stopifnot(nrow(raw) >= 10L, !anyNA(got), all(abs(got - lor) < 1e-6))
  }
  cat("selftest: OK\n")
}

# ---- Main -------------------------------------------------------------------

main <- function(args = commandArgs(trailingOnly = TRUE)) {
  if ("--selftest" %in% args) return(invisible(selftest()))
  open_final <- "--open-final" %in% args
  sets <- if (open_final) "final" else c("development", "validation")
  d <- load_studies()
  cases <- build_cases(d, sets)
  out_dir <- file.path("analysis", "data")
  for (s in sets) {
    part <- cases[cases$set == s, , drop = FALSE]
    saveRDS(part, file.path(out_dir, sprintf("cases-%s.rds", s)))
    cat(sprintf("%-12s %6d cases, %5d reviews, %5d status changes (%.1f%%)\n",
                s, nrow(part), length(unique(part$review_id)),
                sum(part$changed), 100 * mean(part$changed)))
  }
  invisible(cases)
}

if (sys.nframe() == 0L) main()
