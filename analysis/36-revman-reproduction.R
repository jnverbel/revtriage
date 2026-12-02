# Third paper: do the analyses of lib-analysis-rule.R reproduce what RevMan
# reports? The data packages of reviews published from 2023 record, for every
# analysis, the heterogeneity estimator and the confidence-interval method the
# authors chose, and RevMan's own pooled estimate, interval, between-study
# variance and prediction interval. Every random-effects analysis that used
# REML or the Hartung-Knapp-Sidik-Jonkman interval is recomputed from the
# study rows of the package and compared with those figures.
#
# It also answers two questions the guidance leaves open: whether RevMan
# truncates the HKSJ variance factor at one (it would then never be narrower
# than the Wald-type interval), and which multiplier and standard error its
# prediction interval uses.
#
# No outcome of any evaluation is read: only the method and the figures of
# each published analysis. The packages of the default folder include later
# versions of validation reviews, so the last table counts what was read by
# set of the review (protocol 03, section 12).
#
# Run from the repository root:
#   Rscript analysis/36-revman-reproduction.R [folder with the packages]
# Default folder: analysis/data/cochrane-updates/raw (development and
# validation reviews).

cli <- commandArgs(trailingOnly = TRUE)
DIR <- if (length(cli)) cli[1] else file.path("analysis", "data", "cochrane-updates", "raw")
source(file.path("analysis", "lib-analysis-rule.R"))
num <- function(v) suppressWarnings(as.numeric(v))
read_csv <- function(zf, pattern) {
  nm <- utils::unzip(zf, list = TRUE)$Name
  utils::read.csv(unz(zf, grep(pattern, nm, value = TRUE)[1]), check.names = FALSE,
                  stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
}
zips <- list.files(DIR, pattern = "\\.zip$", full.names = TRUE)
out <- list(); with_method <- 0L; users <- character(0); recording <- character(0)
for (zf in zips) {
  ov <- read_csv(zf, "overall-estimates-and-settings\\.csv$")
  if (!all(c("CI method", "Heterogeneity estimator") %in% names(ov))) next
  with_method <- with_method + 1L; recording <- c(recording, basename(zf))
  ov <- ov[ov[["Analysis model"]] == "Random effect" &
             (ov[["CI method"]] == "HKSJ" | ov[["Heterogeneity estimator"]] == "REML"), ]
  if (!nrow(ov)) next
  users <- c(users, basename(zf))
  dr <- read_csv(zf, "data-rows\\.csv$")
  for (i in seq_len(nrow(ov))) {
    a <- ov[i, ]
    s <- dr[dr[["Analysis group"]] == a[["Analysis group"]] & dr[["Analysis number"]] == a[["Analysis number"]], ]
    ratio <- grepl("Ratio", a[["Effect measure"]])
    tr <- function(v) if (ratio) log(num(v)) else num(v)
    y <- tr(s$Mean); lo <- tr(s[["CI start"]]); hi <- tr(s[["CI end"]])
    ok <- is.finite(y) & is.finite(lo) & is.finite(hi) & hi > lo
    y <- y[ok]; v <- ((hi - lo)[ok] / (2 * Z))^2; k <- length(y)
    if (k < 2L || !is.finite(tr(a$Mean))) next
    est <- a[["Heterogeneity estimator"]]
    tau <- if (est == "REML") reml_rows(y, v) else tau_dl(y, v)
    w <- 1 / (v + tau); mu <- sum(w * y) / sum(w); se <- sqrt(1 / sum(w))
    q <- sum(w * (y - mu)^2) / (k - 1); tc <- stats::qt(0.975, k - 1)
    pi_half <- (tr(a[["PI end"]]) - tr(a[["PI start"]])) / 2
    out[[length(out) + 1L]] <- data.frame(
      package = basename(zf), estimator = est, ci = a[["CI method"]], k = k,
      tau = tau, tau_revman = num(a[["Heterogeneity Tau²"]]), est_diff = mu - tr(a$Mean),
      half = (tr(a[["CI end"]]) - tr(a[["CI start"]])) / 2,
      wald = Z * se, hk = tc * sqrt(q) * se, hk_truncated = tc * sqrt(max(1, q)) * se, q = q,
      pi_half = pi_half, pi_wald = Z * sqrt(tau + se^2), pi_hk = tc * sqrt(tau + q * se^2),
      pi_t_k2 = if (k > 2L) stats::qt(0.975, k - 2) * sqrt(tau + se^2) else NA_real_)
  }
}
cat(sprintf("data packages: %d; recording the method of each analysis: %d; with REML or HKSJ in some analysis: %d\n",
            length(zips), with_method, length(users)))
if (!length(out)) { cat("no analysis with REML or HKSJ in this folder\n"); quit(save = "no") }
o <- do.call(rbind, out)
b <- new.env(); sys.source(file.path("analysis", "02-build-cases.R"), envir = b)
set_of <- function(package) factor(b$assign_set(substr(package, 1, 8)), levels = c("development", "validation", "final"))
by_set <- rbind(
  "data packages" = table(set_of(basename(zips))),
  "recording the method" = table(set_of(recording)),
  "with REML or HKSJ in some analysis" = table(set_of(users)),
  "analyses recomputed" = table(set_of(o$package)),
  "HKSJ analyses" = table(set_of(o$package[o$ci == "HKSJ"])),
  "HKSJ analyses with a variance factor below one" = table(set_of(o$package[o$ci == "HKSJ" & o$q < 1])))
agree <- function(mine, theirs) abs(mine - theirs) / pmax(abs(theirs), 1e-8) < 0.01
cat(sprintf("analyses recomputed: %d, from %d reviews\n", nrow(o), length(unique(o$package))))
for (g in split(o, paste(o$estimator, o$ci, sep = " + "))) {
  cat(sprintf("\n%s + %s: %d analyses, median %d studies\n", g$estimator[1], g$ci[1], nrow(g), stats::median(g$k)))
  cat(sprintf("  pooled estimate within 1%% of the interval half-width: %d; between-study variance within 0.0001: %d\n",
              sum(abs(g$est_diff) / pmax(g$half, 1e-8) < 0.01), sum(abs(g$tau - g$tau_revman) < 1e-4, na.rm = TRUE)))
  cat(sprintf("  interval half-width within 1%%: Wald-type %d, HKSJ %d, HKSJ truncated at one %d\n",
              sum(agree(g$wald, g$half)), sum(agree(g$hk, g$half)), sum(agree(g$hk_truncated, g$half))))
  if (g$ci[1] == "HKSJ") {
    z <- g[g$q < 1, ]
    cat(sprintf("  analyses with a variance factor below one, where truncation would widen the interval: %d; agree untruncated %d, truncated %d\n",
                nrow(z), sum(agree(z$hk, z$half)), sum(agree(z$hk_truncated, z$half))))
    cat(sprintf("  HKSJ used where the decision tree recommends the Wald-type interval: zero variance %d, two studies %d\n",
                sum(g$tau <= 0), sum(g$k == 2L)))
  }
  p <- g[is.finite(g$pi_half) & g$k > 2L, ]
  if (nrow(p)) cat(sprintf("  prediction intervals (3+ studies): %d; within 1%%: normal multiplier with Wald-type error %d, t(k-1) with HKSJ error %d, t(k-2) with Wald-type error %d\n",
                           nrow(p), sum(agree(p$pi_wald, p$pi_half)), sum(agree(p$pi_hk, p$pi_half)), sum(agree(p$pi_t_k2, p$pi_half))))
}
cat("\nwhat was read, by set of the review:\n"); print(by_set)
