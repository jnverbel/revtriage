# Third paper: what the analysis Cochrane now recommends does to the
# meta-analyses as they stood in 2019. Every meta-analysis of the study-level
# data (all its studies, none listed twice) is analysed three ways:
#
#   classic    DerSimonian-Laird, Wald-type interval (RevMan 5)
#   tree       REML; HKSJ when the estimated between-study variance is above
#              zero and there are more than two studies, Wald-type otherwise
#   always     REML with HKSJ in every meta-analysis, for comparison (the
#              reviews that adopted HKSJ followed the tree instead;
#              36-revman-reproduction.R)
#
# and the status of the interval relative to the null is compared. Nothing is
# predicted and no update is involved.
#
# Run from the repository root:
#   Rscript analysis/37-rule-effect-on-published.R [set] [cores] [--open-sealed]
# set: development (default), validation or final. The validation and final
# sets are described once, after protocol 03 is registered, and only with
# --open-sealed.

cli <- commandArgs(trailingOnly = TRUE)
OPEN <- "--open-sealed" %in% cli
cli <- setdiff(cli, "--open-sealed")
SET <- if (length(cli)) cli[1] else "development"
CORES <- if (length(cli) >= 2L) as.integer(cli[2]) else 2L
if (!SET %in% c("development", "validation", "final")) stop("set must be development, validation or final", call. = FALSE)
if (SET != "development" && !OPEN) {
  stop("the validation and final sets are opened once, after protocol 03 is registered: add --open-sealed", call. = FALSE)
}
source(file.path("analysis", "lib-analysis-rule.R"))
b <- new.env(); sys.source(file.path("analysis", "02-build-cases.R"), envir = b)
COMMIT <- run_commit(OPEN)
d <- b$load_studies()
d <- d[b$assign_set(d$id) == SET, ]
g <- split(seq_len(nrow(d)), d$ma)
g <- g[lengths(g) >= 2L]
res <- parallel::mclapply(g, function(ix) {
  s <- d[ix, ]
  if (anyDuplicated(s$study.name)) return(NULL)
  dl <- analyse(s$yi, s$sei^2, "DL"); re <- analyse(s$yi, s$sei^2, "REML")
  c(k = nrow(s), classic = dl[["wald"]], tree = re[["cochrane"]], always = re[["hk"]],
    reml_wald = re[["wald"]], positive = re[["tau"]] > 0, binary = s$outcome.flag[1] %in% c("DICH", "IPD"))
}, mc.cores = CORES)
res <- as.data.frame(do.call(rbind, res))
cat(sprintf("%s reviews: %d meta-analyses with 2+ studies and no repeated study, from %d reviews\n",
            SET, nrow(res), length(unique(sub("[|].*", "", rownames(res))))))
pct <- function(v) 100 * mean(v)
row <- function(z) {
  s <- z$classic == 1
  c(n = nrow(z), significant_classic = pct(s), significant_tree = pct(z$tree), lose_tree = pct(z$tree[s] == 0),
    gain_tree = pct(z$tree[!s] == 1), lose_always = pct(z$always[s] == 0), lose_reml_wald = pct(z$reml_wald[s] == 0),
    variance_above_zero = pct(z$positive))
}
kb <- cut(res$k, c(1, 2, 3, 4, 5, 9, 19, Inf), labels = c("2", "3", "4", "5", "6-9", "10-19", "20+"))
cat("\nby number of studies (percentages; lose and gain are among the classic significant and non-significant)\n")
print(round(t(sapply(split(res, kb), row)), 1))
cat("\nall, and with three or more studies\n")
print(round(rbind(all = row(res), three_or_more = row(res[res$k >= 3, ])), 1))
cat("\nthree or more studies, by type of outcome\n")
print(round(t(sapply(split(res[res$k >= 3, ], ifelse(res$binary[res$k >= 3] == 1, "binary", "other")), row)), 1))
k3 <- res[res$k >= 3, ]; s <- k3$classic == 1
ci <- stats::binom.test(sum(k3$tree[s] == 0), sum(s))$conf.int
cat(sprintf("\nthree or more studies: %d of %d classic significant results are not significant under the decision tree (%.1f%%; %.1f to %.1f, ignoring clustering by review)\n",
            sum(k3$tree[s] == 0), sum(s), pct(k3$tree[s] == 0), 100 * ci[1], 100 * ci[2]))
attr(res, "commit") <- COMMIT
saveRDS(res, file.path("analysis", "data", sprintf("rule-effect-%s.rds", SET)))
