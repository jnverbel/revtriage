# Download the study-level Cochrane data set used for development and
# evaluation, and verify it against a pinned SHA-256.
#
# Source: Schwab S (2020). Re-estimating 400,000 treatment effects from
# intervention studies in the Cochrane Database of Systematic Reviews.
# OSF, https://osf.io/xjv9g/ (CC-BY 4.0).
#
# Run from the repository root:  Rscript analysis/01-download.R

url <- "https://osf.io/download/cne28/"
dest <- file.path("analysis", "data", "CDSR.RData")
pinned_sha256 <- "e71210eb70a9601d7d3a56fef2b08cb63bf3a346a132c4a2c934de0a45541ba5"

dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
if (!file.exists(dest)) {
  old <- options(timeout = 600)
  on.exit(options(old), add = TRUE)
  utils::download.file(url, dest, mode = "wb", quiet = TRUE)
}
sha <- unname(tools::sha256sum(dest))
cat("sha256:", sha, "\n")
if (!identical(sha, pinned_sha256)) {
  stop("CDSR.RData does not match the pinned SHA-256; the source changed or ",
       "the download is corrupt.", call. = FALSE)
}
cat("OK:", dest, "\n")
