# Comparative ratio measures stored on the log scale on the analysis scale, and
# comparative difference measures stored on the identity scale. Single-group
# summaries (proportions, raw means, correlations) have no comparative null or
# treatment threshold and are refused explicitly.

RATIO_MEASURES <- c("RR", "OR", "HR", "IRR", "ROM")
DIFF_MEASURES  <- c("MD", "SMD", "RD")
SUPPORTED_MEASURES <- c(RATIO_MEASURES, DIFF_MEASURES)
# Measures whose default priors in p_status_change() are those of binary outcomes.
BINARY_MEASURES <- c("RR", "OR", "RD")
CERTAINTY_TIERS <- c("high", "moderate", "low", "very_low", "ungraded")

is_ratio_measure <- function(measure) {
  measure %in% RATIO_MEASURES
}

check_scalar_number <- function(x, name, lower = -Inf, upper = Inf,
                                strict_lower = FALSE, strict_upper = FALSE) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x)) {
    stop(sprintf("`%s` must be a single finite number.", name), call. = FALSE)
  }
  if (strict_lower && x <= lower) {
    stop(sprintf("`%s` must be strictly greater than %s.", name, format(lower)),
         call. = FALSE)
  }
  if (!strict_lower && x < lower) {
    stop(sprintf("`%s` must be at least %s.", name, format(lower)),
         call. = FALSE)
  }
  if (strict_upper && x >= upper) {
    stop(sprintf("`%s` must be strictly less than %s.", name, format(upper)),
         call. = FALSE)
  }
  if (!strict_upper && x > upper) {
    stop(sprintf("`%s` must be at most %s.", name, format(upper)),
         call. = FALSE)
  }
  as.double(x)
}

check_whole_number <- function(x, name, min_val = 1L) {
  val <- check_scalar_number(x, name, lower = min_val)
  if (abs(val - round(val)) > 1e-8) {
    stop(sprintf("`%s` must be a whole number.", name), call. = FALSE)
  }
  as.integer(round(val))
}

check_seed <- function(seed) {
  if (is.null(seed)) return(NULL)
  if (!is.numeric(seed) || length(seed) != 1L || is.na(seed) ||
      !is.finite(seed) || abs(seed - round(seed)) > 0 ||
      seed < -.Machine$integer.max || seed > .Machine$integer.max) {
    stop("`seed` must be NULL or a single whole number in [-.Machine$integer.max, .Machine$integer.max].",
         call. = FALSE)
  }
  as.integer(round(seed))
}

with_preserved_seed <- function(seed, expr) {
  seed <- check_seed(seed)
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had_seed) {
    old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  }
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }, add = TRUE)
  if (!is.null(seed)) set.seed(seed)
  force(expr)
}
