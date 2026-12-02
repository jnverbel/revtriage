# Feasibility (third paper): does the simulation-free calculation of
# lib-analysis-rule.R agree with simulation of the same model?
#
# For a sample of development cases, the new studies are simulated one by one
# from the model behind the calculation (same posterior of the heterogeneity,
# same shrunken effect, same variance of the new studies, same discordant
# tail) and the updated meta-analysis is run exactly: DerSimonian-Laird or
# REML, then the Wald-type interval, the Hartung-Knapp-Sidik-Jonkman interval
# or Cochrane's decision tree. The calculation replaces sums over the new
# studies by ratios of expectations; this measures what that costs. No
# observed outcome is used.
#
# Run from the repository root:
#   Rscript analysis/32-analysis-rule-simulation.R [cases] [draws] [cores]

args <- commandArgs(trailingOnly = TRUE)
N_CASES <- if (length(args) >= 1L) as.integer(args[1]) else 240L
N_DRAWS <- if (length(args) >= 2L) as.integer(args[2]) else 4000L
CORES <- if (length(args) >= 3L) as.integer(args[3]) else 8L
source(file.path("analysis", "lib-analysis-rule.R"))
b <- new.env(); sys.source(file.path("analysis", "02-build-cases.R"), envir = b)
x <- readRDS(file.path("analysis", "data", "cases-development.rds"))
frozen <- readRDS(file.path("analysis", "data", "study-level-development.rds"))
if (is.null(frozen$contam)) frozen$contam <- readRDS(file.path("analysis", "data", "quadrature-development.rds"))$contam
d <- b$load_studies(); d <- d[d$ma %in% x$case_id, , drop = FALSE]; rows <- split(seq_len(nrow(d)), d$ma)
binary <- x$outcome_flag %in% c("DICH", "IPD")
# Half of the sample with one new study, half with several.
h <- b$hash_int(paste0("revtriage-rule-simulation:", x$case_id))
one <- which(x$k_new == 1); many <- which(x$k_new > 1)
sel <- sort(c(one[order(h[one])][seq_len(N_CASES %/% 2L)], many[order(h[many])][seq_len(N_CASES - N_CASES %/% 2L)]))

simulate <- function(yi, vi, ni, n_new, beta_ab, mix, contam, draws) {
  k <- length(yi); m <- length(n_new)
  w <- 1 / vi; W0 <- sum(w); yfe <- sum(w * yi) / W0
  q <- sum(w * (yi - yfe)^2); c0 <- W0 - sum(w^2) / W0
  tt <- (k - 1) / c0 * RHO / (1 - RHO)
  eq <- (k - 1) + c0 * tt
  vq <- 2 * (k - 1) + 4 * c0 * tt + 2 * (sum(w^2) - 2 * sum(w^3) / W0 + sum(w^2)^2 / W0^2) * tt^2
  w_rho <- stats::dgamma(max(q, 1e-6), shape = eq^2 / vq, rate = eq / vq) * stats::dbeta(RHO, beta_ab[1], beta_ab[2])
  lu <- log(ni * vi); u_sd <- stats::mad(lu) / sqrt(m); if (!is.finite(u_sd)) u_sd <- 0
  shr <- mix$s2 / (mix$s2 + 1)
  r <- sample(N_RHO, draws, replace = TRUE, prob = w_rho)
  a <- if (u_sd == 0) rep(2L, draws) else sample(3L, draws, replace = TRUE, prob = U_W)
  Ynew <- matrix(NA_real_, draws, m); Vnew <- matrix(NA_real_, draws, m)
  for (rr in unique(r)) {
    i <- which(r == rr); tau2 <- tt[rr]
    wre <- 1 / (vi + tau2); var0 <- 1 / sum(wre); y0 <- sum(wre * yi) * var0
    pw <- mix$p * stats::dnorm(y0 / sqrt(var0), 0, sqrt(mix$s2 + 1))
    j <- sample(length(pw), length(i), replace = TRUE, prob = pw)
    theta <- stats::rnorm(length(i), y0 * shr[j], sqrt(var0 * shr[j]))
    v <- exp(stats::median(lu) + u_sd * U_NODE[a[i]]) %o% (1 / n_new)
    y <- theta + matrix(stats::rnorm(length(i) * m), length(i), m) * sqrt(v + tau2)
    # Discordant new evidence: the pooled estimate of the new studies is
    # moved away from its expectation; their internal dispersion is kept.
    disc <- stats::runif(length(i)) < contam[1]
    yb <- rowSums(y / v) / rowSums(1 / v)
    y[disc, ] <- y[disc, , drop = FALSE] + (contam[2] - 1) * (yb[disc] - y0 * shr[j[disc]])
    Ynew[i, ] <- y; Vnew[i, ] <- v
  }
  Y <- cbind(matrix(yi, draws, k, byrow = TRUE), Ynew); V <- cbind(matrix(vi, draws, k, byrow = TRUE), Vnew)
  out <- NULL
  for (est in c("DL", "REML")) {
    tau <- if (est == "REML") reml_rows(Y, V) else {
      wf <- 1 / V; sw <- rowSums(wf); mu <- rowSums(wf * Y) / sw
      pmax(0, (rowSums(wf * (Y - mu)^2) - (ncol(Y) - 1)) / (sw - rowSums(wf^2) / sw))
    }
    s1 <- status_rows(Y, V, tau)[, RULES, drop = FALSE]
    s0 <- analyse(yi, vi, est)[RULES]
    p <- colMeans(s1 != matrix(s0, draws, 3, byrow = TRUE))
    out <- c(out, stats::setNames(p, paste(est, RULES, sep = ".")))
  }
  out
}

set.seed(20261130)
res <- parallel::mclapply(sel, function(i) {
  s <- d[rows[[x$case_id[i]]], , drop = FALSE]
  prev <- s$study.year <= x$cut_year[i]
  new <- s$study.year > x$cut_year[i] & s$study.year <= x$cut_year[i] + b$CFG$window_years
  yi <- s$yi[prev]; vi <- s$sei[prev]^2; ni <- s$n[prev]; n_new <- s$n[new][order(s$study.year[new])]
  hy <- frozen$hyper[[if (binary[i]) "binary" else "other"]]
  sim <- simulate(yi, vi, ni, n_new, hy$beta_ab, hy$mix, frozen$contam, N_DRAWS)
  calc <- c(p_rule(yi, vi, ni, n_new, hy$beta_ab, hy$mix, frozen$contam, "DL")[RULES],
            p_rule(yi, vi, ni, n_new, hy$beta_ab, hy$mix, frozen$contam, "REML")[RULES])
  c(sim, stats::setNames(calc, paste0("calc.", names(sim))))
}, mc.cores = CORES, mc.set.seed = TRUE)
bad <- vapply(res, function(v) !is.numeric(v) || length(v) != 12L, NA)
if (any(bad)) stop("failed for ", sum(bad), " cases: ", paste(utils::head(unlist(res[bad]), 2), collapse = " | "))
res <- do.call(rbind, res)
saveRDS(list(case_id = x$case_id[sel], res = res), file.path("analysis", "data", "analysis-rule-simulation.rds"))


several <- x$k_new[sel] > 1
# Inequality of the sizes of the new studies: largest over smallest.
ratio <- vapply(sel, function(i) {
  s <- d[rows[[x$case_id[i]]], , drop = FALSE]
  n <- s$n[s$study.year > x$cut_year[i] & s$study.year <= x$cut_year[i] + b$CFG$window_years]
  max(n) / min(n)
}, 0)
cat(sprintf("%d cases (%d with several new studies), %d draws each; Monte Carlo error of a simulated probability up to %.3f\n",
            length(sel), sum(several), N_DRAWS, 0.5 / sqrt(N_DRAWS)))
tab <- t(sapply(colnames(res)[1:6], function(nm) {
  s <- res[, nm]; cl <- res[, paste0("calc.", nm)]
  c(correlation = stats::cor(s, cl), mean_sim = mean(s), mean_calc = mean(cl),
    mean_abs_diff_one = mean(abs(s - cl)[!several]), mean_abs_diff_several = mean(abs(s - cl)[several]),
    max_abs_diff = max(abs(s - cl)), bias_several = mean((cl - s)[several]))
}))
print(round(tab, 4))

cat("\nREML with Cochrane's decision tree, cases with several new studies: calculation minus simulation\n")
grp <- cut(ratio[several], c(0, 2, 5, 15, Inf), labels = c("up to 2", "2 to 5", "5 to 15", "over 15"))
dd <- (res[, "calc.REML.cochrane"] - res[, "REML.cochrane"])[several]
print(round(t(sapply(split(dd, grp), function(z) c(cases = length(z), mean = mean(z), mean_abs = mean(abs(z)), largest = max(abs(z))))), 4))
two <- x$k_new[sel][several] == 2
cat("by number of new studies (two, three or more):\n")
print(round(t(sapply(split(dd, ifelse(two, "two", "three or more")), function(z) c(cases = length(z), mean = mean(z), mean_abs = mean(abs(z)), largest = max(abs(z))))), 4))
cat(sprintf("share of development cases with several new studies: %.3f; of those, with two: %.3f\n",
            mean(x$k_new > 1), mean(x$k_new[x$k_new > 1] == 2)))
