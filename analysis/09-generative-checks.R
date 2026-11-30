# Development diagnostic: do the generative assumptions about the new studies
# hold? Checks (1) the precision predicted from sample sizes, (2) the dispersion
# of the new pooled estimate around its prediction, and (3) systematic shrinkage
# of new evidence towards the null. Development cases only.
#
# Run from the repository root:  Rscript analysis/09-generative-checks.R

b <- new.env(); sys.source("analysis/02-build-cases.R", envir = b)
x <- readRDS("analysis/data/cases-development.rds")
d <- b$load_studies(); d <- d[d$ma %in% x$case_id, ]; rows <- split(seq_len(nrow(d)), d$ma)
out <- t(vapply(seq_len(nrow(x)), function(i) {
  s <- d[rows[[x$case_id[i]]], ]; prev <- s$study.year <= x$cut_year[i]; new <- s$study.year > x$cut_year[i] & s$study.year <= x$cut_year[i] + 5
  k <- x$k_prev[i]; th <- x$tau2_prev[i]; s2 <- max(k * x$se_prev[i]^2 - th, 1e-10)
  v_pred <- s2 * (x$n_prev[i] / k) / s$n[new]; v_act <- s$sei[new]^2
  # per-participant variance of old studies (median n*v) vs new
  u_old <- median(s$n[prev] * s$sei[prev]^2); u_new <- median(s$n[new] * v_act)
  wn <- 1 / (v_act + th); yn <- sum(wn * s$yi[new]) / sum(wn)
  pv <- (s2 + th) / k + 1 / sum(wn)      # predictive variance of new pooled mean around y0, tau2 = estimate
  c(wratio = sum(1 / v_act) / sum(1 / v_pred), uratio = u_new / u_old, uratio_s2 = u_new / (s2 * x$n_prev[i] / k),
    zres = (yn - x$yi_prev[i]) / sqrt(pv), rel = yn / x$yi_prev[i], sgn = sign(x$yi_prev[i]) * (yn - x$yi_prev[i]) / sqrt(pv))
}, numeric(6)))
o <- as.data.frame(out); l <- x$sig_prev
q <- function(v) round(quantile(v, c(.1, .25, .5, .75, .9), na.rm = TRUE), 2)
cat("actual/predicted FE weight of new studies:\n"); print(q(o$wratio))
cat("per-participant variance new/old (median-based):\n"); print(q(o$uratio)); cat(" vs s2-based:\n"); print(q(o$uratio_s2))
cat("standardized residual of new pooled mean: sd all", sd(o$zres), " robust sd (IQR/1.349)", IQR(o$zres)/1.349, "\n")
for (g in c(TRUE, FALSE)) cat(if (g) "lose" else "gain", ": mean signed resid", mean(o$sgn[l == g]), " median", median(o$sgn[l == g]), " sd", sd(o$zres[l == g]), " robust", IQR(o$zres[l==g])/1.349, " median yn/y0", median(o$rel[l == g]), "\n")
zz <- abs(x$yi_prev / x$se_prev); cat("median yn/y0 by |z| bin:\n"); print(round(tapply(o$rel, cut(zz, c(0, .5, 1, 1.5, 1.96, 2.5, 3.5, 100)), median), 2))
cat("signed resid mean by |z| bin:\n"); print(round(tapply(o$sgn, cut(zz, c(0, .5, 1, 1.5, 1.96, 2.5, 3.5, 100)), mean), 2))
cat("robust sd of resid by I2 bin:\n"); print(round(tapply(o$zres, cut(x$i2_prev, c(-1, 0, .3, .6, 1)), function(v) IQR(v)/1.349), 2))
cat("robust sd by k_prev:\n"); print(round(tapply(o$zres, cut(x$k_prev, c(2, 3, 5, 10, 1e4)), function(v) IQR(v)/1.349), 2))
