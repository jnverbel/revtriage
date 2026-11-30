# Development experiment (round 4, not adopted): two candidate repairs of the
# crossing probability.
#   analysis = "blend": the interval of the updated analysis uses the
#     heterogeneity the update would estimate, not the scenario's true value
#   mix: zero-mean normal-mixture prior on the signal-to-noise ratio of the
#     pooled effect ("dev3": fitted to development baselines; "vanzwet":
#     Table 1 of van Zwet, Schwab and Senn, Stat Med 2021, which describes
#     single trials, not pooled estimates)
# Neither improves on the integrated formula overall; see
# docs/2026-11-28-primera-medicion.md, round 4. Development cases only.
#
# Run from the repository root:  Rscript analysis/10-shrinkage-variants.R

fe <- new.env(); invisible(capture.output(suppressWarnings(sys.source("analysis/05-integrated-formula.R", envir = fe))))
x <- fe$cases; y <- x$changed; auc <- fe$auc; calib <- fe$calib
Z <- qnorm(.975); RHO <- (seq_len(200) - 0.5) / 200 * 0.999
sizes <- lapply(strsplit(x$n_new, ";", fixed = TRUE), as.numeric)
# EM for zero-mean normal mixture on z (sd_j >= 1)
fit_mix <- function(z, J = 3, iter = 500) {
  sd <- quantile(abs(z), seq(.3, .95, length.out = J)) * 1.5 + 1; p <- rep(1 / J, J)
  for (it in seq_len(iter)) {
    dens <- sapply(seq_len(J), function(j) p[j] * dnorm(z, 0, sd[j])); r <- dens / rowSums(dens)
    p <- colMeans(r); sd <- pmax(1.0001, sqrt(colSums(r * z^2) / colSums(r)))
  }
  list(p = p, s2 = sd^2 - 1, ll = sum(log(rowSums(sapply(seq_len(J), function(j) p[j] * dnorm(z, 0, sd[j]))))))
}
z0 <- x$yi_prev / x$se_prev; z0 <- z0[is.finite(z0)]
for (J in 2:4) { m <- fit_mix(z0, J); cat("J", J, "p", round(m$p, 3), "snr sd", round(sqrt(m$s2), 2), "ll", round(m$ll, 1), "\n") }
MIX <- list(flat = NULL, dev3 = fit_mix(z0, 3)[c("p", "s2")],
            vanzwet = list(p = c(.32, .31, .30, .07), s2 = c(1.17, 1.74, 2.38, 5.73)^2 - 1))
p3 <- function(i, mix, analysis = "true") {
  k <- x$k_prev[i]; y0 <- x$yi_prev[i]; se0 <- x$se_prev[i]; th <- x$tau2_prev[i]; q <- x$q_prev[i]
  n_new <- sizes[[i]]; m <- length(n_new); sig0 <- x$sig_prev[i]
  s2 <- max(k * se0^2 - th, 1e-10); v_new <- s2 * (x$n_prev[i] / k) / n_new
  tt <- s2 * RHO / (1 - RHO)
  w <- dchisq(q * (1 - RHO), df = k - 1L) * (1 - RHO); w <- w / sum(w)
  ta <- if (analysis == "true") tt else { raw <- s2 * (q / (k - 1) - 1); pmax(0, ((k - 1) * raw + m * tt) / (k - 1 + m)) }
  var0 <- (s2 + tt) / k; w0a <- k / (s2 + ta); wja <- 1 / outer(ta, v_new, "+")
  wn <- rowSums(wja); W <- w0a + wn; noise <- rowSums(wja^2 * outer(tt, v_new, "+")); bound <- Z / sqrt(W)
  comp <- function(shr) {   # shr = s_j^2/(s_j^2+1); flat = 1
    mu <- (w0a * y0 + wn * y0 * shr) / W; sdu <- sqrt(wn^2 * var0 * shr + noise) / W
    pnorm(bound, mu, sdu, lower.tail = FALSE) + pnorm(-bound, mu, sdu)
  }
  if (is.null(mix)) ps <- comp(1) else {
    zt <- y0 / sqrt(var0)
    pw <- sapply(seq_along(mix$p), function(j) mix$p[j] * dnorm(zt, 0, sqrt(mix$s2[j] + 1))); pw <- pw / rowSums(pw)
    ps <- rowSums(pw * sapply(seq_along(mix$p), function(j) comp(mix$s2[j] / (mix$s2[j] + 1))))
  }
  sum(w * if (sig0) 1 - ps else ps)
}
run <- function(...) vapply(seq_len(nrow(x)), p3, numeric(1), ...)
V <- list()
for (nm in names(MIX)) for (an in c("true", "blend")) V[[paste(nm, an, sep = "_")]] <- run(mix = MIX[[nm]], analysis = an)
gain <- !x$sig_prev
res <- t(sapply(V, function(p) c(auc = auc(p, y), auc_gain = auc(p[gain], y[gain]), auc_lose = auc(p[!gain], y[!gain]),
  brier = mean((p - y)^2), slope = calib(p, y)[2], sl_gain = calib(p[gain], y[gain])[2], sl_lose = calib(p[!gain], y[!gain])[2],
  pred_gain = mean(p[gain]), pred_lose = mean(p[!gain]))))
print(round(res, 3)); cat("obs gain", mean(y[gain]), "lose", mean(y[!gain]), "\n")
