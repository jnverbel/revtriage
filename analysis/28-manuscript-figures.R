# Figures and descriptive tables of the manuscript, from the saved results of
# 14, 17, 24, 25 and 26. Nothing is scored here.
#
# Run from the repository root:  Rscript analysis/28-manuscript-figures.R

OUT <- file.path("manuscript", "figures")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
D <- file.path("analysis", "data")
COL <- c(index = "#257de0", simple = "#f47230", summary = "#00b894", closeness = "#f2a600",
         takwoingi = "#6a4ce2")
LTY <- c(index = 1, simple = 2, summary = 4, closeness = 3, takwoingi = 5)
LAB <- c(index = "Study-level method", simple = "Simple logistic model",
         summary = "Summary-level formula", closeness = "Closeness to threshold",
         takwoingi = "Takwoingi equation")
INK <- "#1f1f1f"; MUTED <- "#6b6b6b"; GRID <- "#e6e6e6"

figure <- function(name, width, height, draw) {
  for (dev in c("png", "pdf")) {
    f <- file.path(OUT, paste0(name, ".", dev))
    if (dev == "png") grDevices::png(f, width = width, height = height, units = "in", res = 300)
    else grDevices::pdf(f, width = width, height = height)
    graphics::par(family = "sans", col.axis = MUTED, col.lab = INK, col.main = INK, fg = MUTED,
                  las = 1, mgp = c(2.9, 0.6, 0), tcl = -0.25, cex.main = 0.95, font.main = 1)
    draw()
    grDevices::dev.off()
  }
}
frame <- function(xlim, ylim, xlab, ylab, main = "", pct = TRUE) {
  graphics::plot.new(); graphics::plot.window(xlim, ylim, xaxs = "i", yaxs = "i")
  at_x <- pretty(xlim); at_y <- pretty(ylim)
  graphics::abline(h = at_y, v = at_x, col = GRID, lwd = 0.8)
  f <- function(a) if (pct) paste0(round(100 * a), "%") else format(a)
  graphics::axis(1, at_x, f(at_x), col = NA, col.ticks = MUTED)
  graphics::axis(2, at_y, f(at_y), col = NA, col.ticks = MUTED)
  graphics::title(main = main, adj = 0); graphics::title(xlab = xlab, line = 2.2); graphics::title(ylab = ylab)
}
auc <- function(s, y) { r <- rank(s); n1 <- sum(y); n0 <- sum(!y); (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
roc <- function(s, y) {
  o <- order(-s); ys <- y[o]; last <- !duplicated(s[o], fromLast = TRUE)
  list(x = c(0, cumsum(!ys)[last] / sum(!ys)), y = c(0, cumsum(ys)[last] / sum(ys)))
}
groups <- function(p, y, g) {
  dd <- cut(rank(p, ties.method = "first"), g)
  n <- as.numeric(table(dd)); obs <- tapply(y, dd, mean)
  ci <- t(mapply(function(k, m) stats::binom.test(k, m)$conf.int, tapply(y, dd, sum), n))
  data.frame(pred = tapply(p, dd, mean), obs = obs, lo = ci[, 1], hi = ci[, 2])
}
calibration <- function(p, y, main, g = 10, lim = NULL, note = NULL) {
  q <- groups(p, y, g)
  if (is.null(lim)) lim <- c(0, max(0.1, ceiling(10 * max(q$hi, q$pred)) / 10))
  frame(lim, lim, "Predicted probability", "Observed frequency", main)
  graphics::abline(0, 1, col = MUTED, lty = 2)
  graphics::segments(q$pred, q$lo, q$pred, q$hi, col = COL[["index"]], lwd = 1.2)
  graphics::points(q$pred, q$obs, pch = 21, bg = COL[["index"]], col = "white", cex = 1.3, lwd = 1.2)
  if (!is.null(note)) graphics::text(lim[2] - 0.03 * diff(lim), lim[1] + 0.09 * diff(lim), note,
                                     adj = 1, col = INK, cex = 0.85)
}

e <- readRDS(file.path(D, "evaluation-final.rds"))
x <- e$scores; y <- x$changed
scores <- list(index = x$p, simple = x$p_simple, summary = x$p_integrated,
               closeness = x$closeness, takwoingi = x$takwoingi)

# Figure 1. Calibration on the final set, by direction.
figure("fig1-calibration-final", 7.2, 3.8, function() {
  graphics::par(mfrow = c(1, 2), mar = c(3.8, 4.6, 2.2, 0.8))
  for (g in c(FALSE, TRUE)) {
    k <- x$sig_prev == g
    calibration(x$p[k], y[k], if (g) "B  Significant at baseline" else "A  Not significant at baseline",
                note = sprintf("%s cases\npredicted %.1f%%, observed %.1f%%", format(sum(k), big.mark = ","),
                               100 * mean(x$p[k]), 100 * mean(y[k])))
  }
})

# Figure 2. Discrimination on the final set.
figure("fig2-roc-final", 4.8, 4.6, function() {
  graphics::par(mar = c(3.8, 4.6, 1, 1.2))
  frame(c(0, 1), c(0, 1), "1 - specificity", "Sensitivity")
  graphics::abline(0, 1, col = MUTED, lty = 2)
  for (m in rev(names(scores))) {
    r <- roc(scores[[m]], y); graphics::lines(r$x, r$y, col = COL[[m]], lty = LTY[[m]], lwd = 2)
  }
  graphics::legend("bottomright", bty = "n", cex = 0.8, text.col = INK, lwd = 2, seg.len = 3,
                   col = COL[names(scores)], lty = LTY[names(scores)],
                   legend = sprintf("%s (AUC %.3f)", LAB[names(scores)], vapply(scores, auc, 0, y = y)))
})

# Figure 3. Usefulness: status changes captured against share updated.
figure("fig3-usefulness-final", 4.8, 4.6, function() {
  graphics::par(mar = c(3.8, 4.6, 1, 1.2))
  frame(c(0, 1), c(0, 1), "Share of meta-analyses updated", "Share of status changes captured")
  n <- length(y); share <- seq_len(n) / n
  graphics::lines(c(0, 1), c(0, 1), col = MUTED, lty = 2)
  graphics::lines(c(0, mean(y), 1), c(0, 1, 1), col = MUTED, lty = 3)
  set.seed(20261130)
  for (m in rev(setdiff(names(scores), "summary"))) {
    o <- order(-scores[[m]], stats::runif(n))
    graphics::lines(c(0, share), c(0, cumsum(y[o]) / sum(y)), col = COL[[m]], lty = LTY[[m]], lwd = 2)
  }
  graphics::text(0.15, 0.955, "Best possible", col = MUTED, cex = 0.75, adj = 0)
  graphics::text(0.62, 0.55, "At random", col = MUTED, cex = 0.75, adj = 0)
  keep <- setdiff(names(scores), "summary")
  graphics::legend("bottomright", bty = "n", cex = 0.8, text.col = INK, lwd = 2, seg.len = 3,
                   col = COL[keep], lty = LTY[keep], legend = LAB[keep])
})

# Figure 4. Shelf life on the final set: calibration at 2, 5 and 10 years.
figure("fig4-shelf-life-final", 9, 3.4, function() {
  graphics::par(mfrow = c(1, 3), mar = c(3.8, 4.6, 2.2, 0.8))
  for (h in c(2L, 5L, 10L)) {
    s <- readRDS(file.path(D, sprintf("shelf-evaluation-final-%dy.rds", h)))$scores
    calibration(s$p_shelf, s$changed, sprintf("%s  Within %d years", LETTERS[match(h, c(2, 5, 10))], h), lim = c(0, 0.5),
                note = sprintf("AUC %.3f\nwith a search %.3f", auc(s$p_shelf, s$changed), auc(s$p_search, s$changed)))
  }
})

# Figure 5. Out-of-time evaluation: planned on final-set reviews, unplanned on
# development and validation reviews.
oot <- list(final = readRDS(file.path(D, "cochrane-updates", "out-of-time-scores-final.rds")),
            earlier = readRDS(file.path(D, "cochrane-updates", "out-of-time-scores.rds")))
figure("fig5-out-of-time", 7.2, 7.2, function() {
  graphics::par(mfrow = c(2, 2), mar = c(3.8, 4.6, 2.2, 1.6))
  titles <- list(final = c("A  Final-set reviews (planned): calibration", "B  Final-set reviews: discrimination"),
                 earlier = c("C  Other reviews (unplanned): calibration", "D  Other reviews: discrimination"))
  for (part in names(oot)) {
    o <- oot[[part]]; yo <- o$observed$modelled[, "status"]; xo <- o$cases
    calibration(xo$p, yo, titles[[part]][1], g = 5, lim = c(0, 0.7),
                note = sprintf("%d cases, %d reviews\npredicted %.1f%%, observed %.1f%%", nrow(xo),
                               length(unique(xo$review_id)), 100 * mean(xo$p), 100 * mean(yo)))
    frame(c(0, 1), c(0, 1), "1 - specificity", "Sensitivity", titles[[part]][2])
    graphics::abline(0, 1, col = MUTED, lty = 2)
    so <- list(index = xo$p, simple = xo$p_simple, closeness = xo$closeness, takwoingi = xo$takwoingi)
    for (m in rev(names(so))) { r <- roc(so[[m]], yo); graphics::lines(r$x, r$y, col = COL[[m]], lty = LTY[[m]], lwd = 2) }
    graphics::legend("bottomright", bty = "n", cex = 0.7, text.col = INK, lwd = 2, seg.len = 3,
                     col = COL[names(so)], lty = LTY[names(so)],
                     legend = sprintf("%s (%.3f)", LAB[names(so)], vapply(so, auc, 0, y = yo)))
  }
})

# Pooled out-of-time estimate (protocol, section 8d): all reviews together.
pool <- do.call(rbind, lapply(oot, function(o) data.frame(
  review_id = o$cases$review_id, p = o$cases$p, p_simple = o$cases$p_simple, takwoingi = o$cases$takwoingi,
  y = o$observed$modelled[, "status"], y_pub = o$observed$published[, "status"])))
pooled <- function(d) c(auc = auc(d$p, d$y), auc_simple = auc(d$p_simple, d$y), diff = auc(d$p, d$y) - auc(d$p_simple, d$y),
                        auc_takwoingi = auc(d$takwoingi, d$y), observed = mean(d$y), predicted = mean(d$p),
                        gap = mean(d$p) - mean(d$y), auc_published = auc(d$p, d$y_pub),
                        diff_published = auc(d$p, d$y_pub) - auc(d$p_simple, d$y_pub), gap_published = mean(d$p) - mean(d$y_pub))
set.seed(20261130)
gr <- split(seq_len(nrow(pool)), pool$review_id)
bt <- replicate(2000, pooled(pool[unlist(gr[sample.int(length(gr), replace = TRUE)]), ]))
cat(sprintf("\npooled out-of-time: %d cases, %d reviews\n", nrow(pool), length(gr)))
print(round(cbind(estimate = pooled(pool), t(apply(bt, 1, stats::quantile, c(0.025, 0.975)))), 3))

# Figure 6. Simulation study: mean predicted minus observed, by scenario type.
sim <- readRDS(file.path(D, "simulation-study.rds"))
kinds <- unique(sim$kind)
KIND <- c(base = "Model holds", heavy = "Heavy tails", drift = "Effect drifts", reversal = "Effect reverses",
          strong = "Strong effect", null = "Null effect", noisy_var = "Noisy variances",
          bigger = "Larger new studies", pub_bias = "Selected baselines", rare_events = "Rare events")
stopifnot(all(kinds %in% names(KIND)))
figure("fig6-simulation", 7.2, 4, function() {
  graphics::par(mar = c(7.2, 4.6, 1, 0.8), mgp = c(2.6, 0.6, 0))
  graphics::plot.new(); graphics::plot.window(c(0.5, length(kinds) + 0.5), range(c(sim$gap_new, sim$gap_fixed, -0.03, 0.03)))
  at <- pretty(range(c(sim$gap_new, sim$gap_fixed)))
  graphics::abline(h = at, col = GRID, lwd = 0.8); graphics::abline(h = 0, col = MUTED)
  graphics::abline(h = c(-0.03, 0.03), col = MUTED, lty = 2)
  graphics::axis(2, at, ifelse(at == 0, "0", sprintf("%+d", round(100 * at))), col = NA, col.ticks = MUTED)
  graphics::axis(1, seq_along(kinds), KIND[kinds], las = 2, col = NA, col.ticks = MUTED, cex.axis = 0.85)
  graphics::title(ylab = "Predicted minus observed (points)")
  set.seed(1)
  for (i in seq_along(kinds)) {
    s <- sim[sim$kind == kinds[i], ]
    graphics::points(i - 0.17 + stats::runif(nrow(s), -0.08, 0.08), s$gap_fixed, pch = 24, cex = 0.7,
                     col = COL[["simple"]], bg = "white", lwd = 1)
    graphics::points(i + 0.17 + stats::runif(nrow(s), -0.08, 0.08), s$gap_new, pch = 21, cex = 0.8,
                     bg = COL[["index"]], col = "white", lwd = 0.6)
  }
  graphics::legend("topright", bty = "n", cex = 0.8, text.col = INK, pch = c(21, 24),
                   pt.bg = c(COL[["index"]], "white"), col = c(COL[["index"]], COL[["simple"]]),
                   legend = c("Study-level method", "Formula with fixed heterogeneity"))
})

# Descriptive table of the three sets.
describe <- function(set) {
  c <- readRDS(file.path(D, sprintf("cases-%s.rds", set)))
  q <- function(v) sprintf("%g (%g to %g)", stats::median(v), stats::quantile(v, 0.25), stats::quantile(v, 0.75))
  c(Reviews = length(unique(c$review_id)), `Meta-analyses (cases)` = nrow(c),
    `Binary outcome, %` = round(100 * mean(c$outcome_flag %in% c("DICH", "IPD")), 1),
    `Existing studies, median (IQR)` = q(c$k_prev),
    `Existing participants, median (IQR)` = q(c$n_prev),
    `New studies, median (IQR)` = q(c$k_new),
    `Growth in participants, median %` = round(100 * stats::median(c$n_new_total / c$n_prev)),
    `I-squared of 0, %` = round(100 * mean(c$tau2_prev == 0), 1),
    `Significant at baseline, %` = round(100 * mean(c$sig_prev), 1),
    `Status changes, %` = round(100 * mean(c$changed), 1),
    `  gained significance, % of non-significant` = round(100 * mean(c$changed[!c$sig_prev]), 1),
    `  lost significance, % of significant` = round(100 * mean(c$changed[c$sig_prev]), 1))
}
tab <- sapply(c(Development = "development", Validation = "validation", Final = "final"), describe)
utils::write.csv(tab, file.path("manuscript", "table1-sets.csv"))
print(noquote(tab))
cat("\nsimulation, by scenario type: mean and worst gap of the method, share within 3 points, mean AUC of both\n")
print(round(t(sapply(split(sim, sim$kind), function(s) c(n = nrow(s), mean_gap = mean(s$gap_new),
  worst = s$gap_new[which.max(abs(s$gap_new))], within3 = mean(abs(s$gap_new) <= 0.03), auc = mean(s$auc_new),
  auc_fixed = mean(s$auc_fixed), mean_gap_fixed = mean(s$gap_fixed)))), 3))

# Tables behind the calibration figures (Supplement S6), as Markdown.
tab <- function(title, p, y, g) {
  dd <- cut(rank(p, ties.method = "first"), g); q <- groups(p, y, g)
  c(sprintf("**%s**", title), "", "| Group | Cases | Mean predicted | Observed (95% CI) |", "|---|---|---|---|",
    sprintf("| %d | %d | %.1f%% | %.1f%% (%.1f to %.1f) |", seq_len(g), as.integer(table(dd)),
            100 * q$pred, 100 * q$obs, 100 * q$lo, 100 * q$hi), "")
}
out <- c(tab("Figure 1A. Final set, not significant at baseline (tenths).", x$p[!x$sig_prev], y[!x$sig_prev], 10),
         tab("Figure 1B. Final set, significant at baseline (tenths).", x$p[x$sig_prev], y[x$sig_prev], 10))
for (h in c(2, 5, 10)) {
  s <- readRDS(file.path(D, sprintf("shelf-evaluation-final-%dy.rds", h)))$scores
  out <- c(out, tab(sprintf("Figure 4. Shelf life within %d years, final set (tenths).", h), s$p_shelf, s$changed, 10))
}
out <- c(out, tab("Figure 5A. Registered out-of-time evaluation, final-set reviews (fifths).",
                  oot$final$cases$p, oot$final$observed$modelled[, "status"], 5),
         tab("Figure 5C. Unplanned out-of-time check, development and validation reviews (fifths).",
             oot$earlier$cases$p, oot$earlier$observed$modelled[, "status"], 5))
writeLines(out, file.path("manuscript", "calibration-tables.md"))
