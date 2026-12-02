# Third paper: figures and descriptive tables of the manuscript, from the
# saved results of 35, 37, 38, 39 and 41. Nothing is scored here and no sealed set
# is opened: the script reads only what those runs stored.
#
# Run from the repository root:  Rscript analysis/44-manuscript-figures-rule.R

OUT <- file.path("manuscript-03", "figures")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
D <- file.path("analysis", "data")
COL <- c(calculation = "#257de0", logistic = "#f47230", forest = "#00b894", published = "#6a4ce2",
         closeness = "#f2a600")
LTY <- c(calculation = 1, logistic = 2, forest = 4, published = 5, closeness = 3)
LAB <- c(calculation = "Extended calculation", logistic = "Logistic model", forest = "Random forest",
         published = "Published method", closeness = "Closeness to threshold")
SETS <- c(Development = "development", Validation = "validation", Final = "final")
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
frame <- function(xlim, ylim, xlab, ylab, main = "", pct = TRUE, x_axis = TRUE) {
  graphics::plot.new(); graphics::plot.window(xlim, ylim, xaxs = "i", yaxs = "i")
  at_x <- pretty(xlim); at_y <- pretty(ylim)
  graphics::abline(h = at_y, col = GRID, lwd = 0.8)
  f <- function(a) if (pct) paste0(round(100 * a), "%") else format(a)
  if (x_axis) {
    graphics::abline(v = at_x, col = GRID, lwd = 0.8)
    graphics::axis(1, at_x, f(at_x), col = NA, col.ticks = MUTED)
  }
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
  data.frame(n = n, pred = tapply(p, dd, mean), obs = obs, lo = ci[, 1], hi = ci[, 2])
}
calibration <- function(p, y, main, g = 10, lim = NULL, note = NULL) {
  q <- groups(p, y, g)
  if (is.null(lim)) lim <- c(0, max(0.1, ceiling(10 * max(q$hi, q$pred)) / 10))
  frame(lim, lim, "Predicted probability", "Observed frequency", main)
  graphics::abline(0, 1, col = MUTED, lty = 2)
  graphics::segments(q$pred, q$lo, q$pred, q$hi, col = COL[["calculation"]], lwd = 1.2)
  graphics::points(q$pred, q$obs, pch = 21, bg = COL[["calculation"]], col = "white", cex = 1.3, lwd = 1.2)
  if (!is.null(note)) graphics::text(lim[1] + 0.04 * diff(lim), lim[2] - 0.04 * diff(lim), note,
                                     adj = c(0, 1), col = INK, cex = 0.85)
}

# ---- Figure 1. What the decision tree does to published results -------------
BANDS <- c("2", "3", "4", "5", "6-9", "10-19", "20+")
band <- function(k) cut(k, c(1, 2, 3, 4, 5, 9, 19, Inf), labels = BANDS)
effect <- lapply(SETS, function(s) as.data.frame(readRDS(file.path(D, sprintf("rule-effect-%s.rds", s)))[
  c("k", "classic", "tree", "always", "reml_wald", "positive", "binary")]))
lost <- function(e, what) tapply(e[[what]][e$classic == 1] == 0, band(e$k[e$classic == 1]), mean)
figure("fig1-rule-effect", 6.4, 4.2, function() {
  graphics::par(mar = c(3.8, 4.6, 1, 1))
  frame(c(0.5, length(BANDS) + 0.5), c(0, 0.8), "Studies in the meta-analysis",
        "Significant results no longer significant", x_axis = FALSE)
  graphics::axis(1, seq_along(BANDS), BANDS, col = NA, col.ticks = MUTED)
  shift <- c(-0.12, 0, 0.12); pch <- c(21, 22, 24)
  all_sets <- do.call(rbind, effect)
  graphics::lines(seq_along(BANDS), lost(all_sets, "always"), col = MUTED, lty = 2, lwd = 1.5)
  for (i in seq_along(effect)) {
    v <- lost(effect[[i]], "tree")
    graphics::lines(seq_along(BANDS) + shift[i], v, col = COL[["calculation"]], lwd = 1)
    graphics::points(seq_along(BANDS) + shift[i], v, pch = pch[i], bg = COL[["calculation"]], col = "white", cex = 1.3)
  }
  graphics::legend("topright", bty = "n", cex = 0.8, text.col = INK,
                   legend = c(sprintf("Decision tree, %s reviews", tolower(names(SETS))), "REML with HKSJ in every meta-analysis, all reviews"),
                   pch = c(pch, NA), pt.bg = COL[["calculation"]], col = c(rep("white", 3), MUTED),
                   lty = c(NA, NA, NA, 2), lwd = c(NA, NA, NA, 1.5), pt.cex = 1.3)
})
cat("Figure 1: share of classic significant results not significant under the tree, by number of studies\n")
print(round(100 * sapply(effect, lost, what = "tree"), 1))
cat("the same with REML and HKSJ in every meta-analysis, all reviews together\n")
print(round(100 * lost(do.call(rbind, effect), "always"), 1))
cat("three or more studies, by set: meta-analyses, classic significant, of which not significant under the tree\n")
print(sapply(effect, function(e) { k <- e$k >= 3 & e$classic == 1
  c(meta_analyses = sum(e$k >= 3), significant = sum(k), lost = sum(e$tree[k] == 0),
    pct = round(100 * mean(e$tree[k] == 0), 1), gained_pct = round(100 * mean(e$tree[e$k >= 3 & e$classic == 0] == 1), 1)) }))

# ---- Final set ---------------------------------------------------------------
e <- readRDS(file.path(D, "rule-evaluation-final.rds"))
stopifnot(length(e$excluded) == 0L)
r <- e$results$REML.cochrane
y <- e$obs[, "REML.chg_cochrane"] == 1; sig <- e$obs[, "REML.sig_cochrane"] == 1
scores <- as.list(r$predictions[names(COL)])
stopifnot(abs(auc(scores$calculation, y) - r$point[["auc"]]) < 1e-12)

# Figure 2. Calibration on the final set, by direction.
figure("fig2-calibration-final", 7.2, 3.8, function() {
  graphics::par(mfrow = c(1, 2), mar = c(3.8, 4.6, 2.2, 0.8))
  for (g in c(FALSE, TRUE)) {
    k <- sig == g
    calibration(scores$calculation[k], y[k], if (g) "B  Significant at baseline" else "A  Not significant at baseline",
                note = sprintf("%s cases\npredicted %.1f%%\nobserved %.1f%%", format(sum(k), big.mark = ","),
                               100 * mean(scores$calculation[k]), 100 * mean(y[k])))
  }
})

# Figure 3. Discrimination on the final set.
figure("fig3-roc-final", 4.8, 4.6, function() {
  graphics::par(mar = c(3.8, 4.6, 1, 1.2))
  frame(c(0, 1), c(0, 1), "1 - specificity", "Sensitivity")
  graphics::abline(0, 1, col = MUTED, lty = 2)
  for (m in rev(names(scores))) {
    q <- roc(scores[[m]], y); graphics::lines(q$x, q$y, col = COL[[m]], lty = LTY[[m]], lwd = 2)
  }
  graphics::legend("bottomright", bty = "n", cex = 0.8, text.col = INK, lwd = 2, seg.len = 3,
                   col = COL[names(scores)], lty = LTY[names(scores)],
                   legend = sprintf("%s (AUC %.3f)", LAB[names(scores)], vapply(scores, auc, 0, y = y)))
})

# Figure 4. Usefulness: status changes captured against share updated.
figure("fig4-usefulness-final", 4.8, 4.6, function() {
  graphics::par(mar = c(3.8, 4.6, 1, 1.2))
  frame(c(0, 1), c(0, 1), "Share of meta-analyses updated", "Share of status changes captured")
  n <- length(y); share <- seq_len(n) / n
  graphics::lines(c(0, 1), c(0, 1), col = MUTED, lty = 2)
  graphics::lines(c(0, mean(y), 1), c(0, 1, 1), col = MUTED, lty = 3)
  set.seed(20261201)
  for (m in rev(names(scores))) {
    o <- order(-scores[[m]], stats::runif(n))
    graphics::lines(c(0, share), c(0, cumsum(y[o]) / sum(y)), col = COL[[m]], lty = LTY[[m]], lwd = 2)
  }
  graphics::text(0.17, 0.955, "Best possible", col = MUTED, cex = 0.75, adj = 0)
  graphics::text(0.62, 0.55, "At random", col = MUTED, cex = 0.75, adj = 0)
  graphics::legend("bottomright", bty = "n", cex = 0.8, text.col = INK, lwd = 2, seg.len = 3,
                   col = COL[names(scores)], lty = LTY[names(scores)], legend = LAB[names(scores)])
})

# ---- Figure 5. Out-of-time: the 2019 analysis against the later version -----
o <- readRDS(file.path(D, "cochrane-updates", "out-of-time-rule-sealed.rds"))
stopifnot(length(o$excluded) == 0L)
po <- o$reml[, "cochrane"]
figure("fig5-out-of-time", 7.2, 3.8, function() {
  graphics::par(mfrow = c(1, 2), mar = c(3.8, 4.6, 2.2, 0.8))
  for (what in c("modelled", "published")) {
    yo <- o$obs[[what]][, "REML.chg_cochrane"] == 1
    calibration(po, yo, if (what == "modelled") "A  Outcome as modelled" else "B  Outcome as published", g = 5,
                lim = c(0, 0.7), note = sprintf("%d cases, %d reviews\npredicted %.1f%%\nobserved %.1f%%\nAUC %.3f",
                                               length(yo), length(unique(o$review_id)), 100 * mean(po),
                                               100 * mean(yo), auc(po, yo)))
  }
})

# ---- Figure 6. Simulation study ---------------------------------------------
sim <- readRDS(file.path(D, "rule-simulation-study-600.rds"))
KIND <- c(base = "Model holds", heavy = "Heavy-tailed study effects", drift = "Effect drifts towards the null",
          reversal = "New studies reverse the effect", strong = "Strong effects", null = "Exactly null effect",
          noisy_var = "Noisy within-study variances", bigger = "New studies four times larger",
          pub_bias = "Selected baselines", rare_events = "Rare events")
stopifnot(setequal(names(KIND), unique(sim$kind)))
figure("fig6-simulation", 7.2, 4.6, function() {
  graphics::par(mar = c(3.8, 13, 1, 1))
  n <- length(KIND)
  stopifnot(max(abs(c(sim$gap_cochrane, sim$gap_published))) < 0.15)
  graphics::plot.new(); graphics::plot.window(c(-0.15, 0.15), c(0.5, n + 0.5), xaxs = "i", yaxs = "i")
  at <- seq(-0.15, 0.15, 0.03)
  graphics::abline(v = at, col = GRID, lwd = 0.8); graphics::abline(v = c(-0.03, 0.03), col = MUTED, lty = 2)
  graphics::abline(v = 0, col = MUTED)
  graphics::axis(1, at, ifelse(abs(at) < 1e-9, "0", sprintf("%+.2f", at)), col = NA, col.ticks = MUTED)
  graphics::axis(2, rev(seq_len(n)), KIND, col = NA, col.ticks = NA)
  graphics::title(xlab = "Mean predicted minus observed frequency", line = 2.2)
  set.seed(20261201)
  for (i in seq_len(n)) {
    s <- sim[sim$kind == names(KIND)[i], ]; row <- n + 1 - i
    graphics::points(s$gap_published, row - 0.2 + stats::runif(nrow(s), -0.07, 0.07), pch = 4,
                     col = COL[["published"]], cex = 0.7)
    graphics::points(s$gap_cochrane, row + 0.2 + stats::runif(nrow(s), -0.07, 0.07), pch = 21,
                     bg = COL[["calculation"]], col = "white", cex = 1)
  }
  graphics::legend("topright", bty = "n", cex = 0.75, text.col = INK, pch = c(21, 4), pt.bg = COL[["calculation"]],
                   col = c("white", COL[["published"]]), legend = c("Extended calculation", "Published method"))
})
cat("\nsimulation, decision tree, by mechanism (all scenarios)\n")
print(round(t(sapply(split(sim, sim$kind)[names(KIND)], function(s) c(
  scenarios = nrow(s), mean_gap = mean(s$gap_cochrane), worst = s$gap_cochrane[which.max(abs(s$gap_cochrane))],
  within3 = mean(abs(s$gap_cochrane) <= 0.03), decile = mean(s$decile_cochrane), auc = mean(s$auc_cochrane),
  auc_published = mean(s$auc_published), gap_published = mean(s$gap_published),
  worst_published = s$gap_published[which.max(abs(s$gap_published))]))), 3))
cat(sprintf("all %d scenarios: within 3 points %d (extension), %d (published method); AUC higher than the published method in %d; Brier better in %d\n",
            nrow(sim), sum(abs(sim$gap_cochrane) <= 0.03), sum(abs(sim$gap_published) <= 0.03),
            sum(sim$auc_cochrane > sim$auc_published), sum(sim$brier_cochrane < sim$brier_published)))
out3 <- sim[abs(sim$gap_cochrane) > 0.03, c("kind", "k", "i2", "m", "gap_cochrane")]
cat("scenarios outside 3 points (extension):\n"); print(out3[order(-abs(out3$gap_cochrane)), ], row.names = FALSE)

# ---- Table 1. The three sets under the two analyses -------------------------
describe <- function(set) {
  c <- readRDS(file.path(D, sprintf("cases-%s.rds", set)))
  v <- readRDS(file.path(D, sprintf("rule-evaluation-%s.rds", set)))
  stopifnot(identical(v$case_id, c$case_id))
  b <- v$obs; pct <- function(x) sprintf("%.1f", 100 * mean(x))
  q <- function(x) sprintf("%g (%g to %g)", stats::median(x), stats::quantile(x, 0.25), stats::quantile(x, 0.75))
  s_tree <- b[, "REML.sig_cochrane"] == 1; c_tree <- b[, "REML.chg_cochrane"] == 1
  s_old <- b[, "DL.sig_wald"] == 1; c_old <- b[, "DL.chg_wald"] == 1
  c(Reviews = length(unique(c$review_id)), `Meta-analyses (cases)` = nrow(c),
    `Binary outcome, %` = pct(c$outcome_flag %in% c("DICH", "IPD")),
    `Existing studies, median (IQR)` = q(c$k_prev), `New studies, median (IQR)` = q(c$k_new),
    `REML estimate above zero at baseline, %` = pct(b[, "REML.hk_used"] == 1),
    `Significant at baseline, RevMan 5 analysis, %` = pct(s_old),
    `Significant at baseline, decision tree, %` = pct(s_tree),
    `Significant under RevMan 5 but not under the tree, % of significant` = pct(!s_tree[s_old]),
    `Status changes, RevMan 5 analysis, %` = pct(c_old), `Status changes, decision tree, %` = pct(c_tree),
    `  number of status changes, decision tree` = sum(c_tree),
    `  gained significance, % of non-significant` = pct(c_tree[!s_tree]),
    `  lost significance, % of significant` = pct(c_tree[s_tree]),
    `Same outcome under both analyses, %` = pct(c_old == c_tree))
}
tab1 <- sapply(SETS, describe)
utils::write.csv(tab1, file.path("manuscript-03", "table1-sets.csv"))
cat("\n"); print(noquote(tab1))

# ---- Tables behind the calibration figures (Supplement), as Markdown --------
tab <- function(title, p, yy, g) {
  q <- groups(p, yy, g)
  c(sprintf("**%s**", title), "", "| Group | Cases | Mean predicted | Observed (95% CI) |", "|---|---|---|---|",
    sprintf("| %d | %d | %.1f%% | %.1f%% (%.1f to %.1f) |", seq_len(g), as.integer(q$n),
            100 * q$pred, 100 * q$obs, 100 * q$lo, 100 * q$hi), "")
}
v <- readRDS(file.path(D, "rule-evaluation-validation.rds"))
pv <- v$results$REML.cochrane$predictions$calculation
yv <- v$obs[, "REML.chg_cochrane"] == 1; sv <- v$obs[, "REML.sig_cochrane"] == 1
md <- c(tab("Figure 2A. Final set, not significant at baseline (tenths).", scores$calculation[!sig], y[!sig], 10),
        tab("Figure 2B. Final set, significant at baseline (tenths).", scores$calculation[sig], y[sig], 10),
        tab("Validation set, not significant at baseline (tenths).", pv[!sv], yv[!sv], 10),
        tab("Validation set, significant at baseline (tenths).", pv[sv], yv[sv], 10),
        tab("Figure 5A. Out-of-time, validation and final-set reviews, outcome as modelled (fifths).",
            po, o$obs$modelled[, "REML.chg_cochrane"] == 1, 5),
        tab("Figure 5B. Out-of-time, validation and final-set reviews, outcome as published (fifths).",
            po, o$obs$published[, "REML.chg_cochrane"] == 1, 5))
writeLines(md, file.path("manuscript-03", "calibration-tables.md"))

# ---- Tables of the manuscript, as Markdown, straight from the saved results --
sg <- function(x) sprintf("%+.3f", ifelse(abs(x) < 0.0005, 0, x))
cap <- function(s) paste0(toupper(substring(s, 1, 1)), substring(s, 2))
ANALYSIS <- c(REML.cochrane = "REML, decision tree (primary)", REML.wald = "REML, Wald-type",
              REML.hk = "REML, HKSJ in every analysis", DL.hk = "DerSimonian-Laird, HKSJ in every analysis")
ci3 <- function(res, what, signed = FALSE) {
  f <- if (signed) "%+.3f (%+.3f to %+.3f)" else "%.3f (%.3f to %.3f)"
  z <- function(x) ifelse(abs(x) < 0.0005, 0, x)   # no "-0.000"
  sprintf(f, z(res$point[[what]]), z(res$ci[1, what]), z(res$ci[2, what]))
}
row <- function(label, ...) sprintf("| %s | %s |", label, paste(c(...), collapse = " | "))
both <- list(Final = e, Validation = v)
prim <- lapply(both, function(s) s$results$REML.cochrane)
stopifnot(identical(colnames(prim$Final$ci), names(prim$Final$point)))
counts <- function(s, col = "REML.chg_cochrane") sum(s$obs[, col] == 1)
mean_pred <- function(s) mean(s$results$REML.cochrane$predictions$calculation)
t2 <- c("**Table 2 (generated).**", "", "| | Final set (95% CI) | Validation set (95% CI) |", "|---|---|---|",
  row("Cases / reviews / status changes", sapply(both, function(s) sprintf("%s / %s / %s", format(length(s$case_id), big.mark = ","),
      format(length(unique(s$review_id)), big.mark = ","), counts(s)))),
  row("AUC, extended calculation", sapply(prim, ci3, "auc")),
  row("AUC, gain", sapply(prim, ci3, "auc_gain")), row("AUC, lose", sapply(prim, ci3, "auc_lose")),
  row("AUC, logistic model", sapply(prim, ci3, "auc_logistic")), row("AUC, random forest", sapply(prim, ci3, "auc_forest")),
  row("AUC, published method", sapply(prim, ci3, "auc_published")), row("AUC, closeness to threshold", sapply(prim, ci3, "auc_closeness")),
  row("H1. Difference with the logistic model", sapply(prim, ci3, "diff_logistic")),
  row("H3. Difference with the published method", sapply(prim, ci3, "diff_published")),
  row("H4. Difference with the random forest", sapply(prim, ci3, "diff_forest")),
  row("Brier score, calculation / logistic / forest", sapply(prim, function(r) sprintf("%.3f / %.3f / %.3f",
      r$point[["brier"]], r$point[["brier_logistic"]], r$point[["brier_forest"]]))),
  row("H2. Decile error, calculation", sapply(prim, function(r) sprintf("%.3f", r$decile_error))),
  row("H2. Predicted minus observed, gain", sapply(prim, ci3, "citl_gain", signed = TRUE)),
  row("H2. Predicted minus observed, lose", sapply(prim, ci3, "citl_lose", signed = TRUE)),
  row("Mean predicted / observed", sapply(both, function(s) sprintf("%.1f%% / %.1f%%", 100 * mean_pred(s),
      100 * mean(s$obs[, "REML.chg_cochrane"])))), "")
use <- function(r) { u <- r$useful; rownames(u) <- c(LAB[rownames(u)[1:5]], "At random", "Best possible")
  c("| Ranking by | Top 10% | Top 20% | Top 30% |", "|---|---|---|---|",
    sprintf("| %s | %.1f%% | %.1f%% | %.1f%% |", rownames(u), 100 * u[, 1], 100 * u[, 2], 100 * u[, 3]), "") }
stopifnot(identical(rownames(prim$Final$useful), c(names(COL), "random", "best")))
t3 <- c("**Table 3 (generated). Final set.**", "", use(prim$Final), "**The same on the validation set.**", "", use(prim$Validation))
sens <- function(r, n_all) { s <- r$sensitivity
  c("| Analysis | Cases | Changes | AUC, calculation | AUC, logistic | AUC, forest | Predicted minus observed, gain / lose |", "|---|---|---|---|---|---|---|",
    sprintf("| %s | %s | %d | %.3f | %.3f | %.3f | %s / %s |", cap(rownames(s)), trimws(format(s[, "cases"], big.mark = ",")), s[, "changes"],
            s[, "auc"], s[, "auc_logistic"], s[, "auc_forest"], sg(s[, "citl_gain"]), sg(s[, "citl_lose"])),
    sprintf("| HKSJ variance factor truncated at one in the outcome | %s | %d | %.3f | | | %s / %s |", format(n_all, big.mark = ","),
            r$truncated[["changes"]], r$truncated[["auc"]], sg(r$truncated[["citl_gain"]]), sg(r$truncated[["citl_lose"]])),
    "", sprintf("With the truncated factor the outcome is the same as untruncated in %.1f%% of the cases.", 100 * r$truncated[["same_outcome"]]), "") }
t4 <- c("**Table 4 (generated). Sensitivity analyses, final set.**", "", sens(prim$Final, length(e$case_id)),
        "**The same on the validation set.**", "", sens(prim$Validation, length(v$case_id)))
ece <- function(p, yy) { q <- groups(p, yy, 10); mean(abs(q$pred - q$obs)) }
stopifnot(abs(ece(scores$calculation, y) - r$decile_error) < 1e-12)
other <- function(s) { keys <- c("REML.cochrane", "REML.wald", "REML.hk", "DL.hk")
  c("| Analysis | Significant at baseline | Status changes | AUC, calculation (95% CI) | Difference with logistic | Difference with forest | Difference with the published method | Decile error: calculation / logistic / forest | Predicted minus observed, gain / lose |",
    "|---|---|---|---|---|---|---|---|---|",
    vapply(keys, function(k) { r <- s$results[[k]]; col <- sub("\\.", ".chg_", k); sg <- sub("\\.", ".sig_", k)
      sprintf("| %s | %.1f%% | %d (%.1f%%) | %s | %s | %s | %s | %.3f / %.3f / %.3f | %s / %s |", ANALYSIS[[k]], 100 * mean(s$obs[, sg]),
              counts(s, col), 100 * mean(s$obs[, col]), ci3(r, "auc"), ci3(r, "diff_logistic"), ci3(r, "diff_forest"),
              ci3(r, "diff_published"), r$decile_error, ece(r$predictions$logistic, s$obs[, col] == 1),
              ece(r$predictions$forest, s$obs[, col] == 1), sg(r$point[["citl_gain"]]), sg(r$point[["citl_lose"]])) }, ""),
    "", "| Prediction interval | Excludes the null at baseline | Status changes | AUC | Decile error | Predicted minus observed, gain / lose |", "|---|---|---|---|---|---|",
    sprintf("| %s | %.1f%% | %d | %.3f | %.3f | %s / %s |", rownames(s$prediction_interval), 100 * s$prediction_interval[, 1],
            as.integer(s$prediction_interval[, 2]), s$prediction_interval[, 3], s$prediction_interval[, 4],
            sg(s$prediction_interval[, 5]), sg(s$prediction_interval[, 6])), "") }
t5 <- c("**Table 5 (generated). The four analyses and the prediction interval, final set.**", "", other(e),
        "**The same on the validation set.**", "", other(v))
oot_tab <- function(x, analysis = "REML.cochrane") {
  g <- names(x$group %||% x$groups)
  cell <- function(what, grp, f) { r <- x$results[[paste(analysis, what, grp, sep = ".")]]; if (is.null(r)) "" else f(r) }
  line <- function(label, what, f) row(label, vapply(g, function(grp) cell(what, grp, f), ""))
  gap <- function(r) sprintf("%+.3f (%+.3f to %+.3f)", r$gap[1], r$gap[2], r$gap[3])
  full <- function(what) c(
    line("Cases / status changes", what, function(r) sprintf("%d / %d", r$cases, r$changes)),
    line("AUC, extended calculation (95% CI)", what, function(r) if (is.null(r$point)) "" else ci3(r, "auc")),
    line("AUC, logistic / forest / published", what, function(r) if (is.null(r$point)) "" else sprintf("%.3f / %.3f / %.3f",
         r$point[["auc_logistic"]], r$point[["auc_forest"]], r$point[["auc_published"]])),
    line("Difference with the logistic model", what, function(r) if (is.null(r$point)) "" else ci3(r, "diff_logistic")),
    line("Difference with the random forest", what, function(r) if (is.null(r$point)) "" else ci3(r, "diff_forest")),
    line("Difference with the published method", what, function(r) if (is.null(r$point)) "" else ci3(r, "diff_published")),
    line("Mean predicted", what, function(r) sprintf("%.1f%%", 100 * r$mean_predicted)),
    line("Predicted minus observed (95% CI)", what, gap),
    line("Predicted minus observed, gains (95% CI)", what, function(r) if (is.null(r$point)) "" else ci3(r, "citl_gain", signed = TRUE)),
    line("Predicted minus observed, losses (95% CI)", what, function(r) if (is.null(r$point)) "" else ci3(r, "citl_lose", signed = TRUE)),
    line("Brier score: calculation / logistic / forest", what, function(r) if (is.null(r$point)) "" else sprintf("%.4f / %.4f / %.4f",
         r$point[["brier"]], r$point[["brier_logistic"]], r$point[["brier_forest"]])))
  c(sprintf("| | %s |", paste(g, collapse = " | ")), paste0("|", strrep("---|", length(g) + 1L)),
    row("*Outcome as modelled*", rep("", length(g))), full("modelled"),
    row("*Outcome as published*", rep("", length(g))), full("published"), "")
}
`%||%` <- function(a, b) if (is.null(a)) b else a
GROUP <- c(`validation and final-set reviews together` = "Both sets", `validation reviews` = "Validation reviews",
           `final-set reviews` = "Final-set reviews")
oot_long <- function(x) {
  g <- names(x$group %||% x$groups); rows <- character()
  for (a in names(ANALYSIS)) for (what in c("modelled", "published")) for (grp in g) {
    r <- x$results[[paste(a, what, grp, sep = ".")]]; stopifnot(!is.null(r), !is.null(r$point))
    rows <- c(rows, sprintf("| %s | %s | %s | %d / %d | %s | %s | %s | %s | %s |", ANALYSIS[[a]], cap(what), GROUP[[grp]], r$cases,
                            r$changes, ci3(r, "auc"), ci3(r, "diff_logistic"), ci3(r, "diff_forest"), ci3(r, "diff_published"),
                            sprintf("%s (%s to %s)", sg(r$gap[1]), sg(r$gap[2]), sg(r$gap[3]))))
  }
  c("| Analysis | Outcome as | Reviews | Cases / changes | AUC, calculation (95% CI) | Difference with logistic | Difference with forest | Difference with the published method | Predicted minus observed (95% CI) |",
    "|---|---|---|---|---|---|---|---|---|", rows, "")
}
pairs <- readRDS(file.path(D, "cochrane-updates", "rule-version-pairs-sealed.rds"))
stopifnot(length(pairs$excluded) == 0L)
t6 <- c("**Table 6 (generated). Out-of-time: the 2019 analysis against the later version; primary analysis.**", "", oot_tab(o),
        "**Table 7 (generated). Pairs of versions both published after 2019; primary analysis.**", "", oot_tab(pairs),
        "pairs, by what became of them and set:", "", utils::capture.output(print(table(pairs$pairs$status, pairs$pairs$set))), "",
        sprintf("out-of-time reviews: together %d, validation %d, final %d; pairs: cases from %d pairs of %d reviews",
                length(unique(o$review_id)), length(unique(o$review_id[o$group[["validation reviews"]]])), length(unique(o$review_id[o$group[["final-set reviews"]]])),
                length(unique(pairs$pair)), length(unique(pairs$review_id))), "",
        "**Table (generated). Out-of-time, every analysis.**", "", oot_long(o),
        "**Table (generated). Pairs after 2019, every analysis.**", "", oot_long(pairs))
BAND_LABEL <- c(`2` = "2", `3` = "3", `4` = "4", `5` = "5", `6-9` = "6 to 9", `10-19` = "10 to 19", `20+` = "20 or more")
effect_tab <- function(e) {
  pc <- function(x) sprintf("%.1f%%", 100 * mean(x))
  line <- function(label, k) { s <- e[k, ]; sig <- s$classic == 1
    sprintf("| %s | %s | %s | %s | %s | %s | %s | %s |", label, format(nrow(s), big.mark = ","), pc(sig), pc(s$tree == 1),
            pc(s$tree[sig] == 0), pc(s$tree[!sig] == 1), pc(s$always[sig] == 0), pc(s$reml_wald[sig] == 0)) }
  c("| Studies | Meta-analyses | Significant, RevMan 5 analysis | Significant, decision tree | Lost under the tree (of significant) | Gained under the tree (of non-significant) | Lost with REML and HKSJ in every analysis | Lost with REML and Wald |",
    "|---|---|---|---|---|---|---|---|", vapply(BANDS, function(b) line(BAND_LABEL[[b]], band(e$k) == b), ""),
    line("All", rep(TRUE, nrow(e))), line("Three or more", e$k >= 3),
    line("Three or more, binary outcomes", e$k >= 3 & e$binary == 1), line("Three or more, other outcomes", e$k >= 3 & e$binary == 0),
    "", sprintf("The REML estimate was above zero in %s of all these meta-analyses and in %s of those with three or more studies.",
                pc(e$positive == 1), pc(e$positive[e$k >= 3] == 1)), "") }
t_effect <- c("**Table (generated). What the decision tree does to published results: final-set reviews.**", "", effect_tab(effect$Final),
              "**Validation reviews.**", "", effect_tab(effect$Validation), "**Development reviews.**", "", effect_tab(effect$Development))
sim_tab <- c("**Table (generated). Simulation study.**", "",
  "| Data mechanism | Scenarios | Mean predicted minus observed | Worst scenario | Within 3 points | Decile error | AUC, extension | AUC, published method | Published method: mean predicted minus observed | Published method: worst |",
  "|---|---|---|---|---|---|---|---|---|---|",
  vapply(names(KIND), function(kd) { s <- sim[sim$kind == kd, ]
    sprintf("| %s | %d | %+.3f | %+.3f | %.0f%% | %.3f | %.3f | %.3f | %+.3f | %+.3f |", KIND[[kd]], nrow(s), mean(s$gap_cochrane),
            s$gap_cochrane[which.max(abs(s$gap_cochrane))], 100 * mean(abs(s$gap_cochrane) <= 0.03), mean(s$decile_cochrane),
            mean(s$auc_cochrane), mean(s$auc_published), mean(s$gap_published), s$gap_published[which.max(abs(s$gap_published))]) }, ""),
  "", sprintf("all %d scenarios: within 3 points %d (extension), %d (published method); AUC higher than the published method in %d; Brier better in %d",
              nrow(sim), sum(abs(sim$gap_cochrane) <= 0.03), sum(abs(sim$gap_published) <= 0.03),
              sum(sim$auc_cochrane > sim$auc_published), sum(sim$brier_cochrane < sim$brier_published)),
  sprintf("scenarios outside 3 points (extension): %s", paste(sprintf("%s k=%d I2=%.1f m=%d %+.3f", out3$kind, out3$k, out3$i2, out3$m,
          out3$gap_cochrane)[order(-abs(out3$gap_cochrane))], collapse = "; ")),
  sprintf("base mechanism, 1 or 3 new studies (18 scenarios): mean gap %+.3f, AUC %.3f; with 6 new studies: decile error %.3f, AUC %.3f; with 10: %.3f, %.3f",
          mean(sim$gap_cochrane[sim$kind == "base" & sim$m <= 3]), mean(sim$auc_cochrane[sim$kind == "base" & sim$m <= 3]),
          mean(sim$decile_cochrane[sim$kind == "base" & sim$m == 6]), mean(sim$auc_cochrane[sim$kind == "base" & sim$m == 6]),
          mean(sim$decile_cochrane[sim$kind == "base" & sim$m == 10]), mean(sim$auc_cochrane[sim$kind == "base" & sim$m == 10])), "")
agree <- table(modelled = o$obs$modelled[, "REML.chg_cochrane"], published = o$obs$published[, "REML.chg_cochrane"])
dec <- function(s, dirn) { d <- s$results$REML.cochrane$deciles[[dirn]]; sprintf("%.3f/%.3f", d$predicted[9:10], d$observed[9:10]) }
extra <- c(sprintf("losses, deciles 9 and 10, predicted/observed: final %s; validation %s", paste(dec(e, "lose"), collapse = ", "),
                   paste(dec(v, "lose"), collapse = ", ")),
           sprintf("IPD outcomes counted as binary among the final-set cases: %d", sum(readRDS(file.path(D, "cases-final.rds"))$outcome_flag == "IPD")), "",
           "out-of-time, agreement of the two outcomes (rows modelled, columns published):", utils::capture.output(print(agree)), "",
  sprintf("final set: baseline significant under the tree %d of %d; mean predicted %.3f gain, %.3f lose; observed %.3f gain, %.3f lose",
          sum(sig), length(sig), mean(scores$calculation[!sig]), mean(scores$calculation[sig]), mean(y[!sig]), mean(y[sig])), "")
sim_events <- c("**Table (generated). Simulation study, other events: mean predicted minus observed / worst scenario / AUC, by mechanism.**", "",
  "| Data mechanism | REML, Wald-type | REML, HKSJ in every analysis | Prediction interval, decision tree |", "|---|---|---|---|",
  vapply(names(KIND), function(kd) { s <- sim[sim$kind == kd & sim$m <= 3, ]
    cell <- function(ev) { g <- s[[paste0("gap_", ev)]]
      sprintf("%s / %s / %.3f", sg(mean(g)), sg(g[which.max(abs(g))]), mean(s[[paste0("auc_", ev)]])) }
    sprintf("| %s | %s | %s | %s |", KIND[[kd]], cell("wald"), cell("hk"), cell("pi_cochrane")) }, ""),
  "", "(18 scenarios per mechanism: 1 or 3 new studies)", "")
writeLines(c(t_effect, t2, t3, t4, t5, t6, sim_tab, sim_events, extra), file.path("manuscript-03", "tables-generated.md"))
