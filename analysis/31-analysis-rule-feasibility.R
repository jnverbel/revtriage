# Feasibility (third paper): can the study-level calculation predict a status
# change under the analyses RevMan offers since 2025 (REML, and the
# Hartung-Knapp-Sidik-Jonkman interval where Cochrane's decision tree
# recommends it)?
#
# DEVELOPMENT CASES ONLY. Hyperparameters are those frozen for the published
# method (study-level-development.rds); nothing is refitted here.
#
# Checks before any result: the REML code against metafor; the package against
# the library of analysis; the generalised calculation with "DL" and "wald"
# against the frozen scores.
#
# Run from the repository root:
#   Rscript analysis/31-analysis-rule-feasibility.R [n_reml] [cores]
# n_reml: development cases scored with REML (a fixed pseudo-random sample;
# default 1500; 0 = all). The DerSimonian-Laird rules are scored on all cases.

args <- commandArgs(trailingOnly = TRUE)
N_REML <- if (length(args) >= 1L) as.integer(args[1]) else 1500L
CORES <- if (length(args) >= 2L) as.integer(args[2]) else 8L
source(file.path("analysis", "lib-analysis-rule.R"))
b <- new.env(); sys.source(file.path("analysis", "02-build-cases.R"), envir = b)
x <- readRDS(file.path("analysis", "data", "cases-development.rds"))
stopifnot(all(x$set == "development"))
frozen <- readRDS(file.path("analysis", "data", "study-level-development.rds"))
if (is.null(frozen$contam)) {
  frozen$contam <- readRDS(file.path("analysis", "data", "quadrature-development.rds"))$contam
}
stopifnot(length(frozen$contam) == 2L, all(is.finite(frozen$contam)))
d <- b$load_studies()
d <- d[d$ma %in% x$case_id, , drop = FALSE]
rows <- split(seq_len(nrow(d)), d$ma)
base <- lapply(seq_len(nrow(x)), function(i) {
  s <- d[rows[[x$case_id[i]]], , drop = FALSE]
  prev <- s$study.year <= x$cut_year[i]
  new <- s$study.year > x$cut_year[i] & s$study.year <= x$cut_year[i] + b$CFG$window_years
  o <- order(s$study.year[new])
  list(yi = s$yi[prev], vi = s$sei[prev]^2, ni = s$n[prev], n_new = s$n[new][o],
       y_new = s$yi[new][o], v_new = s$sei[new][o]^2)
})
binary <- x$outcome_flag %in% c("DICH", "IPD")

# ---- checks -----------------------------------------------------------------
set.seed(20261130)
chk <- sample(nrow(x), 300)
dif <- vapply(chk, function(i) {
  y <- c(base[[i]]$yi, base[[i]]$y_new); v <- c(base[[i]]$vi, base[[i]]$v_new)
  m <- tryCatch(metafor::rma(y, v, method = "REML", control = list(maxiter = 1000, stepadj = 0.5)),
                error = function(e) NULL)
  if (is.null(m)) return(NA_real_)
  h <- metafor::rma(y, v, method = "REML", test = "knha", control = list(maxiter = 1000, stepadj = 0.5))
  a <- analyse(y, v, "REML")
  stopifnot(a[["wald"]] == (m$pval < 0.05), a[["hk"]] == (h$pval < 0.05))
  abs(a[["tau"]] - m$tau2) / stats::median(v)
}, 0)
cat(sprintf("REML against metafor on %d updated meta-analyses: largest difference in tau2 %.2e of the median within-study variance; same status in all\n",
            sum(!is.na(dif)), max(dif, na.rm = TRUE)))
stopifnot(max(dif, na.rm = TRUE) < 0.01)

# The package and this library are two implementations of the same
# calculation (the library also covers the prediction interval).
pkg <- do.call(rbind, parallel::mclapply(chk[1:100], function(i) {
  z <- base[[i]]; type <- if (binary[i]) "binary" else "other"; h <- frozen$hyper[[type]]
  unlist(lapply(c("DL", "REML"), function(est) {
    lib <- p_rule(z$yi, z$vi, z$ni, z$n_new, h$beta_ab, h$mix, frozen$contam, est)[RULES]
    mine <- vapply(c("wald", "hksj", "cochrane"), function(it) {
      p_status_change(z$yi, sqrt(z$vi), z$ni, z$n_new, type, estimator = est, interval = it)$p_change
    }, 0)
    abs(mine - lib)
  }))
}, mc.cores = CORES))
stopifnot(is.numeric(pkg), nrow(pkg) == 100L)
cat(sprintf("package against this library on 100 cases, six analyses: largest difference %.1e\n", max(pkg)))
stopifnot(max(pkg) < 1e-8)

# ---- outcomes under each analysis -------------------------------------------
obs <- do.call(rbind, lapply(base, function(z) {
  out <- NULL
  for (est in c("DL", "REML")) {
    a0 <- analyse(z$yi, z$vi, est); a1 <- analyse(c(z$yi, z$y_new), c(z$vi, z$v_new), est)
    o <- c(a0[EVENTS] != a1[EVENTS], a0[EVENTS], dist = c(abs(abs(a0[["z"]]) - Z),
           abs(abs(a0[["t"]]) - stats::qt(0.975, length(z$yi) - 1))), hk_used = a0[["tau"]] > 0)
    names(o) <- paste(est, c(paste0("chg_", EVENTS), paste0("sig_", EVENTS), "dist_z", "dist_t", "hk_used"), sep = ".")
    out <- c(out, o)
  }
  out
}))
stopifnot(all(obs[, "DL.chg_wald"] == x$changed), all(obs[, "DL.chg_hk"] == x$changed_hk))
cat("\nstatus changes among the development cases, by analysis:\n")
print(round(colMeans(obs[, grep("chg_", colnames(obs))]), 4))
cat(sprintf("baseline significant: DL+Wald %.3f, DL+HKSJ %.3f, REML+Wald %.3f, REML+Cochrane rule %.3f\n",
            mean(obs[, "DL.sig_wald"]), mean(obs[, "DL.sig_hk"]), mean(obs[, "REML.sig_wald"]), mean(obs[, "REML.sig_cochrane"])))
cat(sprintf("baseline with a REML estimate above zero (the tree then recommends HKSJ): %.3f\n", mean(obs[, "REML.hk_used"])))
cat(sprintf("same outcome as DL+Wald: REML+Wald %.3f, REML+Cochrane rule %.3f, DL+HKSJ %.3f\n",
            mean(obs[, "REML.chg_wald"] == x$changed), mean(obs[, "REML.chg_cochrane"] == x$changed),
            mean(obs[, "DL.chg_hk"] == x$changed)))

# ---- scores -----------------------------------------------------------------
score <- function(idx, estimator) {
  r <- parallel::mclapply(idx, function(i) {
    z <- base[[i]]; h <- frozen$hyper[[if (binary[i]) "binary" else "other"]]
    p_rule(z$yi, z$vi, z$ni, z$n_new, h$beta_ab, h$mix, frozen$contam, estimator)
  }, mc.cores = CORES)
  bad <- vapply(r, function(v) !is.numeric(v) || length(v) != 2L * length(EVENTS), NA)
  if (any(bad)) stop("scoring failed for ", sum(bad), " cases: ", paste(utils::head(unlist(r[bad]), 2), collapse = " | "))
  do.call(rbind, r)
}
t0 <- Sys.time()
dl <- score(seq_len(nrow(x)), "DL")
cat(sprintf("\nDL scored on %d cases in %.1f min\n", nrow(x), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
cat(sprintf("generalised calculation, DL and Wald, against the frozen scores: largest difference %.2e\n",
            max(abs(dl[, "wald"] - frozen$study_level_by_type))))
stopifnot(max(abs(dl[, "wald"] - frozen$study_level_by_type)) < 1e-8)
stopifnot(all(dl[, "sig0.hk"] == obs[, "DL.sig_hk"]))
sel <- if (N_REML > 0L && N_REML < nrow(x)) sort(order(b$hash_int(paste0("revtriage-reml-feasibility:", x$case_id)))[seq_len(N_REML)]) else seq_len(nrow(x))
t0 <- Sys.time()
reml <- score(sel, "REML")
cat(sprintf("REML scored on %d cases in %.1f min\n", length(sel), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
stopifnot(all(reml[, "sig0.cochrane"] == obs[sel, "REML.sig_cochrane"]))
saveRDS(list(case_id = x$case_id, obs = obs, dl = dl, reml = reml, reml_cases = sel),
        file.path("analysis", "data", "analysis-rule-development.rds"))

# ---- evaluation -------------------------------------------------------------
auc <- function(s, y) { y <- y == 1; if (!any(y) || all(y)) return(NA_real_)
  r <- rank(s); n1 <- sum(y); n0 <- sum(!y); (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
ece <- function(p, y) { dd <- cut(rank(p, ties.method = "first"), 10); mean(abs(tapply(p, dd, mean) - tapply(y, dd, mean))) }
fold <- b$hash_int(paste0("revtriage-cv:", x$review_id)) %% 5L
# Comparator: a logistic model fitted to each outcome, cross-validated by
# review. It sees the distance to the critical value on both scales, which
# interval the baseline used, and the growth of the evidence.
simple_cv <- function(y, est, sig, idx) {
  cap <- cap_distance
  dd <- data.frame(y = y[idx], dz = cap(obs[idx, paste0(est, ".dist_z")]), dt = cap(obs[idx, paste0(est, ".dist_t")]),
                   hk = obs[idx, paste0(est, ".hk_used")] == 1, sig = sig[idx] == 1,
                   lgrow = log(x$n_new_total / x$n_prev)[idx], lk = log(x$k_new)[idx], kprev = log(x$k_prev)[idx], fold = fold[idx])
  p <- numeric(nrow(dd))
  for (f in 0:4) {
    fit <- suppressWarnings(stats::glm(y ~ (dz + dt) * sig * hk + lgrow + lk + kprev, family = stats::binomial(), data = dd[dd$fold != f, ]))
    p[dd$fold == f] <- stats::predict(fit, dd[dd$fold == f, ], type = "response")
  }
  p
}
B <- 1000L
# `p`, `y`, `sig`, `dist` and `old` have one value per development case; `idx`
# selects the cases that were scored.
report <- function(label, p, y, sig, est, idx, old = NULL) {
  ps <- simple_cv(y, est, sig, idx)
  p <- p[idx]; y <- y[idx] == 1; sig <- sig[idx] == 1
  rev <- x$review_id[idx]; ur <- unique(rev); by <- split(seq_along(rev), rev)
  set.seed(20261130)
  bt <- replicate(B, { i <- unlist(by[sample(ur, replace = TRUE)], use.names = FALSE)
    c(auc(p[i], y[i]), auc(p[i], y[i]) - auc(ps[i], y[i])) })
  cat(sprintf("\n%s: %d cases, %d changes (%.1f%%)\n", label, length(y), sum(y), 100 * mean(y)))
  cat(sprintf("  AUC %.3f (%.3f to %.3f); simple model (cross-validated) %.3f; difference %.3f (%.3f to %.3f)\n",
              auc(p, y), quantile(bt[1, ], 0.025, na.rm = TRUE), quantile(bt[1, ], 0.975, na.rm = TRUE), auc(ps, y),
              auc(p, y) - auc(ps, y), quantile(bt[2, ], 0.025, na.rm = TRUE), quantile(bt[2, ], 0.975, na.rm = TRUE)))
  if (!is.null(old)) cat(sprintf("  published method (DL + Wald probabilities) against this outcome: AUC %.3f\n", auc(old[idx], y)))
  cat(sprintf("  decile error %.3f (simple %.3f); predicted minus observed: gain %+.3f (n %d), lose %+.3f (n %d)\n",
              ece(p, y), ece(ps, y), mean(p[!sig]) - mean(y[!sig]), sum(!sig), mean(p[sig]) - mean(y[sig]), sum(sig)))
  one <- x$k_new[idx] == 1
  cat(sprintf("  AUC with one new study %.3f (n %d); with several %.3f (n %d); gain %.3f; lose %.3f\n",
              auc(p[one], y[one]), sum(one), auc(p[!one], y[!one]), sum(!one), auc(p[!sig], y[!sig]), auc(p[sig], y[sig])))
}
all_idx <- seq_len(nrow(x)); old <- frozen$study_level_by_type
full <- function(v) replace(rep(NA_real_, nrow(x)), sel, v)
report("DL + Wald (the published method; reference)", dl[, "wald"], obs[, "DL.chg_wald"], obs[, "DL.sig_wald"], "DL", all_idx)
report("DL + HKSJ always", dl[, "hk"], obs[, "DL.chg_hk"], obs[, "DL.sig_hk"], "DL", all_idx, old)
report("DL + Cochrane rule", dl[, "cochrane"], obs[, "DL.chg_cochrane"], obs[, "DL.sig_cochrane"], "DL", all_idx, old)
report("REML + Wald", full(reml[, "wald"]), obs[, "REML.chg_wald"], obs[, "REML.sig_wald"], "REML", sel, old)
report("REML + HKSJ always", full(reml[, "hk"]), obs[, "REML.chg_hk"], obs[, "REML.sig_hk"], "REML", sel, old)
report("REML + Cochrane rule (what the guidance recommends)", full(reml[, "cochrane"]), obs[, "REML.chg_cochrane"],
       obs[, "REML.sig_cochrane"], "REML", sel, old)

# ---- prediction interval (secondary): no comparator fitted -------------------
cat("\nprediction interval excluding zero: status change, by analysis\n")
for (spec in list(c("DL", "pi_wald"), c("DL", "pi_hk"), c("REML", "pi_wald"), c("REML", "pi_hk"), c("REML", "pi_cochrane"))) {
  est <- spec[1]; ev <- spec[2]
  idx <- if (est == "DL") all_idx else sel
  p <- if (est == "DL") dl[, ev] else full(reml[, ev])[sel]
  y <- obs[idx, paste0(est, ".chg_", ev)] == 1; s0 <- obs[idx, paste0(est, ".sig_", ev)] == 1
  cat(sprintf("  %-4s %-12s excludes zero at baseline %.3f; changes %d (%.1f%%); AUC %.3f; decile error %.3f; predicted minus observed: gain %+.3f, lose %+.3f (n %d)\n",
              est, ev, mean(s0), sum(y), 100 * mean(y), auc(p, y), ece(p, y), mean(p[!s0]) - mean(y[!s0]), mean(p[s0]) - mean(y[s0]), sum(s0)))
}
