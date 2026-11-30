# Pre-Specified Protocol: Temporal-Split and Prospective Validation of `revtriage`

Status: **Superseded by `PROTOCOL-02-FINAL-SET-EVALUATION.md`.** Draft v0.1, never registered; kept for the record.

## 1. Scientific Rationale

Retrospective evaluation in `staleness` demonstrated that the five statistical
updating triggers published between 1999 and 2007 (`rcma`, `ottawa`,
`barrowman`, `sufficiency_changepoint`, and `simulation`) either cannot be
queried on the 91% of historical cuts where the prior meta-analysis is already
significant, or miss 79%–98% of recorded Cochrane conclusion changes when
evaluated on pooled estimates alone.

`revtriage` tests the hypothesis that **pre-extraction surveillance** —
combining trial sample-size growth, bidirectional random-effects predictive
threshold-crossing probability (`p_cross_threshold()`), completed unreported
registry volume, and structured qualitative PUGs/Ottawa triggers — achieves
substantially higher discrimination and 100% comparative-review coverage before
study-level effect extraction is performed.

## 2. Strict Separation of Calibration and Evaluation Windows

1. **Calibration window (`<= 2024-12-31`):** Threshold parameters
   (`p_priority`, `n_growth_priority`, `p_watch`, `sceptical_attenuation`) may
   be tuned exclusively on updates published on or before `2024-12-31`.
2. **Held-out evaluation window (`> 2025-01-01`):** Confirmatory evaluation runs
   strictly on systematic review updates (Cochrane, AHRQ Evidence-based Practice
   Center reports, and NICE/WHO living guideline updates) published after the
   frozen cutoff, enforced programmatically by `temporal_split_benchmark()`.

## 3. Primary Estimands and Pre-Specified Decision Criteria

- **Coverage:** Proportion of comparative-outcome reviews receiving a defined
  quantitative crossing probability (target: `1.00`, compared against `0.09–0.33`
  for null-restricted legacy methods).
- **Sensitivity and Specificity:** Clustered by review (`n_boot = 2000`
  review-level bootstrap replicates) against dual-coded human adjudication of
  conclusion or GRADE-certainty changes (reporting inter-rater Cohen's Kappa).
- **Workload Deferred:** Share of non-event updates assigned `"defer"` or
  `"watch"` without full effect-size extraction.
- **Baseline Comparator:** Direct head-to-head comparison on the identical
  held-out cohort against `staleness::ottawa()`, `staleness::rcma()`, and
  `staleness::barrowman()`.
