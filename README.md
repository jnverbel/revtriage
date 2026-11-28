# revtriage

<!-- badges: start -->
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
<!-- badges: end -->

`revtriage` implements **pre-extraction quantitative and qualitative
surveillance** for deciding when a completed systematic review or meta-analysis
warrants a formal update.

It begins directly where [`staleness`](https://github.com/jnverbel/staleness)
ended. Evaluating the five statistical updating signals published between 1999
and 2007 across unselected historical reviews and 6,686 Cochrane version updates
exposed three structural reasons why standalone post-extraction summary triggers
fail:

1. **The post-extraction bottleneck:** legacy signals require the extracted
   effect sizes and variances (`yi`, `vi`) of every new study, after most of
   the cost of updating has already been spent.
2. **91% domain blindness on significant priors:** sample-size and power rules
   such as Barrowman et al. (2003) and Sutton et al. (2007) ask only when an
   inconclusive review might become significant, leaving them undefined on the
   91% of historical cuts whose baseline meta-analysis is already significant —
   a pattern reinforced by classical time-lag bias (Xing et al., 2026).
3. **Qualitative and certainty-driven conclusion changes:** roughly two-fifths
   to half of recorded Cochrane conclusion changes arise from emerging harms,
   obsolete comparators, or GRADE imprecision and certainty shifts rather than
   50% jumps in a single point estimate.

## What `revtriage` does instead

- **Operates pre-extraction:** takes a completed review's Summary-of-Findings
  baseline (`baseline_from_sof()` or `baseline_review()`) plus post-cutoff
  candidate trial records carrying only participant sample sizes and publication
  or trial-registry completion status (`candidate_evidence()`).
- **Solves the 91% domain restriction symmetrically:** `p_cross_threshold()`
  computes the exact closed-form predictive probability that candidate studies
  of sizes `n_new` will flip the review's status relative to a decision
  threshold — whether gaining exclusion on an inconclusive baseline or losing
  exclusion on an already-significant baseline — under both consistent
  random-effects predictive distributions (Higgins, Thompson & Spiegelhalter,
  2009) and time-lag-attenuated priors (Xing et al., 2026).
- **Integrates qualitative PUGs / Ottawa signals without conflating unknown with
  absent:** `triage_review()` combines `new_harm`, `pivotal_discordant`,
  `comparator_obsolete`, `scope_shift`, and completed unreported registry volume
  into four transparent priority tiers (`immediate_update`, `priority_update`,
  `watch`, `defer`), keeping unchecked `NA` criteria explicitly flagged.
- **Blocks calibration leakage by construction:** `temporal_split_benchmark()`
  refuses to score any evaluation cohort whose timestamps overlap or precede
  `calibration_cutoff`.

## Installation

```r
# install.packages("remotes")
remotes::install_github("jnverbel/revtriage")
```

## Example

```r
library(revtriage)

# Baseline review already statistically significant (RR = 0.75 [0.60, 0.94])
base <- baseline_from_sof(
  est = 0.75, ci_lo = 0.60, ci_hi = 0.94,
  k_prev = 6L, n_prev = 1850, measure = "RR",
  tau2 = 0.02, certainty = "moderate",
  search_year = 2021, review_id = "CD004120"
)

# Post-2021 surveillance identifies two published trials and one completed
# unreported ClinicalTrials.gov registration (no effect extraction needed):
cands <- candidate_evidence(
  data.frame(
    record_id = c("PMID38910", "PMID39402", "NCT05112004"),
    year = c(2023, 2024, 2024),
    n_participants = c(480, 620, 900),
    status = c("published", "published", "completed_unreported")
  ),
  new_harm = FALSE,
  pivotal_discordant = FALSE,
  comparator_obsolete = FALSE,
  scope_shift = FALSE,
  baseline_search_year = 2021
)

triage_review(base, cands)
```

## Prospective Evaluation Protocol

`protocol/PROTOCOL-01-PROSPECTIVE.md` specifies the pre-registered prospective
and temporal-split validation design against post-cutoff systematic review
updates and clinical guideline surveillance decisions.

## License

MIT. See `LICENSE`.
