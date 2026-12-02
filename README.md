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
- **Uses the existing forest plot when it is available:** `p_status_change()`
  takes the effect, standard error and size of each study already in the
  review, plus the sizes of the new studies, and follows the whole updated
  analysis — including the re-estimation of the between-study variance —
  without simulation. It accounts for uncertainty in the heterogeneity,
  shrinks the expected effect of future studies towards the null, and allows
  for occasional discordant evidence. Its fixed hyperparameters are returned by
  `status_change_priors()`. This is the method under evaluation in
  [`analysis/`](analysis/README.md).
- **Looks beyond significance:** `p_update_changes()` reads the same
  calculation for other changes of the updated analysis: a shift of the
  estimate by a given share of its size, a sign reversal, and an updated
  estimate outside the existing confidence interval.
- **Integrates qualitative PUGs / Ottawa signals without conflating unknown with
  absent:** `triage_review()` combines `new_harm`, `pivotal_discordant`,
  `comparator_obsolete`, `scope_shift`, and completed unreported registry volume
  into four transparent priority tiers (`immediate_update`, `priority_update`,
  `watch`, `defer`), keeping unchecked `NA` criteria explicitly flagged.
  Given a baseline built with `baseline_from_studies()` it uses
  `p_status_change()`; given only a Summary-of-Findings baseline it falls back
  on `p_cross_threshold()` and says so. The probability thresholds of the tiers
  are conventions to be set by the review group, not values estimated from
  data.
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

When the study-level results of the existing meta-analysis are at hand, the
probability can be computed from them directly:

```r
# Five existing trials (log odds ratios) and two new trials known only by size
p_status_change(
  yi  = c(-0.42, -0.10, -0.35, 0.05, -0.28),
  sei = c(0.21, 0.18, 0.30, 0.25, 0.16),
  ni  = c(180, 240, 90, 130, 310),
  n_new = c(400, 150),
  outcome = "binary"
)$p_change
```

The same studies can feed the triage itself:

```r
studies <- baseline_from_studies(
  yi  = c(-0.42, -0.10, -0.35, 0.05, -0.28),
  sei = c(0.21, 0.18, 0.30, 0.25, 0.16),
  ni  = c(180, 240, 90, 130, 310),
  measure = "OR", search_year = 2021
)
triage_review(studies, cands)
```

`p_update_changes()` takes the same arguments and returns the probability of
each change (`status`, `shift`, `outside_interval`, `reversal`, `any_signal`).

## Evaluation Protocol

`protocol/PROTOCOL-02-FINAL-SET-EVALUATION.md` is the protocol (version 1.0)
for the evaluation of `p_status_change()` and `p_update_changes()` on a sealed
set of Cochrane reviews. It was registered on OSF on 29 November 2026
(<https://osf.io/n28ah>, under embargo until the preprint) and must not be
edited: the registration carries its SHA-256. It replaces `protocol/PROTOCOL-01-PROSPECTIVE.md`, whose
design required dual human adjudication.

## Manuscript

The method and its evaluation are described in a preprint (not peer
reviewed), archived on Zenodo under CC BY 4.0:

> Núñez, J. (2026). *Predicting whether an update will change the statistical
> significance of a meta-analysis: development and registered validation in
> Cochrane reviews.* Zenodo. <https://doi.org/10.5281/zenodo.24684314>

`manuscript/` holds the draft of the paper that reports the method and its
evaluation (text, supplement and figures). The figures are rebuilt from saved
results with `Rscript analysis/28-manuscript-figures.R`.

A second preprint extends the calculation to the analysis that Cochrane
recommends today (not peer reviewed; CC BY 4.0):

> Núñez, J. (2026). *Predicting a change of statistical significance when
> meta-analyses are updated under restricted maximum likelihood and the
> Hartung-Knapp-Sidik-Jonkman interval: a registered evaluation in Cochrane
> reviews.* Zenodo. <https://doi.org/10.5281/zenodo.24763824>

The code of version 0.2.0 is archived on Zenodo:
<https://doi.org/10.5281/zenodo.24763831>.

`manuscript-03/` holds the paper that preprint reports: the calculation extended
to restricted maximum likelihood and Cochrane's rule for the
Hartung-Knapp-Sidik-Jonkman interval, evaluated under
`protocol/PROTOCOL-03-ANALYSIS-RULE.md` (registered on OSF,
<https://osf.io/uprbg>, frozen: it must not be edited). Its figures and tables
are rebuilt from saved results with
`Rscript analysis/44-manuscript-figures-rule.R`, and its supplement with
`python3 manuscript-03/build-supplement.py`.

## Provenance of the registered code

The protocol of the final evaluation was registered on the Open Science
Framework (<https://osf.io/n28ah>) with the SHA-256 of
`protocol/PROTOCOL-02-FINAL-SET-EVALUATION.md`
(`ab184f2d4e84e3e8263dc2b8a4be624a6b9a97d397c1ba20bdcb941461cd2490`) and the
commit of the code in the author's private development repository
(`01cc137a0ac4056f9a4aec1449bbbc5c0b3c5092`). This public repository carries
that snapshot as its second commit, without the development notes, so the
commit identifier differs; the content can be checked with the Git tree of
the package code, which is independent of history:
`git rev-parse <commit>:R` gives `80862860a18095f471ba91f5be5453fd1751004c`
both for the registered snapshot and for the current version.

The protocol of the extension to restricted maximum likelihood and Cochrane's
interval rule was registered on the Open Science Framework
(<https://osf.io/uprbg>) on 1 December 2026 with the SHA-256 of
`protocol/PROTOCOL-03-ANALYSIS-RULE.md`
(`ec7b279e16e1ea077a2c3f02d0858b19c4081d8cb98654b483cb02800adefd1c`) and the
commit of the method and scripts in the author's private development
repository (`f42cb33e351ec0a97e397be7928f2fa07c1798d4`). The commit
identifiers of this public repository differ, as above; the Git tree of the
package code at the registered commit, `git rev-parse <commit>:R`, is
`35bd0a96d58fa7636f8ddeff7267a7951c499e27`, and it is that of the version evaluated.

## License

MIT. See `LICENSE`.
