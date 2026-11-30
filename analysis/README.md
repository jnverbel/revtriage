# Analysis pipeline

Scripts that build the empirical evaluation of `revtriage`. They are not part
of the R package (`^analysis$` is in `.Rbuildignore`) and their data are not
committed (`analysis/data/` is git-ignored).

| Script | What it does |
|---|---|
| `01-download.R` | Downloads `CDSR.RData` (Schwab 2020, <https://osf.io/xjv9g/>, CC-BY 4.0) and checks it against a pinned SHA-256 |
| `02-build-cases.R` | Builds one cumulative-update case per meta-analysis and assigns reviews to development, validation and final sets |
| `01b-review-dates.R` | Publication date of each review version (needs the `staleness` corpus) |
| `03` to `06` | Development: summary-level formula against simple rules and the Takwoingi equation |
| `07`, `15` | Development: shelf life (change within a horizon, without a search) |
| `08` | Validation intervals of the summary-level formula |
| `09` to `12` | Development: diagnostics and intermediate models |
| `13`, `lib-study-level.R` | Development: the study-level method and its hyperparameters |
| `14-validation-pass.R` | The single validation pass of the frozen study-level method |
| `16-portfolio-usefulness.R` | Development: status changes captured when only a share of a portfolio is updated |
| `17-simulation-study.R` | Simulation study: calibration under the model and under violations |
| `18-conclusion-change-check.R` | Exploratory check against recorded conclusion changes (Bashir et al. 2021) |
| `20-material-change.R` | Development: `p_update_changes()` for changes other than significance (effect size, sign, original interval) against a model fitted to each |
| `21-update-policy.R` | Development: an update policy built on the shelf life against a fixed rule and simple rankings |
| `22-read-cochrane-files.R` | Reads the data files of later review versions, downloaded by hand from the Cochrane Library (not redistributed) |
| `23-out-of-time-cases.R` | Out-of-time check: matches the 2019 meta-analyses to the later version and builds the cases |
| `24-out-of-time-score.R` | Out-of-time check: scores the cases once. Scripts 22 to 24 take `--open-final` for the final-set reviews (protocol, section 8d): once, after registration |
| `25-final-evaluation.R` | The evaluation of the protocol (comparators, measures, hypotheses, usefulness, other changes, sensitivity analyses) on one set: `validation` as a rehearsal, `final` once after registration |
| `26-shelf-life-evaluation.R` | Shelf life on one set, with the arrival model fitted on development: same two modes, once per horizon |
| `27-out-of-time-sample.R` | Rebuilds the list of reviews with a version after the 2019 cut; with `--open-final`, the list of final-set reviews (latest version, as registered) |
| `out-of-time-sample-final.csv` | The same list for the final-set reviews, written after registration |
| `28-manuscript-figures.R` | Figures and descriptive table of the manuscript, from saved results |
| `29-post-hoc-final.R` | Post hoc analyses of the saved final-set scores (review-level aggregation; where the Hartung-Knapp outcome departs from the Wald outcome). Not in the protocol |
| `out-of-time-sample.csv` | Ordered sample of reviews with a version after the 2019 cut, for an out-of-time check |

The reasoning behind each round is in the author's development notes (in
Spanish, not part of the public repository). The protocol for
the final set is `protocol/PROTOCOL-02-FINAL-SET-EVALUATION.md`.

Run from the repository root:

    Rscript analysis/01-download.R
    Rscript analysis/02-build-cases.R --selftest
    Rscript analysis/02-build-cases.R

## The final set is sealed

Reviews are split 50 / 20 / 30 by a hash of the review identifier. Only the
development and validation cases are built by default. The final set is built
with `--open-final`, once, after the protocol is registered. Do not explore it
before that.

## Case definition

A meta-analysis (review, comparison, outcome) is frozen at a cut year chosen by
hash among the eligible years: at least 3 studies up to the cut and at least
one study in the following 5 years. Those later studies are the update. The
outcome is whether the DerSimonian-Laird Wald interval changes status relative
to the null when they are added. Meta-analyses that list the same study more
than once (subgroups, multi-arm trials) are excluded.

These are development choices. They become fixed when the protocol is
registered.
