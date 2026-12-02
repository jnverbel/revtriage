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
| `lib-out-of-time.R` | Pieces shared by the out-of-time designs: the readers of Cochrane's data files, the recipe for the effects, the matching rules, which downloaded file is which version, and the cases from a pair of versions |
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
| `30-conclusion-feasibility.R` | Development, third paper: does the probability anticipate recorded changes of conclusions (Cochrane's controlled vocabulary)? It does not; kept as the record of that check |
| `lib-analysis-rule.R` | Third paper: the study-level calculation under REML, the Hartung-Knapp-Sidik-Jonkman interval and Cochrane's decision tree, and the prediction interval. Uses the REML solver of the package |
| `31-analysis-rule-feasibility.R` | Development: status changes under each analysis, the calculation against a cross-validated logistic model |
| `32-analysis-rule-simulation.R` | Development: the calculation against exact simulation of its own model |
| `33-post-2019-pairs.R` | Pairs of consecutive versions both published after the 2019 cut, and the list of data files still to download by hand. It first checks the rule that tells the version of a downloaded file against the files whose version is known, and stops if one comes out wrong |
| `post-2019-pairs.csv` | Those pairs, in a fixed pseudo-random order |
| `post-2019-versions.csv` | Every published version of the reviews of those pairs, with its date: a downloaded file is recognised by the dates stamped in it |
| `34-machine-learning-comparator.R` | Development: a random forest fitted to each outcome, cross-validated by review (needs `ranger`) |
| `35-rule-simulation-study.R` | Simulation study of the calculation under REML and the three interval rules (same mechanisms as `17`) |
| `36-revman-reproduction.R` | Recomputes the analyses that used REML or HKSJ in the downloaded data packages and compares them with RevMan's own figures |
| `37-rule-effect-on-published.R` | What Cochrane's decision tree does to the significance of the meta-analyses as they stood in 2019. Validation and final reviews only with `--open-sealed`, after protocol 03 is registered |
| `lib-rule-evaluation.R` | Third paper: pieces shared by the two evaluations below (outcomes under each analysis, frozen comparators, measures) |
| `38-rule-evaluation.R` | Evaluation under REML and Cochrane's decision tree on one set, comparators frozen on development (protocol 03). Rehearsed on development; the sealed sets need `--open-sealed`. With `development --freeze` it records the checksums of the comparators in `frozen-comparators.csv`, which every later run of `38` and `39` must reproduce |
| `39-rule-out-of-time.R` | The same on the out-of-time cases of `23`: the 2019 analysis against the later published version (protocol 03, section 8b). `development` is the rehearsal; `sealed --open-sealed` evaluates validation and final-set reviews together and each apart |
| `40-version-pair-cases.R` | Cases from pairs of consecutive versions, the earlier one as the baseline: the pairs after 2019 (protocol 03, section 8c; development reviews as the rehearsal, the others with `--open-sealed`) and the prospective follow-up (`--follow-up`, section 8e) |
| `41-rule-version-pairs.R` | Evaluation on those cases, with the frozen comparators and no criterion attached; with fewer than 20 status changes only counts and mean predicted against observed |
| `42-prospective-versions.R` | Prospective follow-up: draws the list of versions published in a window after the registration, each with the version before it, and the data files still to download by hand. `--rehearsal` uses development reviews and the years already past |
| `43-hypothesis-assurance.R` | Development only: how often the hypotheses of protocol 03 would hold on sets of the size of the final set drawn from the development reviews, with the comparators cross-validated by review |
| `44-manuscript-figures-rule.R` | Third paper: figures and tables of `manuscript-03/`, from the saved results of `35`, `37`, `38`, `39` and `41`. Nothing is scored and no sealed set is opened |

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
