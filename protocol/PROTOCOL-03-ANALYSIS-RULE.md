# Protocol: the status-change probability under restricted maximum likelihood and Cochrane's interval rule

Status: **Version 1.0, frozen on 1 December 2026 for registration on OSF.**
No validation or final-set outcome under REML or the decision tree has been
computed, and no probability of the extension for those sets (section 12).

This file is registered on OSF together with its SHA-256. The method and the
analysis scripts are those of commit
`f42cb33e351ec0a97e397be7928f2fa07c1798d4` of the repository; the commit that
adds this frozen file changes no script. The sealed sets are opened only
after registration.

## 1. Background

`p_status_change()` gives, without simulation, the probability that adding new
studies of known size changes whether the confidence interval of a
meta-analysis excludes the null. It was built and evaluated for the analysis
RevMan 5 ran: DerSimonian-Laird heterogeneity and a Wald-type interval
(protocol 02; manuscript under review).

Cochrane has changed that analysis. RevMan now estimates the between-study
variance by restricted maximum likelihood (REML) by default, offers the
Hartung-Knapp-Sidik-Jonkman (HKSJ) interval, and its guidance recommends HKSJ
when the estimated between-study variance is above zero and there are more
than two studies, and the Wald-type interval otherwise ("the decision tree").
The evaluation of protocol 02 showed that the published probabilities do not
carry over: against the HKSJ outcome on the final set their AUC was 0.736 and
calibration failed in both directions.

This protocol evaluates an extension of the calculation to those analyses.
The generative model and its hyperparameters are those of the published
method, unchanged. What changes is the updated analysis that is followed:
REML, the HKSJ variance factor and its t quantile, and the switch of the
decision tree, each re-evaluated at every point of the numerical integral.

## 2. Objectives

1. **Primary.** Estimate the discrimination and calibration of
   `p_status_change(estimator = "REML", interval = "cochrane")` for a change
   of status when new studies are added, with the baseline and the update both
   analysed by REML and the decision tree, on reviews never used to develop
   the extension.
2. **Comparative.** Compare it with (a) a logistic model and (b) a random
   forest, each fitted to that outcome on development and frozen, and (c) the
   published method unchanged.
3. **Other analyses (secondary).** The same for REML with the Wald-type
   interval, REML with HKSJ in every analysis, and DerSimonian-Laird with HKSJ
   in every analysis.
4. **Out-of-time.** The same when the baseline is the meta-analysis published
   by November 2019 and the new studies are those of the version published
   afterwards (section 8b), and on pairs of versions both published after
   2019 (section 8c).
5. **Descriptive.** How often a meta-analysis that is significant under the
   RevMan 5 analysis is not significant under the decision tree, by number of
   studies (section 8d).
6. **Prediction interval (secondary, descriptive).** Discrimination and
   calibration of the same calculation for a change in whether the prediction
   interval reported by RevMan excludes the null.
7. **Prospective follow-up.** The same frozen code on the versions published
   in the 12 and 24 months after registration, reported separately
   (section 8e).

## 3. Data

- **Source.** The study-level data of the Cochrane Database of Systematic
  Reviews compiled by Schwab, Kreiliger and Held (`CDSR.RData`,
  <https://osf.io/xjv9g/>, CC-BY 4.0, reviews selected on 11 November 2019),
  as in protocol 02, with the same analysis scale.
- **Later versions.** The analysis data files of later versions of the same
  reviews, downloaded by hand by the author from the Cochrane Library. They
  are read locally and not redistributed; only code and aggregate figures are
  published. Reviews whose file cannot be obtained or read are counted.

## 4. Split

The split of protocol 02, unchanged: reviews are assigned by a hash of their
identifier to development (50%), validation (20%) and final (30%). For this
protocol the validation and final sets are both held out: no outcome under
REML or the decision tree has been computed outside development. Section 12
states what is already known about them from protocol 02.

## 5. Cases and outcome

- **Cases.** Those of protocol 02 (`analysis/02-build-cases.R`): each eligible
  meta-analysis with its most recent studies withdrawn at a cut and put back
  over a 5-year window; at least three existing studies and one new study.
  Development 8,251 cases; validation 3,166; final 5,181.
- **Outcome.** Change of status between the baseline and the updated
  meta-analysis, each analysed by REML and the decision tree at the 5% level:
  the interval excludes zero or it does not.
- **REML.** The global maximiser of the restricted likelihood over
  non-negative between-study variances (`reml_solve()`); "above zero" is
  strict.
- **HKSJ.** Variance factor not truncated at one, t quantile with (number of
  studies minus one) degrees of freedom, as RevMan computes it (reproduced on
  the 63 published analyses that use HKSJ,
  `analysis/36-revman-reproduction.R`).

## 6. Index method

`p_status_change(yi, sei, ni, n_new, outcome, estimator = "REML", interval =
"cochrane")` of the package at the registered commit, with the priors frozen
for the published method (`status_change_priors()`). Its inputs are the
existing studies and the sample sizes of the new ones. Nothing is fitted to
any outcome of this protocol. The evaluation scripts call its twin in
`analysis/lib-analysis-rule.R`, which also gives the prediction interval; the
two agree to 1e-10 on the six analyses (checked in `analysis/31`).

## 7. Comparators

Fitted on all development cases to each outcome, then frozen
(`analysis/lib-rule-evaluation.R`). The models are refitted in every run with
a fixed seed; checksums of their predictions on the development cases are
recorded in `analysis/frozen-comparators.csv`, with the versions of R and of
`ranger`, at the registered commit, and `analysis/38` and `analysis/39` fit
and check every comparator before any case is evaluated, and stop if a fit
does not reproduce them. The checksums are recorded for the last time just
before registration, in the environment in which the sealed sets are opened:

1. **Logistic model**: distance of the baseline to the critical value on the
   normal and the t scale, which interval the baseline used, its status, their
   interactions, log growth in participants, log number of new and of existing
   studies.
2. **Random forest** (`ranger`, 1,000 trees, probability forest, minimum node
   size 20, fixed seed) on 22 variables computable before extraction: the
   baseline (size, estimate, heterogeneity, both distances, statuses) and the
   new studies by size only.
3. **Published method**: `p_status_change()` with its defaults
   (DerSimonian-Laird, Wald-type), unchanged.
4. **Closeness**: minus the distance of the baseline to the critical value of
   the rule, as the minimal reference.

## 8. Measures

Those of protocol 02, section 8: area under the ROC curve overall and by
direction; decile error; calibration-in-the-large by direction; decile table
by direction; Brier score; share of all status changes captured when 10%, 20%
or 30% of the portfolio is updated, for the index method and every
comparator. The logistic calibration slope by direction is given for
completeness, with probabilities kept between 0.0001 and 0.9999.

## 8b. Out-of-time: the 2019 analysis against the later version

The design of protocol 02, section 8d, with the outcome of section 5 of this
protocol. Cases are those of `analysis/23-out-of-time-cases.R`, whose matching
rules were written before any outcome was seen and are unchanged; the script
now also stores the effects of the new studies. It refuses to overwrite
stored cases that it does not reproduce column by column. `analysis/39`
checks that the cases are those stored with the scores of protocol 02 (same
cases, same values in every shared column) and that the added effects
reproduce the updated analyses stored with them. A case is excluded if either
outcome cannot be computed.

- **Reviews.** Validation reviews (234 cases from 72 reviews, files on disk)
  and final-set reviews (343 cases from 90 reviews, files on disk). H5 is
  decided on the two together (577 cases from 162 reviews); each is also
  reported apart, with no criterion attached.
- **Primary outcome ("as modelled").** Baseline studies plus the new studies.
- **Secondary outcome ("as published").** The whole later analysis, with the
  corrections and removals made to studies already in the review. Reported
  with no criterion attached.
- **Run.** `analysis/23-out-of-time-cases.R --open-final` (rebuilds the cases
  of final-set reviews so that they carry the effects of the new studies; no
  outcome summary), then `analysis/39-rule-out-of-time.R sealed
  --open-sealed`, once: it evaluates the two sets together and each apart in
  the same run.

## 8c. Out-of-time: pairs of versions both published after 2019

Neither version is in the 2019 data, so both are read from Cochrane's files.

- **Pairs.** `analysis/post-2019-pairs.csv`: 161 pairs of consecutive versions
  from 137 reviews, listed from publication records only.
- **Which file is which version.** The files do not state their version
  reliably (the newer data packages carry no DOI, and the DOI of a RevMan 5
  file is sometimes that of the version before), so a file is recognised by
  the dates stamped in it (`file_version()` in `analysis/lib-out-of-time.R`):
  it is the version published within 30 days of the latest date in the file;
  failing that, the version in force on that date, unless the next version
  came out 31 to 180 days later, when the file is left undetermined. A
  RevMan 5 file with no date of modification is the only version published
  in the month of the issue it says it is to be cited with; with none or
  several, undetermined. Exact copies count once; two different files
  recognised as one version are both left out; a version whose file was
  downloaded for protocol 02 keeps that file. A pair without a recognised
  file for either version gives no case and is counted. The rule was set on
  files of development reviews: on the 340 downloaded for protocol 02, whose
  version is known, it is right in 338 and leaves 2 undetermined (26 of the
  340 are recognised by the issue). `analysis/33-post-2019-pairs.R` repeats
  that check and stops if the rule gives a wrong version.
- **Rules.** Those of section 8b, with the earlier version of the pair in
  place of the 2019 analysis: effects of both versions recomputed with one
  recipe; each earlier meta-analysis with three or more studies matched by
  study name to the later analysis of the same type that retains most of its
  studies, at least 80% retained, a single candidate, each later analysis
  used once; a case is a matched pair with at least one new study. The code
  is that of section 8b, moved to `analysis/lib-out-of-time.R` with its rules
  unchanged so that both designs share it; after the move `analysis/23`
  reproduces the cases stored by protocol 02.
- **Rehearsal.** The reading and matching were written and rehearsed on the
  pairs of development reviews only (70 pairs; section 12), and are committed
  before any study data of a pair of a validation or final-set review are
  read. A change of rule after that is a deviation.
- **Evaluation.** Pairs of validation and final-set reviews (91 pairs), the
  two sets together, once: `analysis/40-version-pair-cases.R --open-sealed`,
  then `analysis/41-rule-version-pairs.R sealed --open-sealed`. For the
  primary analysis and the three secondary analyses of section 2, and both
  outcomes of section 8b: the counts of pairs (by what
  became of each), cases and status changes; the mean predicted probability
  against the observed frequency, with its interval; and, when there are at
  least 20 status changes, the measures of section 8. With fewer, only the
  counts and the mean predicted against observed. Few cases are expected (the
  rehearsal gave 101 from 70 pairs), so the intervals will be wide; the
  result is reported with no criterion attached.

## 8d. Descriptive: what the decision tree does to published results

Every meta-analysis of the validation and final-set reviews with two or more
studies and no repeated study, analysed with DerSimonian-Laird and Wald, with
REML and the decision tree, and with REML and HKSJ throughout
(`analysis/37-rule-effect-on-published.R --open-sealed`). Reported: the share
of significant results that are not significant under the tree, and the
reverse, overall and by number of studies and type of outcome. No hypothesis.

## 8e. Prospective follow-up

A commitment registered with this protocol and reported apart from the paper,
which does not wait for it.

- **Cut-offs.** Two: 12 and 24 months after the date of registration. A
  window runs from the day after registration to the same calendar date 12 or
  24 months later, inclusive. The windows are cumulative: the second report
  covers every version of the first and those of the second year, and gives
  the second year apart as well.
- **List of versions.** The publication records used for section 8c,
  refreshed no earlier than 60 days after each cut-off to allow for late
  indexing (`analysis/42-prospective-versions.R`). A version belongs to a window by
  its date of publication in those records. The list, with the date it was
  drawn, is committed before any file of the window is read.
- **Eligible versions.** Every version with a new DOI of a review that is in
  the 2019 data, published inside the window; protocols and withdrawn reviews
  (a record whose title begins with "WITHDRAWN") are not versions. About 100 such versions a year were published in 2024 and
  2025. A version enters whether or not it added studies: those that give no
  case (no analysis matched, no new study in any matched analysis, file not
  obtained, file unreadable) are counted by reason.
- **Baseline.** The version immediately before it. When that is the version
  in the 2019 data, the baseline is taken from those data with the rules of
  section 8b; otherwise from its own data file with the rules of section 8c.
  The data files are downloaded by hand by the author.
- **Several versions of one review in a window.** Each consecutive pair is
  evaluated; the cases of a review are resampled together, as in section 9.
- **Groups.** Validation and final-set reviews together are the result of the
  follow-up. Development reviews are reported apart, since their 2019 data
  were used to design the extension.
- **What is reported.** The primary analysis only (REML and the decision
  tree), for the index method and the four comparators of section 7, against
  the outcome as modelled and, apart, as published: the counts of versions,
  cases and status changes; the mean predicted probability against the
  observed frequency, with its interval; and, when the group and outcome
  reported have at least 20 status changes, the AUC with its interval, its
  differences with the comparators, and predicted against observed by fifths.
  With fewer than 20 status changes only the counts and the mean predicted
  against observed are given. No criterion is attached to any figure. With
  about 100 versions a year, half of them of validation or final-set reviews,
  a cut-off may well stay below 20 status changes: it is then reported as
  counts.
- **Code.** The package and the scripts at the registered commit, with the
  comparators frozen as in section 7. Nothing is refitted or changed. If
  Cochrane changes the format of its data files so that the reader at the
  registered commit fails, only the reader may be changed: the change is
  committed and reported as a deviation, and the versions it concerns are
  flagged. The matching rules, the outcome and the method stay as registered.
- **Run.** `analysis/42-prospective-versions.R <date of registration>
  <cut-off>` draws the list: it refuses a date of registration earlier than
  this protocol (1 December 2026), refuses to run before the 60 days have
  passed or with records last written before them, and never draws a list
  twice. The
  list and the records it was drawn from are committed; the files are then
  downloaded; then `analysis/40-version-pair-cases.R --follow-up <cut-off>`
  and `analysis/41-rule-version-pairs.R follow-up-<cut-off>`, both from a
  clean commit. Files are recognised as in section 8c. The three steps were
  rehearsed on development reviews, with the versions published since
  November 2019 as if they were a window (section 12).
- **Report.** An addendum to this registration on OSF within six months of
  each cut-off, whatever the result. The paper states the commitment and, if
  a cut-off has passed by then, its result.

## 9. Analysis

- **Scripts**, at the registered commit and rehearsed on development only
  (section 12): `analysis/38-rule-evaluation.R` for sections 5 to 8 and 11
  and for H1 to H4; `analysis/39-rule-out-of-time.R sealed` for section 8b
  and H5; `analysis/40-version-pair-cases.R` and
  `analysis/41-rule-version-pairs.R` for sections 8c and 8e;
  `analysis/37-rule-effect-on-published.R` for section 8d. Each refuses the
  validation and final sets without `--open-sealed`. The runs of the
  follow-up take no such flag: they read only versions published after this
  protocol, from a committed list, and refuse a list that reaches further
  back.
- Point estimates on all cases of each set.
- 95% confidence intervals by bootstrap of whole reviews (2,000 resamples,
  percentile method, seed fixed in the script). Differences between methods
  are bootstrapped jointly on the same resamples.
- The final set is the primary evaluation. The validation set is opened in
  the same session and reported beside it as a replication, with no criterion
  attached: the hypotheses are decided on the final set alone, and a
  disagreement between the two sets is reported as found.
- The sealed sets are opened from a checkout of the registered commit with no
  uncommitted change; the scripts refuse otherwise and store the commit with
  their output.
- A case for which an outcome or a probability cannot be computed is excluded
  from every method, listed and counted. Nothing is changed to recover it. A
  worker process that dies is not a failed case: the script stops, excludes
  nothing and is run again.
- Every integrity check, the comparison of the comparators with the frozen
  ones included, runs before any result is printed. If one stops a script, it
  has produced no result: the cause is corrected and reported as a deviation.
- No hyperparameter, grid, feature, comparator or threshold is changed after
  a sealed set is opened. Any departure is reported as a deviation.

## 10. Hypotheses and criteria

For the primary analysis (REML and the decision tree); H1 to H4 on the final
set:

- **H1 (discrimination).** The AUC of the index method exceeds that of the
  logistic model: the 95% interval of the difference lies wholly above zero.
- **H2 (calibration).** Decile error over all cases below 0.03, and
  calibration-in-the-large within 3 percentage points in each direction
  (point estimates, as in protocol 02).
- **H3 (published method).** The AUC exceeds that of the published method,
  scored against the same outcome, by more than 0.05: the 95% interval of the
  difference lies wholly above 0.05.
- **H4 (secondary: machine learning).** The AUC exceeds that of the random
  forest: the 95% interval of the difference lies wholly above zero.
- **H5 (secondary: out-of-time, section 8b).** On validation and final-set
  reviews together, on the outcome as modelled, the AUC exceeds that of the
  logistic model (interval wholly above zero) and the mean predicted
  probability is within 3 percentage points of the observed frequency.

H1 to H3 are the primary hypotheses. Each is assessed on its own interval or
thresholds, with no adjustment: the extension is said to be supported only if
the three hold, which cannot be more likely than any one of them holding. H2
is a criterion on point estimates, as in protocol 02, not a test. H4 and H5
are secondary. The result is reported whatever it is.
If H1 or H4 fails, the paper reports that a calculation fitted to no outcome
matches a fitted model, with the interval. If H2 fails in one direction, that
is stated in the abstract.

## 11. Sensitivity analyses

Pre-specified, on the final set, for the primary analysis, nothing refitted:

1. Outcome with the HKSJ variance factor truncated at one, which some
   software applies. The calculation does not truncate.
2. By outcome type (binary, other).
3. One new study; several; several with sizes within, and beyond, a factor of
   five (where the calculation is exact, and where it is most approximate).
4. At least five existing studies.
5. Randomised trials only.

## 12. What has already been seen

- **Development set.** Used freely to build the extension. REML with the
  decision tree, 8,251 cases, 1,177 changes: AUC 0.893 (0.884 to 0.901);
  logistic model cross-validated by review 0.853, difference 0.040 (0.032 to
  0.047); random forest cross-validated by review 0.869, difference 0.023
  (0.017 to 0.029); published method 0.768, difference 0.124 (0.112 to
  0.137, `analysis/38`); decile error 0.014;
  calibration-in-the-large +0.016 (gain) and -0.004 (lose); calibration
  slope 0.93 and 0.90. REML with HKSJ
  throughout 0.903; REML with Wald 0.879; DerSimonian-Laird with HKSJ 0.903.
  Prediction interval: AUC 0.865 to 0.889, with under-prediction of about 4
  points in the "lose" direction.
- **Calculation against its own model.** Exact simulation on 400 development
  cases: mean absolute difference 0.002 to 0.003 with one new study, 0.005 to
  0.006 with several, up to 0.015 on average when the largest new study is
  more than 15 times the smallest (`analysis/32`).
- **Simulation study.** 198 scenarios of 600 replicates, the mechanisms of
  protocol 02 (`analysis/35-rule-simulation-study.R`). Decision tree, by
  mechanism (means over its scenarios): AUC 0.881 to 0.958; mean predicted
  minus observed -0.009 to +0.020; decile error 0.022 to 0.032. Worst single
  scenarios: +0.078 (true effect zero) and -0.060 (new studies four times
  larger). With 6 or 10 new studies: decile error 0.045 and 0.046, AUC 0.879
  and 0.869. The published method against the same outcome: AUC 0.783 to
  0.886; the extension has the better Brier score in 197 of 198 scenarios.
  Largest Monte Carlo standard error of an observed frequency: 0.020. With
  600 replicates a decile holds 60, so the decile error of a perfectly
  calibrated method is itself about 0.02: these decile errors are upper
  bounds, not estimates of miscalibration. The method was not changed after
  this run.
- **Rehearsals on development.** `analysis/38` (comparators scored on the
  cases they were fitted to, so only the mechanics are informative) and
  `analysis/39` on the 600 out-of-time cases of 173 development reviews: AUC
  0.876 (0.837 to 0.912), logistic 0.837, forest 0.859, published method
  0.762; difference with the logistic model 0.039 (0.010 to 0.068), with the
  forest 0.017 (0.000 to 0.034); mean predicted minus observed -0.004;
  calibration slope 0.93 (gain) and 0.54 (lose, 184 cases with 15 status
  changes).
- **How often the hypotheses would hold.** Development only
  (`analysis/43-hypothesis-assurance.R`): 1,000 sets of 941 reviews, the
  number in the final set, drawn with replacement from the development
  reviews, with the logistic model and the forest cross-validated by review.
  H1, H3 and H4 held in every set; H2 in 99.7%. When the development reviews
  are resampled first, so that the uncertainty of the development values
  counts, H2 held in 96.7%. The "gain" direction is the narrow one
  (+0.016 against a threshold of 0.03): moved by +0.007, as it moved between
  development and final set for the published method in protocol 02 (+0.016
  to +0.023), H2 held in 92.3% and 85.8% of the sets. That the calculation
  under REML would move as the published method did is an assumption. No
  hypothesis, threshold or part of the method was changed after this run.
- **RevMan.** 147 data packages of later versions were read to reproduce
  RevMan's REML, HKSJ and prediction interval (`analysis/36`): 101 of
  development reviews and 46 of validation reviews. Seven packages use REML
  or HKSJ in some analysis, all of development reviews, so the 98 analyses
  recomputed, and the 21 HKSJ analyses with a variance factor below one that
  show RevMan does not truncate it, come from development reviews only. In
  the packages of validation reviews only the fields that record the method
  of each analysis were used; none uses REML or HKSJ. No status and no change
  of status was computed.
- **Effect of the tree on published results.** Development reviews only:
  1,218 of 5,159 significant meta-analyses with three or more studies are not
  significant under the tree (23.6%).
- **Validation and final sets, from protocol 02.** Their cases exist and were
  scored with the published method. Known: the outcome with
  DerSimonian-Laird and HKSJ in every analysis (final set: 793 changes in
  5,181 cases; 38% of the significant baselines were not significant under
  HKSJ), and the performance of the published method against it (validation:
  AUC 0.747, calibration +0.071 and -0.137; final: AUC 0.736, +0.070 and
  -0.151). Not computed for either set: any outcome under REML or the
  decision tree, any probability of the extension, any comparator of
  section 7.
- **Out-of-time cases of validation and final-set reviews.** Built and scored
  for protocol 02 with the published method and the Wald outcome. The case
  table of validation reviews was rebuilt for this protocol to store the
  effects of the new studies, and compared with the copy stored by protocol
  02: same cases, same values. No outcome was computed.
- **Pairs after 2019.** Listed from publication records. Rehearsal on the
  pairs of development reviews (`analysis/40`, `analysis/41`), run twice as
  files were downloaded. Second run: of 70 pairs, 61 had both files
  recognised and 19 gave cases, 101 in all (16 from each of two reviews),
  with 8 status changes under the decision tree: too few for an AUC. Mean
  predicted minus observed +0.148 (0.037 to 0.250): the calculation predicted
  more changes than occurred (22.9 against 8). One review accounts for 6.6 of
  the changes predicted and for none of those observed: nine of its cases are
  one analysis that it lists nine times, close to the critical value
  (probability 0.60) and unchanged by a new study in the opposite direction.
  First run, with 55 pairs: 75 cases, 5 changes, +0.174 (0.023 to 0.283). The
  method was not changed after either run. Of the files of pairs of validation
  and final-set reviews downloaded so far, only the dates stamped in them
  were read, to tell their version; no study data.
- **Runner of the follow-up.** Rehearsed on development reviews with every
  version published from 12 November 2019 as if that were the window (the
  publication records end on 6 August 2026): 553 versions, 183 with cases,
  662 cases. They are the 600 of the rehearsal of `analysis/39`, reproduced
  exactly by the shared code, and 62 whose baseline was read from a file, the
  path that most versions of the real follow-up will take. AUC 0.858 (0.812 to 0.898); mean
  predicted minus observed +0.013 (-0.015 to 0.044). A first run, with fewer
  files downloaded, gave 652 cases and an AUC of 0.855.

## 13. Limitations fixed by design

- The outcome is a change of statistical significance, not of the review's
  conclusions. A check on development found no usable link between the two
  (`analysis/30-conclusion-feasibility.R`); the paper makes no claim about
  conclusions.
- The validation and final sets were opened for protocol 02. They are held
  out for the extension, not untouched: section 12 states what was known.
- Few published reviews have adopted REML or HKSJ so far (7 of 78 data
  packages that record the method). The outcome is the analysis the guidance
  recommends, applied by us to every meta-analysis.
- With several new studies of unequal size the calculation is approximate;
  the size of the error is reported (sections 11 and 12).
- The method predicts the effect of adding studies, not of corrections to
  studies already in a review.
- Cochrane reviews of interventions only; retrospective cuts. Three open
  collections of meta-analyses from outside Cochrane were examined for an
  external validation and none could be used: one has no study sizes
  (Salcher-Konrad et al., doi:10.5281/zenodo.4958221), one holds 16
  meta-analyses with the effect, the size and the year of each study (the R
  package `metadat` 1.6.0), and one publishes results per meta-analysis, not
  studies (Fanelli et al., doi:10.1073/pnas.1618569114).

## 14. Reporting and openness

- TRIPOD statement for prediction-model validation.
- Code, protocol and derived tables public at submission; the source data are
  already public; Cochrane's files are not redistributed.
- Preprint at submission.
- Use of AI assistance in coding, analysis and drafting is disclosed in the
  manuscript, with the author responsible for all content.
