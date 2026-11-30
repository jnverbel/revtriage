# Protocol: evaluation of the study-level status-change probability on a sealed set of Cochrane reviews

Status: **Version 1.0, frozen on 29 November 2026 for registration on OSF.**
Supersedes `PROTOCOL-01-PROSPECTIVE.md` (v0.1), whose design required dual
human adjudication and is not feasible for this project.

This file is registered on OSF together with its SHA-256. The method and the
analysis scripts are those of commit
`01cc137a0ac4056f9a4aec1449bbbc5c0b3c5092` of the repository. The sealed set
is opened only after registration.

## 1. Background

Sutton et al. (2009) proposed to prioritise review updates by the probability
that the new studies, known only by their sample sizes, change the statistical
significance of the main meta-analysis. They computed it by simulation with a
fixed heterogeneity variance and assessed it on 12 reviews. Takwoingi et al.
(2013) fitted a prediction equation (weight ratio and number of new studies)
on 65 reviews and reported an apparent AUC of 0.72. Langan et al. (2012) gave
a graphical version restricted to one new study. None of these has been
evaluated at scale, for both directions of change, or for calibration.

`p_status_change()` computes the same quantity without simulation. It enters
the existing meta-analysis study by study, integrates over the uncertainty of
the heterogeneity variance, shrinks the expected effect of future studies
towards the null, allows for discordant new evidence, and follows the
re-estimation of the heterogeneity in the updated analysis.

## 2. Objectives

1. **Primary.** Estimate the discrimination and calibration of
   `p_status_change()` for a change in the significance status of a
   meta-analysis when new studies are added, on reviews never used in its
   development.
2. **Comparative.** Compare it with (a) a logistic model on simple
   pre-extraction features, (b) the equation of Takwoingi et al. (2013), and
   (c) the earlier summary-level formula.
3. **Secondary: shelf life.** Estimate how well the probability of a status
   change within 2, 5 and 10 years can be given at the time a review is
   published, without any search, by predicting the arrival of new studies
   from the history of the meta-analysis (section 8b).
4. **Usefulness.** Quantify the status changes captured when only a fixed
   share of a portfolio can be updated.
5. **Secondary: changes other than significance.** Estimate how well the same
   calculation, with nothing refitted, gives the probability of a material
   shift of the estimate, of a sign reversal, and of an updated estimate
   outside the original confidence interval (section 8c).
6. **Out-of-time.** Estimate the discrimination and calibration of
   `p_status_change()` when the existing meta-analysis is the one published by
   November 2019 and the outcome comes from the version of the same review
   published afterwards, on final-set reviews (section 8d).

## 3. Data

- **Source.** Study-level data of the Cochrane Database of Systematic Reviews
  compiled by Schwab, Kreiliger and Held: `CDSR.RData`, <https://osf.io/xjv9g/>,
  CC-BY 4.0, reviews selected on 11 November 2019. The file is downloaded by
  `analysis/01-download.R` and checked against a pinned SHA-256.
- **Analysis scale.** The study effect is `effect.t * effect.se` (log odds
  ratio for binary outcomes, standardised mean difference for continuous
  outcomes, generic inverse-variance estimate otherwise).
- **Study eligibility.** Finite effect and standard error, known publication
  year, at least 2 participants.
- **Review dates** (needed only for the secondary objective). Publication date
  of the review version current on 11 November 2019, from PubMed / Europe PMC
  metadata (`analysis/01b-review-dates.R`).

## 4. Split

Reviews are assigned by a hash of the review identifier
(`sha256("revtriage-split-v1:" + id)` modulo 100): 50% development, 20%
validation, 30% final. All meta-analyses of a review fall in the same set. The
final set has not been built: `analysis/02-build-cases.R` writes it only with
`--open-final`.

## 5. Cases and outcome

- **Unit.** One meta-analysis (review, comparison, outcome). Meta-analyses
  listing the same study more than once are excluded.
- **Cut.** A year chosen by hash among the eligible years of the meta-analysis:
  at least 3 studies published up to the cut and at least one in the following
  5 years. Studies up to the cut are the existing review; studies in the
  following 5 years are the update.
- **Outcome.** Change of significance status: whether the 95% Wald interval of
  the DerSimonian-Laird random-effects estimate excludes the null before and
  after adding the new studies. It is computed, not judged.
- **Direction.** "Gain" when the existing interval includes the null, "lose"
  when it excludes it.

## 6. Index method

`p_status_change()` as in commit `01cc137a0ac4056f9a4aec1449bbbc5c0b3c5092`,
with the hyperparameters returned by `status_change_priors()` and the grid in
`STATUS_GRID`. Inputs per case: effect, standard error and sample size of each
existing study; sample sizes of the new studies; outcome type (binary for
dichotomous and individual-patient-data outcomes, other otherwise). No
quantity of the final set enters the method.

How the hyperparameters were obtained (development reviews only):

- Beta prior on the true I-squared: marginal likelihood of Cochran's Q of the
  existing meta-analyses, by outcome type.
- Normal mixture on the signal-to-noise ratio: fitted to the z values of the
  existing meta-analyses, by outcome type.
- Discordant-evidence tail: maximum likelihood on the pooled estimate of the
  new studies. This is the only hyperparameter that uses post-cut data, and it
  uses the effect of the new studies, not the outcome.

## 7. Comparators

1. **Simple logistic model**, fitted on development and frozen: distance of
   |z| from the critical value, existing status, their interaction, log growth
   in participants, log number of new studies, log number of existing studies.
2. **Takwoingi et al. (2013)**, published coefficients:
   `logit(p) = 0.1207 + 0.4101 log(weight ratio) + 0.1836 (number of new
   studies)`, with the weight ratio computed from sample sizes (the information
   available before extraction). Its intercept reflects a sample with 62%
   changes, so only its discrimination is compared.
3. **Summary-level formula** (`analysis/05-integrated-formula.R`, variant
   `uniform`), which has no fitted parameter.
4. **Closeness to the threshold alone** (negative distance of |z| from the
   critical value), as the minimal reference.

## 8. Measures

- **Discrimination.** Area under the ROC curve, overall and by direction.
- **Calibration.** (a) Decile error: mean absolute difference between mean
  predicted probability and observed frequency over ten equal-size groups.
  (b) Calibration-in-the-large by direction: mean predicted minus observed.
  (c) Decile table by direction. The logistic calibration slope is reported
  for completeness only: in development it depended strongly on how
  probabilities near zero were clipped (0.64 with a floor of 1e-4, 0.89 with
  1e-2, for the same predictions).
- **Overall accuracy.** Brier score.
- **Usefulness.** For a portfolio in which only 10%, 20% or 30% of the
  meta-analyses can be updated, the share of all status changes captured when
  ranking by each method, against ranking at random and against the best
  possible ranking. Reported for the index method and every comparator.

## 8b. Shelf life (secondary)

- **Cases.** One per meta-analysis, with the cut at any calendar year from the
  year of its third study to the year before publication of the review minus
  the horizon; meta-analyses that received no new study are kept. Reviews with
  a placeholder publication date, or published before their own latest study,
  are excluded.
- **Arrival model.** Negative binomial regression for the number of new
  studies within the horizon on: studies in the last 5 and 10 years, years
  since the latest study, age of the meta-analysis, number of existing studies,
  studies of the whole review in the last 5 years, and calendar year. Fitted
  on development and frozen.
- **Probability.** Sum over the predicted number of new studies (1 to 8, the
  last absorbing the tail) of `p_status_change()` with that many studies. Their
  sizes are the quantiles of the existing sizes times a growth factor (median
  ratio of the median size of new to existing studies, by horizon), estimated
  on development and frozen.
- **Reference points.** Closeness to the threshold alone (no search) and
  `p_status_change()` with the true sizes of the new studies (with search).
- **Measures.** As in section 8, for horizons of 2, 5 and 10 years.

## 8c. Changes other than significance (secondary)

A change of significance is one reading of the updated analysis. The integral
of `p_status_change()` gives the joint distribution of the updated estimate
and its standard error, and `p_update_changes()` reads it for other events.
Model, hyperparameters and grid are those of section 6; nothing is fitted to
these events.

- **Cases.** Those of section 5.
- **Events**, all on the DerSimonian-Laird estimate and computed, not judged:
  1. *Shift.* The estimate moves by at least 50% of its existing size (the
     quantitative signal of Shojania et al. 2007, without its significance
     part).
  2. *Reversal.* The estimate changes sign.
  3. *Outside the original interval.* The updated estimate falls outside the
     95% interval of the existing analysis.
  4. *Any signal.* Change of significance status or shift (the quantitative
     signal of Shojania et al. 2007).
- **Comparator.** For each event, a logistic model fitted on development and
  frozen: the features of the simple model of section 7 plus `log(1 + |z|)`
  and the I-squared of the existing analysis. Unlike the index method, it is
  fitted to each event.
- **Measures.** As in section 8, per event, with the intervals of section 9;
  the difference in AUC with the comparator is bootstrapped jointly.
- **Status.** Descriptive. No hypothesis is attached, and H1 to H3 do not
  depend on it. The event "outside the original interval" is rare (about 2%
  in development), so its estimates will be imprecise; this is reported, not
  remedied.

## 8d. Out-of-time evaluation on final-set reviews

Sections 5 to 8c withdraw the most recent studies of a 2019 meta-analysis and
put them back. Here nothing is withdrawn: the existing analysis is the one
published by 11 November 2019 and the new studies are those of a version
published after that date. The same design was run, unplanned, on development
and validation reviews before registration (section 12); this section plans
its repetition on reviews that nothing has touched.

- **Reviews.** Every final-set review with a version published after the cut
  of the data, listed after registration from the publication records already
  used for section 8b (`analysis/out-of-time-sample-final.csv`).
- **Later versions.** The analysis data files of the latest version, obtained
  by hand by the author from the Cochrane Library. They are read locally and
  not redistributed; only code and aggregate figures are published. Reviews
  whose file cannot be obtained or read are counted and reported.
- **Matching and cases.** The rules written in `analysis/23-out-of-time-cases.R`
  at the registered commit, unchanged: effects of both versions recomputed
  from the raw data with one recipe; each 2019 meta-analysis with three or
  more studies matched by study name to the later analysis of the same type
  that retains most of its studies, with at least 80% retained, a single
  candidate, and each later analysis used once; a case is a matched pair with
  at least one new study.
- **Index method and comparators.** The index method of section 6 and
  comparators 1, 2 and 4 of section 7, frozen. The inputs are the 2019 studies
  and the sample sizes of the new studies.
- **Primary outcome ("as modelled").** Change of significance status between
  the 2019 analysis and the analysis of its studies plus the new ones.
- **Secondary outcome ("as published").** The same change computed on the
  whole later analysis, including the corrections and removals the authors
  made to studies already in the review. The method does not model such
  edits; before registration it fell short by 3.5 percentage points on this
  outcome. It is reported, with no criterion attached.
- **Measures and intervals.** Those of sections 8 and 9. The events of section
  8c are reported descriptively.
- **Run.** `analysis/22` to `24` with `--open-final`, once, after the files
  are complete. No rule is changed after any outcome is computed.
- **Pooled estimate.** The same measures on development, validation and
  final-set reviews together are reported as a secondary, more precise
  estimate, labelled as partly unplanned.

Precision. Before registration, 470 reviews gave 834 cases from 245 reviews.
The final set holds 30% of the reviews, so about a hundred reviews with cases
are expected. At that size the interval of an AUC difference is wide: on the
72 validation reviews the difference with the simple model was 0.048 (-0.003
to 0.107). The decile error is not used as a criterion here: with 834 cases a
perfectly calibrated method gives 0.022 on average and up to 0.033 in 95% of
samples.

## 9. Analysis

- **Scripts**, at the registered commit and rehearsed on the validation set
  (section 12): `analysis/25-final-evaluation.R final` for sections 7, 8, 8c,
  10 and 11; `analysis/26-shelf-life-evaluation.R final` for section 8b, once
  per horizon; `analysis/22` to `24` with `--open-final` for section 8d.
- Point estimates on all final-set cases.
- 95% confidence intervals by bootstrap of whole reviews (2,000 resamples,
  percentile method, seed fixed in the script).
- Differences between methods are bootstrapped jointly on the same resamples.
- No hyperparameter, grid, feature or threshold is changed after the final set
  is opened. Any departure is reported as a deviation.

## 10. Hypotheses and criteria

- **H1 (discrimination).** The AUC of `p_status_change()` exceeds that of the
  simple logistic model: the 95% interval of the difference excludes zero.
- **H2 (calibration).** Decile error below 0.03, and calibration-in-the-large
  within 3 percentage points in each direction.
- **H3 (prior work).** The AUC exceeds that of the Takwoingi equation by at
  least 0.15.

- **H4 (out-of-time, section 8d).** On the primary outcome of section 8d, the
  AUC of `p_status_change()` exceeds that of the simple logistic model (the 95%
  interval of the difference excludes zero), and calibration-in-the-large is
  within 3 percentage points.

H1 to H3 are the primary hypotheses; H4 is secondary, and section 8d states
its limited precision in advance.

The result is reported whatever it is. If H1 fails, the paper reports that a
parameter-free calculation matches a fitted model, with the interval. If H2
fails in one direction, that is stated in the abstract.

## 11. Sensitivity analyses

Pre-specified, on the final set, without refitting anything:

1. Outcome defined with the Hartung-Knapp-Sidik-Jonkman interval instead of
   the Wald interval. The method is built for the Wald interval, so this
   measures how far its probabilities carry over; no agreement is expected.
2. Update window of 3 and of 10 years instead of 5: cases rebuilt with that
   window, the models frozen on the 5-year development cases.
3. At least 5 existing studies instead of 3.
4. By outcome type (binary, other) and by number of new studies (one, several).
5. Randomised trials only: cases in which every study, existing and new, is
   flagged as a randomised trial in the source data.

## 12. What has already been seen

Stated so that the evidential status of each figure is clear.

- **Development set (50% of reviews).** Used freely over eight rounds to
  design the method and estimate its hyperparameters.
- **Validation set (20%).** Consulted repeatedly for the earlier
  summary-level formula. For the study-level method it was scored once, after
  the model and its hyperparameters were frozen: AUC 0.889 (0.872 to 0.905),
  difference with the simple model 0.026 (0.013 to 0.039), Brier 0.081,
  decile error 0.015, calibration-in-the-large +0.008 (gain) and +0.025 (lose).
  A first run of that script returned an all-zero column because of a
  parameter-loading error; it carried no information and was corrected.
- **Shelf life and usefulness.** Explored on development only (AUC 0.84,
  0.84 and 0.81 at 2, 5 and 10 years, decile error at most 0.011, after one
  revision of the assumed size of future studies; 67% of status changes
  captured when updating 20% of the portfolio). On validation only in the
  rehearsal below.
- **Changes other than significance.** Explored on development only
  (`analysis/20-material-change.R`, 8,251 cases). AUC of the index method
  against the comparator fitted to each event: shift 0.881 against 0.872,
  reversal 0.903 against 0.889, outside the original interval 0.746 against
  0.681, any signal 0.850 against 0.835. Observed and mean predicted
  frequency: 30.8% and 33.6%, 8.5% and 10.5%, 1.7% and 2.2%, 40.4% and 43.2%.
  Decile error at most 0.030. Over-prediction in all four. The comparator was
  chosen after a first, weaker one had been tried. On validation only in the
  rehearsal below.
- **Update policy.** Explored on development only
  (`analysis/21-update-policy.R`): ranking by shelf life, the top 20% of
  meta-analyses holds 67%, 65% and 57% of the status changes at 2, 5 and 10
  years.
- **Simulation study.** 198 scenarios (`analysis/17-simulation-study.R`: 144
  first, then 54 with selected baselines, rare events and 6 or 10 new
  studies); the method was not changed after it.
- **Out-of-time check.** Not planned here and run before registration: 834
  meta-analyses of 245 development and validation reviews, as published by
  November 2019, against the version published afterwards
  (`analysis/22` to `24`). The files arrived in two batches and the first
  (475 cases) was scored before the second was downloaded. All cases: AUC
  0.870 (0.839 to 0.900), difference with the simple model 0.057 (0.031 to
  0.086), mean predicted minus observed -0.020. Second batch alone: AUC 0.871,
  difference 0.061 (0.013 to 0.114). With the later analysis as published,
  edits included: AUC 0.849 and -0.035 (-0.061 to -0.012).
  The matching rules were written before any outcome was computed.
- **Rehearsal of the final scripts on validation.** `analysis/25` and `26`
  were written after everything above and run once each on the validation
  set, to check that they work; the method, the comparators and this protocol's
  criteria were not changed afterwards. The primary figures reproduce the
  validation pass above. Seen for the first time on validation: usefulness
  (43%, 68% and 85% of the changes in the top 10%, 20% and 30%; simple model
  41%, 67% and 81%); the events of section 8c (AUC 0.878, 0.901, 0.798 and
  0.859 for shift, reversal, outside the interval and any signal, each above
  its fitted comparator, with over-prediction of 0 to 3 points); shelf life
  (AUC 0.848, 0.811 and 0.788 at 2, 5 and 10 years, decile error at most
  0.014, mean predicted minus observed +0.003, +0.001 and -0.012); and the
  sensitivity analyses of section 11. In these the difference with the simple
  model stayed between 0.015 and 0.033, with an interval reaching zero for
  "at least 5 existing studies" and "randomised trials only". With the
  Hartung-Knapp-Sidik-Jonkman outcome the AUC fell to 0.747 against 0.742 for
  the simple model and calibration failed (+0.071 gain, -0.137 lose), as
  expected of a method built for the Wald interval.
- **Final set (30%).** Not built. No case, outcome or summary of it has been
  computed.
- **Known weakness going in.** Over-prediction of about 2.5 percentage points
  in the "lose" direction on validation, and of 2 to 3 points for the events
  of section 8c on development.

## 13. Limitations fixed by design

- The outcome is a change of statistical significance, not a change of the
  review's conclusions. An exploratory check against the conclusion changes
  recorded by Bashir, Dunn and Surian (2021) was run on the 92 linkable reviews
  outside the final set (22 changes): AUC 0.65 (0.52 to 0.78) for the highest
  probability among the meta-analyses of a review, 0.71 for the ratio of new
  trials, and 0.55 for an actual change of significance. The link between
  significance and recorded conclusions is weak in these data, and the paper
  makes no claim about conclusions. The events of section 8c are also
  statistical: they widen what is predicted, not what it means clinically.
- The method predicts the effect of adding studies. It does not model
  corrections to studies already in a review, which the out-of-time check
  found in 28% of cases (section 8d).
- Cuts are retrospective: the "new" studies are those the review authors later
  included, not what a search at the cut would have found.
- Cochrane reviews of interventions only.
- The data are a 2019 snapshot.

## 14. Reporting and openness

- TRIPOD statement for prediction-model validation.
- Code, protocol and derived tables public at submission; the source data are
  already public.
- Preprint at submission.
- Use of AI assistance in coding, analysis and drafting is disclosed in the
  manuscript, with the author responsible for all content.
