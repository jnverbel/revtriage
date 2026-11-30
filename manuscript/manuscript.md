# Predicting whether an update will change the statistical significance of a meta-analysis: development and registered validation in Cochrane reviews

Javier Núñez

Independent researcher, Colombia. ORCID 0009-0003-9770-4986.
Correspondence: jnverbel@gmail.com

Preprint, version 1, 30 November 2026. Not peer reviewed.

---

## Abstract

Systematic reviews go out of date, and capacity to update them is limited. A proposal made in 2009 was to prioritise reviews by the probability
that new studies, known only by their sample sizes, change the statistical
significance of a meta-analysis; it had not been evaluated at scale. We derive that probability without
simulation. The existing meta-analysis enters study by study, and the
calculation integrates over the uncertainty of the between-study variance,
shrinks the expected effect of future studies towards the null and follows
the re-estimation of heterogeneity in the update. Its hyperparameters were
estimated once on half of the reviews of a 2019 snapshot of the Cochrane
Database of Systematic Reviews; none is fitted to the change of significance.
Under a protocol registered before the data were opened, on a sealed set of
941 reviews (5,181 meta-analyses), the area under the ROC curve (AUC) was
0.877 (95% CI 0.864 to 0.889), 0.029 above a logistic model fitted to the
outcome and 0.262 above the one published prediction equation; predicted and
observed frequencies were 14.3% and 12.8%. Updating the fifth of
meta-analyses with the highest probability captured 65% of the changes.
Against the versions that 90 of those reviews published after 2019, the AUC
was 0.869 (0.815 to 0.919). Without any search, the probability of a change
within 2 to 10 years had an AUC of 0.80 to 0.86. The method predicts a
statistical event, not a change of conclusions, and does not carry over to
Hartung-Knapp intervals.

**Keywords:** systematic review updating; meta-analysis; prediction;
heterogeneity; research prioritisation; living systematic reviews.

---

## Highlights

**What is already known.** Whether a review needs updating depends, among
other things, on whether new evidence would change its result. Sutton et al.
(2009) estimated the probability of a change of significance by simulation,
in 12 reviews; Takwoingi et al. (2013) fitted a prediction equation on 65.
Neither has been validated at scale.

**What is new.** A deterministic, simulation-free version of that probability that takes the
existing meta-analysis study by study, carries the uncertainty of the
heterogeneity, works in both directions (gaining and losing significance),
and has no parameter fitted to the change of significance. It was evaluated under a registered
protocol on a sealed set of 941 Cochrane reviews, against later versions of
the same reviews, and in a simulation study of 198 scenarios. The same
calculation gives the probability of a change within a horizon when no search
has been done.

**Potential impact for Research Synthesis Methods readers.** Review groups can compute the probability
from a published forest plot and a list of candidate studies with their sample
sizes, before any data extraction, and use it to rank a portfolio. The paper
states where it should not be used.

---

## 1. Introduction

A systematic review is a snapshot. Shojania and colleagues estimated that
about a quarter of reviews show a signal for updating within two years of
publication [1]. Updating is costly, and guidance on when to do it asks
editors to weigh the currency of the question, the appearance of new studies
and the chance that those studies change the findings [2]. The last of
these is the one that can be quantified before any work is done.

Three lines of work address it. Sutton and colleagues simulated new studies of
known size from the predictive distribution of the existing meta-analysis and
recorded how often the pooled result became significant; they called the
result the power of the updated meta-analysis, held the between-study variance
fixed at its estimate, considered only non-significant baselines, and assessed
the approach in 12 reviews [3]. Langan and colleagues drew the regions of
a funnel plot in which a single new study would change the conclusion, a
graphical device with no probability attached and, as the authors state, no
extension to several new studies [4]. Takwoingi and colleagues fitted a
logistic equation with two predictors, the ratio of new to existing
statistical information and the number of new studies, on 65 reviews of which
40 changed, and reported an apparent area under the ROC curve (AUC) of 0.72
without a test sample; in the same reviews the simulated power of Sutton et
al. did not predict changes of conclusions [5]. A fourth line predicts
a change of the review's stated conclusions from features of the review and
its update, with AUCs between 0.71 and 0.80 in samples of up to 256 review
pairs [6, 7].

In an earlier preprint we implemented the five statistical signals for
updating published between 1999 and 2007 and replayed them on longitudinal
meta-analyses and on consecutive versions of Cochrane reviews [8]. Two of its
findings motivate the present work. The method of Sutton et al., which is
defined only for non-significant meta-analyses, could not be applied in 12 of
17 longitudinal reviews, most of which were already significant. And the
three signals that could be tested against recorded changes of conclusions
had a sensitivity of at most 0.21.

What is missing is a version of the Sutton quantity that (a) is defined
whatever the current significance of the meta-analysis, (b) does not treat the
heterogeneity variance as known, which matters because almost half of Cochrane
meta-analyses estimate it at exactly zero, (c) can be computed without
simulation, by deterministic quadrature of an analytic integrand, and (d) has been tested for discrimination and calibration on
enough reviews to say how far it can be trusted. This paper supplies the four.

We also ask a question that the earlier work does not: how well can the
probability be given at the moment a review is published, when no search for
new studies exists? We call the answer the shelf life of the meta-analysis.

## 2. Methods

The evaluation followed a protocol registered on the Open Science Framework
before the final set of reviews was opened (<https://osf.io/n28ah>, version
1.0, 29 November 2026). Section 2.11 lists what had been seen before
registration. Reporting follows TRIPOD [9] (Supplement S3).

### 2.1 The quantity

An existing random-effects meta-analysis has $k \ge 2$ studies with effects
$y_i$, standard errors $s_i$ and sample sizes $n_i$. Its pooled estimate
$\hat\mu_0$ and standard error come from the DerSimonian-Laird
method [10], and its status is whether the Wald interval
$\hat\mu_0 \pm z_{1-\alpha/2}\,\mathrm{se}(\hat\mu_0)$ excludes a threshold
$\theta_0$ (the null value unless stated). A search has identified $m$ new
studies, of which only the sample sizes $n^*_1,\dots,n^*_m$ are known. The
quantity of interest is

$$ p = \Pr\{\text{status of the analysis of all } k+m \text{ studies} \ne \text{status of the existing analysis}\}, $$

where the updated analysis re-estimates the between-study variance. It is
defined in both directions: a non-significant analysis may gain significance,
and a significant one may lose it.

### 2.2 Model

*Heterogeneity.* Let $c_0 = \sum w_i - \sum w_i^2/\sum w_i$ with
$w_i = 1/s_i^2$, and let $s^2 = (k-1)/c_0$ be the typical within-study
variance. The true between-study variance $\tau^2$ is expressed as the true
proportion $\rho = \tau^2/(\tau^2 + s^2)$, which receives a Beta prior. Its
likelihood is that of Cochran's $Q$, approximated by a gamma distribution
matched to the exact mean and variance of $Q$ given
$\tau^2$ [11]. The posterior of $\rho$ is evaluated on 30 points.

*True effect.* Given $\tau^2$, the generalised least-squares estimate
$\hat\mu(\tau^2)$ has variance $v(\tau^2)$. Following the construction that
van Zwet, Schwab and Senn applied to single trials [12], the
signal-to-noise ratio of the true pooled effect has a zero-mean mixture of
three normal distributions as prior, here applied to pooled estimates. The
posterior of the true effect is then a normal mixture that shrinks
$\hat\mu(\tau^2)$ towards the null, more strongly for weak baselines.

*New studies.* The sampling variance of a new study of size $n^*_j$ is
$u/n^*_j$, where $\log u$ is normal with mean the median of
$\log(n_i s_i^2)$ over the existing studies and standard deviation their
scaled median absolute deviation divided by $\sqrt{m}$; three quadrature nodes
carry this uncertainty. Given the true effect and $\tau^2$, the fixed-effect
pooled estimate $\bar y^*$ of the new studies is normal. With probability
0.02 its standard deviation is inflated by a factor of 4.9: this tail
represents updates in which the new evidence is discordant with the old for
reasons outside the model.

### 2.3 Computation without simulation

Given $\bar y^*$ and the internal Cochran statistic $Q^*$ of the new studies,
everything in the updated analysis is determined. The updated statistic is

$$ Q_{\text{upd}} = Q + Q^* + \frac{W W^*}{W + W^*}\,(\bar y^* - \bar y)^2, $$

with $W$ and $W^*$ the total fixed-effect weights and $\bar y$ the
fixed-effect estimate of the existing studies; the re-estimated
$\hat\tau^2_{\text{upd}} = \max\{0, (Q_{\text{upd}} - (k+m-1))/c_{\text{upd}}\}$
follows, and with it the updated estimate, its standard error and its status.
The probability is therefore the integral of an indicator over $\rho$, the
variance scale $u$, $\bar y^*$ and $Q^*$. Every density in the integrand has
an analytic expression, and the integral is evaluated by deterministic
quadrature, not by simulation: it is not a closed-form expression. The rules
are a midpoint rule on 30 points for $\rho$; three Gauss-Hermite nodes for
$\log u$; for $\bar y^*$, 81 equal-probability points of its central normal
component plus 20 equally spaced points over the range of the discordance
tail, each weighted by the probability of its cell under the mixture; and
five equal-probability quantiles of the gamma approximation for $Q^*$, which
is degenerate at zero when $m = 1$. That is 30 by 3 by 101 by 5, or 45,450
evaluations of the updated analysis (Supplement S1). The only approximation beyond the grid is the replacement of
the new studies by their pooled estimate when computing their contribution to
the updated estimate; the calculation is exact for one new study. It takes a
few hundredths of a second. Against a brute-force simulation of the same
model that draws every study and re-runs the analysis, the correlation of the
two probabilities over 150 development cases (20,000 replications each) was
0.9989.

The same integral gives the probability of any event defined on the updated
estimate and its standard error. We report four besides the change of status:
a shift of the estimate by at least 50% of its size, a change of sign, an
updated estimate outside the original 95% interval, and "any signal" (change
of status or shift), the quantitative signal of Shojania et al [1].

### 2.4 Hyperparameters

Three sets of hyperparameters are fixed in the software. They were estimated
once, on the development reviews (section 2.6), separately for binary and for
other outcomes:

- the Beta prior on $\rho$, by marginal likelihood of $Q$ over the existing
  meta-analyses: Beta(1.10, 3.05) for binary outcomes and Beta(1.23, 1.18)
  for the rest;
- the three-component mixture on the signal-to-noise ratio, fitted to the $z$
  values of the existing meta-analyses;
- the discordance tail (share 0.020, inflation 4.93), by maximum likelihood on
  the pooled estimate of the new studies.

None was fitted to the change of significance. The first two use only the
baseline meta-analyses. The third uses post-cut data: the effects of the new
studies, though not whether the status changed. In this sense the method is
not a prediction model trained on its target, but it is not free of empirical
input either. The arrival model of section 2.5 is a regression fitted on
development to the number of new studies.

### 2.5 Shelf life

When no search has been done, the number of new studies within a horizon of
$h$ years is predicted by a negative binomial regression on the history of
the meta-analysis: studies in the last 5 and 10 years, years since the latest
study, age of the meta-analysis, number of existing studies, studies of the
whole review in the last 5 years, and calendar year. The shelf-life
probability is the sum, over 1 to 8 or more new studies, of the probability
of that number times $p$ computed with that many studies, whose sizes are the
quantiles of the existing sizes multiplied by a growth factor (the median
ratio of the median size of new to existing studies). The regression and the
factor were fitted on development. Shelf-life cases differ from those of
section 2.6: the cut is any calendar year from the year of the third study to
the year before the review was published minus the horizon, so that the whole
horizon was observed, and meta-analyses that received no new study are kept.

### 2.6 Data and design

*Source.* The study-level data of the Cochrane Database of Systematic Reviews
compiled by Schwab, Kreiliger and Held: reviews selected on 11 November 2019,
CC-BY 4.0 [13]. After excluding studies without a finite effect, standard
error, publication year or sample size, 404,475 study records from 6,307
reviews and 120,237 meta-analyses remained. Effects are log odds ratios for
binary outcomes, standardised mean differences for continuous outcomes, and
the reported estimate for generic inverse-variance outcomes. The few
outcomes analysed from individual participant data (59 of the final-set
cases) are treated as binary.

*Split.* Reviews, not meta-analyses, were assigned by a hash of the review
identifier to development (50%), validation (20%) and final (30%) sets.

*Cases.* For each meta-analysis without repeated studies, one cut year was
chosen by hash among the years with at least three studies published up to
the cut and at least one in the following five years. Studies up to the cut
form the existing analysis; those of the following five years form the
update. This is the retrospective design of Sutton et al.: the most recent
studies are withdrawn and put back.

*Outcome.* A change of status at the 5% level between the existing and the
updated DerSimonian-Laird analyses. It is computed, not judged.

*Out-of-time evaluation.* The retrospective design reuses studies that the
review authors had already chosen. To test the method forward, the
meta-analyses as published by November 2019 were matched to the analysis data
of a version of the same review published afterwards. The data files of the
later versions were obtained by hand from the Cochrane Library and are not
redistributed. The effects of both versions were recomputed from the raw data
with one recipe, which reproduced the 2019 effects in 100% of the rows compared (27,046 binary
and 11,599 continuous in the unplanned check; 11,471 and 5,772 in the
registered evaluation). A 2019 meta-analysis with three or more studies
was matched, by study name, to the later analysis of the same type that
retained most of its studies; at least 80% had to be retained, with a single
candidate, each later analysis used once. A case is a matched pair with at
least one new study. Two outcomes were computed: "as modelled" (the 2019
studies plus the new ones) and "as published" (the whole later analysis, with
the corrections and removals that the authors made to studies already
included). The rules were fixed before any outcome was computed.

### 2.7 Comparators

1. *Simple logistic model*, fitted to the outcome on development and frozen:
   distance of $|z|$ from the critical value, current status, their
   interaction, log growth in participants, log number of new studies and log
   number of existing studies. It is the strongest comparator, since it is
   trained on the outcome.
2. *Takwoingi et al.*, with the published coefficients (0.1207, 0.4101 for
   the logarithm of the weight ratio, as the web appendix of that paper
   specifies, and 0.1836 per new study) and the weight ratio computed from
   sample sizes. Its intercept reflects a sample in which 62% of
   reviews changed, so only its discrimination is compared.
3. *Summary-level formula*: the same probability computed from the pooled
   estimate, its standard error and the number of studies, integrating over
   the heterogeneity but without study-level data.
4. *Closeness to the threshold*: the distance of $|z|$ from the critical
   value, as the minimal reference.

For the events other than a change of status, the comparator is a logistic
model fitted to each event on development, with the features of the simple
model plus $\log(1+|z|)$ and $I^2$.

### 2.8 Measures and analysis

Discrimination was measured by the AUC, overall and by direction. Calibration
was measured by the decile error (the mean absolute difference between mean
predicted probability and observed frequency over ten equal-size groups), by
calibration-in-the-large in each direction, and by decile plots. The logistic
calibration slope is given for completeness only, because in development it
depended on how probabilities near zero were clipped. Overall accuracy was
measured by the Brier score. Usefulness was measured by the share of all
status changes captured when only 10%, 20% or 30% of a portfolio is updated.
Confidence intervals are percentile intervals from 2,000 bootstrap resamples
of whole reviews; differences between methods were bootstrapped jointly.

### 2.9 Registered hypotheses

- **H1.** The AUC of the method exceeds that of the simple logistic model: the
  95% interval of the difference excludes zero.
- **H2.** Decile error below 0.03 and calibration-in-the-large within 3
  percentage points in each direction.
- **H3.** The AUC exceeds that of the Takwoingi equation by at least 0.15.
- **H4 (secondary).** H1 and calibration-in-the-large within 3 points in the
  out-of-time evaluation of final-set reviews.

Five sensitivity analyses were pre-specified: the Hartung-Knapp-Sidik-Jonkman
interval [14] instead of the Wald interval; update windows of 3 and 10
years; at least five existing studies; outcome type and number of new studies;
and meta-analyses of randomised trials only.

### 2.10 Simulation study

A simulation study, planned with the ADEMP framework [15], asked whether
the probability is accurate when the data are generated as the method assumes
and how it degrades when they are not. It crossed 3, 6 and 15 existing
studies, a true $I^2$ of 0, 0.3 and 0.6 and 1 or 3 new studies with ten data
mechanisms (Supplement S4), plus 6 and 10 new studies under the base mechanism: 198
scenarios of 2,000 replications each. The comparator was the closed form of
the fixed-heterogeneity approach of Sutton et al. The method was not changed
after the simulation.

### 2.11 What had been seen before registration

The development set was used freely over eight rounds of design. The
validation set was scored once for the frozen method. The simulation, the
analysis of other changes and the shelf life had been run on development, and
the final scripts were rehearsed once on validation. The out-of-time check on
development and validation reviews was unplanned and ran before registration.
The final set was built ten minutes after the registration was time-stamped
and was analysed once.

### 2.12 Post hoc analyses

Two analyses were added after the final set had been opened, in response to
review comments, on the scores already saved; they are not in the protocol.
The first aggregates to the review: a review is scored by the probability
that at least one of its meta-analyses changes, $1 - \prod (1 - p_j)$, and by
the highest $p_j$, against whether any of them changed. The second describes
where the Hartung-Knapp-Sidik-Jonkman outcome departs from the Wald outcome.

### 2.13 Software

The method is implemented in the R package `revtriage` (functions
`p_status_change()` and `p_update_changes()`). The analysis code is in the same
repository.

## 3. Results

### 3.1 The three sets

The sets were similar by construction (Table 1). The typical case is a small
meta-analysis: four existing studies, one new study, and a 41% increase in
participants. In 45% of cases the heterogeneity variance was estimated at
zero. About 13% of updates changed the status.

**Table 1. Characteristics of the cases.**

| | Development | Validation | Final |
|---|---|---|---|
| Reviews | 1,525 | 648 | 941 |
| Meta-analyses (cases) | 8,251 | 3,166 | 5,181 |
| Binary outcome, % | 68.2 | 67.6 | 66.2 |
| Existing studies, median (IQR) | 4 (3 to 5) | 4 (3 to 6) | 4 (3 to 5) |
| Existing participants, median (IQR) | 563 (267 to 1,357) | 592 (284 to 1,524) | 623 (295 to 1,369) |
| New studies, median (IQR) | 1 (1 to 3) | 1 (1 to 3) | 1 (1 to 3) |
| Growth in participants, median % | 42 | 42 | 41 |
| Heterogeneity estimated at zero, % | 44.4 | 45.0 | 44.6 |
| Significant at baseline, % | 35.5 | 36.4 | 36.4 |
| Status changes, % | 13.0 | 13.1 | 12.8 |
| Gained significance, % of non-significant | 14.7 | 16.1 | 14.1 |
| Lost significance, % of significant | 10.0 | 7.8 | 10.4 |

### 3.2 Primary analysis on the final set

All three primary hypotheses were met (Table 2, Figures 1 and 2). The AUC was 0.877, 0.029
above the logistic model fitted to the outcome and 0.262 above the Takwoingi
equation (Figure 2). Using study-level data instead of the pooled summary
added 0.018 (0.010 to 0.027). The method over-predicted by 2.3 percentage
points when the baseline was not significant and by 0.1 points when it was
(Figure 1).

**Table 2. Discrimination and calibration on the final set (5,181
meta-analyses, 941 reviews, 661 status changes) and on the validation set.
The validation column comes from the rehearsal of the final scripts, with
its own bootstrap; the estimates are those of the original validation pass
and the intervals differ from it in the third decimal.**

| | Final set (95% CI) | Validation set (95% CI) |
|---|---|---|
| AUC, study-level method | 0.877 (0.864 to 0.889) | 0.889 (0.872 to 0.904) |
| AUC, gain | 0.890 (0.876 to 0.903) | 0.896 (0.879 to 0.911) |
| AUC, lose | 0.848 (0.822 to 0.873) | 0.832 (0.782 to 0.874) |
| AUC, simple logistic model | 0.848 (0.833 to 0.863) | 0.863 (0.842 to 0.883) |
| AUC, summary-level formula | 0.859 (0.845 to 0.873) | 0.854 (0.833 to 0.873) |
| AUC, closeness to threshold | 0.818 (0.800 to 0.835) | 0.819 (0.795 to 0.840) |
| AUC, Takwoingi equation | 0.615 (0.593 to 0.638) | 0.629 (0.599 to 0.658) |
| **H1.** Difference with the simple model | **0.029 (0.020 to 0.037)** | 0.026 (0.014 to 0.038) |
| **H3.** Difference with Takwoingi | **0.262 (0.235 to 0.287)** | 0.260 (0.229 to 0.290) |
| Brier score, method / simple model | 0.083 / 0.088 | 0.081 / 0.086 |
| **H2.** Decile error, method | **0.016 (0.012 to 0.025)** | 0.015 (0.010 to 0.026) |
| Decile error, simple model | 0.006 (0.006 to 0.018) | 0.014 (0.012 to 0.028) |
| **H2.** Predicted minus observed, gain | **+0.023 (0.012 to 0.034)** | +0.008 (-0.006 to 0.022) |
| **H2.** Predicted minus observed, lose | **+0.001 (-0.013 to 0.014)** | +0.025 (0.008 to 0.040) |
| Mean predicted / observed | 14.3% / 12.8% | 14.5% / 13.1% |
| Calibration slope (floor 1e-4 / 1e-2) | 0.98 / 1.07 | 1.06 / 1.15 |

![Figure 1](figures/fig1-calibration-final.png)

**Figure 1. Calibration on the final set.** Mean predicted probability and
observed frequency of a status change in tenths of the cases, with 95%
binomial intervals. A, meta-analyses that were not significant and could gain
significance; B, meta-analyses that were significant and could lose it.

![Figure 2](figures/fig2-roc-final.png)

**Figure 2. Discrimination on the final set.** ROC curves of the study-level
method and the four comparators.

### 3.3 Usefulness

Ranking by the method and updating the top 20% of meta-analyses captured
65.4% of all status changes, against 61.3% for the simple model, 57.6% for
closeness to the threshold and 30.7% for the Takwoingi equation (Table 3,
Figure 3). In the top 10% the method and the simple model were
indistinguishable.

**Table 3. Share of all status changes captured when a fraction of the
meta-analyses is updated (final set).**

| Ranking by | Top 10% | Top 20% | Top 30% |
|---|---|---|---|
| Study-level method | 39.0% | 65.4% | 82.9% |
| Simple logistic model | 38.9% | 61.3% | 77.2% |
| Summary-level formula | 38.1% | 62.9% | 79.0% |
| Closeness to threshold | 35.6% | 57.6% | 72.9% |
| Takwoingi equation | 16.3% | 30.7% | 43.9% |
| At random | 10.0% | 20.0% | 30.0% |
| Best possible | 78.4% | 100% | 100% |

![Figure 3](figures/fig3-usefulness-final.png)

**Figure 3. Usefulness on the final set.** Share of all status changes
captured against the share of meta-analyses updated, ranking by each method.

### 3.4 Sensitivity analyses

The advantage over the simple model held in the eight rows of Table 4 that
keep the Wald outcome (four of the five pre-specified analyses), between 0.019 and 0.039 of AUC, every interval
excluding zero (Table 4). With the Hartung-Knapp-Sidik-Jonkman interval the
method lost its advantage and its calibration: it over-predicted gains by 7.0
points and under-predicted losses by 15.1.

**Table 4. Sensitivity analyses on the final set.**

| Analysis | Cases | Changes | AUC | Difference with the simple model (95% CI) | Predicted minus observed, gain / lose |
|---|---|---|---|---|---|
| Update window of 3 years | 4,774 | 569 | 0.893 | 0.031 (0.023 to 0.039) | +0.017 / +0.006 |
| Update window of 10 years | 5,468 | 749 | 0.870 | 0.026 (0.018 to 0.034) | +0.024 / 0.000 |
| At least 5 existing studies | 1,922 | 208 | 0.901 | 0.032 (0.018 to 0.047) | 0.000 / +0.011 |
| Binary outcomes | 3,432 | 405 | 0.871 | 0.023 (0.011 to 0.035) | +0.019 / 0.000 |
| Other outcomes | 1,749 | 256 | 0.885 | 0.039 (0.024 to 0.055) | +0.033 / +0.003 |
| One new study | 2,685 | 268 | 0.902 | 0.037 (0.024 to 0.051) | +0.023 / +0.002 |
| Several new studies | 2,496 | 393 | 0.847 | 0.021 (0.008 to 0.033) | +0.023 / 0.000 |
| Randomised trials only | 1,394 | 189 | 0.884 | 0.019 (0.002 to 0.035) | +0.030 / -0.003 |
| Hartung-Knapp-Sidik-Jonkman interval | 5,181 | 793 | 0.736 | -0.006 (-0.017 to 0.006) | +0.070 / -0.151 |

### 3.5 Shelf life

Without any search, the probability of a status change within 2, 5 and 10
years had an AUC of 0.859, 0.834 and 0.800 on the final set, 0.05 to 0.06
above closeness to the threshold alone, with mean predicted and observed
frequencies within half a percentage point (Table 5, Figure 4). Knowing the
new studies and their sizes raised the AUC to 0.90 to 0.97; the difference is
what a search adds.

**Table 5. Shelf life on the final set.**

| | 2 years | 5 years | 10 years |
|---|---|---|---|
| Cases / reviews | 7,613 / 1,130 | 6,041 / 987 | 3,742 / 709 |
| No new study within the horizon, observed / predicted | 66.5% / 66.0% | 44.0% / 46.4% | 31.4% / 34.0% |
| Status changes, observed / predicted | 3.8% / 4.2% | 7.8% / 7.9% | 11.9% / 11.7% |
| AUC without a search (95% CI) | 0.859 (0.838 to 0.880) | 0.834 (0.817 to 0.852) | 0.800 (0.779 to 0.821) |
| AUC, closeness to threshold | 0.805 | 0.781 | 0.740 |
| Difference (95% CI) | 0.054 (0.037 to 0.070) | 0.053 (0.039 to 0.067) | 0.060 (0.045 to 0.074) |
| AUC with a search | 0.967 | 0.931 | 0.903 |
| Decile error | 0.005 | 0.005 | 0.010 |

![Figure 4](figures/fig4-shelf-life-final.png)

**Figure 4. Shelf life on the final set.** Calibration of the probability of
a status change within 2, 5 and 10 years, computed without a search. Tenths
of the cases with 95% binomial intervals (values in Supplement S6).

### 3.6 Changes other than significance

The same calculation, with nothing refitted, ranked the other four events at
least as well as a logistic model fitted to each of them (Table 6). It
over-predicted all four by 0.6 to 2.6 percentage points. "Outside the original
interval" was rare and its estimates are imprecise.

**Table 6. Other changes of the updated analysis (final set).**

| Event | Observed | Predicted | AUC, method | AUC, model fitted to the event | Difference (95% CI) | Decile error |
|---|---|---|---|---|---|---|
| Estimate shifts by 50% or more | 31.1% | 33.4% | 0.882 | 0.872 | 0.010 (0.006 to 0.013) | 0.024 |
| Sign reversal | 9.1% | 10.4% | 0.898 | 0.887 | 0.011 (0.006 to 0.016) | 0.015 |
| Outside the original 95% interval | 1.7% | 2.3% | 0.741 | 0.681 | 0.060 (0.004 to 0.114) | 0.008 |
| Any signal (status or shift) | 40.4% | 43.0% | 0.851 | 0.835 | 0.016 (0.011 to 0.020) | 0.027 |

### 3.7 Out-of-time evaluation

*Planned evaluation on final-set reviews (H4).* Of the 192 final-set reviews
with a version after the cut, the data files of 190 were obtained (one later
version had been withdrawn and one offered no analysis data). Of 1,244
meta-analyses published by 2019 with three or more studies, 343 from 90
reviews formed cases (Supplement S5); 459 were excluded for retaining less
than 80% of their studies, 224 for tied candidates, 179 for having no new
study, 19 for having no candidate, 18 for sharing a later analysis and 2 for
other reasons. The files were read and scored once.

The AUC was 0.869 (0.815 to 0.919), 0.042 (0.017 to 0.066) above the simple
model, and predicted and observed frequencies were 14.7% and 15.2% (Table 7,
Figure 5). Predicted minus observed was -0.005 for gains (198 cases) and
-0.004 for losses (145 cases). H4 was met. The sample is small: the intervals
of calibration-in-the-large reach 4 to 7 points in each direction, and the
decile error was 0.034. With the outcome as published, which
includes the authors' edits to existing studies (24% of cases), the AUC was
0.825 and the method under-predicted by 2.8 points (-6.7 to 0.9). For the
other events the AUCs were 0.84 to 0.92, with shifts and sign reversals
over-predicted by 4 points.

Pooling the planned and unplanned cases, as the protocol specifies (1,177
meta-analyses, 335 reviews), the AUC was 0.870 (0.843 to 0.895), 0.052 (0.032
to 0.073) above the simple model, and predicted minus observed was -0.015
(-0.034 to 0.004).

*Unplanned check on development and validation reviews.* Of 2,831 meta-analyses
published by 2019 in 470 reviews with a later version, 834 from 245 reviews
formed cases (Supplement S2); 743 were excluded for retaining less than 80% of their studies,
507 for tied candidates, 675 for having no new study, 30 for sharing a later
analysis, 27 for having no candidate and 15 for a change of scale. The files
arrived in two batches, and the first was scored before the second was
downloaded.

The AUC was 0.870 (0.839 to 0.900), 0.057 (0.031 to 0.086) above the simple
model, and the method under-predicted by 2.0 points (Table 7, Figure 5). The
second batch reproduced the first. When the outcome included the authors'
corrections to studies already in the review, which occurred in 28% of cases,
the method under-predicted by 3.5 points.

**Table 7. Out-of-time evaluation: meta-analyses as published by November
2019 against a later version of the same review. The first column is the
registered evaluation; the others are the unplanned check on development and
validation reviews.**

| | Final-set reviews (planned) | Other reviews, all | First batch | Second batch | Validation reviews only |
|---|---|---|---|---|---|
| Cases / reviews | 343 / 90 | 834 / 245 | 475 / 140 | 359 / 105 | 234 / 72 |
| Observed / predicted | 15.2% / 14.7% | 16.2% / 14.2% | 16.2% / 14.6% | 16.2% / 13.6% | 16.2% / 13.3% |
| AUC, method (95% CI) | 0.869 (0.815 to 0.919) | 0.870 (0.839 to 0.900) | 0.870 (0.825 to 0.909) | 0.871 (0.819 to 0.916) | 0.878 (0.822 to 0.928) |
| AUC, simple model | 0.827 | 0.814 | 0.814 | 0.810 | 0.830 |
| Difference (95% CI) | 0.042 (0.017 to 0.066) | 0.057 (0.031 to 0.086) | 0.056 (0.027 to 0.086) | 0.061 (0.013 to 0.114) | 0.048 (-0.003 to 0.107) |
| AUC, Takwoingi | 0.676 | 0.643 | 0.609 | 0.689 | 0.575 |
| Predicted minus observed (95% CI) | -0.004 (-0.044 to 0.033) | -0.020 (-0.043 to 0.003) | -0.016 (-0.047 to 0.015) | -0.025 (-0.063 to 0.009) | -0.030 (-0.068 to 0.008) |
| *Outcome as published* |  | | | | |
| AUC, method (95% CI) | 0.825 (0.758 to 0.883) | 0.849 (0.814 to 0.881) | 0.844 (0.795 to 0.887) | 0.856 (0.806 to 0.901) | 0.822 (0.754 to 0.880) |
| Difference with the simple model | 0.057 (0.031 to 0.086) | 0.042 (0.016 to 0.071) | 0.040 (0.008 to 0.074) | 0.049 (0.002 to 0.096) | 0.017 (-0.031 to 0.072) |
| Predicted minus observed | -0.028 (-0.067 to 0.009) | -0.035 (-0.061 to -0.012) | -0.033 (-0.066 to -0.001) | -0.039 (-0.079 to -0.003) | -0.068 (-0.114 to -0.026) |

![Figure 5](figures/fig5-out-of-time.png)

**Figure 5. Out-of-time evaluation.** A and B, registered evaluation on
final-set reviews; C and D, unplanned check on development and validation
reviews. Calibration in fifths of the cases, and ROC curves with the AUC in
brackets.

The cases are a selected subset: 71% of the eligible meta-analyses (72% in
the planned evaluation) were excluded, mostly because the analysis had been reorganised between versions
or had received no study, and what the method would have done on those cannot
be assessed. The observed frequencies (15.2% and 16.2%) are not comparable with that of
the retrospective design (12.8%), because here the update is everything
added between two versions (two new studies at the median, against one)
rather than the studies of a five-year window.

### 3.8 Simulation study

Under the base mechanism the method over-predicted by 1.2 percentage points on
average, and it stayed within 3 points in 184 of 198 scenarios (Table 8,
Figure 6). The 14 scenarios outside 3 points all but one had three new studies. The
failure was largest where the true effect was exactly null and the existing
meta-analysis was small: the method over-predicted by up to 13 points with
three existing studies and up to 7 with six, and the fixed-heterogeneity
formula by up to 15. In the other nine scenarios the error was between 3.0
and 4.7 points, mostly under drift towards the null and selected baselines
with three or six studies and no true heterogeneity. Selected (publication-biased)
baselines, rare events and up to ten new studies did not break it. Its AUC was
higher than that of the fixed-heterogeneity formula in 186 of 198 scenarios.

**Table 8. Simulation study: 198 scenarios of 2,000 replications. Two worst
values shown as +0.030 are 0.0304 and 0.0305, just outside 3 points.**

| Data mechanism | Scenarios | Mean predicted minus observed | Worst scenario | Within 3 points | AUC, method | AUC, fixed heterogeneity |
|---|---|---|---|---|---|---|
| Model holds (1 to 10 new studies) | 36 | +0.012 | +0.030 | 97% | 0.884 | 0.866 |
| Heavy-tailed study effects | 18 | +0.010 | +0.030 | 100% | 0.910 | 0.892 |
| Effect drifts towards the null | 18 | +0.013 | +0.047 | 83% | 0.875 | 0.825 |
| New studies reverse the effect | 18 | -0.008 | -0.032 | 94% | 0.859 | 0.810 |
| Strong effects | 18 | +0.012 | +0.032 | 94% | 0.957 | 0.949 |
| Exactly null effect | 18 | +0.030 | +0.130 | 72% | 0.891 | 0.807 |
| Noisy within-study variances | 18 | +0.008 | +0.024 | 100% | 0.896 | 0.872 |
| New studies four times larger | 18 | +0.007 | +0.024 | 100% | 0.887 | 0.865 |
| Selected baselines | 18 | +0.013 | +0.046 | 89% | 0.910 | 0.877 |
| Rare events | 18 | +0.011 | +0.030 | 94% | 0.908 | 0.879 |

![Figure 6](figures/fig6-simulation.png)

**Figure 6. Simulation study.** Mean predicted minus observed frequency of a
status change in each scenario, by data mechanism, for the study-level method
and for the formula with the heterogeneity variance fixed at its estimate.
Dashed lines mark 3 percentage points.

### 3.9 Post hoc analyses

*Review level.* The 941 final-set reviews held a median of 4 meta-analyses
(interquartile range 2 to 7), and in 41.4% at least one changed status.
Scoring a review by the probability that at least one of its meta-analyses
changes gave an AUC of 0.882 (0.862 to 0.902), against 0.862 for the simple
model aggregated in the same way (difference 0.020, 0.010 to 0.031) and 0.770
for the number of meta-analyses in the review (Table 9). Treating the
meta-analyses of a review as independent, the predicted and observed
frequencies in fifths of the reviews were 2/1, 19/16, 44/39, 68/61 and 91/90%.
Updating the 20% of reviews with the highest score captured 43% of the reviews
with a change.

**Table 9. Review-level aggregation on the final set (941 reviews; post
hoc).**

| Score of the review | AUC for any status change (95% CI) |
|---|---|
| Probability that at least one meta-analysis changes, method | 0.882 (0.862 to 0.902) |
| Highest probability among its meta-analyses, method | 0.860 (0.837 to 0.882) |
| Probability that at least one changes, simple model | 0.862 (0.840 to 0.884) |
| Highest probability, simple model | 0.842 (0.816 to 0.866) |
| Closest meta-analysis to the threshold | 0.812 (0.785 to 0.838) |
| Number of meta-analyses in the review | 0.770 (0.740 to 0.799) |
| Highest Takwoingi score | 0.704 (0.671 to 0.737) |

*Hartung-Knapp-Sidik-Jonkman.* The two definitions disagree first about the
existing analysis: 36.4% of baselines were significant with the Wald interval
and 25.1% with the other, and 713 of the 1,886 Wald-significant baselines
(38%) were not significant under Hartung-Knapp-Sidik-Jonkman. These had a
median of three studies, for which the critical value is 4.30 instead of
1.96. For them the method gives the probability of losing significance (mean
17.1%), while under the other definition they can only gain it, and 51.6%
did. Discrimination against the Hartung-Knapp-Sidik-Jonkman outcome rose with
the number of existing studies, from 0.675 with three to 0.887 with eleven or
more, where the two intervals nearly coincide.

## 4. Discussion

### 4.1 Principal findings

The probability that a set of new studies, known only by their sizes, changes
the statistical significance of a meta-analysis can be computed without
simulation and is accurate. On 5,181 meta-analyses of 941 Cochrane reviews that had not
been touched before a protocol was registered, it discriminated better than a
logistic model trained on the outcome itself, and far better than the one
published equation for the task; its probabilities were within about two
percentage points of the observed frequencies. It held in the sensitivity
analyses that keep the Wald interval, against later versions of the reviews,
and in 184 of 198 simulated scenarios. Combined with a model of how studies arrive, it gives a usable
probability of change at the moment a review is published.

### 4.2 Relation to earlier work

The quantity is that of Sutton et al [3]. What this paper adds to it is
a deterministic calculation for any number of new studies, the two directions, the
uncertainty of the heterogeneity variance, and an evaluation. The last two are
linked. With a fixed between-study variance the calculation is poorly
calibrated, because in almost half of these meta-analyses the estimate is
zero while the truth is not; during development, integrating over it brought most of the
gain in calibration, and entering the studies one by one the gain in
discrimination over the summary-level formula (0.018 of AUC on the final set).

The Takwoingi equation ranked these updates only a little better than chance
(AUC 0.615). The comparison is fair to the task but not to the intent of that
tool: it was built to predict changes of conclusions in a sample where 62% of
reviews changed, and it has no term for how close the current result is to
the threshold, which alone gives an AUC of 0.818.

### 4.3 Why not the logistic model?

A logistic model with six terms came within 0.029 of the method on the final
set, was better calibrated in deciles, and captured as many changes in the
top tenth. Three things separate them. First, the logistic model is trained
on the event in data of the same design, and its calibration is that of those
data. In the registered out-of-time evaluation, where the update is defined
differently, the advantage of the method was 0.042 (0.017 to 0.066), and
0.052 (0.032 to 0.073) over all out-of-time cases, against 0.029 (0.020 to
0.037) in the retrospective design. The intervals overlap: the advantage
held forward in time, and we cannot claim that it grew. Second, the logistic model predicts one event at one threshold. The
method gave the four other events of Table 6 with nothing refitted, where
each comparator had to be fitted to its own event, and it accepts any
decision threshold and significance level, although only the null value at
5% was evaluated here. Third, at the level at which editors decide, the
review, the advantage remained (section 3.9). The logistic model is
nonetheless a fair summary of how far simple information goes: closeness to
the threshold and the amount of new evidence carry most of the signal.

### 4.4 What the probability is not

It predicts a statistical event. In an exploratory check against the changes
of conclusions recorded by Bashir, Dunn and Surian [7] in 92
linkable reviews outside the final set (22 changes), the highest probability
among the meta-analyses of a review had an AUC of 0.65 (0.52 to 0.78) for a
change of conclusions, no better than counting new trials (0.71); the actual
change of significance of those meta-analyses did not predict it either
(0.55). Conclusions change for reasons the calculation does not see: new
harms, new comparators, certainty of evidence. The probability is one input to
a decision that guidance already frames as multi-factorial [2], and the
package keeps the qualitative triggers separate from it.

### 4.5 Limitations

*It over-predicts slightly.* By 1.5 points overall on the final set, by 2.3
when the baseline is not significant, and by about one point across the
simulation. The registered criterion of 3 points was met, but the interval for
the "gain" direction reaches 3.4. On validation the larger excess was in the other
direction (2.5 points for losses, 0.8 for gains), so we did not correct it.

*A fitted model is better calibrated in deciles.* The simple logistic model
had a decile error of 0.006 against 0.016. It is fitted to the event rate of
these data; the method is not, which is also why it can be used outside them.

*No advantage at the very top.* In the 10% of meta-analyses with the highest
probability the method captured as many changes as the simple model.

*DerSimonian-Laird and Wald intervals only.* With
Hartung-Knapp-Sidik-Jonkman intervals the probabilities are wrong in both
directions. The main reason is not the calculation of the update but the
starting point: with three or four studies the critical value of the $t$
distribution is 4.30 or 3.18, so that more than a third of the analyses that
are significant by the Wald interval are not significant by the other, and
the method assigns them to the wrong direction (section 3.9). A version for
that interval would redefine the event. With one new study its variance
estimate is still a function of the new estimate, so the construction
extends; with several it depends on their dispersion under random-effects
weights, which the two summaries used here do not determine, and a further
approximation would be needed. We have not done either.
Restricted maximum likelihood is a different matter. The calculation rests
on the DerSimonian-Laird estimator being an explicit function of $Q$, which
makes the updated analysis a function of the pooled estimate and internal $Q$
of the new studies. The restricted maximum likelihood estimate has no such
form and would have to be solved at every grid point, with a different
reduction of the new studies. The method therefore describes the analysis
that most published Cochrane reviews report, not the one that current
guidance recommends.

*Null effects and small meta-analyses.* The simulation located the main
failure: a truly null effect with few existing studies, where the method
over-predicts by up to 13 points with three studies and 7 with six.

*Edits to existing studies.* The method predicts the consequence of adding
studies. When authors also corrected or removed studies already included,
which happened in 24% of the cases of the registered out-of-time evaluation,
it under-predicted by 2.8 points (-6.7 to 0.9); in the unplanned check, 28%
and 3.5 points (-6.1 to -1.2).

*The design is retrospective, and so in part is the out-of-time check.* The
new studies are those the review authors later included, with the sizes they
reported, not what a search at the cut would have found. Only reviews that
were updated enter the out-of-time evaluation.

*Scope.* Cochrane reviews of interventions; log odds ratios and standardised
mean differences. Other effect measures use the same priors without having
been evaluated.

*The out-of-time samples are small.* The registered one has 343
meta-analyses and 52 changes; it confirms discrimination, and bounds
calibration-in-the-large only to within about 5 points.

*Unplanned analyses.* The out-of-time check on development and validation
reviews was not in the protocol, and 72% of its cases come from reviews whose
2019 meta-analyses informed the hyperparameters.

### 4.6 Use

A review group needs, for each meta-analysis of interest, the effect,
standard error and size of each included study, which a forest plot gives,
and the sample sizes of the candidate studies found by a search or a
surveillance service. No data extraction is needed. Where no search exists,
the shelf-life version needs only the publication years of the included
studies. Ranking a portfolio by either, and working down it, captures about
two-thirds of the status changes with a fifth of the work. Editors update
reviews, not forest plots. Where a review has pre-specified primary outcomes,
the probability should be computed for those. Where it has not, the
probability that at least one meta-analysis changes ranked reviews better
than the highest single probability (section 3.9); it grows with the number
of meta-analyses, which is appropriate for the question "will anything in
this review change?" and not for "will its main result change?". These data
do not identify primary outcomes, so the second question was not evaluated. The thresholds at
which a group acts are a matter of capacity, not of the method, and we give
none.

## 5. Conclusion

A question that editors have asked informally for decades, whether the new
studies are likely to change the result, has a simulation-free answer that can be
read from a forest plot and a list of sample sizes. It is accurate on Cochrane
reviews it had never seen, forward in time, and under most of the violations
we could simulate; it is not a prediction of changed conclusions.

---

## Declarations

**Registration.** Open Science Framework, <https://osf.io/n28ah>, registered
29 November 2026 before the final set was built.

**Analyses outside the protocol.** The out-of-time check on development and
validation reviews (section 3.7) and the post hoc analyses of section 3.9.

**Deviations from the protocol.** For the out-of-time evaluation of final-set
reviews the latest version of each review was used, as registered; the earlier
unplanned check had used the first version after the cut (30 of 481 reviews
had more than one). The data files of two of the 192 reviews could not be
obtained: the later version of one had been withdrawn, and that of the other
offered no analysis data for download.

**Author contributions (CRediT).** Javier Núñez: conceptualization,
methodology, software, formal analysis, investigation, data curation,
visualization, writing (original draft, review and editing).

**Use of generative AI.** Claude (Anthropic; Claude 5 model family, used
through Claude Code) was used in November 2026 to write and test code, run
the analyses under the author's direction, and draft and edit the text and
figures from the author's data. It is available at <https://claude.com>. The
author directed the work, reviewed all code, results and text, and is
responsible for them.

**Funding statement.** This work received no specific grant from any funding
agency, commercial or not-for-profit sectors.

**Competing interests.** The author declares none.

**Ethics statement.** The study used published aggregate data from
systematic reviews; no ethical approval was required.

**Data availability statement.** The source data are public [13]. The R
package, the analysis scripts and the derived tables are available at
<https://github.com/jnverbel/revtriage> under the MIT licence. The registered
protocol and its time stamp are at <https://osf.io/n28ah>. The analysis data
files of the Cochrane review versions published after 2019 were downloaded
from the Cochrane Library and cannot be redistributed; the list of reviews
and the scripts that read the files are provided.

---

## References

1. Shojania KG, Sampson M, Ansari MT, Ji J, Doucette S, Moher D. How quickly do systematic reviews go out of date? A survival analysis. *Ann Intern Med* 2007;147:224-233. doi:10.7326/0003-4819-147-4-200708210-00179
2. Garner P, Hopewell S, Chandler J, et al. When and how to update systematic reviews: consensus and checklist. *BMJ* 2016;354:i3507. doi:10.1136/bmj.i3507
3. Sutton AJ, Donegan S, Takwoingi Y, Garner P, Gamble C, Donald A. An encouraging assessment of methods to inform priorities for updating systematic reviews. *J Clin Epidemiol* 2009;62:241-251. doi:10.1016/j.jclinepi.2008.04.005
4. Langan D, Higgins JPT, Gregory W, Sutton AJ. Graphical augmentations to the funnel plot assess the impact of additional evidence on a meta-analysis. *J Clin Epidemiol* 2012;65:511-519. doi:10.1016/j.jclinepi.2011.10.009
5. Takwoingi Y, Hopewell S, Tovey D, Sutton AJ. A multicomponent decision tool for prioritising the updating of systematic reviews. *BMJ* 2013;347:f7191. doi:10.1136/bmj.f7191
6. Bashir R, Surian D, Dunn AG. The risk of conclusion change in systematic review updates can be estimated by learning from a database of published examples. *J Clin Epidemiol* 2019;110:42-49. doi:10.1016/j.jclinepi.2019.02.015
7. Bashir R, Dunn AG, Surian D. A rule-based approach for automatically extracting data from systematic reviews and their updates to model the risk of conclusion change. *Res Synth Methods* 2021;12:216-225. doi:10.1002/jrsm.1473
8. Núñez J. Five published signals for updating meta-analyses, applied and evaluated: an exploratory and confirmatory study of when they work and when they can be used at all. Preprint. Zenodo; 2026. doi:10.5281/zenodo.22050351
9. Collins GS, Reitsma JB, Altman DG, Moons KGM. Transparent reporting of a multivariable prediction model for individual prognosis or diagnosis (TRIPOD): the TRIPOD statement. *BMJ* 2015;350:g7594. doi:10.1136/bmj.g7594
10. DerSimonian R, Laird N. Meta-analysis in clinical trials. *Control Clin Trials* 1986;7:177-188. doi:10.1016/0197-2456(86)90046-2
11. Biggerstaff BJ, Tweedie RL. Incorporating variability in estimates of heterogeneity in the random effects model in meta-analysis. *Stat Med* 1997;16:753-768.
12. van Zwet E, Schwab S, Senn S. The statistical properties of RCTs and a proposal for shrinkage. *Stat Med* 2021;40:6107-6117. doi:10.1002/sim.9173
13. Schwab S, Kreiliger G, Held L. Assessing treatment effects and publication bias across different specialties in medicine: a meta-epidemiological study. *BMJ Open* 2021;11:e045942. doi:10.1136/bmjopen-2020-045942. Data: <https://osf.io/xjv9g/>.
14. IntHout J, Ioannidis JPA, Borm GF. The Hartung-Knapp-Sidik-Jonkman method for random effects meta-analysis is straightforward and considerably outperforms the standard DerSimonian-Laird method. *BMC Med Res Methodol* 2014;14:25. doi:10.1186/1471-2288-14-25
15. Morris TP, White IR, Crowther MJ. Using simulation studies to evaluate statistical methods. *Stat Med* 2019;38:2074-2102. doi:10.1002/sim.8086
