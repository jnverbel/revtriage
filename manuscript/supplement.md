# Supplementary material

Preprint, version 2, 30 November 2026.

## S1. Hyperparameters fixed in the software

| | Binary outcomes | Other outcomes |
|---|---|---|
| Beta prior on the true proportion of between-study variance | Beta(1.103, 3.049) | Beta(1.226, 1.178) |
| Signal-to-noise mixture, proportions | 0.483, 0.468, 0.049 | 0.758, 0.238, 0.004 |
| Signal-to-noise mixture, variances | 0.497, 6.630, 44.71 | 3.769, 18.97, 252.1 |
| Discordance tail, share and inflation | 0.0203, 4.928 | 0.0203, 4.928 |

Quadrature of the integral, by dimension:

| Dimension | Rule | Points |
|---|---|---|
| True proportion of between-study variance | Midpoint rule on (0, 0.999); weights are the normalised product of the Beta prior and the gamma likelihood of Q | 30 |
| Log variance scale of the new studies | Gauss-Hermite, nodes at 0 and plus or minus the square root of 3 standard deviations, weights 4/6, 1/6, 1/6; a single node when the existing studies have no spread | 3 |
| Pooled estimate of the new studies | 81 equal-probability points of the central normal component and 20 equally spaced points over plus or minus four inflated standard deviations; each point is weighted by the probability of its cell (between midpoints of neighbouring points) under the mixture of components and of the discordance tail | 101 |
| Internal Q of the new studies | Five equal-probability quantiles of the gamma approximation; degenerate at zero for one new study | 5 |

For several new studies the updated analysis is evaluated 45,450 times; for
one new study, 9,090 times. The grid is part of the fixed definition of the
method: changing it moves results in the third decimal.

## S2. Flow of the out-of-time check (development and validation reviews)

| Step | Meta-analyses |
|---|---|
| Published by November 2019, three or more studies, no repeated study, in 470 reviews with a later version read | 2,831 |
| No candidate analysis in the later version | 27 |
| Best candidate retains less than 80% of the studies | 743 |
| Tied candidates | 507 |
| Change of scale between versions | 15 |
| No new study | 675 |
| Later analysis already used by a better match | 30 |
| **Cases** | **834** (245 reviews) |

In 74% of cases the later analysis kept the comparison and outcome numbers of
2019; in 87% it retained every study; in 28% at least one retained study had
an edited effect.

## S3. TRIPOD checklist

The method is not a regression model fitted to the outcome, so items on model
building apply to its hyperparameters and to the comparators.

| Item | Where |
|---|---|
| 1 Title | Title |
| 2 Abstract | Abstract |
| 3a Background, 3b objectives | Section 1 |
| 4a Source of data, 4b dates | Section 2.6 |
| 5a Setting, 5b eligibility | Section 2.6 |
| 6a Outcome, 6b blinding | Section 2.6: the outcome is computed, not judged |
| 7a Predictors, 7b blinding | Sections 2.1, 2.2 and 2.7 |
| 8 Sample size | Section 2.6: all eligible meta-analyses; Table 1 |
| 9 Missing data | Section 2.6: studies without effect, standard error, year or size are excluded |
| 10a-10d Analysis, model, measures | Sections 2.2 to 2.4, 2.7 and 2.8 |
| 10e Model updating | None: nothing was refitted after validation |
| 11 Risk groups | Table 3: top 10%, 20% and 30% |
| 12 Differences between development and validation data | Table 1 |
| 13a Flow, 13b characteristics, 13c comparison | Table 1; S2; S5 |
| 14 Model development | Section 2.4; S1 |
| 15 Model specification | Sections 2.2 and 2.3; S1; the R package |
| 16 Performance | Tables 2 to 9; Figures 1 to 6; S6 |
| 17 Model updating | Not applicable |
| 18 Limitations | Section 4.5 |
| 19a, 19b Interpretation | Sections 4.1 to 4.4 |
| 20 Implications | Section 4.6 |
| 21 Supplementary information | This file; the repository |
| 22 Funding | Declarations |

## S4. Data-generating mechanisms of the simulation study

Every replication draws an existing meta-analysis of $k$ studies and $m$ new
studies.

- *Sizes.* $n_i$ log-normal with median 150 and log standard deviation 0.8,
  and at least 20.
- *Within-study variances.* $v_i = 4u_i/n_i$, with $u_i$ log-normal with log
  mean 0 and log standard deviation 0.25.
- *Between-study variance.* $\tau^2$ set so that the true $I^2$, against the
  typical within-study variance, is 0, 0.3 or 0.6.
- *True effects.* $\theta_i = \mu + \tau e_i$ with $e_i$ standard normal, and
  $y_i \sim N(\theta_i, v_i)$.
- *Mean effect.* $\mu$ is the signal-to-noise ratio of the existing analysis,
  drawn from the three-component mixture of S1 for other outcomes, times the
  standard error of that analysis.

Factors: $k \in \{3, 6, 15\}$, true $I^2 \in \{0, 0.3, 0.6\}$,
$m \in \{1, 3\}$, crossed with the mechanisms below (18 scenarios each); the
first is also run with $m \in \{6, 10\}$.

| Mechanism | Departure from the above |
|---|---|
| Model holds | None. The discordance tail of the method is not simulated |
| Heavy-tailed study effects | $e_i$ follows a $t$ distribution with 3 degrees of freedom, scaled to unit variance |
| Effect drifts towards the null | The new studies are centred at $0.6\mu$ |
| New studies reverse the effect | In 10% of replications the new studies are centred at $-\mu$ |
| Strong effects | Signal-to-noise ratio normal with standard deviation 6 |
| Exactly null effect | $\mu = 0$ |
| Noisy within-study variances | Log standard deviation of $u_i$ of 0.8 |
| New studies four times larger | Sizes of the new studies multiplied by 4 |
| Selected baselines | An existing study that is not significant is kept with probability 0.3; the new studies are not selected |
| Rare events | Binary data with a control risk of 5%; effects are log odds ratios from 2 by 2 tables, with 0.5 added when a cell is zero and studies without events redrawn; priors for binary outcomes |

Estimand: whether the status of the DerSimonian-Laird Wald analysis changes.
Methods: the study-level method with its fixed priors, and the formula with
the heterogeneity variance fixed at its estimate. Performance: mean predicted
minus observed frequency with its Monte Carlo standard error (at most 0.011),
decile error, AUC and Brier score, per scenario; 2,000 replications each.

## S5. Flow of the registered out-of-time evaluation (final-set reviews)

| Step | Meta-analyses |
|---|---|
| Published by November 2019, three or more studies, no repeated study, in 190 reviews with a later version read (of 192 identified) | 1,244 |
| No candidate analysis in the later version | 19 |
| Best candidate retains less than 80% of the studies | 459 |
| Tied candidates | 224 |
| Change of scale between versions | 1 |
| No new study | 179 |
| New study unusable | 1 |
| Later analysis already used by a better match | 18 |
| **Cases** | **343** (90 reviews) |

In 50% of cases the later analysis kept the comparison and outcome numbers of
2019; in 80% it retained every study; in 24% at least one retained study had
an edited effect. The recipe reproduced the 2019 effects in 100% of 11,471
binary and 5,772 continuous rows.

## S6. Tables behind the calibration figures

Groups are equal-size fractions of the cases ordered by predicted
probability; intervals are exact binomial.

**Figure 1A. Final set, not significant at baseline (tenths).**

| Group | Cases | Mean predicted | Observed (95% CI) |
|---|---|---|---|
| 1 | 330 | 0.0% | 0.0% (0.0 to 1.1) |
| 2 | 329 | 0.0% | 0.3% (0.0 to 1.7) |
| 3 | 330 | 0.0% | 0.3% (0.0 to 1.7) |
| 4 | 329 | 0.2% | 0.3% (0.0 to 1.7) |
| 5 | 330 | 2.4% | 2.4% (1.1 to 4.7) |
| 6 | 329 | 8.8% | 7.0% (4.5 to 10.3) |
| 7 | 329 | 18.3% | 12.5% (9.1 to 16.5) |
| 8 | 330 | 29.0% | 26.1% (21.4 to 31.2) |
| 9 | 329 | 42.6% | 33.7% (28.6 to 39.1) |
| 10 | 330 | 62.8% | 58.5% (53.0 to 63.9) |

**Figure 1B. Final set, significant at baseline (tenths).**

| Group | Cases | Mean predicted | Observed (95% CI) |
|---|---|---|---|
| 1 | 189 | 0.2% | 0.0% (0.0 to 1.9) |
| 2 | 189 | 0.5% | 0.5% (0.0 to 2.9) |
| 3 | 188 | 1.3% | 0.5% (0.0 to 2.9) |
| 4 | 189 | 2.7% | 1.1% (0.1 to 3.8) |
| 5 | 188 | 5.0% | 4.8% (2.2 to 8.9) |
| 6 | 189 | 8.3% | 4.2% (1.8 to 8.2) |
| 7 | 188 | 12.3% | 11.2% (7.0 to 16.6) |
| 8 | 189 | 16.8% | 13.8% (9.2 to 19.5) |
| 9 | 188 | 23.1% | 28.2% (21.9 to 35.2) |
| 10 | 189 | 34.7% | 39.7% (32.7 to 47.0) |

**Figure 4. Shelf life within 2 years, final set (tenths).**

| Group | Cases | Mean predicted | Observed (95% CI) |
|---|---|---|---|
| 1 | 762 | 0.0% | 0.3% (0.0 to 0.9) |
| 2 | 761 | 0.1% | 0.3% (0.0 to 0.9) |
| 3 | 761 | 0.3% | 0.3% (0.0 to 0.9) |
| 4 | 761 | 0.6% | 0.4% (0.1 to 1.1) |
| 5 | 762 | 1.0% | 1.2% (0.5 to 2.2) |
| 6 | 761 | 1.8% | 1.3% (0.6 to 2.4) |
| 7 | 761 | 3.2% | 2.0% (1.1 to 3.2) |
| 8 | 761 | 5.3% | 3.9% (2.7 to 5.6) |
| 9 | 761 | 9.3% | 8.1% (6.3 to 10.3) |
| 10 | 762 | 20.1% | 20.5% (17.7 to 23.5) |

**Figure 4. Shelf life within 5 years, final set (tenths).**

| Group | Cases | Mean predicted | Observed (95% CI) |
|---|---|---|---|
| 1 | 605 | 0.1% | 0.2% (0.0 to 0.9) |
| 2 | 604 | 0.5% | 0.3% (0.0 to 1.2) |
| 3 | 604 | 1.1% | 1.0% (0.4 to 2.1) |
| 4 | 604 | 2.0% | 2.0% (1.0 to 3.4) |
| 5 | 604 | 3.2% | 2.8% (1.6 to 4.5) |
| 6 | 604 | 4.8% | 5.3% (3.7 to 7.4) |
| 7 | 604 | 7.3% | 6.5% (4.6 to 8.7) |
| 8 | 604 | 11.0% | 10.3% (8.0 to 13.0) |
| 9 | 604 | 17.1% | 16.4% (13.5 to 19.6) |
| 10 | 604 | 32.0% | 33.3% (29.5 to 37.2) |

**Figure 4. Shelf life within 10 years, final set (tenths).**

| Group | Cases | Mean predicted | Observed (95% CI) |
|---|---|---|---|
| 1 | 375 | 0.3% | 0.3% (0.0 to 1.5) |
| 2 | 374 | 1.4% | 1.6% (0.6 to 3.5) |
| 3 | 374 | 2.8% | 4.0% (2.3 to 6.5) |
| 4 | 374 | 4.4% | 4.5% (2.7 to 7.2) |
| 5 | 374 | 6.2% | 8.0% (5.5 to 11.3) |
| 6 | 374 | 8.4% | 5.9% (3.7 to 8.8) |
| 7 | 374 | 11.5% | 9.9% (7.1 to 13.4) |
| 8 | 374 | 16.4% | 18.4% (14.6 to 22.8) |
| 9 | 374 | 23.9% | 24.3% (20.1 to 29.0) |
| 10 | 375 | 41.4% | 41.6% (36.6 to 46.8) |

**Figure 5A. Registered out-of-time evaluation, final-set reviews (fifths).**

| Group | Cases | Mean predicted | Observed (95% CI) |
|---|---|---|---|
| 1 | 69 | 0.0% | 0.0% (0.0 to 5.2) |
| 2 | 68 | 1.2% | 4.4% (0.9 to 12.4) |
| 3 | 69 | 7.0% | 2.9% (0.4 to 10.1) |
| 4 | 68 | 19.8% | 19.1% (10.6 to 30.5) |
| 5 | 69 | 45.5% | 49.3% (37.0 to 61.6) |

**Figure 5C. Unplanned out-of-time check, development and validation reviews (fifths).**

| Group | Cases | Mean predicted | Observed (95% CI) |
|---|---|---|---|
| 1 | 167 | 0.0% | 0.0% (0.0 to 2.2) |
| 2 | 167 | 1.1% | 3.0% (1.0 to 6.8) |
| 3 | 166 | 6.5% | 9.0% (5.1 to 14.5) |
| 4 | 167 | 19.3% | 16.2% (10.9 to 22.6) |
| 5 | 167 | 44.0% | 52.7% (44.8 to 60.5) |

