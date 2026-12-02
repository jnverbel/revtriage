# Supplementary material

Predicting a change of statistical significance when meta-analyses are updated under restricted maximum likelihood and the Hartung-Knapp-Sidik-Jonkman interval: a registered evaluation in Cochrane reviews.

## S1. What is exact and what is approximate in the calculation

### Notation

- Existing analysis: $k$ studies with estimates $y_i$ and variances $v_i = s_i^2$.
- New studies: $m$ studies with estimates $y^*_j$ and variances $v^*_j$. In the model $v^*_j$ is inversely proportional to the size $n^*_j$, so that $R = \max_j v^*_j / \min_j v^*_j = n^*_{\max}/n^*_{\min}$.
- Weights for a between-study variance $t \ge 0$: $w_i(t) = 1/(v_i + t)$ and $\omega_j(t) = 1/(v^*_j + t)$. Write $A(t) = \sum_j \omega_j(t)$ and $W(t) = \sum_i w_i(t) + A(t)$.
- Fixed-effect summary of the new studies: $\bar y^* = \sum_j \omega_j(0)\,y^*_j / A(0)$ and $Q^* = \sum_j \omega_j(0)\,(y^*_j - \bar y^*)^2$.
- Updated analysis: $\hat\tau^2$ (DerSimonian-Laird or REML), $\hat\mu = \sum w\,y / W$ with weights at $t = \hat\tau^2$, and half-width of the interval
  - Wald-type: $z_{1-\alpha/2} / \sqrt{W(\hat\tau^2)}$;
  - HKSJ, not truncated: $t_{k+m-1,\,1-\alpha/2}\,\sqrt{S(\hat\tau^2) / \big((k+m-1)\,W(\hat\tau^2)\big)}$, with $S(t)$ the weighted sum of squares around $\hat\mu$;
  - decision tree: HKSJ if $\hat\tau^2 > 0$ and there are more than two studies; Wald-type otherwise.
- Event: the status of the updated interval against the threshold differs from that of the existing analysis, analysed with the same rule.
- Predictive model (that of the published method): given the true heterogeneity $\tau^2$ and the effect $\theta$, the $y^*_j$ are independent normal with mean $\theta$ and variance $v^*_j + \tau^2$; with a small probability the deviation of $\bar y^*$ from its centre is multiplied by a factor (discordant evidence), leaving the internal deviations untouched.

The calculation integrates over $(\tau^2, \bar y^*, Q^*)$ and, at each point, evaluates the updated analysis as a function of $(\bar y^*, Q^*)$.

### Proposition 1: exact cases

**Statement.** If there is one new study ($m = 1$) or all new studies have the same variance, then, for the six analyses (DerSimonian-Laird or REML; Wald-type, HKSJ or the decision tree) and for the prediction interval:

1. the updated analysis is a deterministic function of $(\bar y^*, Q^*)$;
2. under the model, $\bar y^*$ and $Q^*$ are independent given $(\theta, \tau^2)$, and $Q^*$ follows exactly the gamma distribution that the calculation uses.

Hence the probability computed equals that of the model, up to the error of the numerical integration.

**Proof.** With $m = 1$ there is no internal dispersion ($Q^* = 0$, $\bar y^* = y^*_1$) and nothing to prove. With equal variances $v^*$, every new weight is $\omega(t) = 1/(v^* + t)$ and $\bar y^*$ is the arithmetic mean. For any $t$ and any $\mu$:

- $\sum_j \omega_j(t)\,y^*_j = m\,\omega(t)\,\bar y^*$;
- $\sum_j \omega_j(t)\,(y^*_j - \mu)^2 = \omega(t)\,\big[v^* Q^* + m(\bar y^* - \mu)^2\big]$;
- $\sum_j \omega_j(t)^2\,(y^*_j - \mu)^2 = \omega(t)^2\,\big[v^* Q^* + m(\bar y^* - \mu)^2\big]$.

The pooled estimate, the $Q$ of DerSimonian-Laird, the restricted likelihood and its derivative, and the HKSJ sum of squares depend on the new studies only through these three sums, and therefore on $(\bar y^*, Q^*)$. The expressions in the code reduce to them when the variances are equal (the ratios of expectations of Proposition 2 are $\omega(t)\,v^*$ and $\omega(t)^2 v^*$). For part 2, the mean and the sum of squares of normal variables with equal variance are independent, and $Q^* = (1 + \tau^2/v^*)\,\chi^2_{m-1}$, a gamma distribution of shape $(m-1)/2$: the one obtained by matching the mean and variance of $Q^*$, which is how the calculation builds it. $\blacksquare$

**Remark.** Under DerSimonian-Laird, $\hat\tau^2$ is an exact function of $(\bar y^*, Q^*)$ whatever the sizes, because the total $Q$ splits without error into that of the existing studies, the internal one of the new studies and a between-group term.

### Proposition 2: what is approximated when sizes differ

**Statement.** With unequal variances the calculation replaces three quantities that $(\bar y^*, Q^*)$ do not determine:

| Exact quantity | Substitute | Where it enters |
|---|---|---|
| $\sum_j \omega_j(t)\,y^*_j$ | $A(t)\,\bar y^*$ | pooled estimate (every analysis) |
| $\sum_j \omega_j(t)\,(y^*_j - \bar y^*)^2$ | $Q^*\,r_1(t)$ | HKSJ and the restricted likelihood |
| $\sum_j \omega_j(t)^2\,(y^*_j - \bar y^*)^2$ | $Q^*\,r_2(t)$ | derivative of the restricted likelihood |

with $r_p(t) = \sum_j \omega_j(t)^p d_j \big/ \sum_j \omega_j(0)\,d_j$ and $d_j = \mathrm{E}\big[(y^*_j - \bar y^*)^2\big]$ given the true heterogeneity. Each substitute:

1. has the same expectation as the exact quantity for every fixed $t$;
2. equals it when the variances are equal; the first two also when $t = 0$.

**Proof.** (1) $\sum_j \omega_j(t)\,y^*_j - A(t)\,\bar y^*$ is a linear combination of the $y^*_j$ whose coefficients add to zero, so its expectation given $\theta$ is zero. For the other two, $\mathrm{E}[Q^*] = \sum_j \omega_j(0)\,d_j$ by the definition of $d_j$, so $\mathrm{E}[Q^*\,r_p(t)] = \sum_j \omega_j(t)^p d_j$, the expectation of the exact quantity. (2) With equal variances it is Proposition 1. With $t = 0$, the $\omega_j(0)$ are the fixed-effect weights: the first row is the definition of $\bar y^*$ and the second that of $Q^*$ ($r_1(0) = 1$). The third row enters only when REML is solved. $\blacksquare$

Sums of squares around the pooled estimate $\hat\mu$ are expanded around $\bar y^*$; the cross terms are linear in the $y^*_j - \bar y^*$ and are replaced, as in the first row, by their expectation, which is zero.

**Consequence.** With DerSimonian-Laird and the Wald-type interval (the published method) only the first row acts. The new analyses add the second and third, which is why their error with very unequal sizes is somewhat larger.

### Proposition 3: bounds on the substitutes

**Statement.** For every $t \ge 0$ and any data:

1. Internal sum (HKSJ): $\big|\sum_j \omega_j(t)\,(y^*_j - \bar y^*)^2 - Q^*\,r_1(t)\big| \le \dfrac{\sqrt R - 1}{\sqrt R + 1}\;Q^*$.
2. Pooled estimate: the difference between the exact one and the one computed, at the same $t$, satisfies $\big|\hat\mu_{\text{exact}} - \hat\mu_{\text{computed}}\big| \le \dfrac{A(t)}{W(t)} \cdot \dfrac{R - 1}{2} \cdot \sqrt{Q^*/A(0)}$.
3. Sum in the derivative of the restricted likelihood: $\big|\sum_j \omega_j(t)^2 (y^*_j - \bar y^*)^2 - Q^*\,r_2(t)\big| \le \Big(\dfrac{b(t)}{v^*_{\min} + t} - \dfrac{a(t)}{v^*_{\max} + t}\Big) Q^*$, with $a(t) = v^*_{\min}/(v^*_{\min}+t)$ and $b(t) = v^*_{\max}/(v^*_{\max}+t)$.

The three bounds vanish when $R = 1$ or when the new studies coincide ($Q^* = 0$).

**Proof.** Let $g_j = \omega_j(t)/\omega_j(0) = v^*_j/(v^*_j + t)$, increasing in $v^*_j$, so that $a(t) \le g_j \le b(t)$.

(1) $\sum_j \omega_j(t)(y^*_j - \bar y^*)^2 = \sum_j g_j\,\omega_j(0)(y^*_j - \bar y^*)^2$ lies between $a(t)\,Q^*$ and $b(t)\,Q^*$. Since $d_j \ge 0$, $r_1(t)$ is a weighted average of the $g_j$ and also lies between $a(t)$ and $b(t)$. The difference is at most $(b(t) - a(t))\,Q^*$, and $b(t) - a(t) = t\,(v^*_{\max} - v^*_{\min}) / \big((v^*_{\min}+t)(v^*_{\max}+t)\big)$ is largest at $t = \sqrt{v^*_{\min} v^*_{\max}}$, where it equals $(\sqrt R - 1)/(\sqrt R + 1)$.

(2) The difference of the estimates is $\frac{A(t)}{W(t)}(\bar y^*_t - \bar y^*)$, with $\bar y^*_t$ the mean of the new studies with weights $\omega_j(t)$. If $\pi_j = \omega_j(0)/A(0)$ and $\bar g = \sum_j \pi_j g_j$, then $\bar y^*_t - \bar y^* = \sum_j \pi_j \frac{g_j - \bar g}{\bar g}(y^*_j - \bar y^*)$, because $\sum_j \pi_j (y^*_j - \bar y^*) = 0$. By the Cauchy-Schwarz inequality its absolute value is at most $\frac{\mathrm{sd}_\pi(g)}{\bar g}\sqrt{Q^*/A(0)}$. The standard deviation of a variable in $[a, b]$ is at most $(b-a)/2$ and $\bar g \ge a$, so $\frac{\mathrm{sd}_\pi(g)}{\bar g} \le \frac{b(t) - a(t)}{2\,a(t)} = \frac{t\,(v^*_{\max} - v^*_{\min})}{2\,v^*_{\min}(v^*_{\max} + t)} \le \frac{R-1}{2}$.

(3) As (1), with $\omega_j(t)^2/\omega_j(0) = g_j\,\omega_j(t)$, which lies between $a(t)/(v^*_{\max}+t)$ and $b(t)/(v^*_{\min}+t)$. $\blacksquare$

**Reading.** With the largest new study four times the smallest ($R = 4$), the internal HKSJ sum departs by at most a third of $Q^*$; with $R = 2$, by 17%. These are worst-case bounds on the ingredients, not on the probability.

### Properties that hold by construction

For the six analyses the probability does not change when the signs of the estimates and of the threshold are reversed, when estimates, standard errors and threshold are multiplied by a positive constant, or when the studies are reordered. Two decisions guarantee it: REML is defined as the global maximum of the restricted likelihood over $t \ge 0$, found by a scan in multiples of the typical within-study variance, and not as the end point of an iteration; and "between-study variance above zero" is strictly $\hat\tau^2 > 0$, with no absolute tolerance. The three invariances are tested in the package.

### What is not proved

- **A bound on the probability.** There are only the bounds on the ingredients and the measurement of S2. The probability changes only in the cases in which the updated interval is closer to the threshold than the perturbation.
- **The distribution of $Q^*$ and its independence of $\bar y^*$ with unequal sizes.** The calculation uses a gamma distribution with the correct mean and variance and treats $\bar y^*$ and $Q^*$ as independent. Both are exact with equal sizes or with no true heterogeneity; in general they are approximations, included in the measurement of S2.
- **That the REML scan always finds every maximum.** It uses four points per decade; two local maxima less than a quarter of a decade apart could be taken for one, and the root-finder could then stop at the minimum between them. The solver is tested in the package against a brute-force search on a grid of 3,000 points in 60 simulated meta-analyses, and it agreed with `metafor` on 300 updated meta-analyses of the development set (section 3.8 of the paper).
- **The prediction interval.** Proposition 1 covers it, but it is not in the package: only in the analysis code. It is $\hat\mu \pm z_{1-\alpha/2}\sqrt{\hat\tau^2 + 1/W(\hat\tau^2)}$ with the Wald-type standard error and $\hat\mu \pm t_{K-1,\,1-\alpha/2}\sqrt{\hat\tau^2 + S(\hat\tau^2)/((K-1)\,W(\hat\tau^2))}$ with the HKSJ standard error, for an analysis of $K$ studies; under the decision tree the second is used when $\hat\tau^2 > 0$ and $K > 2$.

## S2. The calculation against an exact simulation of its own model

On 400 development cases, with 4,000 draws each (Monte Carlo error of up to 0.008), every new study was drawn from the model and the analysis re-run.

| | One new study | Several new studies |
|---|---|---|
| Mean absolute difference, across analyses | 0.002 to 0.003 | 0.005 to 0.006 |
| Mean bias | | -0.001 to +0.002 |

Over all 400 cases the correlation between the calculation and the simulation was 0.999.

REML with the decision tree, several new studies, by the ratio of the largest to the smallest:

| Ratio of sizes | Cases | Mean absolute difference | Largest difference |
|---|---|---|---|
| up to 2 | 55 | 0.0035 | 0.022 |
| 2 to 5 | 77 | 0.0037 | 0.023 |
| 5 to 15 | 42 | 0.0073 | 0.025 |
| above 15 | 26 | 0.0147 | 0.078 |

With one new study the difference is of the order of the Monte Carlo error, as Proposition 1 predicts. In the development set 47% of the cases have several new studies.

## S3. TRIPOD+AI checklist

The units of this study are meta-analyses of Cochrane reviews, not patients, and the index method is a calculation fitted to no outcome, so several items do not apply or apply to its fixed hyperparameters, which are those of the published method (reference 4), and to the comparators. Items marked D apply to model development and E to evaluation.

| Item | Where |
|---|---|
| 1 Title | Title |
| 2 Abstract | Abstract |
| 3a Background and rationale | Section 1 |
| 3b Target population, intended purpose and users | Sections 1 and 4.6: groups that set priorities for updating reviews |
| 3c Health inequalities | Not applicable: the units are meta-analyses |
| 4 Objectives | Section 1, last paragraph |
| 5a Sources of data | Sections 2.4 and 2.5 |
| 5b Dates | Section 2.4 (reviews selected on 11 November 2019; cut years and five-year windows); section 2.5 (versions published after 2019) |
| 6a Setting | Section 2.4: Cochrane reviews of interventions |
| 6b Eligibility | Section 2.4 (cases); section 2.5 (matching rules) |
| 6c Treatments | Not applicable |
| 7 Data preparation | Section 2.4 (analysis scale); section 2.5 (one recipe for the effects of both versions); S7 |
| 8a Outcome and time horizon | Sections 2.1 and 2.4: change of status when the studies of the following five years are added |
| 8b, 8c Outcome assessors and blinding | Not applicable: the outcome is computed, not judged |
| 9a Choice of predictors (D) | Section 2.2 and reference 4 for the calculation; section 2.7 for the comparators |
| 9b Definition of predictors | Sections 2.1 and 2.7 |
| 9c Predictor assessors | Not applicable |
| 10 Study size | Section 2.4: all eligible meta-analyses of the held-out reviews; section 2.10 (how often the hypotheses would hold on a set of that size) |
| 11 Missing data | Section 3.3: no case was excluded; S7 for the versions published after 2019 |
| 12a How the data were used (D) | Sections 2.4 and 2.10 |
| 12b Handling of predictors (D) | Sections 2.2, 2.3 and 2.7 |
| 12c Type of model, building steps, tuning (D) | Sections 2.2 and 2.3: nothing fitted to the outcome and no hyperparameter re-estimated; section 2.7 for the comparators |
| 12d Heterogeneity across clusters | Section 2.8: intervals from resamples of whole reviews; section 3.5 for subgroups |
| 12e Performance measures | Section 2.8 |
| 12f Model updating (E) | None: nothing was refitted or recalibrated |
| 12g How predictions were calculated (E) | Sections 2.3 and 2.11: the R package at the registered commit |
| 13 Class imbalance | No method for class imbalance was used |
| 14 Fairness | Not applicable to meta-analyses; performance by type of outcome and by design is in section 3.5 |
| 15 Model output (D) | Section 2.1: a probability; no classification threshold |
| 16 Differences between development and evaluation data | Section 2.4 (same source and rules, split by a hash of the review); Table 2 |
| 17 Ethical approval | Declarations |
| 18a Funding, 18b conflicts of interest | Declarations |
| 18c Protocol, 18d registration | Declarations; section 2 |
| 18e Data sharing, 18f code sharing | Declarations |
| 19 Patient and public involvement | None |
| 20a Flow | Table 2; S7 |
| 20b Characteristics, 20c comparison with the development data (E) | Table 2 |
| 21 Numbers of units and of outcome events in each analysis | Tables 2, 3 and 5 to 7 |
| 22 Full model (D) | Sections 2.2 and 2.3; S1; reference 4; the R package |
| 23a Performance with confidence intervals, key subgroups | Tables 3 to 8; Figures 2 to 6; S5 to S7. The subgroup analyses are point estimates |
| 23b Heterogeneity of performance across clusters | Not examined beyond the resampling of whole reviews |
| 24 Model updating (E) | None |
| 25 Interpretation | Sections 4.1 to 4.4 |
| 26 Limitations | Section 4.5 |
| 27a Poor or unavailable input data (D), 27b user interaction (D) | Section 4.6: the inputs are the existing studies and the sizes of the new ones, passed to one function |
| 27c Next steps | Sections 4.5 and 4.6; the registered prospective follow-up is in section 2.5 and the Declarations |

## S4. Simulation study

The data-generating mechanisms are those of the earlier paper (its Supplement S4). Every replication draws an existing meta-analysis of $k$ studies and $m$ new studies: sizes log-normal with median 150 and log standard deviation 0.8, at least 20; within-study variances $v_i = 4u_i/n_i$ with $u_i$ log-normal (log standard deviation 0.25); $\tau^2$ set so that the true $I^2$ is 0, 0.3 or 0.6; true effects normal around a mean drawn from the prior on the signal-to-noise ratio. Factors: $k \in \{3, 6, 15\}$, true $I^2 \in \{0, 0.3, 0.6\}$, $m \in \{1, 3\}$, crossed with ten mechanisms (18 scenarios each); the first is also run with $m \in \{6, 10\}$.

| Mechanism | Departure from the above |
|---|---|
| Model holds | None. The discordance tail of the method is not simulated |
| Heavy-tailed study effects | Study effects follow a $t$ distribution with 3 degrees of freedom, scaled to unit variance |
| Effect drifts towards the null | The new studies are centred at 0.6 times the mean effect |
| New studies reverse the effect | In 10% of replications the new studies are centred at minus the mean effect |
| Strong effects | Signal-to-noise ratio normal with standard deviation 6 |
| Exactly null effect | Mean effect of zero |
| Noisy within-study variances | Log standard deviation of $u_i$ of 0.8 |
| New studies four times larger | Sizes of the new studies multiplied by 4 |
| Selected baselines | An existing study that is not significant is kept with probability 0.3; the new studies are not selected |
| Rare events | Binary data with a control risk of 5%; priors for binary outcomes |

Estimands: whether the status changes under REML with the decision tree (Table 8 of the paper), with the Wald-type interval and with HKSJ in every analysis, and whether the status of the prediction interval changes. Methods: the extended calculation under each analysis, and the published method scored against the decision tree. Performance: mean predicted minus observed frequency (Monte Carlo standard error at most 0.020), decile error, AUC and Brier score, per scenario; 600 replications each.

**Table S1. Simulation study, other events: mean predicted minus observed / worst scenario / AUC, by mechanism (18 scenarios each, 1 or 3 new studies).**

| Data mechanism | REML, Wald-type | REML, HKSJ in every analysis | Prediction interval, decision tree |
|---|---|---|---|
| Model holds | +0.013 / +0.031 / 0.907 | +0.001 / -0.033 / 0.929 | +0.007 / +0.021 / 0.896 |
| Heavy-tailed study effects | +0.011 / +0.031 / 0.916 | +0.001 / -0.042 / 0.927 | +0.001 / +0.026 / 0.888 |
| Effect drifts towards the null | +0.011 / +0.040 / 0.880 | +0.012 / +0.057 / 0.901 | -0.002 / -0.026 / 0.880 |
| New studies reverse the effect | -0.012 / -0.047 / 0.857 | -0.007 / -0.055 / 0.890 | -0.010 / -0.038 / 0.886 |
| Strong effects | +0.010 / +0.019 / 0.958 | +0.003 / +0.016 / 0.960 | +0.009 / +0.056 / 0.909 |
| Exactly null effect | +0.031 / +0.131 / 0.885 | +0.017 / +0.085 / 0.923 | +0.007 / +0.042 / 0.961 |
| Noisy within-study variances | +0.007 / +0.035 / 0.890 | -0.001 / -0.041 / 0.905 | +0.000 / -0.031 / 0.878 |
| New studies four times larger | +0.003 / +0.022 / 0.886 | -0.006 / -0.086 / 0.903 | -0.007 / -0.076 / 0.841 |
| Selected baselines | +0.013 / +0.051 / 0.905 | +0.009 / +0.027 / 0.928 | -0.005 / +0.035 / 0.897 |
| Rare events | +0.010 / +0.038 / 0.906 | +0.001 / +0.033 / 0.921 | +0.004 / +0.024 / 0.907 |

Scenarios outside 3 percentage points under the decision tree, in decreasing order of error (mechanism, existing studies, true $I^2$, new studies, mean predicted minus observed):

| Mechanism | Existing studies | True $I^2$ | New studies | Mean predicted minus observed |
|---|---|---|---|---|
| Exactly null effect | 3 | 0.0 | 3 | +0.078 |
| New studies four times larger | 3 | 0.0 | 3 | -0.060 |
| Exactly null effect | 3 | 0.3 | 3 | +0.057 |
| Exactly null effect | 6 | 0.0 | 3 | +0.051 |
| Exactly null effect | 3 | 0.6 | 3 | +0.043 |
| New studies reverse the effect | 6 | 0.0 | 3 | -0.041 |
| Exactly null effect | 6 | 0.3 | 3 | +0.039 |
| Model holds | 3 | 0.0 | 6 | -0.038 |
| Model holds | 3 | 0.6 | 10 | +0.037 |
| Exactly null effect | 6 | 0.6 | 3 | +0.037 |
| New studies four times larger | 3 | 0.3 | 3 | -0.036 |
| Model holds | 3 | 0.3 | 6 | -0.035 |
| Effect drifts towards the null | 6 | 0.0 | 3 | +0.035 |
| New studies reverse the effect | 3 | 0.0 | 3 | -0.034 |
| Effect drifts towards the null | 3 | 0.6 | 3 | +0.033 |
| Selected baselines | 6 | 0.3 | 3 | +0.032 |
| New studies reverse the effect | 6 | 0.6 | 1 | -0.031 |

## S5. Validation set

The validation set was opened in the same session as the final set and carries no criterion.

**Table S2. Share of all status changes captured when only a share of the portfolio is updated: validation set.**

| Ranking by | Top 10% | Top 20% | Top 30% |
|---|---|---|---|
| Extended calculation | 42.0% | 66.0% | 81.5% |
| Logistic model | 38.7% | 61.3% | 74.6% |
| Random forest | 40.6% | 65.0% | 78.4% |
| Published method | 21.6% | 41.3% | 56.8% |
| Closeness to threshold | 29.3% | 49.8% | 62.7% |
| At random | 10.0% | 20.0% | 30.0% |
| Best possible | 74.3% | 100.0% | 100.0% |

**Table S3. Sensitivity analyses, validation set, primary analysis.**

| Analysis | Cases | Changes | AUC, calculation | AUC, logistic | AUC, forest | Predicted minus observed, gain / lose |
|---|---|---|---|---|---|---|
| Binary outcomes | 2,140 | 259 | 0.876 | 0.838 | 0.867 | +0.018 / +0.027 |
| Other outcomes | 1,026 | 167 | 0.889 | 0.838 | 0.865 | +0.008 / -0.002 |
| One new study | 1,677 | 178 | 0.910 | 0.853 | 0.885 | +0.005 / +0.031 |
| Several new studies | 1,489 | 248 | 0.848 | 0.819 | 0.845 | +0.028 / +0.004 |
| Several, sizes within a factor of 5 | 990 | 152 | 0.857 | 0.840 | 0.847 | +0.025 / +0.023 |
| Several, sizes beyond a factor of 5 | 499 | 96 | 0.828 | 0.778 | 0.839 | +0.033 / -0.042 |
| Five or more existing studies | 1,207 | 137 | 0.885 | 0.836 | 0.876 | +0.017 / +0.018 |
| Randomised trials only | 848 | 119 | 0.874 | 0.844 | 0.852 | +0.021 / +0.013 |
| HKSJ variance factor truncated at one in the outcome | 3,166 | 439 | 0.873 | | | +0.017 / -0.004 |

With the truncated factor the outcome is the same as untruncated in 98.5% of the cases.

**Table S4. The four analyses and the prediction interval, validation set. The outcome with DerSimonian-Laird and HKSJ in every analysis was known before registration.**

| Analysis | Significant at baseline | Status changes | AUC, calculation (95% CI) | Difference with logistic | Difference with forest | Difference with the published method | Decile error: calculation / logistic / forest | Predicted minus observed, gain / lose |
|---|---|---|---|---|---|---|---|---|
| REML, decision tree (primary) | 28.5% | 426 (13.5%) | 0.882 (0.866 to 0.897) | 0.044 (0.030 to 0.057) | 0.015 (0.005 to 0.025) | 0.124 (0.105 to 0.146) | 0.019 / 0.012 / 0.015 | +0.015 / +0.017 |
| REML, Wald-type | 36.0% | 407 (12.9%) | 0.878 (0.862 to 0.894) | 0.025 (0.013 to 0.037) | 0.023 (0.014 to 0.033) | 0.021 (0.012 to 0.030) | 0.019 / 0.016 / 0.010 | +0.015 / +0.019 |
| REML, HKSJ in every analysis | 27.4% | 472 (14.9%) | 0.893 (0.877 to 0.908) | 0.036 (0.024 to 0.049) | 0.011 (0.003 to 0.019) | 0.146 (0.126 to 0.167) | 0.016 / 0.021 / 0.012 | +0.009 / +0.010 |
| DerSimonian-Laird, HKSJ in every analysis | 27.1% | 473 (14.9%) | 0.896 (0.882 to 0.911) | 0.030 (0.019 to 0.043) | 0.008 (0.000 to 0.015) | 0.150 (0.129 to 0.172) | 0.014 / 0.023 / 0.017 | +0.010 / +0.005 |

| Prediction interval | Excludes the null at baseline | Status changes | AUC | Decile error | Predicted minus observed, gain / lose |
|---|---|---|---|---|---|
| Normal multiplier, Wald-type error | 24.6% | 398 | 0.854 | 0.022 | +0.007 / -0.035 |
| t multiplier, HKSJ error | 19.1% | 446 | 0.880 | 0.019 | -0.001 / -0.048 |
| Decision tree | 20.2% | 410 | 0.868 | 0.019 | +0.005 / -0.033 |

Prediction interval, final set:

| Prediction interval | Excludes the null at baseline | Status changes | AUC | Decile error | Predicted minus observed, gain / lose |
|---|---|---|---|---|---|
| Normal multiplier, Wald-type error | 23.1% | 632 | 0.878 | 0.005 | +0.012 / -0.045 |
| t multiplier, HKSJ error | 17.5% | 649 | 0.894 | 0.015 | +0.008 / -0.026 |
| Decision tree | 18.9% | 645 | 0.891 | 0.005 | +0.008 / -0.050 |

## S6. Tables behind the calibration figures

**Figure 2A. Final set, not significant at baseline (tenths).**

| Group | Cases | Mean predicted | Observed (95% CI) |
|---|---|---|---|
| 1 | 380 | 0.0% | 0.0% (0.0 to 1.0) |
| 2 | 380 | 0.0% | 0.0% (0.0 to 1.0) |
| 3 | 380 | 0.0% | 0.3% (0.0 to 1.5) |
| 4 | 379 | 0.0% | 0.0% (0.0 to 1.0) |
| 5 | 380 | 1.0% | 1.3% (0.4 to 3.0) |
| 6 | 380 | 6.0% | 4.2% (2.4 to 6.7) |
| 7 | 379 | 15.2% | 13.2% (10.0 to 17.0) |
| 8 | 380 | 27.7% | 22.4% (18.3 to 26.9) |
| 9 | 380 | 44.0% | 40.8% (35.8 to 45.9) |
| 10 | 380 | 72.8% | 67.4% (62.4 to 72.1) |

**Figure 2B. Final set, significant at baseline (tenths).**

| Group | Cases | Mean predicted | Observed (95% CI) |
|---|---|---|---|
| 1 | 139 | 0.2% | 0.7% (0.0 to 3.9) |
| 2 | 138 | 0.6% | 0.0% (0.0 to 2.6) |
| 3 | 138 | 1.6% | 0.7% (0.0 to 4.0) |
| 4 | 138 | 3.3% | 4.3% (1.6 to 9.2) |
| 5 | 139 | 5.8% | 4.3% (1.6 to 9.2) |
| 6 | 138 | 9.1% | 9.4% (5.1 to 15.6) |
| 7 | 138 | 14.4% | 10.1% (5.7 to 16.4) |
| 8 | 138 | 20.9% | 18.1% (12.1 to 25.6) |
| 9 | 138 | 29.2% | 36.2% (28.2 to 44.8) |
| 10 | 139 | 41.5% | 51.8% (43.2 to 60.3) |

**Validation set, not significant at baseline (tenths).**

| Group | Cases | Mean predicted | Observed (95% CI) |
|---|---|---|---|
| 1 | 227 | 0.0% | 0.4% (0.0 to 2.4) |
| 2 | 226 | 0.0% | 0.0% (0.0 to 1.6) |
| 3 | 226 | 0.0% | 0.4% (0.0 to 2.4) |
| 4 | 227 | 0.0% | 0.0% (0.0 to 1.6) |
| 5 | 226 | 0.9% | 1.3% (0.3 to 3.8) |
| 6 | 226 | 5.2% | 5.8% (3.1 to 9.6) |
| 7 | 227 | 13.8% | 11.9% (8.0 to 16.8) |
| 8 | 226 | 26.6% | 23.5% (18.1 to 29.5) |
| 9 | 226 | 42.4% | 39.4% (33.0 to 46.1) |
| 10 | 227 | 70.8% | 62.1% (55.5 to 68.4) |

**Validation set, significant at baseline (tenths).**

| Group | Cases | Mean predicted | Observed (95% CI) |
|---|---|---|---|
| 1 | 91 | 0.1% | 1.1% (0.0 to 6.0) |
| 2 | 90 | 0.5% | 2.2% (0.3 to 7.8) |
| 3 | 90 | 1.2% | 0.0% (0.0 to 4.0) |
| 4 | 90 | 2.9% | 2.2% (0.3 to 7.8) |
| 5 | 90 | 5.4% | 4.4% (1.2 to 11.0) |
| 6 | 90 | 9.0% | 10.0% (4.7 to 18.1) |
| 7 | 90 | 13.6% | 13.3% (7.1 to 22.1) |
| 8 | 90 | 20.5% | 23.3% (15.1 to 33.4) |
| 9 | 90 | 29.5% | 20.0% (12.3 to 29.8) |
| 10 | 91 | 42.4% | 31.9% (22.5 to 42.5) |

**Figure 5A. Out-of-time, validation and final-set reviews, outcome as modelled (fifths).**

| Group | Cases | Mean predicted | Observed (95% CI) |
|---|---|---|---|
| 1 | 116 | 0.0% | 0.0% (0.0 to 3.1) |
| 2 | 115 | 0.8% | 0.9% (0.0 to 4.7) |
| 3 | 115 | 5.1% | 7.0% (3.1 to 13.2) |
| 4 | 115 | 19.2% | 16.5% (10.3 to 24.6) |
| 5 | 116 | 51.6% | 53.4% (44.0 to 62.8) |

**Figure 5B. Out-of-time, validation and final-set reviews, outcome as published (fifths).**

| Group | Cases | Mean predicted | Observed (95% CI) |
|---|---|---|---|
| 1 | 116 | 0.0% | 2.6% (0.5 to 7.4) |
| 2 | 115 | 0.8% | 2.6% (0.5 to 7.4) |
| 3 | 115 | 5.1% | 7.0% (3.1 to 13.2) |
| 4 | 115 | 19.2% | 22.6% (15.3 to 31.3) |
| 5 | 116 | 51.6% | 56.0% (46.5 to 65.2) |

## S7. Flow of the evaluations on versions published after 2019

The complete output of every run is in the logs, in `manuscript-03/logs/` of the repository: for each analysis, outcome and group, the AUC by direction, the Brier scores, the decile error, the calibration slopes and predicted against observed by fifths.

**The 2019 analysis against the later version.** The cases are those of the earlier paper, rebuilt by the same code to carry the effects of the new studies and compared with the stored copy: same cases, same values. For the final-set reviews, 1,244 meta-analyses with three or more studies and no repeated study, in 190 reviews with a later version read, gave 343 cases from 90 reviews; the rest had no candidate analysis in the later version (19), a best candidate that retained less than 80% of the studies (459), tied candidates (224), a change of scale (1), no new study (179), an unusable new study (1), or a later analysis already used by a better match (18). The validation reviews gave 234 cases from 72 reviews; their flow is given, together with that of the development reviews, in Supplement S2 of the earlier paper.

**Table S5. The 2019 analysis against the later version: the four analyses, both outcomes, the two sets together and each apart.**

| Analysis | Outcome as | Reviews | Cases / changes | AUC, calculation (95% CI) | Difference with logistic | Difference with forest | Difference with the published method | Predicted minus observed (95% CI) |
|---|---|---|---|---|---|---|---|---|
| REML, decision tree (primary) | Modelled | Both sets | 577 / 90 | 0.893 (0.863 to 0.922) | 0.064 (0.032 to 0.096) | 0.009 (-0.007 to 0.026) | 0.053 (0.021 to 0.091) | -0.002 (-0.027 to +0.023) |
| REML, decision tree (primary) | Modelled | Validation reviews | 234 / 39 | 0.898 (0.855 to 0.936) | 0.068 (0.026 to 0.113) | 0.014 (-0.009 to 0.040) | 0.055 (0.005 to 0.108) | -0.029 (-0.064 to +0.008) |
| REML, decision tree (primary) | Modelled | Final-set reviews | 343 / 51 | 0.896 (0.852 to 0.932) | 0.066 (0.022 to 0.116) | 0.011 (-0.012 to 0.035) | 0.055 (0.009 to 0.110) | +0.016 (-0.021 to +0.049) |
| REML, decision tree (primary) | Published | Both sets | 577 / 105 | 0.859 (0.819 to 0.895) | 0.063 (0.029 to 0.100) | 0.011 (-0.005 to 0.029) | 0.058 (0.028 to 0.094) | -0.028 (-0.057 to -0.002) |
| REML, decision tree (primary) | Published | Validation reviews | 234 / 45 | 0.886 (0.837 to 0.929) | 0.055 (0.014 to 0.098) | 0.023 (0.001 to 0.047) | 0.075 (0.026 to 0.131) | -0.055 (-0.089 to -0.018) |
| REML, decision tree (primary) | Published | Final-set reviews | 343 / 60 | 0.845 (0.784 to 0.896) | 0.074 (0.025 to 0.131) | 0.008 (-0.015 to 0.032) | 0.047 (0.009 to 0.094) | -0.011 (-0.052 to +0.025) |
| REML, Wald-type | Modelled | Both sets | 577 / 91 | 0.881 (0.839 to 0.917) | 0.047 (0.021 to 0.075) | 0.029 (0.008 to 0.050) | 0.023 (0.011 to 0.039) | -0.015 (-0.040 to +0.009) |
| REML, Wald-type | Modelled | Validation reviews | 234 / 44 | 0.900 (0.845 to 0.944) | 0.041 (-0.004 to 0.090) | 0.032 (-0.006 to 0.072) | 0.028 (0.009 to 0.051) | -0.054 (-0.091 to -0.017) |
| REML, Wald-type | Modelled | Final-set reviews | 343 / 47 | 0.870 (0.809 to 0.922) | 0.054 (0.024 to 0.093) | 0.031 (0.008 to 0.055) | 0.018 (-0.001 to 0.040) | +0.012 (-0.021 to +0.043) |
| REML, Wald-type | Published | Both sets | 577 / 103 | 0.834 (0.786 to 0.879) | 0.046 (0.022 to 0.074) | 0.024 (0.002 to 0.046) | 0.020 (0.008 to 0.034) | -0.036 (-0.062 to -0.011) |
| REML, Wald-type | Published | Validation reviews | 234 / 48 | 0.857 (0.784 to 0.914) | 0.030 (-0.016 to 0.076) | 0.036 (-0.003 to 0.077) | 0.025 (0.007 to 0.048) | -0.071 (-0.111 to -0.034) |
| REML, Wald-type | Published | Final-set reviews | 343 / 55 | 0.820 (0.737 to 0.883) | 0.060 (0.030 to 0.098) | 0.017 (-0.012 to 0.041) | 0.014 (-0.002 to 0.034) | -0.012 (-0.049 to +0.021) |
| REML, HKSJ in every analysis | Modelled | Both sets | 577 / 101 | 0.887 (0.859 to 0.915) | 0.035 (0.009 to 0.064) | 0.009 (-0.008 to 0.028) | 0.087 (0.047 to 0.131) | -0.011 (-0.038 to +0.015) |
| REML, HKSJ in every analysis | Modelled | Validation reviews | 234 / 44 | 0.887 (0.844 to 0.927) | 0.073 (0.037 to 0.113) | 0.027 (0.005 to 0.051) | 0.112 (0.056 to 0.181) | -0.034 (-0.071 to +0.005) |
| REML, HKSJ in every analysis | Modelled | Final-set reviews | 343 / 57 | 0.890 (0.850 to 0.930) | 0.005 (-0.026 to 0.040) | -0.003 (-0.025 to 0.021) | 0.066 (0.014 to 0.125) | +0.005 (-0.032 to +0.038) |
| REML, HKSJ in every analysis | Published | Both sets | 577 / 107 | 0.837 (0.796 to 0.873) | 0.030 (-0.001 to 0.064) | 0.007 (-0.013 to 0.028) | 0.083 (0.045 to 0.129) | -0.021 (-0.053 to +0.007) |
| REML, HKSJ in every analysis | Published | Validation reviews | 234 / 46 | 0.838 (0.770 to 0.895) | 0.053 (0.001 to 0.101) | 0.022 (-0.003 to 0.048) | 0.105 (0.040 to 0.176) | -0.042 (-0.082 to +0.001) |
| REML, HKSJ in every analysis | Published | Final-set reviews | 343 / 61 | 0.839 (0.782 to 0.889) | 0.013 (-0.026 to 0.059) | -0.003 (-0.029 to 0.024) | 0.065 (0.017 to 0.121) | -0.007 (-0.050 to +0.027) |
| DerSimonian-Laird, HKSJ in every analysis | Modelled | Both sets | 577 / 100 | 0.890 (0.862 to 0.918) | 0.040 (0.016 to 0.068) | 0.006 (-0.010 to 0.024) | 0.102 (0.065 to 0.146) | -0.007 (-0.033 to +0.018) |
| DerSimonian-Laird, HKSJ in every analysis | Modelled | Validation reviews | 234 / 44 | 0.887 (0.845 to 0.927) | 0.067 (0.029 to 0.109) | 0.013 (-0.009 to 0.040) | 0.127 (0.070 to 0.192) | -0.029 (-0.068 to +0.009) |
| DerSimonian-Laird, HKSJ in every analysis | Modelled | Final-set reviews | 343 / 56 | 0.895 (0.855 to 0.932) | 0.018 (-0.011 to 0.056) | 0.002 (-0.019 to 0.025) | 0.080 (0.032 to 0.135) | +0.008 (-0.025 to +0.039) |
| DerSimonian-Laird, HKSJ in every analysis | Published | Both sets | 577 / 105 | 0.843 (0.803 to 0.880) | 0.030 (-0.001 to 0.061) | 0.006 (-0.012 to 0.025) | 0.099 (0.061 to 0.143) | -0.016 (-0.044 to +0.012) |
| DerSimonian-Laird, HKSJ in every analysis | Published | Validation reviews | 234 / 46 | 0.843 (0.776 to 0.900) | 0.050 (-0.003 to 0.098) | 0.010 (-0.015 to 0.036) | 0.117 (0.050 to 0.186) | -0.037 (-0.077 to +0.003) |
| DerSimonian-Laird, HKSJ in every analysis | Published | Final-set reviews | 343 / 59 | 0.845 (0.787 to 0.895) | 0.014 (-0.018 to 0.056) | 0.003 (-0.020 to 0.029) | 0.083 (0.037 to 0.138) | -0.001 (-0.039 to +0.031) |

In the validation reviews the decile error of the primary analysis, outcome as modelled, was 0.045 (logistic model 0.032, forest 0.064); on the two sets together it was 0.024.

**Pairs of versions both published after 2019** (91 pairs of 77 validation and final-set reviews):

| What became of the pair | Final-set reviews | Validation reviews |
|---|---|---|
| A version without meta-analyses of interventions | 4 | 1 |
| Analyses matched, none with a usable new study | 8 | 11 |
| Gave cases | 14 | 15 |
| File not obtained or version not recognised | 11 | 8 |
| No analysis matched | 9 | 10 |

**Table S6. Pairs of versions both published after 2019: the four analyses and both outcomes.**

| Analysis | Outcome as | Reviews | Cases / changes | AUC, calculation (95% CI) | Difference with logistic | Difference with forest | Difference with the published method | Predicted minus observed (95% CI) |
|---|---|---|---|---|---|---|---|---|
| REML, decision tree (primary) | Modelled | Both sets | 145 / 25 | 0.883 (0.749 to 0.967) | -0.027 (-0.116 to 0.052) | 0.019 (-0.037 to 0.074) | 0.013 (-0.073 to 0.083) | -0.029 (-0.085 to +0.018) |
| REML, decision tree (primary) | Published | Both sets | 145 / 29 | 0.854 (0.732 to 0.946) | -0.041 (-0.118 to 0.034) | 0.000 (-0.056 to 0.057) | 0.016 (-0.053 to 0.088) | -0.056 (-0.156 to +0.017) |
| REML, Wald-type | Modelled | Both sets | 145 / 24 | 0.853 (0.696 to 0.939) | -0.002 (-0.059 to 0.065) | 0.026 (-0.022 to 0.083) | 0.043 (-0.004 to 0.105) | -0.037 (-0.124 to +0.040) |
| REML, Wald-type | Published | Both sets | 145 / 26 | 0.831 (0.679 to 0.931) | 0.016 (-0.052 to 0.078) | -0.002 (-0.066 to 0.072) | 0.035 (-0.005 to 0.104) | -0.050 (-0.163 to +0.042) |
| REML, HKSJ in every analysis | Modelled | Both sets | 145 / 20 | 0.883 (0.725 to 0.958) | -0.021 (-0.143 to 0.078) | 0.018 (-0.057 to 0.104) | 0.017 (-0.067 to 0.091) | +0.000 (-0.064 to +0.054) |
| REML, HKSJ in every analysis | Published | Both sets | 145 / 28 | 0.859 (0.752 to 0.940) | -0.022 (-0.111 to 0.059) | -0.002 (-0.067 to 0.052) | 0.018 (-0.043 to 0.071) | -0.055 (-0.155 to +0.019) |
| DerSimonian-Laird, HKSJ in every analysis | Modelled | Both sets | 145 / 23 | 0.883 (0.750 to 0.961) | -0.001 (-0.096 to 0.086) | 0.010 (-0.061 to 0.079) | 0.049 (-0.031 to 0.129) | -0.018 (-0.079 to +0.042) |
| DerSimonian-Laird, HKSJ in every analysis | Published | Both sets | 145 / 30 | 0.836 (0.699 to 0.930) | -0.032 (-0.131 to 0.047) | -0.009 (-0.073 to 0.047) | 0.022 (-0.052 to 0.076) | -0.066 (-0.169 to +0.012) |

For the primary analysis, outcome as modelled, the mean predicted minus observed frequency was -0.014 (-0.071 to +0.036) for gains of significance (89 cases) and -0.052 (-0.209 to +0.072) for losses (56 cases); the Brier scores were 0.0997 for the calculation, 0.0980 for the logistic model and 0.1040 for the forest; the decile error was 0.040 (logistic model 0.061, forest 0.054).

## S8. What the decision tree does to published results: validation and development reviews

**Validation reviews.**

| Studies | Meta-analyses | Significant, RevMan 5 analysis | Significant, decision tree | Lost under the tree (of significant) | Gained under the tree (of non-significant) | Lost with REML and HKSJ in every analysis | Lost with REML and Wald |
|---|---|---|---|---|---|---|---|
| 2 | 3,435 | 25.3% | 25.3% | 0.0% | 0.0% | 74.1% | 0.0% |
| 3 | 1,865 | 29.5% | 18.7% | 37.9% | 0.5% | 55.0% | 4.2% |
| 4 | 1,038 | 33.9% | 24.9% | 28.1% | 0.7% | 37.8% | 3.1% |
| 5 | 661 | 39.3% | 30.4% | 23.1% | 0.2% | 27.3% | 4.6% |
| 6 to 9 | 1,105 | 46.2% | 36.1% | 22.7% | 0.8% | 24.5% | 6.3% |
| 10 to 19 | 675 | 53.3% | 49.2% | 9.4% | 1.9% | 9.4% | 2.5% |
| 20 or more | 170 | 71.2% | 68.8% | 3.3% | 0.0% | 3.3% | 2.5% |
| All | 8,949 | 33.8% | 28.2% | 17.3% | 0.4% | 43.5% | 3.0% |
| Three or more | 5,514 | 39.1% | 30.0% | 24.2% | 0.7% | 31.1% | 4.2% |
| Three or more, binary outcomes | 3,638 | 36.6% | 29.6% | 20.4% | 0.7% | 27.8% | 3.5% |
| Three or more, other outcomes | 1,876 | 43.9% | 30.9% | 30.5% | 0.7% | 36.5% | 5.3% |

The REML estimate was above zero in 50.5% of all these meta-analyses and in 56.8% of those with three or more studies.

**Development reviews (seen before registration).**

| Studies | Meta-analyses | Significant, RevMan 5 analysis | Significant, decision tree | Lost under the tree (of significant) | Gained under the tree (of non-significant) | Lost with REML and HKSJ in every analysis | Lost with REML and Wald |
|---|---|---|---|---|---|---|---|
| 2 | 8,954 | 23.3% | 23.3% | 0.0% | 0.0% | 76.6% | 0.0% |
| 3 | 4,397 | 27.7% | 18.8% | 34.0% | 0.8% | 53.9% | 3.1% |
| 4 | 2,743 | 31.6% | 21.9% | 32.1% | 0.7% | 41.2% | 4.7% |
| 5 | 1,705 | 35.5% | 25.9% | 27.8% | 0.5% | 33.4% | 4.5% |
| 6 to 9 | 3,060 | 42.9% | 34.8% | 19.7% | 0.5% | 21.8% | 4.7% |
| 10 to 19 | 1,565 | 56.6% | 51.6% | 9.8% | 1.3% | 10.6% | 3.0% |
| 20 or more | 424 | 63.0% | 61.6% | 3.7% | 2.5% | 3.7% | 1.9% |
| All | 22,848 | 31.7% | 26.7% | 16.8% | 0.4% | 44.3% | 2.8% |
| Three or more | 13,894 | 37.1% | 28.8% | 23.6% | 0.7% | 31.2% | 3.9% |
| Three or more, binary outcomes | 9,474 | 33.2% | 27.5% | 19.0% | 0.8% | 27.3% | 2.1% |
| Three or more, other outcomes | 4,420 | 45.5% | 31.8% | 30.9% | 0.5% | 37.2% | 6.6% |

The REML estimate was above zero in 49.2% of all these meta-analyses and in 55.3% of those with three or more studies.
