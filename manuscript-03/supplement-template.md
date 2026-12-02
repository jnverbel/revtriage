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

<<sim_events>>

Scenarios outside 3 percentage points under the decision tree, in decreasing order of error (mechanism, existing studies, true $I^2$, new studies, mean predicted minus observed):

<<sim_outside>>

## S5. Validation set

The validation set was opened in the same session as the final set and carries no criterion.

<<validation_useful>>

<<validation_sensitivity>>

<<validation_analyses>>

Prediction interval, final set:

<<final_pi>>

## S6. Tables behind the calibration figures

<<calibration>>

## S7. Flow of the evaluations on versions published after 2019

The complete output of every run is in the logs, in `manuscript-03/logs/` of the repository: for each analysis, outcome and group, the AUC by direction, the Brier scores, the decile error, the calibration slopes and predicted against observed by fifths.

**The 2019 analysis against the later version.** The cases are those of the earlier paper, rebuilt by the same code to carry the effects of the new studies and compared with the stored copy: same cases, same values. For the final-set reviews, 1,244 meta-analyses with three or more studies and no repeated study, in 190 reviews with a later version read, gave 343 cases from 90 reviews; the rest had no candidate analysis in the later version (19), a best candidate that retained less than 80% of the studies (459), tied candidates (224), a change of scale (1), no new study (179), an unusable new study (1), or a later analysis already used by a better match (18). The validation reviews gave 234 cases from 72 reviews; their flow is given, together with that of the development reviews, in Supplement S2 of the earlier paper.

<<oot_all>>

In the validation reviews the decile error of the primary analysis, outcome as modelled, was 0.045 (logistic model 0.032, forest 0.064); on the two sets together it was 0.024.

**Pairs of versions both published after 2019** (91 pairs of 77 validation and final-set reviews):

<<pairs_flow>>

<<pairs_all>>

For the primary analysis, outcome as modelled, the mean predicted minus observed frequency was -0.014 (-0.071 to +0.036) for gains of significance (89 cases) and -0.052 (-0.209 to +0.072) for losses (56 cases); the Brier scores were 0.0997 for the calculation, 0.0980 for the logistic model and 0.1040 for the forest; the decile error was 0.040 (logistic model 0.061, forest 0.054).

## S8. What the decision tree does to published results: validation and development reviews

<<effect_other>>
