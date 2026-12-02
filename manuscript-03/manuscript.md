# Predicting a change of statistical significance when meta-analyses are updated under restricted maximum likelihood and the Hartung-Knapp-Sidik-Jonkman interval: a registered evaluation in Cochrane reviews

Javier Núñez

Independent researcher, Colombia. ORCID 0009-0003-9770-4986.
Correspondence: jnverbel@gmail.com

Preprint, version 1, 2 December 2026. Not peer reviewed.

---

## Abstract

Cochrane now estimates the between-study variance by restricted maximum likelihood (REML) and recommends the Hartung-Knapp-Sidik-Jonkman (HKSJ) interval when that estimate is above zero and there are more than two studies. A published calculation of the probability that new studies, known only by their sizes, change the statistical significance of a meta-analysis was built for the DerSimonian-Laird analysis and does not carry over. We extend it by following the recommended analysis at every point of its numerical integral, with its model unchanged and nothing fitted to the new outcome. Under a protocol registered before any held-out outcome was computed under that analysis, on 941 Cochrane reviews (5,181 meta-analyses, 756 changes) the area under the ROC curve (AUC) was 0.902 (95% CI 0.893 to 0.911): 0.050 (0.040 to 0.060) above a logistic model and 0.019 (0.012 to 0.025) above a random forest, both fitted to the outcome, and 0.144 (0.130 to 0.159) above the published calculation. Predicted and observed frequencies were 15.6% and 14.6%, with gains of significance over-predicted by 1.7 points. Updating the fifth with the highest probability captured 70% of the changes. Against versions published after 2019 (162 reviews) the AUC was 0.893 (0.863 to 0.922), level with the random forest; a smaller sample of version pairs could not separate the methods. The five registered hypotheses were met. Of 3,282 significant meta-analyses with three or more studies in 1,524 reviews, 24% were not significant under the recommended analysis. The method predicts a statistical event, not a change of conclusions.

**Keywords:** systematic review updating; meta-analysis; restricted maximum likelihood; Hartung-Knapp-Sidik-Jonkman; prediction; research prioritisation.

---

## Highlights

**What is already known**

- A published calculation gives the probability that new studies, known only by their sizes, change the statistical significance of a meta-analysis analysed with DerSimonian-Laird and a Wald-type interval.
- Cochrane now estimates heterogeneity by restricted maximum likelihood and recommends the Hartung-Knapp-Sidik-Jonkman interval when the estimated heterogeneity is above zero and there are more than two studies; the published probabilities fail against an outcome defined with the HKSJ interval.

**What is new**

- The calculation is extended to that analysis with nothing fitted to the new outcome. On 941 held-out Cochrane reviews, under a registered protocol, it outperformed a logistic model, a random forest and the published calculation.
- In Cochrane meta-analyses with three or more studies, one significant result in four is not significant under the recommended analysis.

**Potential impact for RSM readers outside the authors' field**

- Groups that adopt the recommended analysis can still rank update priorities from a forest plot and the sizes of the new studies, before any data extraction.
- The paper states where the extension is weaker: gains of significance are slightly over-predicted, and after 2019 a random forest does as well.

---

## 1. Introduction

Systematic reviews go out of date, and the capacity to update them is limited [1,2]. One way to set priorities is to ask, for each meta-analysis, how likely it is that the studies found by a new search will change its result. Sutton and colleagues proposed to estimate by simulation the probability that new studies, of which only the sample sizes are known, change the statistical significance of a meta-analysis [3]. An earlier paper, a preprint under review, derived that probability without simulation and evaluated it under a registered protocol on Cochrane reviews [4]; we call it the published method or the published calculation. That method, like the proposal it formalises, was built for the analysis that Review Manager 5 ran: the DerSimonian-Laird estimate of the between-study variance and a Wald-type confidence interval [5].

Cochrane has since changed that analysis: new random-effects methods were introduced in RevMan in January 2025 [6]. The between-study variance is now estimated by restricted maximum likelihood (REML) by default [7,8,9], and the Hartung-Knapp-Sidik-Jonkman (HKSJ) interval [10,11] is available. The default interval remains the Wald-type one, but RevMan prompts authors to use HKSJ when the estimated between-study variance is above zero and there are more than two studies [7], and Cochrane's explanatory guidance recommends exactly that rule [12]. We call it the decision tree. Its two branches avoid the known weaknesses of each interval: the Wald-type interval is too narrow when heterogeneity is estimated from few studies, and the HKSJ interval can be narrower than the Wald-type one when the estimate of heterogeneity is zero and is very wide with two studies [7,13,14].

The change matters for what a status change is. In 689 Cochrane meta-analyses with three or more studies, 25.1% of the results that were significant with the DerSimonian-Laird analysis were not significant with HKSJ [13]; in 114 significant random-effects meta-analyses in advanced cancer the share was 29.8% [15]. Under the decision tree the interval also switches type when the estimate of heterogeneity crosses zero, so an update can change the status of a meta-analysis by changing which interval is used. The earlier paper reported that its probabilities do not carry over: against the outcome defined with HKSJ in every analysis, their AUC on the final set fell from 0.877 to 0.736, and calibration failed in both directions [4]. It listed this as a limitation and left it open.

Tools that anticipate the result of an update, such as the conditional power of an updated meta-analysis [16] and power calculations for random-effects meta-analysis [17], were developed for a test based on the normal distribution, with the DerSimonian-Laird estimate of heterogeneity. In searches of PubMed and the web, which were not systematic, we found no method that predicts a change of status under REML or the HKSJ interval, and no study that applied the full decision tree to a large set of published meta-analyses.

This paper does three things. It extends the calculation to the recommended analysis without changing its model or its hyperparameters and without fitting anything to the new outcome (sections 2.1 to 2.3). It evaluates the extension under a protocol registered before any outcome of the held-out reviews had been computed under that analysis, against a logistic model, a random forest and the published calculation, including two evaluations on versions published after 2019 (sections 2.4 to 2.8). And it describes what the decision tree does to the significance of Cochrane meta-analyses as they stood in 2019 (section 3.1).

---

## 2. Methods

The evaluation followed a protocol registered on the Open Science Framework before the held-out sets were opened (<https://osf.io/uprbg>, version 1.0, 1 December 2026). Section 2.10 lists what had been seen before registration. Reporting follows TRIPOD+AI [18] (Supplement S3).

### 2.1 The quantity and the analysis that is followed

An existing random-effects meta-analysis has $k$ studies with effects $y_i$, standard errors $s_i$ and sample sizes $n_i$. A search has identified $m$ new studies, of which only the sample sizes $n^*_1, \dots, n^*_m$ are known. The status of an analysis is whether its 95% confidence interval excludes the null value. The quantity of interest is

$$ p = \Pr\{\text{status of the analysis of all } k+m \text{ studies} \ne \text{status of the existing analysis}\}, $$

in both directions: a non-significant analysis may gain significance and a significant one may lose it. In the published method both analyses are DerSimonian-Laird with a Wald-type interval. Here both follow the decision tree.

*Between-study variance.* $\hat\tau^2$ is the REML estimate, defined as the global maximiser of the restricted likelihood over $\tau^2 \ge 0$.

*Intervals.* With weights $w_i = 1/(s_i^2 + \hat\tau^2)$, $W = \sum w_i$ and $\hat\mu = \sum w_i y_i / W$ over the $K$ studies of an analysis, the Wald-type interval is $\hat\mu \pm z_{0.975}/\sqrt{W}$, and the HKSJ interval is

$$ \hat\mu \pm t_{K-1,\,0.975}\,\sqrt{\frac{\sum w_i (y_i - \hat\mu)^2}{(K-1)\,W}} . $$

The variance factor $\sum w_i (y_i - \hat\mu)^2/(K-1)$ is not truncated at one. RevMan does not truncate it either, which we checked on published analyses that used HKSJ (sections 2.9 and 3.9).

*Decision tree.* The HKSJ interval is used when $\hat\tau^2 > 0$, strictly, and $K > 2$; the Wald-type interval otherwise. Every case of this study has at least three existing studies, so the interval is decided by whether $\hat\tau^2$ is zero, at baseline and again in the update.

### 2.2 The model, unchanged

The generative model and its hyperparameters are those of the published method [4], and we only summarise them. The true between-study variance is expressed as a proportion $\rho = \tau^2/(\tau^2 + s^2)$ of the typical within-study variance $s^2$, with a Beta prior and the likelihood of Cochran's $Q$ approximated by a gamma distribution [19]; its posterior is evaluated on 30 points. Given $\tau^2$, the signal-to-noise ratio of the true pooled effect has a zero-mean mixture of three normal distributions as prior, which shrinks the expected effect of future studies towards the null [20]. The sampling variance of a new study of size $n^*_j$ is $v^*_j = u/n^*_j$, with the uncertainty of $u$ carried by three quadrature nodes. With probability 0.02 the pooled estimate of the new studies is drawn from a distribution 4.9 times wider, which represents discordant evidence. The hyperparameters were estimated once on the development reviews, separately for binary and for other outcomes, from the baseline meta-analyses and from the pooled estimate of the new studies; none was fitted to a change of significance under any analysis, and none was re-estimated for this paper.

The probability is the integral of an indicator over $\rho$, $u$, the fixed-effect pooled estimate $\bar y^*$ of the new studies and their internal Cochran statistic $Q^*$, evaluated by deterministic quadrature on a grid of 30 by 3 by 101 by 5 points: up to 45,450 evaluations of the updated analysis (9,090 with one new study, for which $Q^*$ is zero).

### 2.3 The extension

What changes is the updated analysis evaluated at each of those points. In the published method it is available in closed form, because the DerSimonian-Laird estimate of the updated analysis is an exact function of $(\bar y^*, Q^*)$. Under REML and HKSJ it is not, and the extension solves it at every point.

*What the new studies contribute.* For a candidate value $t$ of the between-study variance of the updated analysis, let $w_i(t) = 1/(s_i^2 + t)$ and $\omega_j(t) = 1/(v^*_j + t)$ be the weights of the existing and of the new studies. The pooled estimate, the restricted likelihood and its derivative, and the HKSJ sum of squares depend on the unobserved effects $y^*_j$ of the new studies through sums of the forms $\sum_j \omega_j(t)\,y^*_j$, $\sum_j \omega_j(t)\,(y^*_j - \bar y^*)^2$ and $\sum_j \omega_j(t)^2\,(y^*_j - \bar y^*)^2$. With one new study, or with new studies of equal size, these are exact functions of $(\bar y^*, Q^*)$, and the calculation follows the model up to the error of the grid (Supplement S1, Proposition 1). With new studies of unequal size they are not, and each is replaced by a quantity with the same expectation: the first by $\bar y^* \sum_j \omega_j(t)$, and the other two by $Q^*$ times the ratio of the expectations of the exact sum and of $Q^*$ (Proposition 2). The substitutes are bounded: for the internal sum of squares of the new studies that enters HKSJ, the error is at most $(\sqrt R - 1)/(\sqrt R + 1)$ times $Q^*$, where $R$ is the ratio of the largest to the smallest new study (Proposition 3). These bound the ingredients, not the probability; the error of the probability is measured in section 3.8.

*REML.* The restricted likelihood can have more than one local maximum, and an iteration started from one value may stop at the wrong one. The solver scans the derivative of the restricted likelihood on a grid of multiples of the typical within-study variance, four points per decade; every change of sign from positive to negative brackets a local maximum, which is located by the Illinois variant of regula falsi; zero is a candidate when the derivative at zero is not positive; and the candidate with the highest restricted likelihood is returned. Because the grid is defined in multiples of the typical within-study variance, the estimate does not depend on the scale of the effects.

*Interval and switch.* With the updated $\hat\tau^2$ the calculation forms the updated estimate, the Wald-type half-width, the HKSJ half-width with the untruncated variance factor and the $t$ quantile with $k + m - 1$ degrees of freedom, and applies the decision tree. The baseline is analysed with the same rule, so the event compares like with like.

*Properties.* The probability does not change when the signs of the effects are reversed, when effects and standard errors are multiplied by a positive constant, or when the studies are reordered. Two decisions guarantee this: REML as a global maximum on a scale-free grid, and "above zero" as a strict inequality with no absolute tolerance.

*Cost.* An REML problem is solved at each point of the grid. On one example with five existing and two new studies the published calculation took 0.03 seconds and the extension 0.3 seconds on a personal computer.

The same code gives the probability under REML with the Wald-type interval, under REML or DerSimonian-Laird with HKSJ in every analysis, and for a change in whether the prediction interval [21] excludes the null; these are secondary analyses (section 2.8). The prediction interval is the one RevMan reports: $\hat\mu \pm c\,\sqrt{\hat\tau^2 + \mathrm{se}(\hat\mu)^2}$, with the normal quantile and the Wald-type standard error, or with the $t$ quantile with $K - 1$ degrees of freedom and the HKSJ standard error, the choice following the decision tree (Supplement S1).

### 2.4 Data and design

*Source.* The study-level data of the Cochrane Database of Systematic Reviews compiled by Schwab, Kreiliger and Held: reviews selected on 11 November 2019, CC-BY 4.0 [22], with the analysis scale of the earlier paper: log odds ratios for binary outcomes, standardised mean differences for continuous outcomes and the reported estimate for generic inverse-variance outcomes. The few outcomes analysed from individual participant data (59 of the final-set cases) are treated as binary.

*Split.* That of the earlier paper, unchanged: reviews were assigned by a hash of the review identifier to development (50%), validation (20%) and final (30%) sets.

*Cases.* Those of the earlier paper: for each meta-analysis without repeated studies, one cut year was chosen by hash among the years with at least three studies published up to the cut and at least one in the following five years. Studies up to the cut form the existing analysis; those of the following five years form the update.

*Outcome.* A change of status at the 5% level between the existing and the updated analysis, each analysed by REML and the decision tree. It is computed, not judged.

*What was held out.* The extension was designed on the development set only. The validation and final sets had been opened for the earlier paper, with another outcome; for this study no outcome under REML or the decision tree, no probability of the extension and no comparator had been computed on either before registration (section 2.10). The final set is the primary evaluation. The validation set was opened in the same session and is reported beside it as a replication, with no criterion attached.

### 2.5 Evaluations on versions published after 2019

The retrospective design reuses studies that the review authors had already chosen. Two designs test the calculation forward in time. The analysis data of the later versions were downloaded by hand from the Cochrane Library by the author and are not redistributed.

*The 2019 analysis against the later version.* The design and the cases are those of the earlier paper [4]: each meta-analysis with three or more studies as published by November 2019 was matched, by study name, to the analysis of the same type in a version published afterwards that retained most of its studies (at least 80%, a single candidate, each later analysis used once); a case is a matched pair with at least one new study. The matching rules were written before any outcome was seen and were not changed. Two outcomes were computed: "as modelled" (the 2019 studies plus the new ones) and "as published" (the whole later analysis, with the corrections and removals made to studies already included). There were 234 cases from 72 validation reviews and 343 cases from 90 final-set reviews. The hypothesis is decided on the two together, on the outcome as modelled; each set and the outcome as published are reported with no criterion attached.

*Pairs of versions both published after 2019.* Neither version is in the 2019 data, so both were read from Cochrane's files, with the earlier version of each pair as the baseline and the same matching rules. A file was assigned to a version by the dates stamped in it, with a rule set and checked on files of development reviews. The reading and matching were written and rehearsed on the 70 pairs of development reviews and committed before any study data of a pair of a validation or final-set review were read. The 91 pairs of validation and final-set reviews were evaluated together, once. Few cases were expected, and the result is reported with no criterion attached.

*Prospective follow-up.* The registration commits to apply the same frozen code to every new version of the reviews of the 2019 data published in the 12 and in the 24 months after registration, and to report each within six months as an addendum, whatever the result. It is not part of this paper.

### 2.6 What the decision tree does to published results

Every meta-analysis of the validation and final-set reviews with two or more studies and no repeated study, as it stood in the 2019 data, was analysed four ways: DerSimonian-Laird with the Wald-type interval, REML with the decision tree, REML with HKSJ in every analysis and, outside the protocol, REML with the Wald-type interval. We report the share of significant results that are not significant under the tree, and the reverse, by number of studies and type of outcome. This analysis is descriptive and carries no hypothesis.

### 2.7 Comparators

All were fitted or fixed on the development cases and frozen. Checksums of their predictions on those cases were recorded at the registered commit, and every evaluation script refits them and stops if a checksum is not reproduced.

1. *Logistic model*, fitted to the outcome: the distance of the baseline to the critical value on the normal and on the $t$ scale, which interval the baseline used, its status, their interactions, log growth in participants, and the log numbers of new and of existing studies.
2. *Random forest* [23], fitted to the outcome with `ranger` [24]: 1,000 trees, probability forest, minimum node size 20, on 22 variables computable before data extraction (the size, estimate, heterogeneity, distances and statuses of the baseline, and the new studies by size only).
3. *Published method*: `p_status_change()` with its defaults (DerSimonian-Laird, Wald-type), unchanged, scored against the new outcome.
4. *Closeness to the threshold*: minus the distance of the baseline to the critical value of the rule, as the minimal reference.

The two fitted models are trained on the outcome; the calculation is not.

### 2.8 Measures, hypotheses and other analyses

Discrimination was measured by the AUC, overall and by direction. Calibration was measured by the decile error (the mean absolute difference between mean predicted probability and observed frequency over ten equal-size groups), by calibration-in-the-large in each direction (mean predicted minus observed), and by decile plots; the logistic calibration slope is given for completeness. Overall accuracy was measured by the Brier score, and usefulness by the share of all status changes captured when 10%, 20% or 30% of a portfolio is updated. Confidence intervals are percentile intervals from 2,000 bootstrap resamples of whole reviews; differences between methods were bootstrapped jointly.

The registered hypotheses, for the primary analysis (REML and the decision tree), were:

- **H1.** The AUC exceeds that of the logistic model: the 95% interval of the difference lies above zero.
- **H2.** Decile error over all cases below 0.03, and calibration-in-the-large within 3 percentage points in each direction (point estimates).
- **H3.** The AUC exceeds that of the published method by more than 0.05: the 95% interval of the difference lies above 0.05.
- **H4 (secondary).** The AUC exceeds that of the random forest: the 95% interval of the difference lies above zero.
- **H5 (secondary).** In the evaluation of the 2019 analysis against the later version, on validation and final-set reviews together and the outcome as modelled, the AUC exceeds that of the logistic model (interval above zero) and the mean predicted probability is within 3 percentage points of the observed frequency.

H1 to H4 are decided on the final set. H1 to H3 are the primary hypotheses, each assessed on its own, with no adjustment: the extension is said to be supported only if the three hold.

Five sensitivity analyses were pre-specified on the final set: the outcome with the HKSJ variance factor truncated at one, which some software applies and the calculation does not; type of outcome; one new study, several, and several with sizes within and beyond a factor of five (where the calculation is exact and where it is most approximate); at least five existing studies; and randomised trials only. Three other analyses were secondary: REML with the Wald-type interval, REML with HKSJ in every analysis, and DerSimonian-Laird with HKSJ in every analysis. The change of status of the prediction interval was secondary and descriptive.

### 2.9 Simulation study and reproduction of RevMan

A simulation study, planned with the ADEMP framework [25], used the ten data mechanisms of the earlier paper (Supplement S4): 3, 6 and 15 existing studies, a true $I^2$ of 0, 0.3 and 0.6 and 1 or 3 new studies, crossed with the mechanisms, plus 6 and 10 new studies under the base mechanism: 198 scenarios of 600 replications. The estimand was the change of status under each analysis; the comparator was the published method scored against the same outcome. The method was not changed after this run.

The calculation was also compared with an exact simulation of its own model, which draws every new study and re-runs the analysis, on 400 development cases with 4,000 draws each. The REML solver was compared with `metafor` [26] on 300 updated meta-analyses.

To check that the analysis we follow is the one RevMan runs, we read the data packages of 147 later versions of development and validation reviews, which record the method of each analysis and the figures RevMan computed, and recomputed every analysis that used REML or HKSJ. From the packages of validation reviews only the fields that record the method were used.

### 2.10 What had been seen before registration

The development set was used freely. On it the extension had an AUC of 0.893 (0.884 to 0.901), 0.040 above the logistic model and 0.023 above the random forest, both cross-validated by review, and 0.124 above the published method; the decile error was 0.014 and calibration-in-the-large +0.016 (gain) and -0.004 (lose). The simulation study, the comparison with the exact simulation, the reproduction of RevMan and the description of the tree on development reviews had been run. All scripts had been rehearsed on development, including the two forward designs: on the 600 cases of 173 development reviews matched to a later version, the AUC was 0.876 (0.837 to 0.912), 0.039 (0.010 to 0.068) above the logistic model; on the pairs after 2019 of development reviews there were 101 cases with 8 status changes, and the calculation predicted more changes than occurred (mean predicted minus observed +0.148, 0.037 to 0.250); one review accounted for 6.6 of the 22.9 changes predicted and for none of those observed. The change of status of the prediction interval had been evaluated on development (AUC 0.865 to 0.889, losses under-predicted by about 4 points), and the scripts of the prospective follow-up had been rehearsed on development reviews with the versions published since November 2019 as if they were a window (662 cases; AUC 0.858, 0.812 to 0.898).

From the earlier paper, the cases of the validation and final sets existed and had been scored with the published method, and the outcome with DerSimonian-Laird and HKSJ in every analysis was known for both, together with the performance of the published method against it.

Before registration we also estimated, from development reviews alone, how often the hypotheses would hold on a set of the size of the final set: in 1,000 sets of 941 reviews drawn with replacement, H1, H3 and H4 held in every set and H2 in 99.7%, or 96.7% when the uncertainty of the development values was added; with the calibration of gains moved by +0.007, as it had moved between the development and the final set for the published method, H2 held in 92.3% and 85.8%. The hypotheses were therefore not set blind to the likely result. What the registration fixes is that neither the method nor the thresholds could be adjusted after the held-out sets were opened.

### 2.11 Software

The extension is in the R package `revtriage`: `p_status_change()` takes `estimator = "REML"` and `interval = "cochrane"`, `"hksj"` or `"wald"`. The analyses ran in R 4.6.1 with `ranger` 0.18.0. The analysis code is in the same repository. The code was written and the analyses were run with the assistance of a generative AI tool under the author's direction (see Declarations).

---

## 3. Results

### 3.1 What the decision tree does to published results

The 1,524 final-set reviews with a meta-analysis of two or more studies held 14,326 such meta-analyses without repeated studies, 8,684 of them with three or more. (The evaluation of section 3.3 uses the 941 of these reviews that give a case, which needs three existing studies and a new one within five years.) Of the 3,282 with three or more studies that were significant under the RevMan 5 analysis, 797 (24.3%) were not significant under the decision tree; 0.7% of the non-significant ones became significant (Table 1, Figure 1). In the validation reviews the figures were 522 of 2,154 (24.2%) and 0.7%, and in the development reviews, seen before registration, 1,218 of 5,159 (23.6%).

The loss was largest with three studies (37.5%) and fell as studies accumulated, to 2.8% with twenty or more. With two studies the tree keeps the Wald-type interval and nothing changed; had REML with HKSJ been used there as well, 77.3% of the significant two-study results would have been lost. The estimator alone mattered little: with REML and the Wald-type interval, 3.7% of the significant results with three or more studies were lost. The loss was larger for continuous and other outcomes (30.8%) than for binary ones (19.7%). The REML estimate was above zero, so that the tree uses HKSJ, in 56.5% of the meta-analyses with three or more studies. In the validation and development reviews the share of significant results lost was 24.2% and 23.6% (Figure 1, Supplement S8).

**Table 1. What the decision tree does to the significance of meta-analyses as they stood in 2019: final-set reviews. "Lost" is the share of the results significant under the RevMan 5 analysis (DerSimonian-Laird, Wald-type) that are not significant under the other analysis; "gained" is the share of the non-significant ones that are.**

| Studies | Meta-analyses | Significant, RevMan 5 analysis | Significant, decision tree | Lost under the tree | Gained under the tree | Lost with REML and HKSJ in every analysis | Lost with REML and Wald |
|---|---|---|---|---|---|---|---|
| 2 | 5,642 | 23.5% | 23.5% | 0.0% | 0.0% | 77.3% | 0.0% |
| 3 | 2,700 | 29.3% | 18.7% | 37.5% | 0.5% | 56.2% | 4.0% |
| 4 | 1,710 | 33.5% | 22.6% | 33.6% | 0.6% | 41.6% | 4.5% |
| 5 | 1,057 | 35.1% | 25.2% | 29.6% | 0.7% | 33.2% | 5.7% |
| 6 to 9 | 1,966 | 43.0% | 36.3% | 16.8% | 1.0% | 18.3% | 3.4% |
| 10 to 19 | 982 | 53.1% | 48.3% | 9.8% | 0.9% | 10.9% | 2.3% |
| 20 or more | 269 | 67.3% | 66.2% | 2.8% | 2.3% | 2.8% | 1.7% |
| All | 14,326 | 32.2% | 26.9% | 17.3% | 0.4% | 44.4% | 2.7% |
| Three or more | 8,684 | 37.8% | 29.1% | 24.3% | 0.7% | 31.2% | 3.7% |

![Figure 1](figures/fig1-rule-effect.png)

**Figure 1. What the decision tree does to published results.** Share of the meta-analyses significant under the RevMan 5 analysis that are not significant under REML and the decision tree, by number of studies, in the reviews of each set. The dashed line is the share lost when REML with the HKSJ interval is used in every meta-analysis, in all reviews.

### 3.2 The three sets

The three sets were alike (Table 2). In the final set, 26.7% of the cases were significant at baseline under the decision tree, against 36.4% under the RevMan 5 analysis, and 14.6% changed status, against 12.8%. The outcome was the same under both analyses in 87.7% of the cases.

**Table 2. The cases of the three sets.**

| | Development | Validation | Final |
|---|---|---|---|
| Reviews | 1,525 | 648 | 941 |
| Meta-analyses (cases) | 8,251 | 3,166 | 5,181 |
| Binary outcome | 68.2% | 67.6% | 66.2% |
| Existing studies, median (IQR) | 4 (3 to 5) | 4 (3 to 6) | 4 (3 to 5) |
| New studies, median (IQR) | 1 (1 to 3) | 1 (1 to 3) | 1 (1 to 3) |
| REML estimate above zero at baseline | 53.3% | 53.6% | 53.8% |
| Significant at baseline, RevMan 5 analysis | 35.5% | 36.4% | 36.4% |
| Significant at baseline, decision tree | 26.4% | 28.5% | 26.7% |
| Status changes, RevMan 5 analysis | 13.0% | 13.1% | 12.8% |
| Status changes, decision tree | 14.3% (1,177) | 13.5% (426) | 14.6% (756) |
| gained significance, of the non-significant | 14.6% | 14.5% | 15.0% |
| lost significance, of the significant | 13.4% | 10.9% | 13.6% |
| Same outcome under both analyses | 87.8% | 88.2% | 87.7% |

### 3.3 Primary analysis on the final set

No case was excluded: an outcome and a probability were computed for all 5,181. The AUC of the extension was 0.902 (95% CI 0.893 to 0.911), against 0.852 for the logistic model, 0.884 for the random forest and 0.758 for the published method (Table 3). The four hypotheses decided on this set were met:

- **H1.** The difference with the logistic model was 0.050 (0.040 to 0.060).
- **H2.** The decile error was 0.014, and calibration-in-the-large was +0.017 for gains of significance and -0.009 for losses.
- **H3.** The difference with the published method was 0.144 (0.130 to 0.159).
- **H4.** The difference with the random forest was 0.019 (0.012 to 0.025).

Overall the calculation predicted 15.6% and 14.6% changed. Gains of significance were over-predicted: 16.7% predicted against 15.0% observed, an excess of 1.7 points whose interval excludes zero (0.8 to 2.6). The excess sat in the upper deciles (Figure 2A). Losses were predicted at 12.7% against 13.6% observed (-0.9 points; -2.7 to 0.7); in the two highest deciles the calculation under-predicted them (Figure 2B, Supplement S6). The calibration slopes were 0.96 and 1.21. The decile error of the logistic model was 0.013 and that of the forest 0.018; the Brier scores were 0.083 for the calculation, 0.094 for the logistic model and 0.088 for the forest. The ROC curves are in Figure 3.

The validation set replicated the discrimination with less precision: AUC 0.882 (0.866 to 0.897), with differences of 0.044 (0.030 to 0.057) with the logistic model, 0.015 (0.005 to 0.025) with the forest and 0.124 (0.105 to 0.146) with the published method. Calibration-in-the-large was +0.015 for gains and +0.017 for losses, within the tolerance. It did not replicate the pattern of calibration among losses. In the two highest deciles of significant baselines, where the final set showed under-prediction (29.2% predicted against 36.2% observed, and 41.5% against 51.8%), the validation set showed over-prediction (29.5% against 20.0%, and 42.4% against 31.9%); its calibration slopes were 0.81 and 0.74. Its decile error, 0.019, was above that of the logistic model (0.012) and of the forest (0.015), and discrimination among significant baselines was lower (0.788, against 0.855 on the final set). These deciles hold about 90 cases each on the validation set and 138 on the final set. The two sets agree that losses are predicted within the tolerance on average and disagree on the direction of the error where the probability is highest.

**Table 3. Primary analysis: REML and the decision tree. Differences are those of the AUC of the extension with each comparator.**

| | Final set (95% CI) | Validation set (95% CI) |
|---|---|---|
| Cases / reviews / status changes | 5,181 / 941 / 756 | 3,166 / 648 / 426 |
| AUC, extended calculation | 0.902 (0.893 to 0.911) | 0.882 (0.866 to 0.897) |
| AUC, gains of significance | 0.917 (0.907 to 0.926) | 0.903 (0.888 to 0.917) |
| AUC, losses of significance | 0.855 (0.828 to 0.880) | 0.788 (0.741 to 0.835) |
| AUC, logistic model | 0.852 (0.839 to 0.865) | 0.838 (0.818 to 0.857) |
| AUC, random forest | 0.884 (0.873 to 0.894) | 0.867 (0.849 to 0.883) |
| AUC, published method | 0.758 (0.743 to 0.773) | 0.757 (0.735 to 0.779) |
| AUC, closeness to threshold | 0.749 (0.729 to 0.769) | 0.736 (0.708 to 0.765) |
| H1. Difference with the logistic model | 0.050 (0.040 to 0.060) | 0.044 (0.030 to 0.057) |
| H3. Difference with the published method | 0.144 (0.130 to 0.159) | 0.124 (0.105 to 0.146) |
| H4. Difference with the random forest | 0.019 (0.012 to 0.025) | 0.015 (0.005 to 0.025) |
| Brier score: calculation / logistic / forest | 0.083 / 0.094 / 0.088 | 0.085 / 0.091 / 0.087 |
| H2. Decile error | 0.014 | 0.019 |
| H2. Predicted minus observed, gains | +0.017 (+0.008 to +0.026) | +0.015 (+0.002 to +0.027) |
| H2. Predicted minus observed, losses | -0.009 (-0.027 to +0.007) | +0.017 (-0.006 to +0.038) |
| Mean predicted / observed | 15.6% / 14.6% | 15.0% / 13.5% |

![Figure 2](figures/fig2-calibration-final.png)

**Figure 2. Calibration on the final set, by direction.** Mean predicted probability and observed frequency of a status change in tenths of the cases, with 95% binomial intervals. A: baselines not significant under the decision tree (gains). B: significant baselines (losses).

![Figure 3](figures/fig3-roc-final.png)

**Figure 3. Discrimination on the final set.** ROC curves of the extended calculation and of the four comparators for a status change under REML and the decision tree.

### 3.4 Usefulness

Updating the 20% of meta-analyses with the highest probability captured 70.1% of all status changes on the final set, against 62.4% with the logistic model, 66.1% with the random forest and 39.9% with the published method (Table 4, Figure 4). When up to 30% of the portfolio was updated, the published method ranked worse than the distance of the baseline to the critical value.

**Table 4. Share of all status changes captured when only a share of the portfolio is updated: final set.**

| Ranking by | Top 10% | Top 20% | Top 30% |
|---|---|---|---|
| Extended calculation | 42.6% | 70.1% | 85.1% |
| Logistic model | 38.1% | 62.4% | 77.6% |
| Random forest | 41.7% | 66.1% | 82.1% |
| Published method | 20.2% | 39.9% | 57.1% |
| Closeness to threshold | 29.9% | 48.5% | 62.0% |
| At random | 10.0% | 20.0% | 30.0% |
| Best possible | 68.5% | 100.0% | 100.0% |

![Figure 4](figures/fig4-usefulness-final.png)

**Figure 4. Usefulness on the final set.** Share of all status changes captured against the share of meta-analyses updated, when they are updated in decreasing order of each score.

### 3.5 Sensitivity analyses

The AUC of the extension was above that of both fitted models in every pre-specified subgroup of the final set (Table 5). It was highest with one new study (0.923), where the calculation is exact, and lowest with several new studies whose sizes differed by more than a factor of five (0.845), where it is most approximate; on this set the logistic model and the forest fell by as much there, so the lower figure reflects harder cases as well as the approximation. Calibration-in-the-large stayed within 3 points in every subgroup but one: among meta-analyses of randomised trials only, losses of significance were under-predicted by 4.0 points. Truncating the HKSJ variance factor at one changed the outcome in 1.3% of the cases and lowered the AUC to 0.897. On the validation set (Supplement S5) the forest was ahead in one subgroup, several new studies with sizes beyond a factor of five (0.839 against 0.828), and calibration-in-the-large was outside 3 points in three cells: losses with one new study (+0.031), and gains (+0.033) and losses (-0.042) with several new studies beyond a factor of five.

**Table 5. Pre-specified sensitivity analyses, final set, primary analysis.**

| Analysis | Cases | Changes | AUC, calculation | AUC, logistic | AUC, forest | Predicted minus observed, gains / losses |
|---|---|---|---|---|---|---|
| Binary outcomes | 3,432 | 457 | 0.897 | 0.850 | 0.879 | +0.014 / -0.007 |
| Other outcomes | 1,749 | 299 | 0.909 | 0.853 | 0.891 | +0.024 / -0.013 |
| One new study | 2,685 | 308 | 0.923 | 0.867 | 0.901 | +0.015 / -0.017 |
| Several new studies | 2,496 | 448 | 0.878 | 0.835 | 0.863 | +0.020 / -0.003 |
| Several, sizes within a factor of 5 | 1,673 | 271 | 0.893 | 0.855 | 0.879 | +0.022 / -0.009 |
| Several, sizes beyond a factor of 5 | 823 | 177 | 0.845 | 0.799 | 0.830 | +0.014 / +0.009 |
| Five or more existing studies | 1,922 | 251 | 0.920 | 0.852 | 0.899 | +0.000 / +0.004 |
| Randomised trials only | 1,394 | 229 | 0.909 | 0.867 | 0.905 | +0.014 / -0.040 |
| HKSJ variance factor truncated at one in the outcome | 5,181 | 750 | 0.897 | | | +0.022 / -0.018 |

### 3.6 Other analyses and the prediction interval

The extension discriminated better than the logistic model and the forest under each of the three secondary analyses (Table 6). With HKSJ in every analysis, whether with REML or with DerSimonian-Laird, the AUC was 0.909 and 0.907 and the published method fell to 0.738 and 0.736. With REML and the Wald-type interval the outcome is close to that of the published method, which reached 0.859; the extension was 0.020 (0.013 to 0.027) above it. The interval, not the estimator, is what the published method cannot follow.

For a change in whether the prediction interval excludes the null, the AUC was 0.878 to 0.894 on the final set. Losses were under-predicted by 2.6 to 5.0 points, which for two of the three variants is outside the threshold used for the confidence interval; we report this event as descriptive and do not recommend the calculation for it.

**Table 6. The four analyses on the final set. The published method is DerSimonian-Laird with the Wald-type interval, scored against each outcome. The outcome of the last row was known for this set before registration (section 2.10).**

| Analysis | Significant at baseline | Status changes | AUC, calculation (95% CI) | Difference with logistic | Difference with forest | Difference with the published method | Decile error | Predicted minus observed, gains / losses |
|---|---|---|---|---|---|---|---|---|
| REML, decision tree (primary) | 26.7% | 756 (14.6%) | 0.902 (0.893 to 0.911) | 0.050 (0.040 to 0.060) | 0.019 (0.012 to 0.025) | 0.144 (0.130 to 0.159) | 0.014 | +0.017 / -0.009 |
| REML, Wald-type | 35.7% | 675 (13.0%) | 0.879 (0.868 to 0.890) | 0.029 (0.019 to 0.038) | 0.022 (0.014 to 0.030) | 0.020 (0.013 to 0.027) | 0.017 | +0.026 / -0.003 |
| REML, HKSJ in every analysis | 25.3% | 794 (15.3%) | 0.909 (0.900 to 0.917) | 0.041 (0.031 to 0.050) | 0.019 (0.013 to 0.024) | 0.171 (0.156 to 0.187) | 0.015 | +0.016 / +0.006 |
| DerSimonian-Laird, HKSJ in every analysis | 25.1% | 793 (15.3%) | 0.907 (0.898 to 0.915) | 0.035 (0.026 to 0.044) | 0.017 (0.012 to 0.023) | 0.171 (0.156 to 0.187) | 0.015 | +0.017 / +0.005 |

### 3.7 Versions published after 2019

*The 2019 analysis against the later version.* On the 577 cases of 162 validation and final-set reviews, with the outcome as modelled, there were 90 status changes. The AUC of the extension was 0.893 (0.863 to 0.922), 0.064 (0.032 to 0.096) above the logistic model, and it predicted 15.4% against 15.6% observed (-0.002; -0.027 to +0.023): H5 was met (Table 7, Figure 5). The forest was level with it (difference 0.009; -0.007 to 0.026), and the advantage over the published method was smaller than in the retrospective design (0.053; 0.021 to 0.091). Each set apart gave similar discrimination with wider intervals; the mean predicted probability was 2.9 points below the observed frequency in the validation reviews and 1.6 points above it in the final-set reviews. In the validation reviews losses of significance were under-predicted by 5.5 points (-11.1 to -0.4).

Against the outcome as published, which includes the corrections that authors made to studies already in the review, there were 105 changes: the two outcomes differed in 21 of the 577 cases, 18 of them changes that occurred only as published. The AUC was 0.859 (0.819 to 0.895) and the calculation under-predicted by 2.8 points (-5.7 to -0.2). The calculation predicts the effect of adding studies, not of correcting them.

The three secondary analyses are in Supplement S7. On the two sets together and the outcome as modelled, the extension was above the logistic model in each (differences of 0.035 to 0.047, with intervals above zero) and level with the forest under HKSJ in every analysis. In the final-set reviews apart, with HKSJ in every analysis, it was level with both fitted models: the difference with the logistic model was 0.005 (-0.026 to 0.040) with REML and 0.018 (-0.011 to 0.056) with DerSimonian-Laird.

**Table 7. The 2019 analysis against the later version: primary analysis. H5 is decided on the two sets together, outcome as modelled.**

| | Validation and final-set reviews | Validation reviews | Final-set reviews |
|---|---|---|---|
| Reviews | 162 | 72 | 90 |
| *Outcome as modelled* | | | |
| Cases / status changes | 577 / 90 | 234 / 39 | 343 / 51 |
| AUC, extended calculation (95% CI) | 0.893 (0.863 to 0.922) | 0.898 (0.855 to 0.936) | 0.896 (0.852 to 0.932) |
| AUC, logistic / forest / published | 0.829 / 0.883 / 0.839 | 0.830 / 0.883 / 0.843 | 0.829 / 0.885 / 0.841 |
| Difference with the logistic model | 0.064 (0.032 to 0.096) | 0.068 (0.026 to 0.113) | 0.066 (0.022 to 0.116) |
| Difference with the random forest | 0.009 (-0.007 to 0.026) | 0.014 (-0.009 to 0.040) | 0.011 (-0.012 to 0.035) |
| Difference with the published method | 0.053 (0.021 to 0.091) | 0.055 (0.005 to 0.108) | 0.055 (0.009 to 0.110) |
| Predicted minus observed (95% CI) | -0.002 (-0.027 to +0.023) | -0.029 (-0.064 to +0.008) | +0.016 (-0.021 to +0.049) |
| gains of significance | +0.002 (-0.034 to +0.039) | -0.012 (-0.056 to +0.037) | +0.012 (-0.043 to +0.063) |
| losses of significance | -0.010 (-0.041 to +0.022) | -0.055 (-0.111 to -0.004) | +0.023 (-0.015 to +0.060) |
| *Outcome as published* | | | |
| Cases / status changes | 577 / 105 | 234 / 45 | 343 / 60 |
| AUC, extended calculation (95% CI) | 0.859 (0.819 to 0.895) | 0.886 (0.837 to 0.929) | 0.845 (0.784 to 0.896) |
| AUC, logistic / forest / published | 0.797 / 0.848 / 0.801 | 0.830 / 0.863 / 0.811 | 0.770 / 0.837 / 0.798 |
| Difference with the logistic model | 0.063 (0.029 to 0.100) | 0.055 (0.014 to 0.098) | 0.074 (0.025 to 0.131) |
| Difference with the random forest | 0.011 (-0.005 to 0.029) | 0.023 (0.001 to 0.047) | 0.008 (-0.015 to 0.032) |
| Difference with the published method | 0.058 (0.028 to 0.094) | 0.075 (0.026 to 0.131) | 0.047 (0.009 to 0.094) |
| Predicted minus observed (95% CI) | -0.028 (-0.057 to -0.002) | -0.055 (-0.089 to -0.018) | -0.011 (-0.052 to +0.025) |
| gains of significance | -0.020 (-0.060 to +0.019) | -0.047 (-0.091 to -0.001) | -0.002 (-0.063 to +0.049) |
| losses of significance | -0.043 (-0.081 to -0.004) | -0.065 (-0.130 to -0.006) | -0.027 (-0.081 to +0.025) |

![Figure 5](figures/fig5-out-of-time.png)

**Figure 5. The 2019 analysis against the later version, validation and final-set reviews together.** Mean predicted probability and observed frequency of a status change under REML and the decision tree in fifths of the cases, with 95% binomial intervals. A: outcome as modelled (the 2019 studies plus the new ones). B: outcome as published (the whole later analysis).

*Pairs of versions both published after 2019.* Of the 91 pairs, from 77 reviews, 29 gave cases; in 19 a file was not obtained or its version was not recognised, in 19 no analysis was matched, in 19 no matched analysis had a usable new study, and in 5 a version had no meta-analysis of interventions. The 29 pairs, from 26 reviews, gave 145 cases with 25 status changes. The AUC of the extension was 0.883 (0.749 to 0.967), against 0.910 for the logistic model (difference -0.027; -0.116 to 0.052), 0.864 for the forest (0.019; -0.037 to 0.074) and 0.870 for the published method (0.013; -0.073 to 0.083). It predicted 14.4% against 17.2% observed (-0.029; -0.085 to +0.018). With the outcome as published there were 29 changes, an AUC of 0.854 (0.732 to 0.946), a difference with the logistic model of -0.041 (-0.118 to 0.034) and under-prediction of 5.6 points (-15.6 to +1.7). The Brier score of the calculation (0.100) was no better than that of the logistic model (0.098). The three secondary analyses gave the same picture (Supplement S7). This sample cannot separate the methods, and in it the extension did not do better than the logistic model.

### 3.8 Simulation and the calculation against its own model

Against an exact simulation of its own model on 400 development cases, the mean absolute difference of the probability under the decision tree was 0.002 to 0.003 with one new study and 0.005 to 0.006 with several, and the correlation was 0.999. With several new studies it grew with the ratio of the largest to the smallest: 0.004 up to a ratio of 5, 0.007 from 5 to 15, and 0.015 above 15, with a largest single difference of 0.078 (Supplement S2). The REML solver agreed with `metafor` on 300 updated meta-analyses to within 0.2% of the median within-study variance, with the same status in all.

In the simulation study the extension stayed within 3 percentage points in 181 of 198 scenarios, and the published method, scored against the same outcome, in 147 (Table 8, Figure 6). The extension had the higher AUC in 196 scenarios and the better Brier score in 197. The largest errors were where the true effect was exactly null and the existing meta-analysis small (over-prediction of up to 7.8 points with three existing and three new studies) and where the new studies were four times larger than the existing ones (under-prediction of up to 6.0 points). With 6 or 10 new studies under the base mechanism the AUC fell to 0.879 and 0.869, and 3 of the 18 scenarios were outside 3 points. Under REML with the Wald-type interval the over-prediction with an exactly null effect was larger, up to 13.1 points (Supplement S4). With 600 replications the Monte Carlo standard error of an observed frequency was up to 0.020 and a decile holds 60 replications, so the decile errors of Table 8 are inflated by Monte Carlo noise and a scenario just outside 3 points may be within them.

**Table 8. Simulation study: 198 scenarios of 600 replications, change of status under REML and the decision tree.**

| Data mechanism | Scenarios | Mean predicted minus observed | Worst scenario | Within 3 points | Decile error | AUC, extension | AUC, published method | Published method: mean predicted minus observed | Published method: worst scenario |
|---|---|---|---|---|---|---|---|---|---|
| Model holds (1 to 10 new studies) | 36 | +0.005 | -0.038 | 92% | 0.035 | 0.896 | 0.797 | -0.018 | -0.107 |
| Heavy-tailed study effects | 18 | +0.003 | +0.023 | 100% | 0.023 | 0.921 | 0.832 | -0.010 | -0.081 |
| Effect drifts towards the null | 18 | +0.010 | +0.035 | 89% | 0.029 | 0.892 | 0.794 | -0.005 | -0.055 |
| New studies reverse the effect | 18 | -0.009 | -0.041 | 83% | 0.029 | 0.881 | 0.783 | -0.023 | -0.084 |
| Strong effects | 18 | +0.005 | +0.027 | 100% | 0.025 | 0.958 | 0.886 | -0.026 | -0.119 |
| Exactly null effect | 18 | +0.020 | +0.078 | 67% | 0.027 | 0.917 | 0.859 | +0.041 | +0.139 |
| Noisy within-study variances | 18 | +0.001 | +0.026 | 100% | 0.025 | 0.895 | 0.806 | -0.009 | -0.082 |
| New studies four times larger | 18 | -0.005 | -0.060 | 89% | 0.032 | 0.894 | 0.793 | -0.016 | -0.075 |
| Selected baselines | 18 | +0.008 | +0.032 | 94% | 0.024 | 0.921 | 0.807 | -0.020 | -0.119 |
| Rare events | 18 | +0.005 | +0.026 | 100% | 0.022 | 0.915 | 0.860 | +0.003 | +0.031 |

![Figure 6](figures/fig6-simulation.png)

**Figure 6. Simulation study.** Mean predicted minus observed frequency of a status change under REML and the decision tree in each scenario, by data mechanism, for the extended calculation and for the published method. Dashed lines mark 3 percentage points.

### 3.9 Reproduction of RevMan

Of the 147 data packages read, 78 recorded the method of each analysis, and 7 of those, all of development reviews, used REML or HKSJ in some analysis. We recomputed their 98 analyses, from 6 reviews. In all 98 the pooled estimate agreed with RevMan's within 1% of the half-width of the interval, and the between-study variance within 0.0001. In the 63 analyses that used HKSJ (62 with DerSimonian-Laird and one with REML) the half-width of the interval agreed within 1% with the HKSJ formula of section 2.1 and in none with the Wald-type formula. In 21 of them the variance factor was below one, where truncation would widen the interval: all 21 agreed with the untruncated factor and 5 with the truncated one. In the 35 analyses with REML and the Wald-type interval the half-width agreed with the Wald-type formula in all. Four of the analyses reported a prediction interval, and all four agreed with the $t$ multiplier with $K - 1$ degrees of freedom on the HKSJ standard error.

What this check supports is the HKSJ formula and the absence of truncation. It says little about REML: the 36 analyses that used it had a median of two studies, and the solver was checked against `metafor` instead (section 3.8). The one analysis that combined REML with HKSJ had two studies and a zero estimate of the between-study variance, a case in which the decision tree recommends the Wald-type interval: the tree is a recommendation that authors may not follow. We could not check on published analyses how RevMan decides that an estimate is above zero when it prompts for HKSJ; the calculation uses a strict inequality.

---

## 4. Discussion

### 4.1 Principal findings

A calculation built for the DerSimonian-Laird analysis was extended to the analysis that Cochrane now recommends by changing only the analysis that it follows. Nothing in it was fitted to the new outcome. On reviews held out from its design it discriminated better than a logistic model and a random forest that were fitted to that outcome, and far better than the calculation it extends, and its probabilities were within the registered tolerance. The five registered hypotheses were met. The validation set replicated the discrimination, though not the pattern of calibration among losses of significance.

The descriptive result stands on its own. Among Cochrane meta-analyses with three or more studies, about 24% of the results that are significant under the RevMan 5 analysis are not significant under the decision tree, and the figure was the same in three disjoint sets of reviews. A group that moves to the recommended analysis will see a share of its significant results change with no new evidence, mostly in meta-analyses of three to five studies.

### 4.2 Relation to earlier work

IntHout and colleagues found that 25.1% of 315 significant Cochrane meta-analyses with three or more studies were not significant with HKSJ applied to the DerSimonian-Laird estimate [13], and Siemens and colleagues 29.8% of 114 in advanced cancer [15]. Our figure for HKSJ in every meta-analysis with three or more studies, with the REML estimate, is higher (31.2% of 3,282 in the final-set reviews), and the decision tree, by keeping the Wald-type interval when the estimate of heterogeneity is zero, brings it to 24.3%. The contribution here is the scale, the rule as Cochrane states it, and the breakdown by number of studies.

For prediction, the earlier paper had shown that the published probabilities fail against the HKSJ outcome [4]. This paper closes that limitation for the confidence interval. It does not close it for the prediction interval, for which losses of significance were under-predicted.

### 4.3 A calculation or a fitted model?

The random forest came within 0.019 of the calculation on the final set and was level with it on the versions published after 2019. A reader may ask why not use the forest. Three reasons favour the calculation. It is fitted to no outcome, so it needs no training set of updated meta-analyses analysed in the new way, which few groups have: only 7 of the 78 data packages that recorded their method had used REML or HKSJ. It is the same calculation under each analysis, selected by two arguments, where a fitted model must be refitted for each. And its error is understood: it is exact with one new study, and with several its approximation is measured and its ingredients are bounded. Against this, the forest is a fair competitor where a large set of past updates exists, and the results after 2019 do not show the calculation ahead of it.

### 4.4 What the probability is not

It is the probability of a statistical event under a stated analysis. It is not the probability that the conclusions of a review change: an exploratory check on development reviews found no usable link between the probability and recorded changes of conclusions, and we make no claim about them. It predicts the effect of adding studies, not of the corrections that authors make to studies already included, which is why it under-predicted the outcome as published.

### 4.5 Limitations

*The held-out sets were not untouched.* They had been opened for the earlier paper with another outcome, and for the HKSJ outcome with DerSimonian-Laird the performance of the published method on them was known. No outcome under REML or the decision tree and no probability of the extension had been computed on them, and the hypotheses, thresholds and code were registered before that was done. The hypotheses were also set knowing the development results, so they were likely to hold; their value is that nothing could be adjusted afterwards.

*Few reviews use the analysis yet.* The default interval in RevMan remains the Wald-type one, and the new methods were not mandatory when the data packages were read. The outcome is the recommended analysis applied by us to every meta-analysis, not the analysis each review chose. The published analyses that we could recompute confirm the HKSJ formula; they are too few and too small to confirm our REML estimates or the point at which RevMan treats an estimate as above zero.

*Calibration is not perfect.* Gains of significance were over-predicted by 1.7 points on the final set and 1.5 on the validation set, with intervals that exclude zero. In the upper deciles of significant baselines losses were under-predicted on the final set and over-predicted on the validation set, so calibration where the probability of a loss is highest is not established. On the validation set the decile error was above that of both fitted models. Among randomised trials only, losses were under-predicted by 4.0 points on the final set.

*After 2019 the evidence is thinner.* The evaluation against later versions has 90 status changes; in it the forest was level with the calculation, and so was the logistic model in the final-set reviews when HKSJ is used in every analysis. The pairs of versions both published after 2019 gave 25 status changes, with intervals too wide to separate the methods, and there the logistic model was numerically ahead. In the rehearsal on development reviews the calculation over-predicted in that design; in the held-out pairs it did not.

*The approximation with unequal new studies.* The error of the probability is measured, not bounded. It is small on average but reached 0.078 in one of 400 cases, and discrimination was lower where the new studies differed most in size.

*Simulation.* The calculation over-predicts when the true effect is exactly null and the meta-analysis is small, and with six or ten new studies 3 of 18 scenarios were outside 3 points.

*Scope.* Cochrane reviews of interventions, with retrospective cuts. Three open collections of meta-analyses from outside Cochrane were examined for an external validation and none could be used: one has no study sizes, one holds 16 meta-analyses, and one publishes results per meta-analysis, not per study.

*One author.* The method, the comparators and the evaluation are by the same author. The comparators were specified in the registered protocol and frozen by checksum, and the code is public.

### 4.6 Use

A group that analyses its reviews with REML and the decision tree can call `p_status_change(yi, sei, ni, n_new, outcome, estimator = "REML", interval = "cochrane")` with the existing studies and the sizes of the new ones. The probability ranks meta-analyses for updating; it should be read with the direction in mind, since a small meta-analysis that is significant under the old analysis may already be non-significant under the new one before any study is added. The registered follow-up will report how the same code performs on the versions published in the two years after registration.

---

## 5. Conclusion

The probability that new studies change the statistical significance of a meta-analysis can be computed for the analysis that Cochrane now recommends, without refitting anything, by following that analysis inside the calculation. Under a registered protocol it outperformed models fitted to the outcome on the held-out final set and was level with the random forest against versions published after 2019. It was calibrated within the registered tolerance, with a small over-prediction of gains of significance; the calibration of losses at the highest probabilities differed between the two held-out sets. It remains a prediction of a statistical event.

---

## Declarations

**Registration.** Open Science Framework, <https://osf.io/uprbg>, registered 1 December 2026 at 13:35 local time (UTC-5; 18:35 UTC), before the validation and final sets were opened for this study. The registration is under embargo and will be made public with the preprint.

**Analyses outside the protocol.** Descriptive outputs that the protocol does not list: the share of significant results lost with REML and the Wald-type interval and the share of REML estimates above zero (section 3.1 and Table 2); the status changes under the RevMan 5 analysis and the share of cases with the same outcome under both analyses (Table 2); the agreement between the two outcomes of section 3.7; the sensitivity analyses repeated on the validation set (Supplement S5); and the breakdown by ratio of sizes of the comparison with the exact simulation (Supplement S2), made before registration.

**Deviations from the protocol.** The protocol states that the held-out sets are opened from the registered commit. They were opened from a commit two commits later; the intervening commits change only the protocol file (the frozen version) and a document on the follow-up, and no script differs between the two. The log of one step, which rebuilt the cases of section 2.5 for the final-set reviews after the sets were opened, does not record its commit; that script is the same at the registered commit and in the public code. For the versions published after 2019 the protocol asks for all the measures of its section 8; the registered scripts print predicted against observed by fifths rather than the decile tables by direction, and do not compute the share of status changes captured, so these two are not reported for those versions.

**Prospective follow-up.** The registration commits to evaluate the same code on the versions published up to 1 December 2027 and up to 1 December 2028, and to report each within six months as an addendum to the registration.

**Author contributions (CRediT).** Javier Núñez: conceptualization, methodology, software, formal analysis, investigation, data curation, visualization, writing (original draft, review and editing).

**Use of generative AI.** Claude (Anthropic; Claude 5 model family, including Claude Fable 5.2, used through the Claude Code tool) was used in November and December 2026 to write and test code, run the analyses under the author's direction, and draft and edit the text and figures from the author's data. It is available at <https://claude.com>. The author directed the work, reviewed all code, results and text, and is responsible for them.

**Funding statement.** This work received no specific grant from any funding agency, commercial or not-for-profit sectors.

**Competing interests.** The author declares none.

**Ethics statement.** The study used published aggregate data from systematic reviews; no ethical approval was required.

**Data availability statement.** The source data are public [22]. The R package, the analysis scripts and the derived tables are available at <https://github.com/jnverbel/revtriage> under the MIT licence and archived on Zenodo (version 0.2.0, doi:10.5281/zenodo.24763832). The logs of the runs on the development and held-out sets, with the commit and the time of each, are in `manuscript-03/logs/` of that repository. The commit identifiers given in the registration and in these logs are those of the author's private development repository; the public repository holds the same code without the development notes, so its identifiers differ, and its README gives the Git tree of the package code at the registered commit, with which the content can be checked. The registered protocol and its time stamp are at <https://osf.io/uprbg>. The analysis data files of the Cochrane review versions published after 2019 were downloaded by hand from the Cochrane Library and cannot be redistributed; the lists of versions and the scripts that read the files are provided.

---

## References

1. Shojania KG, Sampson M, Ansari MT, Ji J, Doucette S, Moher D. How quickly do systematic reviews go out of date? A survival analysis. *Ann Intern Med* 2007;147:224-233. doi:10.7326/0003-4819-147-4-200708210-00179
2. Garner P, Hopewell S, Chandler J, et al. When and how to update systematic reviews: consensus and checklist. *BMJ* 2016;354:i3507. doi:10.1136/bmj.i3507
3. Sutton AJ, Donegan S, Takwoingi Y, Garner P, Gamble C, Donald A. An encouraging assessment of methods to inform priorities for updating systematic reviews. *J Clin Epidemiol* 2009;62:241-251. doi:10.1016/j.jclinepi.2008.04.005
4. Núñez J. Predicting whether an update will change the statistical significance of a meta-analysis: development and registered validation in Cochrane reviews. Preprint. Zenodo; 2026. doi:10.5281/zenodo.24684314
5. DerSimonian R, Laird N. Meta-analysis in clinical trials. *Control Clin Trials* 1986;7:177-188. doi:10.1016/0197-2456(86)90046-2
6. Cochrane. RevMan release notes. RevMan Knowledge Base. Accessed 1 December 2026. <https://documentation.cochrane.org/revman-kb/revman-release-notes-342261851.html>
7. Deeks JJ, Higgins JPT, Altman DG, McKenzie JE, Veroniki AA, Simmonds M, editors. Chapter 10: Analysing data and undertaking meta-analyses (last updated November 2026). In: Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, Welch VA, editors. *Cochrane Handbook for Systematic Reviews of Interventions*. Version 6.5.1. Cochrane; 2026. <https://www.cochrane.org/handbook>
8. Veroniki AA, Jackson D, Viechtbauer W, et al. Methods to estimate the between-study variance and its uncertainty in meta-analysis. *Res Synth Methods* 2016;7:55-79. doi:10.1002/jrsm.1164
9. Langan D, Higgins JPT, Jackson D, et al. A comparison of heterogeneity variance estimators in simulated random-effects meta-analyses. *Res Synth Methods* 2019;10:83-98. doi:10.1002/jrsm.1316
10. Hartung J, Knapp G. A refined method for the meta-analysis of controlled clinical trials with binary outcome. *Stat Med* 2001;20:3875-3889. doi:10.1002/sim.1009
11. Sidik K, Jonkman JN. A simple confidence interval for meta-analysis. *Stat Med* 2002;21:3153-3159. doi:10.1002/sim.1262
12. Cochrane Methods Support Unit. Simplified methods explainer: random-effects meta-analysis methods for intervention reviews. Cochrane; 2025. Accessed 1 December 2026. <https://methods.cochrane.org/sites/methods.cochrane.org/files/uploads/news/final_-re-methods-explainer.pdf>
13. IntHout J, Ioannidis JPA, Borm GF. The Hartung-Knapp-Sidik-Jonkman method for random effects meta-analysis is straightforward and considerably outperforms the standard DerSimonian-Laird method. *BMC Med Res Methodol* 2014;14:25. doi:10.1186/1471-2288-14-25
14. Röver C, Knapp G, Friede T. Hartung-Knapp-Sidik-Jonkman approach and its modification for random-effects meta-analysis with few studies. *BMC Med Res Methodol* 2015;15:99. doi:10.1186/s12874-015-0091-1
15. Siemens W, Meerpohl JJ, Rohe MS, Buroh S, Schwarzer G, Becker G. Reevaluation of statistically significant meta-analyses in advanced cancer patients using the Hartung-Knapp method and prediction intervals: a methodological study. *Res Synth Methods* 2022;13:330-341. doi:10.1002/jrsm.1543
16. Roloff V, Higgins JPT, Sutton AJ. Planning future studies based on the conditional power of a meta-analysis. *Stat Med* 2013;32:11-24. doi:10.1002/sim.5524
17. Jackson D, Turner R. Power analysis for random-effects meta-analysis. *Res Synth Methods* 2017;8:290-302. doi:10.1002/jrsm.1240
18. Collins GS, Moons KGM, Dhiman P, et al. TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. *BMJ* 2024;385:e078378. doi:10.1136/bmj-2023-078378
19. Biggerstaff BJ, Tweedie RL. Incorporating variability in estimates of heterogeneity in the random effects model in meta-analysis. *Stat Med* 1997;16:753-768.
20. van Zwet E, Schwab S, Senn S. The statistical properties of RCTs and a proposal for shrinkage. *Stat Med* 2021;40:6107-6117. doi:10.1002/sim.9173
21. Higgins JPT, Thompson SG, Spiegelhalter DJ. A re-evaluation of random-effects meta-analysis. *J R Stat Soc Ser A Stat Soc* 2009;172:137-159. doi:10.1111/j.1467-985X.2008.00552.x
22. Schwab S, Kreiliger G, Held L. Assessing treatment effects and publication bias across different specialties in medicine: a meta-epidemiological study. *BMJ Open* 2021;11:e045942. doi:10.1136/bmjopen-2020-045942. Data: <https://osf.io/xjv9g/>.
23. Breiman L. Random forests. *Mach Learn* 2001;45:5-32. doi:10.1023/A:1010933404324
24. Wright MN, Ziegler A. ranger: a fast implementation of random forests for high dimensional data in C++ and R. *J Stat Softw* 2017;77(1). doi:10.18637/jss.v077.i01
25. Morris TP, White IR, Crowther MJ. Using simulation studies to evaluate statistical methods. *Stat Med* 2019;38:2074-2102. doi:10.1002/sim.8086
26. Viechtbauer W. Conducting meta-analyses in R with the metafor package. *J Stat Softw* 2010;36(3). doi:10.18637/jss.v036.i03
