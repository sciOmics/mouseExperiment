# Statistical methods reference

For each analysis module: what the method does, when to choose it, what the result fields mean, and the assumptions you accept by using it.

This document complements the per-function roxygen — read it when you're trying to decide which model to use, not when you're looking up a specific argument. The roxygen is canonical for argument-level detail; this is canonical for the "why" and the "what's in the box".

For the Bayesian-specific diagnostics surface (Rhat, ESS, NUTS, LOO, Bayes R², PPC coverage, etc.), see [`BAYESIAN.md`](BAYESIAN.md).

---

## Multiple comparisons: one rule (v0.72.0)

Every analysis that compares several arms adjusts its p-values over the comparisons it reports, and its default follows one rule:

- **Comparisons from one fitted model** use the adjustment that allows for their correlation: Dunnett for each arm against the reference, Tukey for all pairs. These are `tumor_growth_statistics()` on the lme4 path and `analyze_body_weight()` (`p_adjust_method = "auto"`), and `apriori_power_analysis()`, which powers the same comparisons.
- **Every other analysis** uses Holm: the AUC path and custom contrasts (`"auto"`), `survival_statistics()`, `aft_survival()`, `growth_delay()`, and the per-arm randomization tests.
- **Bonferroni** is offered everywhere but is never the default: Holm rejects everything Bonferroni rejects. It was the default of `tumor_growth_statistics()`, `analyze_body_weight()`, `survival_statistics()` and `apriori_power_analysis()` before v0.72.0.

The power functions that offer Bonferroni and not Holm (`apriori_survival_power()`, `apriori_power_simulation()`) keep it: for the comparison with the smallest p-value, Holm's threshold is Bonferroni's, so a study powered at Bonferroni has at least that power under Holm.

## Endpoint TGI and evaluable days

Synergy, the therapeutic window, dose-response and the AUC all read each arm's volume at an endpoint from one model, the endpoint model (v0.26.0, `CODE_REVIEW.md` R20.1, R20.29):

- **Scale and curve:** log volume, with a natural spline in time (3 df) for each arm, or a straight line when an arm has fewer than 4 measured days.
- **Random effects:** per-animal random slopes, falling back to uncorrelated slopes and then to a random intercept when a fit fails.
- **Cages (v0.74.0, R25.17):** when each cage holds one arm and arms have two or more cages, the model adds a cage intercept, `(1 | cage)`.
  - **Its df:** comparisons are then referred to t with Satterthwaite degrees of freedom, the smallest over the pairs of arms at the evaluation day. Without cages the df are animals − arms (v0.68.0, R25.24).
  - **Why:** without the term, cages that differ in tumor size made the endpoint and AUC comparisons reject a true null in 12 to 24 % of simulated studies with 2 to 4 cages per arm. With it and these df the rate was 4.5 to 6.7 %, at 0 to 7 points of power when cages do not differ. With animals − arms df the term only halved the excess.
  - **What it does not cover:** cages that differ in growth rate still inflate these comparisons (see the cage caveat under Tumor Growth).
  - **Where it is reported:** `endpoint_model$cage_term` and `endpoint_model$df_method` on each result.
- **Data:** fitted to every measurement of every animal, so animals removed at the volume limit still inform their arm. This is valid when removal depends on a measured volume (missing at random).
- **Zero volumes:** those measured before a tumour was palpable are left out; a zero after a positive volume is set to the smallest positive volume.
- **Reported mean:** each arm's geometric mean at the endpoint day, exp of its log-scale mean.
- **Intervals:** any function of the arm means (TGI, the Bliss excess, an AUC) gets its interval from draws of the model's fixed effects.
- **%T/C** (v0.43.0): the treated arm's mean as a percentage of the control's, at the same day and from the same model, so 100 − TGI with the interval mirrored. The therapeutic window and dose-response tables report it beside TGI (`TC`, `TC_Lower`, `TC_Upper`). The historical NCI activity criterion is T/C ≤ 42 %.

**Evaluable days** (`evaluable_days()`; maintainer decision R20-K, 2026-09-30). An arm is evaluable on a day when at least 50 % of its enrolled animals, and at least 3, are still on study (measured on that day or later). Every endpoint uses only days on which every arm it compares is evaluable. The default is the last such day, and a requested day that is not evaluable is an error. Past that day an arm's mean would be extrapolated beyond most of its own animals; the straight-line model that preceded this one put the Combo demo's control at 28,544 mm³ against about 3,000 observed. Each result reports `evaluability`: the rule, the day used, and the days and arms it excluded.

## Tumor Growth

Function family: `tumor_growth_statistics()`, `bayesian_tumor_growth()`, `tumor_doubling_time()`.

The tumor growth pipeline supports three models:

| Model | Function | Use when |
|---|---|---|
| `"lme4"` | `tumor_growth_statistics(..., model_type = "lme4")` | Default. Linear mixed-effects on log-volume with per-animal random slopes `(Day \| animal)` since v0.26.0, falling back to uncorrelated slopes and then a random intercept (with a warning) when a fit fails. Type III F-tests with Satterthwaite degrees of freedom. |
| `"auc"` | `tumor_growth_statistics(..., model_type = "auc")` | When total tumour burden over a window is the question. The area under each arm's fitted curve over the window in which every arm is evaluable, compared by AUC ratios with intervals from model draws (v0.26.0). |
| Bayesian LMM | `bayesian_tumor_growth(...)` | When you want posterior probability statements, credible intervals with direct probability interpretation, or prior information to bring in. The first fit of a model structure in an R session compiles Stan code; the README's example on the demo study took about 50 s in all, and later fits of the same structure reuse the compiled model. |

### Required columns

| Column | Notes |
|---|---|
| `id_column` | Identifies the animal within its arm and cage. IDs may restart in each arm or cage: every entry point groups animals by treatment + ID + cage (v0.25.0, `CODE_REVIEW.md` T1) |
| `time_column` | Numeric study day. A `Date` column is an error: convert dates to days first with `study_days()` |
| `volume_column` | Tumor volume (mm³). If you have `Length`/`Width`, run `calculate_volume()` first |
| `treatment_column` | Treatment group label |

Optional: `cage_column` (random intercept), `dose_column` (when crossed with treatment), `necrotic_column` (binary indicator → handled per `necrotic_handling`).

**Cage labels** (v0.41.0, `CODE_REVIEW.md` R22.3). A cage label is read as one cage. With cages numbered within each arm (C1 and C2 in every arm), each label would be one cage holding every arm: cage becomes a fixed effect estimated across arms instead of a random intercept for each physical cage, and the p-values are too small. Run `label_cages()` first ("C1" becomes "Vehicle C1"); on the dashboard, choose "Numbered within each arm" under Study Design. From the labels alone the two layouts look the same, so it is the study's choice. Tumour growth, survival, the body-weight model and the Bayesian models warn when every arm's cage labels come from one set.

### Transforms (`transform` argument)

- `"log"` (default) — exponential growth is linear on log scale; standard.
- `"sqrt"` — variance-stabilizing for Poisson-like growth; rarely the right choice for tumors but available.
- `"none"` — for already-transformed data or when explicitly testing additive effects.

### LME4 path: what the result list contains

`tumor_growth_statistics(model_type = "lme4")` returns:

| Field | Description |
|---|---|
| `model` | The fitted `lmerMod` object (or `NULL` when `return_model = FALSE`) |
| `model_type_used` | `"lme4"` |
| `transform_used` | The transform that was applied |
| `treatment_effects` | One row per treatment group: `Group`, `Adjusted_Mean`, `SE`, `DF`, `Lower_CL`, `Upper_CL` (95% CI), `Note`. Marginal means from `emmeans` at the mean study day |
| `pairwise_comparisons` | Growth-rate differences between arms (each arm's Treatment × Day slope from `emmeans::emtrends`, per day on the analysis scale), the question the Treatment × Day test asks (R25.19). Columns: `contrast`, `estimate`, `SE`, `df`, `lower.CL`, `upper.CL` (unadjusted 95 %), `t.ratio`, `p.value`; the multiplicity-adjusted `P_Value_Adjusted` and `CI_Adjusted_Lower`/`CI_Adjusted_Upper`, with `P_Value_Raw`, `P_Adjust_Method`, `Comparison_Family`, `Adjust_Scope`, `CI_Adjustment` and `Estimand`; and against the reference `Growth_Inhibition_Pct` = 100 × (1 − arm rate / reference rate) with an unadjusted 95 % delta-method interval (`Growth_Inhibition_Lower`, `Growth_Inhibition_Upper`) |
| `growth_rate_estimates` | Each arm's growth rate with its 95 % interval |
| `level_comparisons` | Each arm's volume at the mean study day against the reference (the table `pairwise_comparisons` held before 0.68.0), with `Ratio` = exp(estimate), the ratio of geometric means, under the log transform. With a true slope difference it rejected in 41 % of simulated studies where the growth-rate test rejected in 78 % |
| `comparison_family`, `p_adjust_method_used` | The family of comparisons (`comparison_family` argument: against the reference, all pairs, or custom contrasts) and the correction applied over it |
| `anova`, `anova_method` | Type III F-tests with Satterthwaite degrees of freedom (`lmerTest`); `car`'s Wald χ² only if that fails |
| `random_effects` | The random-effects structure requested and used, and the reason for any fallback |
| `growth_rates` | Per-animal exponential growth rate (= slope on log scale); one row per animal |
| `treatment_effects_over_time` | Each arm's marginal mean at five study days (the first, the last and the quartiles of the days measured) |
| `data_summary` | One row per arm and day: `n`, `mean_volume`, `sd_volume`, `sem_volume`, `geometric_mean_volume` |
| `plots` | A list of ggplots (`data_summary`, `growth_rates`, `cage_effects`, `diagnostics`, `adjusted_means`), when `plots = TRUE` (the default). Draw the growth curves with `plot_tumor_growth()` |
| `diag_qq_plot`, `diag_resid_fitted_plot`, `diag_scale_location_plot`, `diag_re_qq_plot`, `diag_cooks_distance`, `diag_dfbetas` | Diagnostic plots and per-animal influence, when `include_diagnostics = TRUE` (the default). Influence is left out above `influence_max_animals` animals, with `influence_note` saying so |
| `permutation_test` | The trajectory randomization test, when a `perm_spec()` is given as `permutation_test` |

### AUC path

Since v0.26.0 (`CODE_REVIEW.md` R20.4) the AUC is **model-based**. It is the area under each arm's fitted geometric-mean curve, from the endpoint model described under "Endpoint TGI and evaluable days" below. The window runs from the first study day to the last day on which every arm is evaluable (`auc_window`).
- `treatment_effects`: each arm's AUC with a 95 % interval.
- Pairwise comparisons: the AUC ratio and difference, with intervals and Wald p-values from 4,000 draws of the model's fixed effects, adjusted over the requested family.
- `anova`: a Wald test that every arm has the same log AUC.

`auc_analysis$individual` keeps each animal's trapezoidal AUC for description only. It covers the animal's own follow-up, so controls removed early at the volume limit get small AUCs; compared directly, that reversed the sign of the effect in 53.5 % of simulated studies.

### Assumptions you're accepting

- **LME4:** linearity in time on the transformed scale within each animal; animals differ in intercept and slope (random slopes); homoscedastic residuals. With a random intercept only, differing growth rates land in the residual and the Treatment × Day test rejected a true null in 73 % of simulated studies (R20.5).
- **AUC:** the endpoint model's assumptions (log-normal volumes, missing at random given the observed volumes, which holds when removal is triggered by a measured volume); independence between animals.
- **Bayesian LMM:** the priors are part of the model; show the result under at least two priors. See [`BAYESIAN.md`](BAYESIAN.md)
- **Cages that differ in growth rate (v0.73.0, R25.17).** When each cage holds one arm, cage enters as a random intercept, `(1 | cage)`. That allows for cages differing in tumor size, but not in growth rate. If cages differ in rate (shared bedding, handling, dosing by cage), the difference is read as a treatment effect.
  - **Default:** in simulations with 2 to 4 cages per arm, the Treatment × Day test then rejected a true null in 9 to 28 % of studies. The randomization test with animals as the unit did so in 12 to 19 %. So these results, and the Bayesian one, carry `cage_rate_caveat` (`cage_caveat` on the randomization test) saying what they assume.
  - **`cage_growth_rates = TRUE`** adds `(0 + Day | cage)`. It held 5 % when cages differed, but cost 11 to 27 points of power when they did not, the usual case. So it is an option, not the default. A data-driven choice (keep the term when a likelihood-ratio test supports it) did not reach 5 %.
  - **The randomization test with cages as the unit** (`perm_spec(unit = "cage")`) makes no such assumption, but has little power with few cages.

### When to pick what

- **Default:** LME4. Familiar; testable; fast.
- **Small N (< 4 per group):** at small N every method depends on its assumptions; a Bayesian fit states them as priors, and its result should be shown under at least two priors.
- **Direct comparison of total tumor burden:** AUC. Use it as a confirmatory metric alongside the rate-based model, not as a replacement.

---

### Growth delay (v0.43.0; statistics in v0.52.0)

A model-free endpoint, from the measured volumes. On the dashboard it is a Statistical Model choice on Tumor Growth, "Growth delay (time to volume)", run with Run Analysis (v0.63.0, CODE_REVIEW.md R24.5); before, the "Growth Delay" tab computed it from the data of whichever model run was shown. `plot_growth_delay()` draws the Kaplan-Meier curves of the time to the volume. The mRECIST response categories (`response_categories()`, `plot_response_waterfall()`) were removed in v0.52.0 (CODE_REVIEW.md R23.1).

**`growth_delay()`: T − C.** The median time for an arm's tumours to reach a volume, minus the reference arm's, in days, and as a percentage of the reference's median.
- **Each animal's time** is interpolated on the log scale between the last measurement below the volume and the first at or above it.
- **An animal that never reached the volume** is censored at its last measurement.
- **The medians** are Kaplan-Meier medians, so censored animals count. An arm in which fewer than half reached the volume is "not reached" (`Inf`).
- **The interval** is a percentile bootstrap over animals within each arm.
- **The test** is a log-rank test of each arm's times against the reference arm's, corrected over the arms (Holm by default). It treats animals as independent, so it overstates the evidence when whole cages were randomised.
- **The specific growth delay** (SGD) is T − C divided by the reference arm's volume doubling time (the median of its animals' doubling times from `tumor_doubling_time()`): the delay in doublings, comparable across models that grow at different rates. Its interval is the delay's, divided by the same doubling time.

It does not borrow strength across arms the way the endpoint model does, and does not correct for animals removed early for reasons unrelated to growth. Read it as a description beside the model-based comparisons, not instead of them.

## Survival

Function family: `survival_statistics()`, `aft_survival()`, `bayesian_survival()`.

### `aft_survival()` — accelerated failure time (v0.54.0)

A parametric model of the time to the endpoint, `survival::survreg()`, reported as **time ratios**: an arm's time to the endpoint relative to the reference's (1.8 = 80 % longer). It does not assume proportional hazards, so it is the alternative when `cox.zph()` rejects them; it assumes a distribution of times instead.
- **The distribution:** Weibull, log-normal or log-logistic. `distribution = "auto"` fits all three and uses the lowest AIC; `distribution_comparison` reports each.
- **The time ratio** is `exp(coefficient)`, with an interval and p-value on the log scale from a t reference with events − arms degrees of freedom and the standard error inflated by √(events / (events − arms)), corrected over the arms (`p_adjust_method`, Holm by default). The Wald z test rejected a true null 10-15 % of the time at 5-8 animals per arm; this gives about 5 % (R25.18).
- **An arm with no events** has no finite time ratio and is reported with a note; it is left out of the fit.
- **The fit** can be checked against Kaplan-Meier: `fitted_curves` holds each arm's model curve (the dashboard draws both).
- **Animals are treated as independent;** with whole cages randomised the function warns that its p-values overstate the evidence.

### `survival_statistics()` — frequentist

Returns:

| Field | Description |
|---|---|
| `results` | One row per arm: `Group`, `HR`, `CI_Lower`, `CI_Upper`, `P_Value` (adjusted), `P_Value_Unadjusted`, `P_Adjust_Method`, `Comparison_Family`, `Median_Survival`, `Events`, `Total`, `Event_Rate`, `Note` |
| `method_used` | `"cox"`, `"coxphf"` (Firth's penalized Cox) or `"logrank"` |
| `firth_reason` | Why Firth's correction was used (an arm with no events, or a monotone likelihood), when it was |
| `model` | The fitted model: a `coxph`, a `coxphf`, or the `survdiff` of the log-rank fallback |
| `ph_test` | `cox.zph()` proportional-hazards check, on the standard Cox path only. A small global p-value means PH is violated |
| `c_index` | Harrell's C-index, on the standard Cox path only. 0.5 = random; 1.0 = perfect |
| `reference_group`, `survival_data` | The reference arm, and the data analysed (Time, Event, Treatment) |
| `cage_structure`, `randomisation_unit`, `cage_permutation`, `cage_caveat` | How cages relate to arms, the declared unit of randomization, the cage-level permutation record (under `"cage"`), and the caveat when each cage holds one arm |

Note: when PH is violated, the Cox HR is no longer a constant ratio of hazards; it is an average over the follow-up. `aft_survival()` with a log-normal or log-logistic distribution does not assume PH. A Weibull model, including the default of `bayesian_survival()`, is itself a proportional-hazards model.

**Unit of randomisation (`randomisation_unit`, v0.25.0).** Say what treatment was assigned to:

- `"mouse"` (default): Cox, or Firth when an arm has no events, with ordinary model-based standard errors; cage is not modelled. When each cage holds one arm, the result carries a `cage_caveat`. The p-values treat cage-mates as independent; in simulation with a moderate cage effect that gave 16–19 % false positives at α = 0.05, and 2–4 % with none.
- `"cage"`: each arm is compared with the reference by a cage-level permutation log-rank that moves whole cages between the two arms, exactly when there are at most 5,000 assignments. `cage_permutation` records the assignments and the smallest attainable p-value: 1/3 with 2 cages per arm, 0.1 with 3 and 0.029 with 4. Hazard ratios are point estimates only, without an interval. Cages holding more than one treatment are refused, because treatment cannot then have been assigned to whole cages.

Before v0.25.0 the function added `cluster(cage)` whenever cages were replicated. A sandwich variance from 4–10 clusters gave 28 % false positives under the null (`CODE_REVIEW.md` R20.6).

### `bayesian_survival()` — Bayesian AFT

Two parametric families (exponential and gamma were removed in v0.23.0; exponential is Weibull with shape fixed at 1):

| Family | Use when |
|---|---|
| `"weibull"` (default) | Flexible — handles increasing, decreasing, and constant hazards. Reportable as both AFT (time ratio) and PH (hazard ratio). |
| `"lognormal"` | Hazard rises then falls. Biologically plausible for treated tumors where late-time animals tend to survive longer once they've cleared an initial dose |

Returns `treatment_effects` (Group, Time_Ratio, Lower_CrI, Upper_CrI, HR, Median_Survival, Events, Total, Event_Rate, Note) plus the Bayesian diagnostics (`mcmc_diagnostics`, `nuts_diagnostics`, `loo_diagnostics`). An arm with no events has its time ratio, HR and median left blank, with a note, since they would come from the prior alone; with no events in any arm the function stops.

It takes one row per animal, like `survival_statistics()`; a longitudinal frame is an error (v0.28.0; it used to be fitted with every measurement as a censored animal, `CODE_REVIEW.md` R20.39). The Weibull shape and log-normal sigma have weakly informative priors that do not follow `prior_strength` (R20.38; see [`BAYESIAN.md`](BAYESIAN.md)).

`include_cage_effect = TRUE` adds a cage-level frailty `(1 | cage)`. Worth using when you have ≥ 5 cages per group and reason to believe between-cage variation is non-trivial.

### Assumptions

- **Cox PH:** the hazard ratio is constant in time. Violated → `aft_survival()` with a log-normal or log-logistic distribution (a Weibull model also assumes PH)
- **Weibull AFT:** time on the log scale is linear in the covariates; the shape parameter is constant
- **All survival models:** non-informative censoring (animals censored for reasons unrelated to their hazard)

---

## Body Weight / Toxicity

Function family: `analyze_body_weight()`, `weight_loss_threshold()`, `therapeutic_window_metric()`.

Body-weight AUC, weight-corrected TGI, the efficacy–toxicity bivariate metric, total benefit area, and the Bayesian body-weight and therapeutic-window models were removed in v0.23.0: each had an estimand flaw that biased it toward calling a toxic arm safe or efficacious (`CODE_REVIEW.md` R20.9–R20.13, R20-K).

### `analyze_body_weight()` — frequentist LME4

Linear mixed-effects model `Weight ~ Treatment * Day` with a random intercept and slope per animal, `(1 + Day | Animal)`, and with `cage_column` a cage random intercept. When that fit fails or is singular, the cage term is dropped first; the animal slope is dropped only if that also fails, with a warning that the rate comparison's p-values may then be too small (R25.20). `model_info$random_effects` gives the structure used. Computes:

- Each arm's rate of weight change (`emmeans_table`, g/day) and the differences in rate against the reference (`pairwise_comparisons`): does weight diverge over time?
- Each arm's weight at the mean study day (`level_means`) and the differences (`level_comparisons`)
- Optionally `adjust_tumor_weight = TRUE`: subtracts estimated tumor weight (volume × `tumor_density`) before modelling. **`volume_units` (`"mm3"` or `"cm3"`) must then be declared** (v0.25.0, also for `weight_loss_threshold()` and `therapeutic_window_metric()`). The data are checked against the declared unit using the 90th percentile of volume, and a tumour mass above half the body weight stops the run. Units used to be inferred from the median volume, which read small-tumour mm³ studies as cm³ (`CODE_REVIEW.md` R20.83).
- **Weighings between calliper days** (v0.27.0, all three functions): animals are usually weighed more often than they are callipered. For the mass correction, each animal's volume is interpolated linearly between its calliper days, and held at the nearest measured value before the first and after the last. No weight row is dropped for lack of a same-day volume. Before, such rows were dropped, and weight-loss nadirs between calliper days were missed: in one scenario the mean worst loss read 12.4 % against a true 22.6 % (`CODE_REVIEW.md` R20.22).

Returns `model`, `fixed_effects`, `random_effects`, `estimand`, `emmeans_table`, `pairwise_comparisons`, `level_means`, `level_comparisons`, `model_info`, `weight_data`, `summary_text` and diagnostic plots.

### `weight_loss_threshold()` — time to a weight-loss threshold

Time to ≥ X % weight loss from each animal's own baseline, with Kaplan-Meier curves, a log-rank test and a Cox model per arm. When an arm has no events, standard Cox does not converge, and Firth's penalised Cox (`coxphf`) is used (`cox_method = "coxphf"`). Before v0.27.0 that fallback never ran, and a non-converged fit was reported as "cox" (HR 6 × 10⁹ against a log-rank p of 10⁻⁵; `CODE_REVIEW.md` R20.21).

**Why an animal's record ended** decides how it is counted. It can be read from an optional removal-reason column (`removal_reason_column`):

| Reason | Treated as |
|---|---|
| In `weight_loss_reasons` (e.g. "Body condition") | A weight-loss event at the animal's last day |
| In `planned_end_reasons` (end of study, scheduled sacrifice, data cut) | Censoring |
| Any other non-empty reason (tumour burden, death) | A competing removal |
| No reason column | Censoring at the last day |

With competing removals, `cuminc` gives the Aalen-Johansen cumulative incidence of weight loss, which `1 − KM` overstates. Without a reason column nothing marks a removal, so an early end is censoring, and `assumption` says so. Before v0.27.0 every record ending before the last study day was a competing removal, so staggered enrolment or a data cut halved the Aalen-Johansen incidence (`CODE_REVIEW.md` R20.23).

### Therapeutic window (two axes)

`therapeutic_window_metric()` reports two quantities per arm, each with a 95 % interval:

- **Efficacy:** the endpoint TGI described under "Endpoint TGI and evaluable days", at the last day on which every arm is evaluable. Its interval comes from draws of the endpoint model, or from a bootstrap of animals under the per-animal estimands.
- **Tolerability:** the worst weight loss, in percent of each animal's own first weighing, averaged over the arm's animals (`Worst_Loss`), with a t interval (a percentile bootstrap covered 80-88 % for these skewed losses, R25.22). It is taken over each animal's whole record, not only up to the efficacy day. `N_Over_Threshold` counts the animals that reached the threshold on their own.

The tolerability flag compares the weight-loss interval with a declared threshold (`tolerability_threshold`, in percent, default 20):

| Flag | Rule |
|---|---|
| Tolerated | the upper bound is below the threshold, and no animal reached it |
| Not tolerated | the lower bound is at or above it |
| Unclear | the interval contains it, or some animals reached the threshold although the mean is below it |

The flag is `NA` without an interval.

Before v0.27.0 the function reported a ratio, TWM = TGI / weight loss, and ranked arms by it. It was replaced (`CODE_REVIEW.md` R20-K) because it needed an arbitrary floor for arms that lose no weight, set below the scales' own noise (R20.70), and because its two parts came from different estimators, so it had no matching interval (R20.2).

### Assumptions

- **BW LME4:** linearity in time on the natural weight scale; animals differ in starting weight and rate (random intercept and slope)
- **Adjusted weight:** the tumor density assumption (default 1.0 g/cm³) — most tumors are within 10% of this; large discrepancies matter
- **TGI:** the comparison is on the chosen endpoint day; trajectories with different shapes can have the same TGI at one day and differ on another
- **Therapeutic window:** the two axes come from separate analyses and are read side by side; no joint interval is implied
- **Weight-loss threshold:** without a removal-reason column, censoring at an early end is assumed non-informative

---

## Drug Synergy

Function family: `analyze_drug_synergy()`, `analyze_drug_synergy_over_time()`. (The Bayesian synergy models were removed in v0.23.0.)

### Bliss Independence

Tests whether the combo effect exceeds what's expected from independent action of each monotherapy:

```
expected_combo = effect_A + effect_B - effect_A × effect_B   (on fractional scale)
synergy        = observed_combo - expected_combo
synergy > 0    = supra-additive (Bliss synergy)
synergy < 0    = sub-additive (Bliss antagonism)
synergy ≈ 0    = independent
```

The fractional effects are the endpoint TGIs described under "Endpoint TGI and evaluable days", at the last day on which all four arms are evaluable. `synergy_ci` gives 95 % intervals for the reported estimates: from draws of the endpoint model under the default estimand, or from a bootstrap of animals under the per-animal estimands. The combination-versus-agent tests use the same estimand.

**The verdict** (`overall_assessment`, v0.27.0) comes from the 95 % interval for the Bliss excess:

| Verdict | Rule |
|---|---|
| Synergy | the interval lies above 0 |
| Antagonism | the interval lies below 0 |
| Additive (no departure from Bliss detected) | the interval contains 0 |

Without an interval (`n_boot = 0`) the point estimate is compared with symmetric bands, ± `additivity_margin` (default 0.1), and the verdict says it has no interval. When a single agent did not inhibit growth, Bliss does not apply and no verdict is given. The bands used to be asymmetric: any positive excess was "Synergy" but negative ones down to −0.1 were "Additivity", so a Bliss-additive combination was called synergistic in about half of simulated studies (`CODE_REVIEW.md` R20.19).

### Why there is no Combination Index

A Loewe-style CI was removed in v0.21.0. The formula above is the real Loewe
definition — dose-equivalence — and it needs a dose-response curve per agent so
the IC50s are known. Single-dose designs do not provide that, so what the package
actually computed was a stand-in:

```
CI = min(FE_A + FE_B, 1) / FE_combo
```

That is *response additivity*, a different null, and it fails the
sham-combination test: combine a drug with itself and it predicts twice the
fractional effect, so an agent at 50 % inhibition should reach 100 %. It will
not, so the method calls a drug antagonistic with itself.

Measured across the (FE_A, FE_B) grid with the combination set to **exactly
Bliss-additive**, 42 % of cells were labelled antagonistic and none synergistic —
a one-directional bias covering most of the range where active single agents sit.

If a Loewe analysis is required, collect per-agent dose-response curves and use
`drc::isobole()` or a full Loewe surface. It is a study-design change, not a code
change.

### `_over_time` variants

Same metric on every evaluable day, from one fit of the endpoint model, returning a `synergy_summary` table with one row per evaluable day and interval columns. Days on which an arm has thinned out are not analysed; `evaluability$excluded` lists them with the arms that failed the rule.

### Assumptions

- **Bliss:** the two drugs act independently (no shared targets / pathways). When the drugs hit the same pathway, "Bliss synergy" can look high but is mechanistically expected
- **Single-dose designs:** Bliss is the only synergy null this package computes, because it is the only one the data support. See "Why there is no Combination Index" above.

---

## Dose-Response

Function family: `dose_response_statistics()`. (The Bayesian dose-response model was removed in v0.23.0.)

### Frequentist (`drc` backend)

Fits a 4-parameter logistic (Hill / Emax) via `drc::drm`:

```
volume(dose) = lower + (upper - lower) / (1 + (dose / EC50)^slope)
```

Returns: `linear_model`, `anova_model`, `trend_test`, `tgi_table`, `endpoint_day`, `evaluability`, and `statistics` with `ec50`, `ec50_ci`, `ec50_determined`, `ec50_in_range`, `ec50_note`, `hill_slope`, `lower_limit`, `upper_limit`, `model_selection`, `selected_model`, `growth_dose_p_value`, plus the analysis data.

**One agent's dose series** (v0.27.0). The analysis takes one agent at several doses plus its control. The control is `reference_group`, which must exist and have dose 0 (a missing dose is read as 0), or by default the rows with dose 0. The agent's arms are `treatments`. Without it, the data may hold only one other arm name, as when one treatment name is used at every dose. A dose held by more than one arm is always an error. Before, every arm went onto one dose axis: on the Master demo, Drug_B and the Drug_A + Drug_B combination were fitted as doses of Drug_A (`CODE_REVIEW.md` R20.16).

The analysis uses one day: by default the last day on which every dose group is evaluable (`endpoint_day`), with the animals measured that day. A requested day that is not evaluable, for example because the control has thinned out, is an error. Before v0.26.0 the default was each animal's own last observation, which gave removed controls capped, earlier volumes (EC50 7.5 against a true 2.2; R20.17). `tgi_table` reports TGI per dose group at `endpoint_day` from the endpoint model, with intervals, against the dose-0 control.

**The EC50** (v0.27.0) is `ED(model, 50)`, the dose giving half the fitted response range. Its 95 % interval (`ec50_ci`) is computed on log dose, so it stays positive.

**The interval's upper end** (v0.74.0) is the larger of that delta-method bound and the 4PL's profile-likelihood bound. The profile bound is the EC50 at which the residual sum of squares, refitted with the EC50 held there, has risen by the 95 % F(1, residual df) amount. `ec50_interval_method` says which bound was used.
- **Why:** when the curve has not flattened by the top dose, a steep curve with a high plateau and a small EC50 fits about as well as a shallow one with a larger EC50. The delta method sees only the first.
- **Before:** in the 2026-12-04 re-check, intervals marked determined near the top dose held the true EC50 in only 69 to 72 % of simulated studies (86 % with 8 doses, 22 % beyond the top dose).
- **After:** 98 to 100 %. Elsewhere in the dose range coverage stayed at 92 to 100 %, and the share of EC50s determined barely changed.
- **The 5-parameter curve** has no profile here. Its EC50 counts as determined only if the 4PL's, with the profile bound, is too. The lower asymptote is constrained to be at least 0. The 5-parameter (asymmetric) curve is considered only with at least 6 dose levels, and only if its lower asymptote is not negative. `ec50_determined` is FALSE when the data do not determine the EC50 (no finite interval, or one spanning more than a 1,000-fold range or reaching more than 10-fold beyond the tested doses); `ec50_in_range` is FALSE when the EC50 or its interval lies outside the tested doses. `ec50_note` says which, and also flags a curve with as many parameters as dose levels, whose shape the data cannot check (R25.29). The EC50 used to be the curve's `e` parameter, which is not the ED50 under the 5-parameter curve, and its interval was symmetric on the dose scale: [−394.7, 592.5] on the dashboard demo (`CODE_REVIEW.md` R20.18).

**Which curve** (v0.58.0, `CODE_REVIEW.md` R23.26). `statistics$model_selection` compares a fixed set of curves, all fitted to the same data: linear in dose; Emax (the hyperbolic curve, a log-logistic with slope 1: baseline, maximum effect, ED50); 3PL (a log-logistic falling to 0); 4PL (with its own lower limit ≥ 0), only with at least 5 dose levels, since with fewer it has nearly as many parameters as doses; and the 5PL when it was fitted. AIC is comparable across them, because each `logLik()` is the full Gaussian log-likelihood of the same observations and each counts the residual variance as a parameter (checked numerically; an earlier note that `lm` and `drc` AICs were on different scales was wrong). `selected_model` is the simplest curve within 2 AIC of the lowest, and `selected_curve` its fitted values over the dose range; the dashboard draws it as the default trend line. The EC50 and Hill slope above remain the 4PL's (or 5PL's).

**Trend test.** The Jonckheere–Terpstra test is two-sided, and `direction` reports whether the dose-group means rise or fall. Choosing the one-sided alternative from the data had doubled its false-positive rate, to 0.096 (`CODE_REVIEW.md` R20.20).

**Growth rates.** Each animal's growth rate is the slope of log volume on day, from days with a positive measured volume; an animal needs three such days. Missing and zero volumes used to be set to half the animal's smallest volume, which turned the missing rows after a death into apparent shrinkage, and an animal with no positive volume stopped the whole analysis (`CODE_REVIEW.md` R20.14). `growth_rate_animals_left_out` counts the animals without enough days.

### Assumptions

- Smooth, monotonic dose-response (no biphasic / hormetic effects)
- Independence of measurements across animals
- The Hill equation is the right functional form (it usually is for cytotoxic response; check the diagnostic fit plot, and the model selection, which also tries a linear and an Emax curve)

---

## Power Analysis

Function family: `apriori_power_analysis()`, `apriori_survival_power()`, `apriori_power_simulation()`. (`bayesian_power_analysis()` was removed in v0.23.0.)

### Analytic (`apriori_power_analysis()`)

Two-sample t-test power via `stats::power.t.test`, for one treated-vs-control comparison. With k ≥ 3 groups the study is analysed as k − 1 such comparisons, so k enters only through the per-comparison alpha: Dunnett's by default (below), or `alpha / n_comparisons` under Bonferroni (`p_adjust_method = "bonferroni"`, `n_comparisons = k − 1`; the default before v0.72.0). `dropout_rate` converts the analysable N into the number to enrol (`Enroll_N`). Fast (< 1 second). Use when:
- You have an effect-size estimate (Cohen's d, treated arm vs control) from a prior study
- You're sketching the study design — first-pass numbers

Before v0.24.0 the k ≥ 3 path powered a one-way ANOVA with f = d/√2 (CODE_REVIEW.md R20.7). The conversion for its own configuration is d/√(2k), and sample sizes came out 2.6–4× too small.

**Dunnett** (`p_adjust_method = "dunnett"`, v0.44.0; the default since v0.72.0, matching Tumor Growth's).
- **How.** Each comparison is powered at Dunnett's per-comparison alpha. That is the two-sided critical value for k − 1 comparisons with a shared control (equal arms, correlation 0.5) on the pooled error df k(n − 1), so the alpha depends on n and is solved for with it.
- **The critical values.** Computed with `mvtnorm` at the classic tables' df and interpolated in 1/df; they agree with the published tables to 0.005.
- **The result.** The N lies between the unadjusted and the Bonferroni ones.

### Survival endpoint (`apriori_survival_power()`, v0.44.0)

Animals per arm, or power, for comparing each treated arm's time to an event (usually the volume limit) with the control by the log-rank test, by Schoenfeld's approximation.
- **Events.** One comparison with equal arms needs D = 4 (z₁₋α/₂ + z₁₋β)² / (log HR)² events: 66 to detect HR = 0.5 at 80 % power and α = 0.05.
- **Animals.** The animals per arm are D / (p_C + p_T), where p_C is the share of controls with the event by the end (an input) and p_T = 1 − (1 − p_C)^HR under proportional hazards.
- **Multiplicity.** Bonferroni, Dunnett (normal statistics) or none, over the k − 1 comparisons.
- **Small studies.** The approximation is asymptotic, and with few events the log-rank test's real power is usually somewhat lower, so treat the N as a minimum.

### LMM simulation (`apriori_power_simulation()`)

Simulates data under an LME4 model with specified variance structure, fits, and counts the proportion of simulated runs where the treatment effect is significant. The analysis powered is the default tumour-growth model, with random slopes (since v0.26.0; `CODE_REVIEW.md` R20.34). Slower (1-10 min depending on `n_simulations`). Use when:
- Downstream analysis is the LMM path (you almost always want this for repeated-measures designs)
- You have an estimate of within-mouse variance from prior data
- You need to size for the right test (not the t-test approximation)

### Assumptions

- Effect size is on the same scale you'll analyze on (log volume for `transform = "log"`; raw volume for `"none"`)
- The simulated variance structure matches reality (the biggest assumption — sensitivity-analyze across plausible variance values)

---

## Data preparation and utilities

The preparation functions take a study file to the data the analyses use. The dashboard runs them in this order, and the R script in its Download Results replays them from the uploaded file (`CODE_REVIEW.md` R20-AB, R20-AC):

| Function | Notes |
|---|---|
| `read_study_csv()` | Reads a CSV with comma, semicolon or tab separators, a decimal comma, and UTF-8, Latin-1 or UTF-16 text. A row with the wrong number of fields stops with its line number |
| `apply_exclusions()` | Removes animals (keyed by arm, ID and cage), treatments, single dose arms and cages |
| `label_cages()` | Cage labels made unique when cages are numbered within each arm (see "Cage labels" above) |
| `study_days()` | Dates to study days from a reference date. The whole column decides the day/month order (a value such as 13/03/2025 settles day-first); a column that cannot say stops unless `date_order` is given |
| `calculate_volume()` | Tumor volume from length × width. Default is the standard ellipsoid `V = (L × W²) × π / 6`. Other formulas: modified ellipsoid, three-axis ellipsoid, cylinder, sphere, box. Dimensions are auto-corrected so the longer measurement is always L (handles "I measured them in the wrong order" data) |
| `label_arms()` | Each row's arm: the treatment, or "Treatment Dose" when a dose column is given |
| `survival_events()` | One row per animal with its time and event, from an event column or a volume limit, with deaths from removal reasons |
| `check_study_data()` | A check of the prepared data (v0.45.0); see below |

**The data check** (`check_study_data()`, v0.45.0). The dashboard runs it on the whole uploaded file once the columns are mapped, and shows it on the Data tab with each flag's line in the file. Nothing is changed or removed. It reports in three tiers:
- **Problems,** probably errors: rows with no ID, arm or day; an animal measured twice on one day (the same volume counts twice; different volumes conflict); negative volumes; non-positive weights.
- **To check:** a row without a volume; a volume change of more than 4-fold between consecutive measurements, both above the study's 10th percentile; caliper width above length, given as measured; a day with no row, when three quarters of the arm was measured and the animal was measured before and after; a body-weight drop of more than 15 % between weighings; rows after an animal's event; animals measured once.
- **Notes,** design rather than errors: staggered starts, arms of fewer than 3, IDs reused across arms, cage labels reused across arms.

| Utility | Notes |
|---|---|
| `calculate_dates()` | Dates to study days when every date has one known format (given, or detected from the first date). Prefer `study_days()` when the day/month order is not known |
| `calculate_auc()` | Trapezoidal AUC over a time-volume vector |
| `tumor_doubling_time()` | Doubling time from exponential growth rate (returns `log(2) / rate`) |
| `tg_priors()`, `tg_mcmc()` | Config helpers (v0.4.7+) — bundle prior and MCMC arguments. See [`BAYESIAN.md`](BAYESIAN.md) |

---

## Choosing between frequentist and Bayesian

A short decision guide:

| Situation | Pick |
|---|---|
| N ≥ 6 per group, normal-ish residuals, simple comparison | Frequentist |
| N < 5 per group | Either; every method depends on its assumptions at small N. A Bayesian fit states them as priors: show it under at least two |
| You want "P(effect > 0)" or direct probability statements | Bayesian |
| You want to formally incorporate prior data | Bayesian |
| You need to publish in a venue that doesn't yet accept Bayesian methods | Frequentist (or both — Bayesian as a supplementary analysis) |
| You're short on compute (CI runs, exploratory analysis) | Frequentist |
| The frequentist model failed to converge | A simpler random-effects structure first; a Bayesian fit with informative priors on the variance components can also help, with its own sampler diagnostics to check |

When in doubt, run both. The frequentist result is what a colleague reviewing the study will compute; the Bayesian result is what the data say under the stated priors, so report the priors with it.

---

## See also

- [`BAYESIAN.md`](BAYESIAN.md) — diagnostics, priors, MCMC interpretation
- Roxygen `?<function_name>` — argument-level reference
- Vignettes in `vignettes/` — worked end-to-end examples
- [`dashboard/ARCHITECTURE.md`](dashboard/ARCHITECTURE.md) — how the UI exposes these methods
- Identifiers such as `CODE_REVIEW.md` R20.6 refer to the maintainers' review log, where each design decision is recorded
