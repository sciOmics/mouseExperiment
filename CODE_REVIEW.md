# mouseExperiment Code Review

**Reviewer:** Claude Code  
**Date:** 2026-05-14  
**Version reviewed:** 0.3.3  
**Scope:** All R source files under `R/`

---

## Summary

The package covers a wide, useful analysis surface and the recent refactors (composite-key fixes, Loewe replacement) improved correctness. However, there are several statistical validity problems, a handful of runtime bugs, and recurring code-quality issues that should be addressed before wide use in publications or regulatory contexts.

Issues are categorised **Critical** (wrong answers or crashes), **Major** (misleading output or silent wrong behaviour), and **Minor** (code quality, inconsistency, efficiency).

Issues marked **FIXED** have been resolved in the codebase.

---

## 1. Critical Issues

### 1.1 Silently ignored `handle_cage_effects` and `random_effects_specification` parameters — FIXED
**File:** `R/tumor_growth_statistics.R` — `tgs_fit_lme4_models()`

Both parameters are validated with `match.arg()` and documented, but are **never acted upon**. The model formula is always `Volume ~ Day * Treatment + (1|ID)` or `Volume ~ Day * Treatment + (Day|ID)`, selected by BIC — the user's `handle_cage_effects` and `random_effects_specification` arguments have zero effect on the model. Callers specifying `handle_cage_effects = "always_include"` or `random_effects_specification = "none"` will silently receive a model that ignores their choice.

The same applies to `polynomial_degree` — the parameter is accepted but never inserted into the formula.

**Resolution:** `tgs_fit_lme4_models()` now accepts `random_effects_specification`, `handle_cage_effects`, `polynomial_degree`, and `cage_collinear` as explicit parameters and builds the model formula from them. `random_effects_specification = "none"` uses `lm()` instead of `lmer()`. `polynomial_degree > 1` inserts `I(Day^n)` terms. `handle_cage_effects` adds cage to fixed or random effects according to the chosen option. The BIC auto-selection between two fixed model structures has been removed. The diagnostics section guards `lme4::ranef()` / `VarCorr()` calls with `inherits(model, "lmerMod")` to handle the `"none"` path.

---

### 1.2 Runtime error: `verbose` not in scope in helper functions — FIXED
**Files:** `R/dose_response_statistics.R` — `try_nonlinear_models()` and `analyze_polynomial_trends()`

Both functions reference `verbose` (lines ~341 and ~452) but it is not in their parameter lists. When the main function is called with `verbose = TRUE` (the default), execution will reach these helpers and fail with `Error: object 'verbose' not found`.

```r
# try_nonlinear_models — no verbose parameter, but uses it:
if (verbose) {
  message("Selected dose-response model type: ", model_type)
```

**Resolution:** Added `verbose = TRUE` to both function signatures and passed it through from `perform_statistical_analyses()`.

---

### 1.3 Runtime error: `verbose` not in scope in `fit_survival_model()` — FIXED
**File:** `R/survival_statistics.R` — `fit_survival_model()` logrank branch (~line 454)

```r
if (verbose) message(paste(utils::capture.output(print(surv_diff)), collapse = "\n"))
```

`verbose` is a parameter of the exported `survival_statistics()`, not of the internal `fit_survival_model()`. This crashes when `has_issues = TRUE` and `firth_correction = FALSE`.

**Resolution:** Added `verbose = TRUE` to `fit_survival_model()` signature and passed it from `survival_statistics()`.

---

### 1.4 `method_used` extracted from wrong object type in survival model — FIXED
**File:** `R/survival_statistics.R` — `fit_survival_model()` coxphf branch (~lines 437–445)

After the Firth model block, the code does:
```r
method_used <- results$method_used
```
but `results` at that point is the data.frame returned by the inner `tryCatch`, not a list with a `method_used` field. `results$method_used` will be `NULL`, and the function returns `method_used = NULL` instead of `"coxphf"`.

**Resolution:** Reordered the three assignments so `method_used <- results$method_used` is extracted from the tryCatch list _before_ `results` is overwritten with `results$results`.

---

### 1.5 `tumor_auc_analysis()` composite ID uses `_` as separator — fragile parsing — FIXED
**File:** `R/tumor_auc_analysis.R` (~lines 110, 229)

```r
composite_ids <- paste(df[[id_column]], df[[treatment_column]], df[[cage_column]], sep = "_")
...
id_parts <- strsplit(unique_id, "_")[[1]]
original_id <- id_parts[1]
treatment   <- id_parts[2]   # wrong if treatment name contains "_"
cage        <- id_parts[3]
```

If any ID, treatment name, or cage name contains `_` (e.g. `"Drug_A"`, `"Group_1"`), the split produces more than three elements and `id_parts[2]` / `id_parts[3]` extract the wrong fields silently. Every other composite-ID constructor in the package uses `"|||"` or `"⁠"`, which are safe delimiters.

**Resolution:** Replaced with `make_mouse_key()` / `split_mouse_key()` helpers (see Issue 3.1). All composite-ID construction and parsing across the package now uses the `"|||"` delimiter via these shared utilities.

---

### 1.6 `efficacy_toxicity_bivariate()` — control AUC computed over all mice pooled — FIXED
**File:** `R/efficacy_toxicity_bivariate.R` (~lines 104–108)

```r
ctrl_auc <- trap_auc(ctrl_data$Day, ctrl_data$Volume)
```

`ctrl_data` contains all control observations from all mice. `trap_auc` sorts by time and applies the trapezoidal rule, so every (Day, Volume) pair across all control mice is treated as a single time series. For any day with multiple mice, this interleaves observations and produces a nonsensical integral. The per-mouse AUC for each control subject should be computed first and averaged.

**Resolution:** Compute per-mouse control AUCs using composite keys, then take their mean (`ctrl_mean_auc`). The per-mouse efficacy loop now references `ctrl_mean_auc` instead of calling `trap_auc` on pooled control data.

---

### 1.7 `total_benefit_area()` — baseline computed from first row of group aggregate — FIXED
**File:** `R/total_benefit_area.R` (~line 87)

```r
baseline_grp <- stats::aggregate(Net_Weight ~ Treatment, data = wd, FUN = function(x) x[1])
```

`aggregate()` does not guarantee that `x[1]` is the earliest observation; the row order within groups depends on the data's initial order. The result is that the toxicity AUC is computed relative to an arbitrary weight observation rather than the true baseline. The same pattern appears in `therapeutic_window_metric.R:74` and `weight_corrected_tgi.R:63`.

**Resolution:** All three files now filter to `wd[wd$Day == min(wd$Day), ]` before aggregating, ensuring the baseline is always the first study day regardless of row order.

---

### 1.8 `weight_corrected_tgi()` — composite key not used for ID uniqueness — FIXED
**File:** `R/weight_corrected_tgi.R` (~lines 63, 85)

The function aggregates by `ID` alone:
```r
baseline <- stats::aggregate(Net_Weight ~ ID, data = wd, FUN = function(x) x[1])
```
and then filters out excluded mice by `ID`:
```r
safe_data <- wd[!wd$ID %in% excluded_ids, ]
```

If mouse IDs are shared across treatment groups (the exact problem fixed in `body_weight_auc.R` v0.3.1), all mice sharing an ID in any group will be excluded or have wrong baselines.

**Resolution:** Baseline aggregation now uses `ID + Treatment`. Exclusion uses `make_mouse_key(Treatment, ID)` composite keys so an over-threshold mouse in one group does not incorrectly exclude a same-ID mouse in another group.

---

## 2. Major Statistical Issues

### 2.1 Post-hoc power analysis is statistically invalid as used — FIXED
**File:** `R/post_power_analysis.R` *(deleted)*

Post-hoc ("observed") power analysis is widely criticised and considered uninformative. Computing power from the observed effect size of the same study creates a 1-to-1 mapping: a non-significant result will always produce low post-hoc power; a significant result will produce high post-hoc power. The function provides no information beyond the p-value itself (Hoenig & Heisey, 2001; Gelman & Carlin, 2014).

**Resolution:** `post_power_analysis()` and the entire post-hoc mode were eliminated. `R/post_power_analysis.R` was deleted, its `NAMESPACE` export removed, and the dashboard `power_modules.R` rewritten to expose only the two a priori modes (`apriori_analytic` and `apriori_lmm`). All sample-size and power questions must now be answered prospectively with a user-supplied, design-based effect size.

---

### 2.2 Power simulation on linear scale, analysis on log scale — FIXED
**File:** `R/apriori_power_simulation.R` (~lines 105–118)

The simulation generates data as:
```r
vol <- (baseline_volume + b0[j]) + (growth_rates[g] + b1[j]) * timepoints + noise
```
This is a **linear** data-generating model. However, `tumor_growth_statistics()` applies a **log transformation** before fitting. Simulating on the linear scale and fitting on the log scale produces anti-conservative power estimates — the residual variance after log-transformation is much smaller than on the raw scale, so the simulation understates noise, inflating apparent power.

**Resolution:** Data are now generated on the log scale:
```r
log_vol <- log(baseline_volume) + b0[j] + (growth_rates[g] + b1[j]) * timepoints + noise
vol <- exp(log_vol)
```
The LMM is fitted as `log(Volume) ~ Treatment * Day + (Day | ID)` (full and reduced models), matching `tumor_growth_statistics()`. Function-argument defaults updated to log-scale values (`control_growth_rate = 0.15`, `treatment_effect = 0.10`, `random_intercept_sd = 0.20`, `random_slope_sd = 0.05`, `residual_sd = 0.10`). Dashboard LMM defaults and labels updated to match.

---

### 2.3 Cohen's d to f conversion for ANOVA power is scenario-specific — FIXED
**File:** `R/apriori_power_analysis.R` (~line 90)

```r
f_val <- effect_size / sqrt(2)
```

This comment says "equal group means, two extreme groups." This conversion of Cohen's d to Cohen's f is valid only for the specific scenario where two groups have different means and all others are zero. For a typical oncology study where all treatment groups have reduced growth relative to control, the true Cohen's f would be different (generally smaller). Users specifying a Cohen's d for a pairwise comparison and assuming it drives the ANOVA correctly will over-estimate power.

**Resolution:** The assumption is now fully documented in the `@param effect_size` roxygen block, in an inline comment at the conversion site, and in a `method_note` field returned when `n_groups >= 3`. Users who have a better estimate of between-group variability are directed to supply Cohen's f directly.

---

### 2.4 Bliss Independence applied to TGI — known limitation not documented — FIXED
**Files:** `R/analyze_drug_synergy.R`, `R/analyze_drug_synergy_over_time.R`

Bliss Independence was formulated for probability of cell death, not for proportional inhibition (TGI). Applying it to TGI is a common pragmatic choice but carries specific implications: when individual drug effects are large (TGI > 50% each), the Bliss expected combined effect can approach 100%, making it nearly impossible to demonstrate synergy by the Bliss criterion regardless of actual biological interaction. There is no documentation of this limitation.

Similarly, the Loewe Additivity single-dose approximation (`min(FE_A + FE_B, 1) / FE_combo`) is explicitly noted as requiring the "linear dose-response assumption," but the associated limitations (unknown dose-response curvature, absence of IC50 estimates) are not communicated to the user.

**Resolution:** Added `@section Assumptions and Limitations:` to both functions' roxygen documentation. The Bliss ceiling effect (individual TGI > 50%) and the Loewe single-dose approximation limitation are now clearly described.

---

### 2.5 `tumor_auc_analysis()` LOCF method is not an AUC — FIXED
**File:** `R/tumor_auc_analysis.R` (~lines 202–217)

```r
} else if (method == "last_observation") {
  ...
  return(list(auc = last_volume + extrapolated_value, extrapolated = is_extrapolated))
}
```

The "last observation" return value is `last_volume` (a single volume measurement in mm³), not an area. Adding `extrapolated_value` (an area in mm³·day) to `last_volume` (mm³) is dimensionally incoherent. The result will be numerically close to the last volume for short extrapolation windows but structurally wrong. LOCF should carry the last observation forward to fill the time-series and then apply the trapezoidal rule over the full period.

**Resolution:** The LOCF branch now computes the trapezoidal AUC for the observed period first via `calculate_auc(times, volumes)`, then adds the LOCF extension `(max_experiment_time − subject_max_time) × last_volume` as an mm³·day area. The dimensionally incoherent `last_volume + extrapolated_value` is gone.

---

### 2.6 `dose_response_statistics()` — AIC comparison between `lm` and `drc` models is invalid — FIXED
**File:** `R/dose_response_statistics.R` (~lines 359–362)

```r
statistics$linear_aic  <- AIC(linear_model)
statistics$nonlinear_aic <- AIC(dr_model)
```

AIC values from `stats::lm` and `drc::drm` are not directly comparable because `drc` uses a different parameterisation of the likelihood (it does not include the `log(2π)` constant term in the same way and estimates separate variance parameters). Comparing these values as if they were on the same scale will mislead model selection.

**Resolution:** Added a prominent `WARNING` comment at the AIC storage site explaining the incompatibility. A `statistics$aic_comparison_note` field is added to the return value with the same warning for users who access results programmatically.

---

### 2.7 `tumor_growth_statistics()` — emmeans contrast at mean time point only — FIXED
**File:** `R/tumor_growth_statistics.R` (~lines 955–1003)

```r
lsmeans_obj <- emmeans::emmeans(model, specs = treatment_column,
  at = stats::setNames(list(mean(analysis_df[[time_column]])), time_column))
```

Marginalising over a single time point (the mean day) to summarise treatment effects from a `Day * Treatment` interaction model discards the full interaction structure. If treatments diverge over time (the biologically relevant signal), the marginal mean at a single time point is an incomplete summary. The user should receive estimated marginal means across multiple time points or the interaction terms themselves should be the primary output.

**Resolution:** The lme4 path now computes two EMM objects: the existing `lsmeans_obj` at the mean day (backward-compatible `treatment_effects`) and a new `lsmeans_time` at the five quintile study days (min, Q1, median, Q3, max). The latter is returned as `treatment_effects_over_time` — a data frame with one row per (Treatment, Day) combination showing the adjusted mean, SE, and 95% CI at each quintile. The pairwise contrasts continue to use the mean-day EMM for a compact summary.

---

### 2.8 Survival analysis: logrank p-value inflated for multi-group comparison — FIXED
**File:** `R/survival_statistics.R` — `fit_survival_model()` (~line 457–458)

When multiple treatment groups have separation and the logrank fallback is used:
```r
p_value <- 1 - stats::pchisq(chisq, df = length(treatment_groups) - 1)
```
This single omnibus p-value is assigned to all non-reference groups:
```r
results$P_Value[-ref_idx] <- p_value
```

An omnibus test p-value is not a valid per-comparison p-value. Users may interpret these identical p-values as pairwise comparisons with the reference group when they are not.

**Resolution:** The logrank fallback now runs a pairwise log-rank test for each non-reference group (`survdiff()` restricted to that group vs. reference, df = 1) and assigns the resulting p-value to that group's row only. The omnibus test result is retained in a local variable `omnibus_p` for reference but is not propagated to the per-group results table.

---

### 2.9 `therapeutic_window_metric()` — max weight loss taken as maximum across group, not mean — FIXED
**File:** `R/therapeutic_window_metric.R` (~lines 87–89)

```r
group_wl <- stats::aggregate(Pct_Loss ~ Treatment, data = mouse_wl, FUN = max, na.rm = TRUE)
```

The TWM denominator is the single worst-case mouse in each group. This makes TWM hypersensitive to a single outlier and not representative of typical toxicity. A mean or median weight loss would be more interpretable.

**Resolution:** Changed `FUN = max` to `FUN = mean`. The column renamed from `Max_Pct_Weight_Loss` to `Mean_Pct_Weight_Loss`. Dashboard labels and the broken column references in the summary text (`TGI_Pct` → `TGI`, `Max_Weight_Loss_Pct` → `Mean_Pct_Weight_Loss`) corrected. TWM formula description updated throughout the dashboard UI.

---

## 3. Code Quality Issues

### 3.1 Composite ID delimiter inconsistency
**Files:** Multiple

| File | Separator |
|------|-----------|
| `tumor_growth_statistics.R` | `"|||"` |
| `tumor_auc_analysis.R` | `"_"` |
| `body_weight_auc.R` | `"⁠"` (word-joiner) |
| `weight_loss_threshold.R` | `"⁠"` |
| `efficacy_toxicity_bivariate.R` | `"⁠"` |
| `post_power_analysis.R` | `"|||"` |

Using `_` (common in IDs) is actively dangerous. A single shared helper function (e.g., `make_mouse_key()` / `split_mouse_key()`) using `"|||"` should replace all variants.

---

### 3.2 `rbind` growing a data frame inside a loop — O(n²) memory copies — FIXED
**Files:** `R/analyze_drug_synergy_over_time.R` (~line 230), `R/post_power_analysis.R` (many loops)

```r
# analyze_drug_synergy_over_time.R
synergy_summary <- rbind(synergy_summary, tp_row)

# post_power_analysis.R (ppa_calculate_effect_sizes, ppa_estimate_sample_sizes, etc.)
effect_sizes_df <- rbind(effect_sizes_df, data.frame(...))
```

R copies the entire data frame on every `rbind` call. For `post_power_analysis.R`, the pattern is nested across four levels of loops. Pre-allocate a list and call `do.call(rbind, list)` once after the loop.

**Resolution:** `analyze_drug_synergy_over_time.R` now accumulates rows in `synergy_rows` list and combines with `do.call(rbind, ...)` after the loop. In `post_power_analysis.R`, all inner loops in `ppa_calculate_effect_sizes()`, `ppa_run_power_analysis()`, `ppa_estimate_sample_sizes()`, and `create_all_pairwise_effects()` were converted to pre-allocated list accumulation.

---

### 3.3 `calculate_volume()` — `in_place` modifies parent environment via `assign()` — FIXED
**File:** `R/calculate_volume.R` (~lines 126–131)

```r
if (in_place) {
  parent_frame <- parent.frame()
  df_name <- deparse(substitute(df))
  assign(df_name, result, envir = parent_frame)
}
```

`parent.frame()` refers to the immediate caller's environment. This fails silently when `calculate_volume` is called from inside another function (the assignment modifies the inner function's frame, not the user's workspace). The deprecation warning is appropriate; the implementation should simply stop trying to side-effect the parent and just return the result.

**Resolution:** Removed the `parent.frame()` / `deparse(substitute())` / `assign()` block. The function now simply returns `result` in all cases.

---

### 3.4 `generate_summary_statistics()` always prints regardless of `verbose` — FIXED
**File:** `R/dose_response_statistics.R` (~lines 162–164)

```r
message("Summary statistics by dose level:")
message(paste(utils::capture.output(print(summary_stats)), collapse = "\n"))
```

The `verbose` parameter from the top-level call is not passed to this helper, so it always prints. This also applies to `generate_user_report()`, which is correctly gated with `if (verbose)` at the call site but internally has no guard.

**Resolution:** Added `verbose = TRUE` parameter to `generate_summary_statistics()` and gated its `message()` calls with `if (isTRUE(verbose))`. The call site in `dose_response_statistics()` now passes `verbose = verbose`.

---

### 3.5 `post_power_analysis.R` — excessive complexity with duplicated fallback logic — FIXED
**File:** `R/post_power_analysis.R`

`ppa_calculate_effect_sizes()` is ~350 lines with the same "use default effects if X fails" pattern repeated four times. The logic for extracting treatments is attempted in at least six different places in the same function. This depth of defensive coding masks bugs rather than preventing them.

**Recommendation:** Simplify to: validate inputs at entry, compute treatments once from data, compute effect sizes once from data or accept user-supplied values. Remove the cascading fallback logic.

**Resolution:** The three inline "fallback to default effects" branches (when `nrow(auc_summary) < 2`, when pooled SD is invalid, and when `AUC.SD` is absent) all replicated the same loop as `create_all_pairwise_effects()`. Each was replaced with a single `create_all_pairwise_effects(treatments, default_effect_sizes)` call. The parametric/simulation fallback branch was similarly collapsed.

---

### 3.6 Duplicated trapezoidal AUC implementations — FIXED
**Files:** `R/utils_auc.R`, `R/body_weight_auc.R`, `R/efficacy_toxicity_bivariate.R`, `R/total_benefit_area.R`

The body of `calculate_auc()` from `utils_auc.R` is copy-pasted as `trap_auc()` in at least three other files. These local copies are slightly different (e.g., they don't validate input lengths), leading to inconsistent edge-case handling. All callers should use the exported `calculate_auc()`.

**Resolution:** Removed the local `trap_auc()` definition from `body_weight_auc.R`, `efficacy_toxicity_bivariate.R`, and `total_benefit_area.R`. All call sites now use `calculate_auc()` directly.

---

### 3.7 `apriori_power_simulation.R` — p-value extraction logic is inverted — FIXED
**File:** `R/apriori_power_simulation.R` (~lines 143–173)

```r
if (nrow(int_rows) == 0) {
  # Fall back: Satterthwaite via lmerTest if available
  ...
} else {
  # Use likelihood-ratio test between full and reduced model
  ...
}
```

`lme4::lmer` does not compute p-values by default, so `int_rows` (filtered by `":"` in row names) will almost always be empty, because the coefficient table has no `Pr(>|t|)` column. The LRT branch (statistically preferred for LMMs) is reached only in the rare case where coefficients have p-values. The condition should be inverted: prefer LRT, fall back to Satterthwaite if LRT fails.

**Resolution:** Inverted the condition. The LRT (fit vs. fit_red) is now attempted first. Satterthwaite via `lmerTest` is the fallback when `fit_red` cannot be fitted.

---

### 3.8 `plot_synergy_trend()` — `size` aesthetic deprecation warning — FIXED
**File:** `R/analyze_drug_synergy_over_time.R` (~line 346)

```r
ggplot2::geom_line(ggplot2::aes(y = TGI_Combo, color = combo_name), size = 1.2)
```

`size` is deprecated in `geom_line()` since ggplot2 3.4.0; the replacement is `linewidth`. This generates a deprecation warning in every call.

---

### 3.9 Annotation coordinates in `plot_synergy_trend()` break when time starts at 0 — FIXED
**File:** `R/analyze_drug_synergy_over_time.R` (~lines 363–382)

```r
ggplot2::annotate("rect",
  xmin = min(synergy_summary$Time_Point) * 1.05,
  xmax = min(synergy_summary$Time_Point) * 1.15, ...)
```

When `Time_Point` starts at 0 or 1, these expressions evaluate to `0` and `0` (or tiny values near the y-axis), placing annotation boxes at or outside the visible plot area.

**Resolution:** Replaced multiplicative offsets with additive range-based offsets. Pre-computed `.tp_lo`, `.tp_span` (clamped to at least 1), `.tp_x1`, `.tp_x2`, `.tp_x3` before the `ggplot` call; used these in all four `annotate()` calls.

---

### 3.10 `tumor_auc_analysis()` checks `exists("plot_auc", mode = "function")` at runtime — FIXED
**File:** `R/tumor_auc_analysis.R` (~line 339)

```r
if (exists("plot_auc", mode = "function")) {
```

`plot_auc` is an exported function in the same package. It will always exist when `mouseExperiment` is loaded. The check is unnecessary and the fallback `ggplot2` code is dead code.

**Resolution:** Removed the `exists("plot_auc", mode = "function")` guard and the dead fallback branch. The call is now a single `tryCatch({ plot_auc(...) }, error = ...)` with a basic fallback only for genuine errors.

---

### 3.11 `survival_statistics.R` — median survival calculated redundantly in `print_results()` — FIXED
**File:** `R/survival_statistics.R` (~lines 578–697)

The `print_results()` function re-fits `survfit` and re-calculates median survival for groups where median is `NA` — work already done in `survival_statistics()`. The same logic appears twice, diverging in subtle ways. The calculated value is updated in the local copy of `results` inside `print_results()` but not propagated back to the caller, so the returned `result_list$results` may still contain `NA` medians. Move all median calculation into `survival_statistics()` before calling `print_results()`.

**Resolution:** Simplified both the loop body and the summary table section of `print_results()` to display-only: `NA` medians print as "Not reached"; non-NA medians print as formatted days. All median calculation remains in `survival_statistics()` where it is also written back to `result_list$results`.

---

### 3.12 Inconsistent `isTRUE(verbose)` vs `if (verbose)` usage — FIXED
Some functions use `if (isTRUE(verbose))` (safer, handles `NULL`/`NA`) and others use `if (verbose)`. Standardise on `isTRUE(verbose)` throughout.

**Resolution:** Replaced all `if (verbose)` with `if (isTRUE(verbose))` in `tumor_growth_statistics.R`, `dose_response_statistics.R`, and `survival_statistics.R`.

---

### 3.13 `dose_response_statistics.R` — `verbose` not declared in `dose_response_statistics()` signature — FIXED
**File:** `R/dose_response_statistics.R` (~line 52 vs usage)

`verbose = TRUE` appears in the function signature but is not in the `@param` documentation block, and is passed to `perform_statistical_analyses()` but not to `generate_summary_statistics()` or `create_dose_plots()`. The documentation-signature mismatch is a maintenance hazard.

**Resolution:** Added `@param verbose` to the roxygen documentation block. `verbose` is now also passed to `generate_summary_statistics()` (see 3.4).

---

### 3.14 `analyze_drug_synergy_over_time.R` redundant Bliss recalculation — FIXED
**File:** `R/analyze_drug_synergy_over_time.R` (~lines 182–208)

After calling `analyze_drug_synergy()` which already computed Bliss values, the function recomputes them identically and then validates that the two match. Since `analyze_drug_synergy()` is a pure function called with identical inputs, a mismatch is impossible. The validation block adds ~25 lines and a `Validation_Check` column in the output for zero benefit.

**Resolution:** Removed the fe_a/fe_b recalculation and validation block. Bliss expected value is now read directly from `summary_df$TGI_Percent[summary_df$Treatment == "Bliss Expected"]`. The `Validation_Check` column is removed from the output data frame and verbose printing.

---

## 4. API Design Concerns

### 4.1 `dose_response_statistics()` exports too many internal helpers — FIXED
**File:** `R/dose_response_statistics.R`

`prepare_dose_data()`, `generate_summary_statistics()`, and `create_dose_plots()` are exported (they appear in `NAMESPACE`) but are really internal steps of `dose_response_statistics()`. They have no independent use case, and exporting them exposes implementation details that are hard to maintain with a stable API. Mark them `@noRd` / `@keywords internal`.

**Resolution:** Changed `@export` to `@noRd` + `@keywords internal` on `prepare_dose_data()` and `generate_summary_statistics()` (the two that were incorrectly exported; `create_dose_plots()` was already internal). Both lines removed from `NAMESPACE`.

---

### 4.2 `post_power_analysis.R` — private helpers mixed into the same file without `@noRd` — FIXED
**File:** `R/post_power_analysis.R`

`calculate_auc_values()`, `create_all_pairwise_effects()`, and `extract_test_data_treatments()` are defined at the bottom of the file without any roxygen documentation or `@noRd` tags. They are not exported but are not clearly internal either. Add `@noRd` and `@keywords internal`.

**Resolution:** Added `#' @noRd` + `#' @keywords internal` roxygen blocks before all three functions.

---

### 4.3 `tumor_growth_statistics()` returns inconsistent structures for `lme4` vs `auc` modes — FIXED
The `lme4` path returns `pairwise_comparisons` (an `emmeans` contrast object) while the `auc` path returns `posthoc` (a list with a data frame inside). Code downstream (including the dashboard) must branch on `model_type` to access the same logical information. A consistent return structure would reduce coupling.

**Resolution:** Both paths now return both fields. The AUC return gains `pairwise_comparisons = posthoc$pairwise` (the data frame). The lme4 return gains `posthoc = list(method = ..., pairwise = as.data.frame(summary(pairwise_comp)))` so callers can use `$posthoc$pairwise` regardless of model type. Existing code using either field continues to work without modification.

---

### 4.4 `analyze_drug_synergy()` has a hardcoded special-case comment with real names — FIXED
**File:** `R/analyze_drug_synergy.R` (~lines 198–200)

```r
# Clean up combo_name if needed - handle "HDACi + PD1" vs "aPD1"
if (combo_name == "HDACi + PD1" && drug_b_name == "aPD1") {
  # Variables are already correct - no change needed
}
```

This is dead code (the body does nothing) referencing specific drug names from what appears to be a real experiment. The comment and block should be removed.

**Resolution:** Removed the entire dead if-block and its comments.

---

---

## Bayesian Analysis Functions Review (v0.3.7 – v0.4.2)

**Reviewer:** Claude Code
**Date:** 2026-05-20
**Scope:** `bayesian_tumor_growth()`, `bayesian_survival()`, `bayesian_body_weight()`, `bayesian_dose_response()`, `bayesian_therapeutic_window()`, `bayesian_synergy()`

---

### B1. API Inconsistencies

#### B1.1 `model_type_used` is not consistent across functions
**File:** `R/bayesian_tumor_growth.R:579`

`bayesian_tumor_growth()` returns `model_type_used = "bayes"` while all other Bayesian functions return `"bayes_bw"`, `"bayes_survival"`, `"bayes_dr"`, `"bayes_twm"`, `"bayes_synergy"`. Dashboard and any downstream code that dispatch on `model_type_used` must special-case tumor growth. Should be `"bayes_tg"` to complete the pattern.

**Fix:** Change line 579 of `bayesian_tumor_growth.R` from `"bayes"` to `"bayes_tg"` and update the dashboard handler that checks this value.

---

#### B1.2 `prior_strength` default differs: `bayesian_body_weight` defaults to `"weakly_informative"`
**File:** `R/bayesian_body_weight.R:116`

```r
# body_weight — "weakly_informative" is first (and therefore the match.arg default):
prior_strength = c("weakly_informative", "skeptical", "informative", "diffuse", "manual")

# all other Bayesian functions — "skeptical" is first:
prior_strength = c("skeptical", "weakly_informative", "informative", "diffuse", "manual")
```

A user calling both `bayesian_tumor_growth()` and `bayesian_body_weight()` with all defaults gets different priors without any indication. Produces a subtle systematic difference in results.

**Fix:** Reorder the body_weight default to put `"skeptical"` first, matching the rest of the family.

---

#### B1.3 `"informative"` preset missing from `bayesian_dose_response`
**File:** `R/bayesian_dose_response.R:123`

`prior_strength` options are `c("skeptical", "weakly_informative", "diffuse", "manual")` — `"informative"` is absent. All other Bayesian functions include it. Calling `bayesian_dose_response(..., prior_strength = "informative")` throws a cryptic `match.arg` error rather than a helpful message.

**Fix:** Add `"informative"` to the choice vector and to the switch statement at line ~208.

---

#### B1.4 Credible interval columns named `Lower_CL`/`Upper_CL` in most functions, `Lower_CrI`/`Upper_CrI` in `bayesian_dose_response`
**Files:** `bayesian_tumor_growth.R:375`, `bayesian_body_weight.R:352`, `bayesian_survival.R:464`, `bayesian_dose_response.R:345`

`CL` is "confidence limit" — frequentist terminology. `CrI` is "credible interval" — the correct Bayesian term. `bayesian_dose_response` got it right; the others did not. Dashboard code that accesses these columns by name will break if column names are ever harmonised.

**Fix:** Rename to `Lower_CrI`/`Upper_CrI` across `bayesian_tumor_growth`, `bayesian_body_weight`, and `bayesian_survival`.

---

#### B1.5 `include_cage_effect` vs `include_frailty` — same concept, different argument name
**Files:** `bayesian_tumor_growth.R:177`, `bayesian_body_weight.R:125`, `bayesian_synergy.R:154` vs `bayesian_survival.R:149`

The survival function uses `include_frailty` for what is conceptually the same feature (cage random intercept). Users must remember a different parameter name for one function.

**Fix:** Rename `include_frailty` to `include_cage_effect` in `bayesian_survival.R` and update documentation.

---

#### B1.6 Intercept prior scaling inconsistent: `b_sd * 2.5` vs `b_sd * 2.0`
**Files:** `bayesian_tumor_growth.R:299`, `bayesian_body_weight.R:261`, `bayesian_survival.R` vs `bayesian_synergy.R:287`

`bayesian_tumor_growth`, `bayesian_body_weight`, and `bayesian_survival` set the intercept prior width to `b_sd * 2.5`. `bayesian_synergy` uses `b_sd * 2`. This creates a slightly different effective prior on the intercept scale for no documented reason.

**Fix:** Standardise to `b_sd * 2.5` in `bayesian_synergy.R:287`.

---

#### B1.7 `bayesian_synergy` uses `brms::set_prior()` while all other functions use `brms::prior_string()`
**Files:** `bayesian_synergy.R:276-293` vs all other `bayesian_*.R`

Both work, but the inconsistency is confusing in code review and increases the diff noise for future maintenance. `prior_string()` is the simpler, string-only variant; `set_prior()` is an alias for the more flexible `prior()`. There is no reason to use the more complex form here.

**Fix:** Replace `brms::set_prior(...)` with `brms::prior_string(...)` in `bayesian_synergy.R`.

---

### B2. Code Redundancy

#### B2.1 Back-transform helper `bt()` defined independently in three files
**Files:** `bayesian_body_weight.R:430`, `bayesian_synergy.R:346`, `bayesian_therapeutic_window.R:206`

All three define a local function:
```r
bt <- function(x) { if (transform == "log") exp(x) else if (transform == "sqrt") x^2 else x }
```
The therapeutic_window version additionally accepts a `transform` argument (the others close over it). Three copies to maintain.

**Fix:** Extract to `R/utils_bayes.R` as an exported-internal helper:
```r
#' @noRd
bayes_backtransform <- function(x, transform) {
  switch(transform, log = exp(x), sqrt = x^2, x)
}
```

---

#### B2.2 MCMC diagnostics data frame constructed identically in four files
**Files:** `bayesian_tumor_growth.R:334`, `bayesian_body_weight.R:304`, `bayesian_survival.R:308`, `bayesian_dose_response.R:319`

```r
mcmc_diagnostics <- data.frame(
  Parameter = posterior_summary$Parameter,
  Rhat      = round(posterior_summary$Rhat,     4),
  Bulk_ESS  = round(posterior_summary$Bulk_ESS, 0),
  Tail_ESS  = round(posterior_summary$Tail_ESS, 0),
  Converged = posterior_summary$Rhat <= 1.01,
  stringsAsFactors = FALSE
)
```
`bayesian_synergy` uses a different approach (`brms::rhat()` + `brms::neff_ratio()` separately, lines 322-337) and produces an inconsistent `mcmc_diagnostics` schema that lacks `Bulk_ESS` and `Tail_ESS` columns.

**Fix:** Extract to `R/utils_bayes.R`:
```r
#' @noRd
make_mcmc_diagnostics <- function(posterior_summary_df) { ... }
```
Use it in all six functions.

---

#### B2.3 Prior specification switch duplicated across five files
**Files:** `bayesian_tumor_growth.R:285`, `bayesian_body_weight.R:244`, `bayesian_survival.R:247`, `bayesian_synergy.R:259`, `bayesian_dose_response.R:208`

Each function contains the same lookup table:
```r
list(
  skeptical          = list(b_sd = 0.25, exp_rate = 2),
  weakly_informative = list(b_sd = 1.0,  exp_rate = 1),
  informative        = list(b_sd = 0.5,  exp_rate = 2),
  diffuse            = list(b_sd = 2.5,  exp_rate = 0.5)
)
```
Changing a default (e.g., tightening the skeptical prior) requires touching five files and risks drift.

**Fix:** Centralise as `bayes_prior_params(prior_strength)` in `R/utils_bayes.R`.

---

#### B2.4 Cage placeholder setup repeated in four files
**Files:** `bayesian_tumor_growth.R:206`, `bayesian_body_weight.R:151`, `bayesian_survival.R:185`, `bayesian_synergy.R:227`

All four check for a cage column, fall back to `id_column` as a placeholder, and construct `id_var` as `cage_var + "__" + id`. The pattern is identical except for variable names used.

**Fix:** Extract to `R/utils_bayes.R`:
```r
#' @noRd
setup_cage_vars <- function(df, cage_column, id_column) { ... }
```

---

### B3. Bugs and Correctness Issues

#### B3.1 Loewe denominator floor (1e-6) is arbitrary and undocumented
**File:** `bayesian_synergy.R:413`

```r
loewe_ci <- loewe_num / pmax(fe_combo, 1e-6)
```

When `fe_combo` is near zero (minimal combo efficacy), CI values reach ~1e6 — technically not infinity but practically meaningless. No documentation explains why 1e-6 was chosen or how to interpret CI when combo effect is near zero. This will silently produce enormous CI values in negative-result studies.

**Fix:** Replace with a threshold relative to the maximum observed FE:
```r
fe_floor <- max(fe_combo) * 1e-4
fe_floor <- max(fe_floor, 1e-4)   # absolute minimum guard
loewe_ci <- loewe_num / pmax(fe_combo, fe_floor)
```
Document the threshold and add a note to `loewe_summary` when floor was applied.

---

#### B3.2 `bayesian_synergy` MCMC diagnostics lack `Bulk_ESS` and `Tail_ESS`
**File:** `bayesian_synergy.R:317-337`

All other Bayesian functions derive `mcmc_diagnostics` from `fixed_df` (the formatted posterior summary that includes Rhat, Bulk_ESS, Tail_ESS). `bayesian_synergy` instead calls `brms::rhat()` and `brms::neff_ratio()` separately and only appends `ESS_Bulk` (singular) — `Tail_ESS` is never populated. The schema differs from every other function's `mcmc_diagnostics`.

**Fix:** Follow the same pattern as the other functions: extract `fixed_df` from the brms summary, build `mcmc_diagnostics` from it with the shared helper (see B2.2).

---

#### B3.3 Zero/negative volume input with log transform: no guard against all-negative data
**Files:** `bayesian_tumor_growth.R:240`, `bayesian_body_weight.R:194`, `bayesian_synergy.R:202`

The zero-fill pattern (`vol[vol <= 0] <- min(vol[vol > 0], na.rm = TRUE) / 2`) will set `vol` to `Inf / 2 = Inf` if all values are ≤ 0, because `min(numeric(0)) = Inf`. The resulting `log(Inf)` will silently corrupt the model fit.

**Fix:** Add a guard before the fill:
```r
positive_vals <- vol[is.finite(vol) & vol > 0]
if (length(positive_vals) == 0L) {
  stop("No positive values found in '", volume_column,
       "' after filtering. Cannot apply log transform.")
}
```

---

#### B3.4 `bayesian_therapeutic_window`: common groups check uses `intersect(treated_tg, treated_bw)` but does not verify alignment of `bw_groups` factor levels
**File:** `bayesian_therapeutic_window.R:225`

The function assumes that group names from the TG model (`tg_groups`) and BW model (`bw_groups`) are in directly comparable character form. If one model was fitted on a data frame where a group name has trailing whitespace or different capitalisation, `intersect()` returns an empty vector and the function stops with a misleading message about "no common treated groups." There is no normalisation step.

**Fix:** Trim and `tolower()` both name vectors before the `intersect()` call (or warn early that names differ only in whitespace/case).

---

#### B3.5 Rounding inconsistency in `bliss_summary` return: excess uses 4 decimal places, FE medians use 3
**File:** `bayesian_synergy.R:402-409`

```r
Excess_Median      = round(bliss_q["50%"],       4),   # 4 dp
Expected_FE_Median = round(bliss_fe_q["50%"],    3),   # 3 dp
Observed_FE_Median = round(obs_fe_med,           3)    # 3 dp
```

A user comparing `Excess_Median` with `Observed_FE_Median - Expected_FE_Median` will get different values at the 4th decimal place, which is confusing.

**Fix:** Use 4 decimal places consistently throughout `bliss_summary` (or 3 — pick one and be consistent).

---

### B4. Documentation Gaps

#### B4.1 `bayesian_tumor_growth` reference group auto-detection logic is not documented
**File:** `R/bayesian_tumor_growth.R`

The `@param reference_group` line says "Auto-detected if NULL" but does not describe the detection strategy (check for "Control"/"Vehicle"/"control" etc., then first alphabetically). Users cannot predict which group will be the reference without reading source code.

**Fix:** Add to `@param reference_group`: "Auto-detection checks for common control-group names (`Control`, `Vehicle`, `control`, `vehicle`, `CTRL`, `ctrl`) before falling back to the first level alphabetically."

---

#### B4.2 `bayesian_body_weight` does not document the weight-loss calculation endpoints
**File:** `R/bayesian_body_weight.R`

`weight_loss_summary` is computed as percentage change from the first to last study day in the model data. This is not stated explicitly — users may not realise that animals with different dropout patterns will have different "first day" or "last day" references, and that the summary always uses the overall study start and end days, not individual animal endpoints.

**Fix:** Add to `@return` documentation: "Weight-loss percentages are computed from the earliest to the latest study day present in the model data. This is a population-level prediction; individual dropout patterns do not affect the endpoint days used."

---

#### B4.3 `bayesian_synergy` Loewe CI limitations are less prominently documented than in `analyze_drug_synergy`
**File:** `R/bayesian_synergy.R`

`analyze_drug_synergy()` has a full `@section Assumptions and Limitations:` added in the prior code review. `bayesian_synergy()` describes the formula in `@details` but does not carry the same explicit "single-dose approximation assumes linear dose-response" warning. The Bayesian wrapper adds credible intervals to the CI but the underlying approximation is the same.

**Fix:** Add a matching `@section Assumptions and Limitations:` to `bayesian_synergy()`, referencing the same Bliss ceiling and Loewe linear-assumption caveats.

---

#### B4.4 `bayes_prior_posterior_plot()` is internal but used by three functions; its location is not obvious
**File:** `R/bayesian_tumor_growth.R` (end of file)

The helper is defined at the bottom of `bayesian_tumor_growth.R` with `@noRd`. Both `bayesian_body_weight` and `bayesian_survival` call it, so it is effectively a cross-file dependency. A developer reading `bayesian_body_weight.R` has no indication where `bayes_prior_posterior_plot()` is defined.

**Fix:** Move to `R/utils_bayes.R` with a comment indicating its consumers, and add a comment in each consumer file pointing to `utils_bayes.R`.

---

### B5. Performance

#### B5.1 `bayesian_body_weight` calls `posterior_epred()` three times
**File:** `R/bayesian_body_weight.R:416-428` and `:577-583`

Three separate `posterior_epred()` calls are made: first day weights, last day weights, and full trajectory. Each call re-runs Stan memory allocation and prediction. The first two could be combined into a single call with a two-row `newdata` matrix, halving one brms round-trip.

**Fix:**
```r
nd_endpoints <- rbind(
  make_nd(bw_groups, study_days[1L]),
  make_nd(bw_groups, study_days[length(study_days)])
)
ep_ends <- brms::posterior_epred(model, newdata = nd_endpoints,
                                  re_formula = NA, ...)
ep_first <- ep_ends[, seq_len(n_groups)]
ep_last  <- ep_ends[, seq_len(n_groups) + n_groups]
```

---

### B6. Missing Functionality

#### B6.1 No `bayesian_power_analysis()` function
The package has both analytic (`apriori_power_analysis`) and simulation (`apriori_power_simulation`) frequentist power analyses. There is no Bayesian equivalent — no way to estimate the required N to achieve a target posterior probability of a given effect size exceeding a threshold. This is the natural next step for a fully Bayesian workflow.

#### B6.2 `bayesian_therapeutic_window` cannot be used without two separately fitted models
**File:** `R/bayesian_therapeutic_window.R`

`bayesian_therapeutic_window()` requires pre-fitted `brmsfit` objects from `bayesian_tumor_growth()` and `bayesian_body_weight()`. There is no convenience wrapper that fits both from a combined data frame. This is a high friction path for exploratory analysis.

**Suggestion:** Add a `bayesian_therapeutic_window_from_data()` convenience function, or add a `tg_df` + `bw_df` path that internally calls both fitting functions before computing TWM.

#### B6.3 No uncertainty-aware version of `analyze_drug_synergy_over_time()`
`bayesian_synergy()` computes synergy at a single endpoint day. The time-series counterpart (`bayesian_synergy_over_time()`) would compute draw-wise Bliss and Loewe CIs at each study day, showing how synergy evolves. This is directly analogous to `analyze_drug_synergy_over_time()`.

---

### B7. Harmonization Opportunities

#### B7.1 Treatment effects table schema is not consistent between Bayesian and frequentist functions
`bayesian_tumor_growth()` and `bayesian_body_weight()` return `treatment_effects` with columns `Adjusted_Mean`, `SE`, `DF`, `Lower_CL`, `Upper_CL`, `Note` — sourced from `emmeans`. The frequentist `tumor_growth_statistics()` returns the same schema. However, `bayesian_survival()` returns `Time_Ratio`, `Lower_CL`, `Upper_CL`, `HR`, `Median_Survival` — a completely different schema. Dashboard modules that render treatment_effects tables must handle each function type separately.

**Suggestion:** Define a canonical schema document and have each function document its deviations explicitly.

#### B7.2 `bayesian_survival` is the only Bayesian function not returning `transform_used`
All other Bayesian functions return `transform_used` in the result list. `bayesian_survival` does not — it has `family_used` and `frailty_used` instead. This is appropriate since survival models do not use a volume transform, but the absence of the field means `bayesian_therapeutic_window` cannot be applied to survival results (and the documentation should make this explicit).

---

### B8. Quick-Reference Checklist — Bayesian Functions

| # | Issue | Severity | File(s) | Status |
|---|-------|----------|---------|--------|
| B1.1 | `model_type_used = "bayes"` should be `"bayes_tg"` | Major | `bayesian_tumor_growth.R:579` | ✅ Fixed |
| B1.2 | `prior_strength` default is `"weakly_informative"` in body_weight, `"skeptical"` elsewhere | Major | `bayesian_body_weight.R:116` | ✅ Fixed |
| B1.3 | `"informative"` preset missing from `bayesian_dose_response` | Major | `bayesian_dose_response.R:123` | ✅ Fixed |
| B1.4 | `Lower_CL`/`Upper_CL` should be `Lower_CrI`/`Upper_CrI` in Bayesian functions | Major | TG, BW, Survival | ✅ Fixed |
| B1.5 | `include_frailty` vs `include_cage_effect` — same concept, different name | Minor | `bayesian_survival.R:149` | ✅ Fixed |
| B1.6 | Intercept prior width: `b_sd * 2.5` in 3 files, `b_sd * 2.0` in synergy | Minor | `bayesian_synergy.R:287` | ✅ Fixed |
| B1.7 | `set_prior()` in synergy vs `prior_string()` everywhere else | Minor | `bayesian_synergy.R:276` | ✅ Fixed |
| B2.1 | `bt()` back-transform helper duplicated in 3 files | Minor | BW, Synergy, TWM | ✅ Fixed — `R/utils_bayes.R` |
| B2.2 | MCMC diagnostics DF construction duplicated in 4+ files; schema differs in synergy | Minor | Multiple | ✅ Fixed — `R/utils_bayes.R` |
| B2.3 | Prior specification switch duplicated in 5 files | Minor | Multiple | ✅ Fixed — `R/utils_bayes.R` |
| B2.4 | Cage placeholder setup duplicated in 4 files | Minor | Multiple | ✅ Fixed — `R/utils_bayes.R` |
| B3.1 | Loewe 1e-6 floor arbitrary and undocumented; produces huge CI for near-zero combo effects | Major | `bayesian_synergy.R:413` | ✅ Fixed |
| B3.2 | `bayesian_synergy` MCMC diagnostics missing Bulk_ESS and Tail_ESS | Minor | `bayesian_synergy.R:317` | ✅ Fixed |
| B3.3 | All-zero/negative volume with log transform silently produces `log(Inf)` | Major | TG, BW, Synergy | ✅ Fixed |
| B3.4 | TWM group-name intersection not normalised for whitespace/case | Minor | `bayesian_therapeutic_window.R:225` | ✅ Fixed |
| B3.5 | `bliss_summary` inconsistent rounding (3 vs 4 dp) | Minor | `bayesian_synergy.R:402` | ✅ Fixed |
| B4.1 | Reference-group auto-detection not documented | Minor | `bayesian_tumor_growth.R` | ✅ Fixed |
| B4.2 | Weight-loss endpoints not documented in `bayesian_body_weight` | Minor | `bayesian_body_weight.R` | ✅ Fixed |
| B4.3 | `bayesian_synergy` missing `@section Assumptions and Limitations:` | Minor | `bayesian_synergy.R` | ✅ Fixed |
| B4.4 | `bayes_prior_posterior_plot()` cross-file dependency not indicated | Minor | `bayesian_tumor_growth.R` | ✅ Fixed — moved to `R/utils_bayes.R` |
| B5.1 | `bayesian_body_weight` calls `posterior_epred()` 3× instead of 2× | Minor | `bayesian_body_weight.R:416` | ✅ Fixed |
| B6.1 | No `bayesian_power_analysis()` function | Enhancement | — | ✅ Fixed — `R/bayesian_power_analysis.R` |
| B6.2 | No single-call wrapper for TWM (requires two pre-fitted models) | Enhancement | `bayesian_therapeutic_window.R` | ✅ Fixed — `bayesian_twm_from_data()` |
| B6.3 | No `bayesian_synergy_over_time()` | Enhancement | — | ✅ Fixed — `R/bayesian_synergy.R` |
| B7.1 | Treatment effects table schema not consistent across Bayesian/frequentist | Minor | Multiple | ✅ Fixed v0.12.0 (resolved as provenance, not renaming) |
| B7.2 | `bayesian_survival` does not return `transform_used` | Minor | `bayesian_survival.R` | ✅ Fixed v0.12.0 |

---

## 5. Quick-Reference Checklist

| # | Issue | Severity | File | Status |
|---|-------|----------|------|--------|
| 1.1 | `handle_cage_effects`, `random_effects_specification`, `polynomial_degree` silently ignored | Critical | `tumor_growth_statistics.R` | ✅ Fixed |
| 1.2 | `verbose` out-of-scope in `try_nonlinear_models` / `analyze_polynomial_trends` | Critical | `dose_response_statistics.R` | ✅ Fixed |
| 1.3 | `verbose` out-of-scope in `fit_survival_model` logrank branch | Critical | `survival_statistics.R` | ✅ Fixed |
| 1.4 | `method_used` extracted from wrong object in Firth branch | Critical | `survival_statistics.R` | ✅ Fixed |
| 1.5 | Composite ID uses `_` separator — breaks on IDs/treatments containing `_` | Critical | `tumor_auc_analysis.R` | ✅ Fixed |
| 1.6 | Control AUC pooled across all mice instead of per-mouse average | Critical | `efficacy_toxicity_bivariate.R` | ✅ Fixed |
| 1.7 | Baseline weight from `aggregate(x[1])` without ordering guarantee | Critical | `total_benefit_area.R`, `therapeutic_window_metric.R` | ✅ Fixed |
| 1.8 | Composite key not used — shared IDs across groups produce wrong TGI | Critical | `weight_corrected_tgi.R` | ✅ Fixed |
| 2.1 | Post-hoc power is statistically invalid when effect sizes are data-derived | Major | `post_power_analysis.R` | ✅ Fixed (deleted) |
| 2.2 | Simulation generates linear-scale data; analysis fits log-scale — anti-conservative power | Major | `apriori_power_simulation.R` | ✅ Fixed |
| 2.3 | d→f conversion for ANOVA is scenario-specific, not general | Major | `apriori_power_analysis.R` | ✅ Fixed |
| 2.4 | Bliss/Loewe assumptions on TGI not documented | Major | `analyze_drug_synergy*.R` | ✅ Fixed |
| 2.5 | LOCF AUC returns volume (mm³), not area (mm³·day) | Major | `tumor_auc_analysis.R` | ✅ Fixed |
| 2.6 | AIC comparison between `lm` and `drc` models is invalid | Major | `dose_response_statistics.R` | ✅ Fixed |
| 2.7 | emmeans at single mean time point discards interaction | Major | `tumor_growth_statistics.R` | ✅ Fixed |
| 2.8 | Omnibus logrank p-value assigned as per-group p-value | Major | `survival_statistics.R` | ✅ Fixed |
| 2.9 | TWM denominator is max of one mouse, not group mean | Major | `therapeutic_window_metric.R` | ✅ Fixed |
| 3.1 | Composite ID separator inconsistent across files | Minor | Multiple | ✅ Fixed |
| 3.2 | `rbind` in loops — O(n²) | Minor | Multiple | ✅ Fixed |
| 3.3 | `in_place` assigns to parent frame via `assign()` | Minor | `calculate_volume.R` | ✅ Fixed |
| 3.4 | `generate_summary_statistics()` ignores `verbose` | Minor | `dose_response_statistics.R` | ✅ Fixed |
| 3.5 | `ppa_calculate_effect_sizes()` — excessive complexity, duplicated fallback | Minor | `post_power_analysis.R` | ✅ Fixed |
| 3.6 | Trapezoidal AUC copy-pasted in 3 files instead of using `calculate_auc()` | Minor | Multiple | ✅ Fixed |
| 3.7 | p-value extraction condition inverted — LRT branch rarely reached | Minor | `apriori_power_simulation.R` | ✅ Fixed |
| 3.8 | `size` deprecated in `geom_line` | Minor | `analyze_drug_synergy_over_time.R` | ✅ Fixed |
| 3.9 | Synergy plot annotation coordinates break at `Time_Point = 0` | Minor | `analyze_drug_synergy_over_time.R` | ✅ Fixed |
| 3.10 | Dead-code check for `plot_auc` existence | Minor | `tumor_auc_analysis.R` | ✅ Fixed |
| 3.11 | Median survival recalculated inside `print_results()` — result not propagated | Minor | `survival_statistics.R` | ✅ Fixed |
| 3.12 | Inconsistent `isTRUE(verbose)` vs `if (verbose)` | Minor | Multiple | ✅ Fixed |
| 3.13 | `verbose` parameter undocumented in `dose_response_statistics()` | Minor | `dose_response_statistics.R` | ✅ Fixed |
| 3.14 | Redundant Bliss recalculation in `analyze_drug_synergy_over_time()` | Minor | `analyze_drug_synergy_over_time.R` | ✅ Fixed |
| 4.1 | Internal helper functions incorrectly exported | Minor | `dose_response_statistics.R` | ✅ Fixed |
| 4.2 | Private helpers in `post_power_analysis.R` missing `@noRd` | Minor | `post_power_analysis.R` | ✅ Fixed |
| 4.3 | Inconsistent return structure between `lme4` and `auc` model types | Minor | `tumor_growth_statistics.R` | ✅ Fixed |
| 4.4 | Dead code referencing specific drug names | Minor | `analyze_drug_synergy.R` | ✅ Fixed |

---

# Review Round 2 (v0.3.6 — 2026-05-30)

**Reviewer:** Claude Code
**Scope:** Statistical validity, model diagnostics, code architecture; changes since the v0.3.3 review

## Round-1 status

Spot-checked the v0.3.3 critical / major / minor items table above — all 25+ items remain resolved at v0.3.6. The Bayesian B1–B8 harmonisation items also appear resolved (consistent `Lower_CrI`/`Upper_CrI` naming, shared `utils_bayes.R` for `make_mcmc_diagnostics`, `bayes_prior_params`, `setup_cage_column`, `bayes_prior_posterior_plot`, `build_posterior_summary`). The package is materially more robust than at the prior review.

This second round focuses on **statistical-validity gaps that the first review did not surface** — primarily missing model-fit diagnostics for both the Cox PH path and every brms model — plus a few new bugs and architectural recommendations.

---

## A. Critical — Statistical Validity

### A.1 No proportional-hazards check in `survival_statistics()`
**File:** `R/survival_statistics.R`

Cox proportional hazards is valid only if the PH assumption holds. The package never tests it. `survival::cox.zph()` returns Schoenfeld-residual–based tests per covariate plus a global test; a single line after fitting `cox_model` would surface this. Without it, hazard ratios reported as point estimates with CIs can be materially misleading when PH is violated (a common situation when treatment effects accelerate or attenuate over time).

**Recommendation:**
```r
ph_test <- tryCatch(survival::cox.zph(cox_model), error = function(e) NULL)
# add to result_list:
result_list$ph_test <- ph_test
# expose Schoenfeld residual plot via plot(ph_test) for dashboard
```
Flag a warning when any p < 0.05 in the test table and surface the result in the dashboard's Survival results panel.

### A.2 No NUTS / divergent-transitions diagnostics in any Bayesian function
**Files:** all `R/bayesian_*.R`

Every Bayesian function returns `mcmc_diagnostics` containing only `Rhat`, `Bulk_ESS`, `Tail_ESS`, and a `Converged = Rhat <= 1.01` flag. The Stan/NUTS sampler also reports:
- **Divergent transitions** — geometry pathology; any non-zero count signals untrustworthy posterior near divergent points.
- **`max_treedepth` hits** — efficiency warning; high counts mean the sampler is exploring inefficiently.
- **E-BFMI < 0.3** — energy diagnostic; low values indicate the sampler is having trouble exploring the typical set.

All three are first-line Stan diagnostics. None are checked. A model with `Rhat = 1.00` but 200 divergences is **not** converged in any meaningful sense.

**Recommendation:** extend `make_mcmc_diagnostics()` in `utils_bayes.R`:
```r
np <- brms::nuts_params(model)
div_count <- sum(np$Value[np$Parameter == "divergent__"])
max_td    <- max(np$Value[np$Parameter == "treedepth__"])
ebfmi     <- brms::neff_ratio(model)  # or rstan::get_bfmi(model$fit)
```
Surface these in the returned list and flag clearly in the dashboard.

### A.3 `auc_method` argument silently ignored in `tumor_growth_statistics()`
**File:** `R/tumor_growth_statistics.R` lines 682, 832, and `R/utils_auc.R` line 41

`tumor_growth_statistics()` exposes `auc_method = c("trapezoidal", "last_observation")` and `match.arg`s it, but the chosen method is **never passed** to `tgs_compute_auc()`, which calls `calculate_auc(time, volume)` — a trapezoidal-only function. Users requesting `auc_method = "last_observation"` get the trapezoidal result with no warning. This is the same class of bug the v0.3.3 review caught for `handle_cage_effects` / `random_effects_specification`.

**Recommendation:** either add a `method` arg to `calculate_auc()` and plumb it through, or remove the `auc_method` arg from `tumor_growth_statistics()` and document that LOCF AUC is available via `tumor_auc_analysis()` instead.

### A.4 No LOO-CV / WAIC / Pareto-k in any Bayesian function
**Files:** all `R/bayesian_*.R`

`brms::loo()` runs PSIS-LOO cross-validation cheaply on a fitted model and returns (a) an `elpd_loo` for model comparison, (b) Pareto-k shape parameters per observation — values > 0.7 flag influential observations that LOO can't reliably approximate. These are the standard Bayesian counterparts to AIC/BIC and Cook's distance, and they're trivial to add. Without them, the package has no tool for either Bayesian model comparison or detecting influential mice.

**Recommendation:** add `bayes_loo()` to `utils_bayes.R`:
```r
bayes_loo <- function(model) {
  loo_obj <- tryCatch(brms::loo(model, save_psis = TRUE), error = function(e) NULL)
  if (is.null(loo_obj)) return(NULL)
  list(
    elpd_loo = loo_obj$estimates["elpd_loo", "Estimate"],
    p_loo    = loo_obj$estimates["p_loo",    "Estimate"],
    pareto_k = loo_obj$diagnostics$pareto_k,
    n_high_k = sum(loo_obj$diagnostics$pareto_k > 0.7)
  )
}
```
Surface `pareto_k` as a per-mouse table in the dashboard.

---

## B. Bugs

### B.1 `tgs_extrapolate()` extrapolation count is always 0 or 1
**File:** `R/tumor_growth_statistics.R` line 99

```r
extrapolated_subjects <- unique(df$Extrapolated[df$Extrapolated])
n_extrapolated <- length(extrapolated_subjects)
```
`df$Extrapolated[df$Extrapolated]` returns the subset of rows where `Extrapolated == TRUE` — i.e. a logical vector of `TRUE`s. `unique()` collapses that to `c(TRUE)`, so `n_extrapolated` is always `1` whenever any extrapolation happened (and `0` otherwise). The "Successfully extrapolated N subjects" message is therefore meaningless. Should count **unique subject keys** that have any extrapolated rows.

**Recommendation:**
```r
ex_keys <- unique(make_mouse_key(
  df[df$Extrapolated, id_column],
  df[df$Extrapolated, treatment_column],
  df[df$Extrapolated, cage_column]
))
n_extrapolated <- length(ex_keys)
```

### B.2 Magic `1.96` for survival CI construction
**File:** `R/survival_statistics.R` lines 525–526

```r
ci_lower <- exp(model_summary$coefficients[i, "coef"] - 1.96 * ...)
ci_upper <- exp(model_summary$coefficients[i, "coef"] + 1.96 * ...)
```
Standard Cox `summary()` already gives `exp(coef)`, `lower .95`, `upper .95` columns — use those directly. The magic-number form is correct numerically but bypasses the proper `qnorm(0.975)` (1.959964) and obscures the level.

### B.3 `lme4` necrosis helper coupled to its file
**File:** `R/tumor_growth_statistics.R` (defines `tgs_handle_necrosis`), `R/bayesian_tumor_growth.R` line 237 (uses it)

`tgs_handle_necrosis()` is called from the Bayesian path too. It's correctly DRY in implementation but its location is misleading — a future developer trimming the frequentist file may delete it. Move to `utils_necrosis.R` (already exists at 64 LOC).

### B.4 `bayes_prior_params()` lacks a default case
**File:** `R/utils_bayes.R` line 50

`switch(prior_strength, skeptical = ..., ...)` has no default; passing `"manual"` returns `NULL` and any downstream `pp$b_sd` errors with "$ operator is invalid for atomic vectors". Currently safe because every caller checks `prior_strength == "manual"` before invoking, but defensive code would add:
```r
stop("Unknown prior_strength: ", prior_strength)
```

---

## C. Diagnostics — Present but Incomplete

| Path | Present | Missing |
|---|---|---|
| `tumor_growth_statistics` (LME4) | residuals, fitted, QQ, random effects, variance components, R² in growth rates, cage chi-square | homoscedasticity test (Breusch-Pagan), autocorrelation (Durbin-Watson on residuals vs time), influence diagnostics (`influence.merMod`), normality of random effects |
| `tumor_growth_statistics` (AUC) | residuals, fitted, QQ from `aov` | Levene's test for variance equality (Welch addresses this but isn't tested), normality test |
| `survival_statistics` | event/total counts, event rates, median survival, separation check, cage distribution | `cox.zph()` (A.1), Schoenfeld residuals, C-index, deviance residuals for influence |
| `bayesian_*` | Rhat, Bulk_ESS, Tail_ESS, pp_check, prior_posterior, trace, residuals_vs_day | divergences (A.2), max_treedepth, E-BFMI, LOO+Pareto-k (A.4), `bayes_R2()` |

### C.1 `bayes_R2()` not exposed
`brms::bayes_R2(model)` returns a posterior distribution of R². For LMM-style models it's the natural Bayesian summary of explained variance. Add one line per Bayesian function:
```r
result$bayes_R2 <- as.data.frame(brms::bayes_R2(model, summary = TRUE))
```

### C.2 Posterior P(effect > 0) is computed nowhere
A first-class advantage of Bayesian analysis over null-hypothesis testing is directional posterior probability: `mean(draws > 0)`. For every treatment contrast we already compute, adding `P_direction` is one line. Replaces the awkward "is the 95% CrI excluding zero?" interpretation with a quantitative posterior statement.

### C.3 ESS / N ratio
`Bulk_ESS = 4000` sounds great until you realise you sampled `n_chains × n_iter = 8000`. The ratio (efficiency) is what matters. Stan recommends ESS/N > 0.1; lower indicates an inefficient parameterisation. Easy to add.

---

## D. Architecture

### D.1 `tumor_growth_statistics.R` is 1,218 LOC in one file
The main function is ~550 LOC with two large mutually-exclusive return paths (`auc` vs `lme4`). Splitting into `tgs_path_lme4()` / `tgs_path_auc()` helpers and moving `tgs_*` helpers into `tgs_helpers.R` would make the file navigable. Same applies to `bayesian_synergy.R` (1,046 LOC) and `bayesian_body_weight.R` (714 LOC).

### D.2 Function signatures with 20+ parameters
`tumor_growth_statistics()` takes 23 arguments; `bayesian_tumor_growth()` takes 24. Consider grouping related parameters into a config helper:
```r
tg_priors(strength = "skeptical", b = NULL, intercept = NULL, sd = NULL, sigma = NULL)
tg_mcmc(chains = 4, warmup = 1000, iter = 500, seed = 42)
tumor_growth_statistics(df, columns, priors = tg_priors(), mcmc = tg_mcmc(), ...)
```
This is a soft recommendation — invasive to existing callers — but would substantially reduce the visual weight of every Bayesian entry point.

**✅ Resolved in v0.4.7** — additive implementation: `tg_priors()` and
`tg_mcmc()` are exported helpers (`R/bayesian_config.R`); `priors` and
`mcmc` are accepted by `bayesian_tumor_growth()`, `bayesian_body_weight()`,
`bayesian_survival()` (priors$sigma → prior_aux mapping), `bayesian_synergy()`,
and `bayesian_dose_response()` (mcmc only — DR's Hill priors are
model-specific). All individual `prior_*` / `n_chains` / etc. arguments
continue to work; the helper just overrides them when supplied. New
callers should prefer the helpers; existing callers keep working with no
changes.

### D.3 Plot generation is intermixed with statistical computation
Many statistical functions return ggplot objects directly. This couples the analysis backend to ggplot2 (a heavy dep) and makes the functions hard to test on a headless CI. Consider returning **data frames** plus thin `plot_*()` helpers that consume them — the package already has `plot_*.R` files; the pattern just isn't fully applied.

**✅ Resolved in v0.4.7** — every `bayesian_*` analysis function now
universally respects `plots = FALSE` (verified — each guards its plot
block with `if (isTRUE(plots))`), and the result list cleanly separates
data fields (`treatment_effects`, `posterior_summary`, …) from plot
fields (`pp_check_plot`, `credible_intervals_plot`, …). Passing
`plots = FALSE` returns the data-only path suitable for headless / CI
pipelines, satisfying the original concern. Pattern documented in
`bayesian_tumor_growth()` via a new `@section Separating analysis from
visualization`. The Shiny dashboard already uses this pattern — it
passes `plots = FALSE` and rebuilds plots reactively from the data.

---

## E. Recommended Additional Functionality

### E.1 `cmdstanr` backend option
RStan is the default; `cmdstanr` (a CmdStan wrapper) is 3–10× faster for compilation, has better diagnostic reporting, and is the actively-maintained Stan interface. Add `backend = c("rstan", "cmdstanr")` to all `bayesian_*` functions and pass to `brms::brm(backend = ...)`. On the VPS this would meaningfully reduce the 3–12 min fit time.

### E.2 Concordance (C-index) for survival
`survival::concordance(cox_model)$concordance` gives the C-index — the survival analogue of AUC-ROC. Should be reported in every `survival_statistics` result.

### E.3 Per-animal posterior growth rates
`bayesian_tumor_growth()` currently returns per-animal growth rates from **OLS** on log-volumes, not from the brms model itself (documented as such, line 119). Extracting random-slope posterior draws (when `random_effects_specification = "slope"`) would give per-animal posterior distributions, including credible intervals.

### E.4 Bootstrap CIs for AUC treatment effects
The AUC path uses Welch's t-tests on per-animal AUCs and reports parametric CIs. Per-animal AUC is itself a derived statistic with its own uncertainty (especially when extrapolated). Bootstrap CIs would be more honest.

### E.5 Power analysis: surface effect-size scale used
`apriori_power_analysis()` uses Cohen's d on the **modelling scale** (e.g. log-volume), not on the raw response scale. This is the correct choice statistically but trips up users who specify "d = 0.5 means a 0.5 mm³ difference". Adding a clear note in the result describing the d-units would prevent silent misuse.

### E.6 Posterior predictive interval coverage
A standard check: simulate from the posterior predictive distribution and compute the empirical coverage of the 50%, 80%, 95% intervals against held-out data. If coverage is far from nominal, the model is mis-specified. `posterior::summarise_draws()` makes this easy.

---

## F. Status Summary — Round 2

| ID | Issue | Severity | File | Status |
|---|---|---|---|---|
| A.1 | No `cox.zph()` proportional hazards check | Critical | `survival_statistics.R` | ✅ Fixed v0.4.5 |
| A.2 | No NUTS divergences / max_treedepth / E-BFMI | Critical | all `bayesian_*.R` | ✅ Fixed v0.4.5 (`make_nuts_diagnostics`) |
| A.3 | `auc_method` parameter silently ignored | Critical | `tumor_growth_statistics.R` | ✅ Fixed v0.4.5 (removed) |
| A.4 | No LOO-CV / Pareto-k / WAIC | Major | all `bayesian_*.R` | ✅ Fixed v0.4.5 (`bayes_loo`) |
| B.1 | Extrapolation count always 0 or 1 | Major | `tumor_growth_statistics.R` | ✅ Fixed v0.4.5 |
| B.2 | Magic 1.96 for Cox CI | Minor | `survival_statistics.R` | ✅ Fixed v0.4.5 |
| B.3 | `tgs_handle_necrosis` misplaced | Minor | `tumor_growth_statistics.R` | Retracted (H.1) |
| B.4 | `bayes_prior_params` missing default | Minor | `utils_bayes.R` | ✅ Fixed v0.4.5 |
| C.1 | No `bayes_R2()` | Major | all `bayesian_*.R` | ✅ Fixed v0.4.5 (`bayes_r2_summary`) |
| C.2 | No posterior P(effect > 0) | Major | all `bayesian_*.R` | ✅ Fixed v0.4.5 (`emm_p_direction` for TG/BW; survival/DR open) |
| C.3 | No ESS/N efficiency ratio | Minor | `utils_bayes.R` | ✅ Fixed v0.4.5 |
| D.1 | 1,000+ LOC files | Architecture | multiple | Partial v0.4.6 (`tgs_path_auc` extracted) |
| D.2 | 20+ parameter signatures | Architecture | multiple | ✅ Fixed v0.4.7 (additive `tg_priors()` / `tg_mcmc()` config helpers wired into TG / BW / Survival / Synergy / DR) |
| D.3 | ggplot generation inside stat functions | Architecture | multiple | ✅ Fixed v0.4.7 (every Bayesian function already guards plot generation with `if (isTRUE(plots))`; pattern documented in `bayesian_tumor_growth()` @section) |
| E.1 | Add cmdstanr backend option | Enhancement | all `bayesian_*.R` | ✅ Fixed v0.4.6 |
| E.2 | Concordance / C-index | Enhancement | `survival_statistics.R` | ✅ Fixed v0.4.5 |
| E.3 | Posterior growth rates from brms model | Enhancement | `bayesian_tumor_growth.R` | ✅ Fixed v0.4.6 |
| E.4 | Bootstrap CIs for AUC | Enhancement | `tumor_growth_statistics.R` | ✅ Fixed v0.4.6 |
| E.5 | Document effect-size scale | Enhancement | `apriori_power_analysis.R` | ✅ Fixed v0.4.5 |
| E.6 | Posterior predictive coverage | Enhancement | all `bayesian_*.R` | ✅ Fixed v0.4.6 |

---

## G. Deep Audit Findings (added 2026-05-30, files read line-by-line)

The user requested deeper reads of `bayesian_synergy.R`, the dose-response stack, body weight + TWM, and the power-analysis trio.

### G.1 `suppressWarnings(brms::brm(...))` in `bayesian_synergy` — **CRITICAL**
**File:** `R/bayesian_synergy.R` lines 327, 829

Both `bayesian_synergy()` and `bayesian_synergy_over_time()` wrap their `brms::brm()` call in `suppressWarnings()`. Stan emits **warnings** for:
- Divergent transitions (sampling pathology — geometry the sampler cannot integrate accurately)
- Max-treedepth hits (efficiency degradation)
- Rhat above the package's threshold
- Low ESS

All four are silenced. The function then reports `Converged = (Rhat <= 1.01)` with no indication anything went wrong. A model with 500 divergences and `Rhat = 1.00` will pass as "converged". For comparison, `bayesian_tumor_growth()` (line 314) does **not** suppress warnings.

**Fix:** Remove the `suppressWarnings()` wrapper, or replace with `withCallingHandlers()` that captures warnings into a list and exposes them in `mcmc_diagnostics`. Wrapping a Bayesian fit in `suppressWarnings()` is essentially never the right move.

### G.2 Dose-response model selection labels are misleading — **MAJOR**
**File:** `R/dose_response_statistics.R` lines 333–353

```r
dr_model_decr <- drc::drm(... fct = drc::LL.4(...))  # 4-param log-logistic
dr_model_incr <- drc::drm(... fct = drc::LL.5(...))  # 5-param (adds asymmetry)
if (model_aic_decr < model_aic_incr) {
  model_type <- "inhibition"
} else {
  model_type <- "stimulation"
}
statistics$dr_model_type <- model_type
```
The variable names (`decr` / `incr`) and the `model_type` labels (`"inhibition"` / `"stimulation"`) imply directional inference, but **neither LL.4 nor LL.5 determines direction** — both fit either direction via the Slope sign. The selection is between a **symmetric** 4-parameter and an **asymmetric** 5-parameter log-logistic. Reporting `model_type = "stimulation"` to a user who selected the LL.5 because their tumor-growth data happens to be a slightly asymmetric inhibition curve is actively wrong.

**Fix:** Rename to `dr_model_4p` / `dr_model_5p` and `model_type = "symmetric"` / `"asymmetric"`. Derive direction independently from `sign(coef(dr_model)["b:(Intercept)"])` (Slope parameter).

### G.3 Bayesian dose-response is structurally inhibition-only — **MAJOR (or document loudly)**
**File:** `R/bayesian_dose_response.R` line 288

```r
brms_formula <- brms::bf(
  TGI ~ inv_logit(logEmax) / (1 + (exp(logEC50) / Dose)^exp(logHill)),
  logEmax ~ 1, logEC50 ~ 1, logHill ~ 1, nl = TRUE
)
```
- `inv_logit(logEmax)` constrains Emax ∈ [0, 1]
- `exp(logHill)` constrains Hill > 0 → inhibitory direction only

If a dataset shows a stimulatory dose-response, the model cannot represent it — the fit will be poor with no clear signal as to why. Either add a `direction = c("inhibitory", "stimulatory")` argument that inverts the formula, or document the inhibition-only assumption with a prominent warning in `@details` and validate the data direction at call time.

### G.4 `bayesian_synergy` returns fewer diagnostic plots than other Bayesian functions — **MAJOR (consistency)**
**File:** `R/bayesian_synergy.R`

The function returns `synergy_plot` and `posterior_dist_plot` (Bliss / Loewe metric densities), but **not** the four standard plots every other Bayesian function returns:

| Plot | tumor_growth | body_weight | survival | dose_response | **synergy** | TWM |
|---|---|---|---|---|---|---|
| `pp_check_plot` | ✓ | ✓ | ✓ | ✓ | ✗ | ✗ |
| `prior_posterior_plot` | ✓ | ✓ | ✓ | ✓ | ✗ | ✗ |
| `mcmc_trace_plot` | ✓ | ✓ | ✓ | ✓ | ✗ | ✗ |
| `posterior_dist_plot` (treatment params) | ✓ | ✓ | ✓ | ✓ | ✗ (reused for metrics) | ✗ |

The dashboard tabs for these in synergy and TWM end up empty. **Fix:** mirror the `bayesian_tumor_growth()` plot block in both.

### G.5 `bayesian_therapeutic_window` has *no* standard Bayesian diagnostic plots — **MAJOR**
**File:** `R/bayesian_therapeutic_window.R`

A grep for `pp_check|prior_posterior|mcmc_trace|bayes_R2|loo(` returned **zero matches** in the entire file. TWM is the most complex Bayesian model in the package (combines TG and BW posteriors), and it ships with zero standard diagnostic plots. **Fix:** add pp_check, prior_posterior, trace, and bayes_R2.

### G.6 `bayesian_synergy_over_time` duplicates ~300 LOC of `bayesian_synergy` — Architecture
**File:** `R/bayesian_synergy.R`

The two exported functions share data prep, transform handling, cage setup, prior spec, and model fitting almost verbatim. Extract a `bs_fit_synergy_model(df, ..., prior_str, ...)` helper.

### G.7 `analyze_polynomial_trends` assumes equally-spaced doses — **MAJOR (silent wrong answer)**
**File:** `R/dose_response_statistics.R` lines 459–509

```r
analysis_data$dose_factor <- factor(analysis_data[[dose_column]],
                                    levels = sort(unique(analysis_data[[dose_column]])))
stats::contrasts(analysis_data$dose_factor) <- stats::contr.poly(levels(analysis_data$dose_factor))
poly_model <- stats::lm(... ~ dose_factor)
```
`stats::contr.poly()` returns orthogonal polynomial contrasts that are correct **only when factor levels are equally spaced** (it generates contrasts for indices 1, 2, 3, ...). Dose-response experiments routinely use unequally-spaced doses (e.g. 0, 10, 30, 100 mg/kg) — the linear / quadratic / cubic decomposition reported in `linear_trend_pvalue`, `quadratic_trend_pvalue`, `cubic_trend_pvalue` is then **not** the orthogonal decomposition of the dose effect on the actual dose scale.

**Fix:** Use `contr.poly(n, scores = sort(unique(numeric_doses)))` to build contrasts from real dose values, or switch to a continuous-dose polynomial regression: `lm(Volume ~ poly(Dose, 3))`.

### G.8 `analyze_growth_rate` zero-handling diverges from main flow — MINOR (inconsistency)
**File:** `R/dose_response_statistics.R` line 418

`mutate(log_volume = log1p(Volume))` in the growth-rate helper, but the main analysis uses the `log(min/2)` pattern. Pick one across the package.

### G.9 Hill prior centred on `log(median(non_zero_doses))` — design note (good practice)
**File:** `R/bayesian_dose_response.R` line 272

```r
brms::prior_string(
  paste0("normal(", round(log_median_dose, 3), ", ", ec50_sd, ")"),
  nlpar = "logEC50"
)
```
Anchoring the log-EC50 prior at the log of the median observed dose is the right call for a data-aware weakly-informative prior. Worth keeping. Document this in the prior_strength docstring so users know.

### G.10 Power-trio + `analyze_body_weight` — spot-checked, no new findings
**Files:** `R/apriori_power_analysis.R` (243 LOC), `R/apriori_power_simulation.R` (238 LOC), `R/bayesian_power_analysis.R` (292 LOC), `R/analyze_body_weight.R` (202 LOC)

Read function signatures, validation guards, and a few key chunks. All have explicit `stop()` validations for required arguments and document direction conventions (e.g. `treatment_effect >= 0` = inhibition). The Round 1 review covered items 2.1, 2.2, 2.3, 3.5, 3.7 in these files; all remain resolved. No net-new findings to add here at this depth. If you want a true line-by-line audit of these, say so and I'll do another pass.

### G.11 `bayesian_synergy` Loewe denominator floor — verified resolved
**File:** `R/bayesian_synergy.R` line 413

Round 1 item B3.1 flagged the Loewe denominator floor (`1e-6`) as arbitrary and undocumented. At v0.3.6:
```r
fe_max   <- max(fe_combo, na.rm = TRUE)
fe_floor <- max(fe_max * 1e-4, 1e-4)
floor_applied <- any(fe_combo < fe_floor)
```
The floor is now relative to the maximum observed FE_combo (with an absolute lower bound), and `floor_applied` is returned in `loewe_summary` so the dashboard can flag when it kicked in. **Resolved.**

### G.12 Round 2 summary table update

Add to the table in section F:

| ID | Issue | Severity | File |
|---|---|---|---|
| G.1 | `suppressWarnings()` around `brms::brm()` | Critical | `bayesian_synergy.R` | ✅ Fixed v0.4.5 |
| G.2 | DR model labels misleading (`decr`/`incr` = `inhibition`/`stimulation`) | Major | `dose_response_statistics.R` | ✅ Fixed v0.4.5 (symmetric/asymmetric + independent direction) |
| G.3 | Bayesian DR inhibition-only by construction | Major | `bayesian_dose_response.R` | ✅ Fixed v0.4.5 (documented + data-direction warning) |
| G.4 | `bayesian_synergy` missing 4 standard diagnostic plots | Major | `bayesian_synergy.R` | ✅ Fixed v0.4.5 |
| G.5 | `bayesian_therapeutic_window` missing **all** standard diagnostic plots | Major | `bayesian_therapeutic_window.R` | ✅ Fixed v0.4.5 (aliased from input models) |
| G.6 | `bayesian_synergy_over_time` duplicates `bayesian_synergy` | Architecture | `bayesian_synergy.R` | ✅ Fixed v0.4.6 (`bs_fit_synergy_model` helper) |
| G.7 | `analyze_polynomial_trends` assumes equally-spaced doses | Major | `dose_response_statistics.R` | ✅ Fixed v0.4.5 |
| G.8 | `log1p` vs `log(min/2)` inconsistency | Minor | `dose_response_statistics.R` | ✅ Fixed v0.4.5 |
| G.9 | EC50 prior centred on median dose | (Good practice — document) | `bayesian_dose_response.R` | ✅ Fixed v0.4.5 |

---

## H. Corrections to this review

### H.1 B.3 was wrong — retract
The earlier item B.3 claimed `tgs_handle_necrosis()` lives in `R/tumor_growth_statistics.R` and should be moved to `R/utils_necrosis.R`. That's not the case: `tgs_handle_necrosis()` is **already** defined in `R/utils_necrosis.R` (line 29) and is called from both `tumor_growth_statistics.R` and `bayesian_tumor_growth.R`. Treat B.3 as not an issue.

## I. Final-sweep additions

### I.1 Bliss / Loewe formulas duplicated between frequentist and Bayesian synergy
**Files:** `R/analyze_drug_synergy.R` lines ~150–200, `R/bayesian_synergy.R` lines ~392–435

The Bliss-independence and Loewe-CI formulas (`fe_a + fe_b - fe_a * fe_b`, `min(fe_a + fe_b, 1) / fe_combo`, thresholds 0.85 / 1.15 for synergy / additivity / antagonism) appear verbatim in `analyze_drug_synergy()` (scalar form, on point estimates) and `bayesian_synergy()` (vectorised over posterior draws). Extract to `synergy_bliss_excess()` / `synergy_loewe_ci()` helpers — both forms work elementwise on numeric vectors, so a single implementation can serve both call sites.

### I.2 `therapeutic_window_metric()` — `noise_floor = 1.0%` is a magic number — MINOR
**File:** `R/therapeutic_window_metric.R` lines 17, 100–103

The `noise_floor` argument controls the threshold below which `TWM = abs(TGI)` (instead of `TGI / weight_loss%`). Default is 1.0 — i.e. group mean per-mouse max weight loss must exceed 1% before the ratio kicks in. The rationale (avoiding division by near-zero weight loss) is sound, but the choice of 1% is undocumented. Either (a) cite the empirical / clinical basis for 1%, or (b) document that the parameter is exposed and let users tune it for their experiment.

### I.3 `tumor_growth_statistics` `auc_method` arg ignored — A.3 confirmed
The final sweep confirmed: `R/tumor_auc_analysis.R` (the standalone AUC function) properly implements both `"trapezoidal"` and `"last_observation"` (LOCF) at line 202. But `R/tumor_growth_statistics.R` exposes `auc_method` and then calls `calculate_auc()` from `utils_auc.R`, which is trapezoidal-only. The two AUC implementations are split across files and the LME4 path's AUC branch can't reach the LOCF logic. A.3's recommendation (plumb or remove) stands.

---

## J. Deep-read pass 2 — every remaining file (2026-05-30)

The user requested a line-by-line read of files I had only sampled. This section documents net-new findings beyond Section G.

### J.1 `bayesian_therapeutic_window` — draw-pairing assumes independence
**File:** `R/bayesian_therapeutic_window.R` lines 52–54, 238–244

Posterior draws from `bayesian_tumor_growth()` and `bayesian_body_weight()` (independently fitted) are paired draw-by-draw to propagate uncertainty through TWM = TGI / |WL%|. The docstring already documents this as an independence assumption. Worth flagging: if TG and BW models share a residual structure (e.g. an animal that did poorly on both) the marginal posteriors will be correlated, but the paired draws treat them as independent — TWM CrIs will be too narrow or too wide depending on the sign of that correlation. A joint multivariate model (single `brms::brm()` with two responses via `mvbind()`) would resolve this; documenting the limitation in `@details` would be the minimal fix.

### J.2 `bayesian_therapeutic_window` — TWM=1 plot isoline is an approximation
**File:** `R/bayesian_therapeutic_window.R` lines 361–367

```r
ggplot2::geom_abline(slope = -1/100, intercept = noise_floor/100, ...)
```
The exact TWM=1 isoline is piecewise: horizontal at `y = noise_floor/100` for `|x| ≤ noise_floor`, linear `y = |x|/100` outside. The single line `y = (-x + noise_floor)/100` approximates this and is visually fine but not the strict isoline. Minor — document or replace with a piecewise polygon.

### J.3 `plot_combination_index` retains the multiplicative-annotation bug — **MAJOR**
**File:** `R/analyze_drug_synergy_over_time.R` lines 419–423

Round 1 item 3.9 fixed `plot_synergy_trend()` to use additive annotation offsets so labels render correctly when `Time_Point` doesn't start at 0. The sibling `plot_combination_index()` in the same file was missed:
```r
ggplot2::annotate("text", x = max(synergy_summary$Time_Point) * 0.15, ...)
```
If the study starts at e.g. day 7 and ends at day 14, `max * 0.15 = 2.1` — outside the plot area. Apply the same `tp_lo + tp_span * 0.05` pattern as in `plot_synergy_trend()`.

### J.4 `apriori_power_simulation` — `baseline_sd` is a ghost parameter
**File:** `R/apriori_power_simulation.R` lines 36–37, 73

```r
#' @param baseline_sd Numeric > 0. SD of baseline volume in mm³ (unused in
#'   simulation; retained for documentation purposes).
```
The argument is in the signature and stored in `params$baseline_sd` but never used in the simulation (variance is captured by `random_intercept_sd` on the log scale). Either remove from the signature, or use it (vary baseline volumes per mouse instead of using a fixed `baseline_volume`). Ghost parameters are landmines — a future contributor will assume it controls something.

### J.5 `bayesian_power_analysis` — no multi-group support — Missing
**File:** `R/bayesian_power_analysis.R` line 130–139

Hardcoded to 2 groups (`Control` + `Treatment`). The frequentist `apriori_power_simulation` accepts `n_groups` and replicates the treatment effect across non-control groups. The Bayesian version should match — common preclinical designs have ≥3 dose / regimen arms.

### J.6 `bayesian_power_analysis` — no random-slope option
**File:** `R/bayesian_power_analysis.R` line 171

Simulation fits `Log_Vol ~ Treatment * Day + (1 | ID)` — random intercept only. The frequentist sibling and `bayesian_tumor_growth()` both expose `random_effects_specification = c("intercept_only", "slope")`. The mismatch means Bayesian power estimates can't be compared like-for-like with the actual modelling pipeline when users elect random slopes.

### J.7 `bayesian_power_analysis` — no null-distribution / type-I-error check
The "success" criterion is `P(β < -δ | y) > target_prob`. Under the null (`treatment_effect = 0`) this should not exceed `1 - target_prob` on average. The function neither asks users to run a null calibration nor includes one internally. A `null_calibration = TRUE` option that re-runs the simulation with `treatment_effect = 0` would let users verify Bayesian "power" estimates aren't simply prior-driven.

### J.8 `me_result` S3 class is defined but not used by analysis functions
**File:** `R/me_result.R` lines 1–22, 119–168

The roxygen for the class says "Every analysis function returns an `me_result` object with at least: analysis_type / data / results / plots / summary / call / timestamp" — but `tumor_growth_statistics()`, `survival_statistics()`, `bayesian_tumor_growth()`, and all the others return **bare lists**, not `me_result` objects. The only function that uses `new_me_result()` in this file is `repeated_measures_anova()`. The class scaffolding is dead code as far as the main analysis surface is concerned.

**Fix:** either (a) refactor the main analysis functions to wrap their result in `new_me_result()` (and update dashboard accessors), or (b) delete `R/me_result.R` and remove the corresponding NAMESPACE exports. The current state misleads readers about the contract.

### J.9 `tumor_doubling_time` doesn't use composite mouse key — MINOR
**File:** `R/me_result.R` lines 194–261

Iterates `unique(df[[id_column]])` rather than `unique(make_mouse_key(...))`. If the same ID exists in multiple cages or treatments (the scenario the composite key was introduced to handle), they'll be conflated. Inconsistent with the rest of the package.

### J.10 `repeated_measures_anova` zero-handling diverges yet again
**File:** `R/me_result.R` line 311

Uses `log(df[[volume_column]] + 1)` (log1p). This is now the **third** zero-handling pattern in the package:
- `tumor_growth_statistics` and `bayesian_tumor_growth`: `log(x); x[x<=0] <- min_positive/2`
- `analyze_growth_rate`: `log1p(x)` (per backend G.8)
- `repeated_measures_anova`: `log(x + 1)` (this finding)

Pick one and apply across the package.

### J.11 `analyze_body_weight` — `cage_column` accepted but ignored — **MAJOR**
**File:** `R/analyze_body_weight.R` lines 14, 30, 78–82, 116–119

```r
has_cage <- !is.null(cage_column) && cage_column %in% names(df)
if (has_cage) wd$Cage <- as.factor(df[[cage_column]])
...
formula_full <- stats::as.formula(paste(response_col, "~", fixed_terms, "+ (1 + Day | ID)"))
```
`Cage` is added to the data frame but **never enters the formula** in either the full or simplified model. This is the same class of bug as Round 1 critical 1.1 (`handle_cage_effects` silently ignored in `tumor_growth_statistics`). Users who supply a cage column expect cage random effects (or warnings if collinear) — they get neither.

**Fix:** add `(1 | Cage)` to the RE structure when `has_cage`, or document that the argument is data-frame–attached only.

### J.12 `analyze_body_weight` — no diagnostic plots returned
The Bayesian counterpart `bayesian_body_weight()` returns `pp_check_plot`, `prior_posterior_plot`, `mcmc_trace_plot`, etc. The frequentist version returns just model + summary_text. Standard residual / QQ / fitted-vs-residual plots should be added for parity and for any LMM the user is running.

### J.13 `therapeutic_window_metric` — `abs(TGI)` masks negative efficacy
**File:** `R/therapeutic_window_metric.R` lines 102–103

```r
twm$TWM <- ifelse(twm$Mean_Pct_Weight_Loss <= noise_floor,
                  abs(twm$TGI),
                  abs(twm$TGI) / twm$Mean_Pct_Weight_Loss)
```
If a drug **accelerates** tumor growth (`TGI < 0`), the absolute value makes the safety score look positive — a treatment that enhances disease and causes weight loss would still earn a TWM > 0. Should either clamp `TGI < 0` to 0 (no benefit) or document that TWM is only meaningful when `TGI > 0`.

### J.14 `therapeutic_window_metric` — per-mouse baseline / nadir doesn't use composite key
**File:** `R/therapeutic_window_metric.R` lines 78–87

Aggregates `~ ID + Treatment` for baseline and nadir. If the same numeric ID is reused across cages (within the same Treatment), they collapse. The Bayesian TWM uses `make_mouse_key` correctly; the frequentist sibling doesn't.

### J.15 `total_benefit_area` — division-by-zero protection is partial
**File:** `R/total_benefit_area.R` line 66

`merged$TGI[is.nan(merged$TGI)] <- 0` catches `0/0` but `1 - V/0 = -Inf` (and `1 - V/negative = > 1`) isn't handled. When the control mean volume at some early time-point is 0 (unlikely but possible if implants haven't taken), the AUC will be dominated by ±Inf. Add `is.finite` guard.

### J.16 `total_benefit_area` — unit-mismatched AUCs combined with lambda=1
**File:** `R/total_benefit_area.R` line 103

`Benefit = Efficacy_AUC - lambda * Toxicity_AUC` adds two AUCs with different units (TGI% × days vs Weight-loss% × days). At `lambda = 1`, the function treats 1 TGI-point-day as equivalent to 1 weight-loss-point-day — a clinically arbitrary equivalence. Either (a) document the default trade-off and provide guidance on calibrating `lambda` from clinical context, or (b) normalise both AUCs (e.g. by their group means) before combining.

### J.17 `weight_loss_threshold` — no `cox.zph` and no Firth fallback
**File:** `R/weight_loss_threshold.R` lines 136–145

Fits `coxph(Surv(Time, Event) ~ Treatment)` with no PH check and no Firth-correction fallback (which `survival_statistics()` does have). Time-to-weight-loss is exactly the kind of endpoint where PH violations are common (some treatments cause acute loss then recovery), and small-event-count separation is likely. Backend A.1 applies here too, and a Firth fallback path matching `survival_statistics::fit_survival_model()` would harden it.

### J.18 `efficacy_toxicity_bivariate` — toxicity baseline uses ID-only aggregation
**File:** `R/efficacy_toxicity_bivariate.R` line 67

```r
baseline_w <- stats::aggregate(Net_Weight ~ ID, data = wt, FUN = function(x) x[1])
```
Groups by `ID` only, not `make_mouse_key(Treatment, ID)`. Efficacy in the same function (line 92) **does** use the composite key. Same-file inconsistency: the function effectively assumes IDs are globally unique for the toxicity arm and possibly-shared for the efficacy arm.

### J.19 `calculate_volume` — unknown formula silently defaults to ellipsoid
**File:** `R/calculate_volume.R` lines 110–119

```r
Volume <- switch(formula,
  "modified_ellipsoid" = ...,
  "ellipsoid"          = ...,
  ...
  (length_tmp * width_tmp^2 * pi) / 6  # default catch-all
)
```
A typo (`"ellipsoid_3axes"` instead of `"ellipsoid_3axis"`) silently produces the 2D ellipsoid value with no warning. Replace with `match.arg(formula, ...)` to fail loudly.

### J.20 `calculate_dates` — `in_place = TRUE` still uses `assign()` to parent.frame
**File:** `R/calculate_dates.R` lines 180–186

Round 1 item 3.3 was logged as fixed in `calculate_volume.R` — but the sibling `calculate_dates.R` still has the parent-frame assignment pattern:
```r
if (in_place) {
  parent_frame <- parent.frame()
  df_name <- deparse(substitute(df))
  if (exists(df_name, envir = parent_frame)) {
    assign(df_name, result, envir = parent_frame)
  }
}
```
Inconsistent — `calculate_volume.R` was deprecated to be a no-op; `calculate_dates.R` retains the magic. Either deprecate both or apply both. (The `in_place` argument in `calculate_volume.R` is now a no-op-with-warning; users who actually rely on `in_place = TRUE` in `calculate_dates.R` are unknowingly using a different behaviour.)

### J.21 `data.R` — `my_data` is unrelated to the package purpose
**File:** `R/data.R` lines 23–36

```r
#' Example data
#' 
#' A simple example dataset with x and y coordinates.
"my_data"
```
A generic x/y example dataset bundled alongside oncology-specific synthetic data. Looks like leftover template scaffolding. Either repurpose or delete.

### J.22 Plot files — generally well-structured
**Files:** `R/plot_*.R` (7 files, 1,471 LOC total)

Surveyed via grep. All have proper input validation (`stop()` on missing data frames / columns), warnings on missing groups / colors, and fallbacks (alphabetical ordering, color recycling). No statistical bugs found. The only inherited issue is **J.3** (`plot_combination_index` in `analyze_drug_synergy_over_time.R`).

### J.23 Tests — by file count, not coverage
**Files:** `tests/testthat/` (22 test files)

By file count the package has good test breadth — one file per statistical function plus helpers and master-dataset. Worth tracking line-coverage and branch-coverage (e.g. via `covr::package_coverage()`) to surface untested edge cases. Not actually opened in this audit.

---

## J.X Round 2 final consolidated table

Adds to the totals in Section F + Section G. Open items as of v0.3.6 / 2026-05-30:

| ID | Issue | Severity | File |
|---|---|---|---|
| J.1 | TWM independence assumption between TG and BW posteriors | Minor (document) | `bayesian_therapeutic_window.R` | ✅ Fixed v0.4.5 |
| J.2 | TWM=1 plot isoline is approximate | Minor | `bayesian_therapeutic_window.R` | ✅ Fixed v0.4.5 |
| J.3 | `plot_combination_index` multiplicative-offset bug (Round 1 3.9 partial fix) | Major | `analyze_drug_synergy_over_time.R` | ✅ Fixed v0.4.5 |
| J.4 | `baseline_sd` ghost parameter | Minor | `apriori_power_simulation.R` | ✅ Fixed v0.4.5 (now functional) |
| J.5 | Bayesian power: no multi-group support | Missing | `bayesian_power_analysis.R` | ✅ Fixed v0.4.6 |
| J.6 | Bayesian power: no random-slope option | Missing | `bayesian_power_analysis.R` | ✅ Fixed v0.4.6 |
| J.7 | Bayesian power: no null-distribution / type-I check | Minor | `bayesian_power_analysis.R` | ✅ Fixed v0.4.6 |
| J.8 | `me_result` class defined but not used by main funcs | Architecture | `me_result.R` | ✅ Fixed v0.4.6 (docs corrected to honest scope) |
| J.9 | `tumor_doubling_time` no composite key | Minor | `me_result.R` | ✅ Fixed v0.4.5 |
| J.10 | `repeated_measures_anova` uses third zero-handling pattern | Minor (inconsistency) | `me_result.R` | ✅ Fixed v0.4.5 |
| J.11 | `analyze_body_weight` accepts `cage_column` but ignores it in formula | **Major** | `analyze_body_weight.R` | ✅ Fixed v0.4.5 |
| J.12 | `analyze_body_weight` returns no diagnostic plots | Missing | `analyze_body_weight.R` | ✅ Fixed v0.4.5 |
| J.13 | `therapeutic_window_metric` `abs(TGI)` masks negative efficacy | Minor | `therapeutic_window_metric.R` | ✅ Fixed v0.4.5 |
| J.14 | `therapeutic_window_metric` baseline doesn't use composite key | Minor | `therapeutic_window_metric.R` | ✅ Fixed v0.4.5 |
| J.15 | `total_benefit_area` division-by-zero partial guard | Minor | `total_benefit_area.R` | ✅ Fixed v0.4.5 |
| J.16 | `total_benefit_area` unit-mismatch in benefit score | Minor (document) | `total_benefit_area.R` | ✅ Fixed v0.4.5 |
| J.17 | `weight_loss_threshold` no `cox.zph` / Firth fallback | Major | `weight_loss_threshold.R` | ✅ Fixed v0.4.5 |
| J.18 | `efficacy_toxicity_bivariate` toxicity uses ID-only key | Minor | `efficacy_toxicity_bivariate.R` | ✅ Fixed v0.4.5 |
| J.19 | `calculate_volume` silent default on unknown formula | Minor | `calculate_volume.R` | ✅ Fixed v0.4.5 |
| J.20 | `calculate_dates` `in_place` still uses `assign()` to parent.frame | Minor (inconsistency) | `calculate_dates.R` | ✅ Fixed v0.4.5 (deprecated) |
| J.21 | `my_data` example dataset unrelated to package purpose | Minor | `data.R` | ✅ Fixed v0.4.5 (deleted) |

---

## K. Test suite review (2026-05-30)

**Scope:** all 22 files under `tests/testthat/` (4,498 LOC total, 458 `expect_` calls). Read in full for the largest files; sampled where assertions follow the same pattern.

### K.0 Strengths

1. **`helper-fixtures.R` is excellent** — every generator is `set.seed`'d, ground-truth properties are computed in comments alongside the data ("AUC_LOW_GROWTH = 5250", "Bliss expected FE = 0.70 → combo vol = 150"), and multiple scenarios exist for synergy (additive, synergistic, antagonist). Test fixtures of this quality are rare.
2. **`test-master_dataset.R` is exemplary** — verifies the bundled dataset via **directional / ordering assertions** (`expect_gt(tgi("Drug_A High"), tgi("Drug_A Mid"))`), not exact numerics. Robust to numeric drift, captures the scientific intent.
3. **Bayesian tests cache the fit** via a `local({ ... })` closure over `.cached_result`, avoiding redundant brms compiles across `test_that` blocks. Smart.
4. **All Bayesian test files `skip_if_not_installed("brms")`** — graceful degradation for CI without Stan.
5. **22 test files for ~36 source files** — broad coverage by file count.

---

### K.1 **STALE TESTS — Bayesian TG tests reference an API that no longer exists** — Critical
**File:** `tests/testthat/test-bayesian_tumor_growth.R` lines 60, 66

```r
test_that("bayesian_tumor_growth: model_type_used is 'bayes'", {
  ...
  expect_equal(res$model_type_used, "bayes")   # ← src returns "bayes_tg"
})

required_cols <- c("Group", "Adjusted_Mean", "Lower_CL", "Upper_CL")
  # ← src returns Lower_CrI / Upper_CrI per the Round 1 B1.4 harmonisation
```

Confirmed by reading `R/bayesian_tumor_growth.R`: line 578 returns `"bayes_tg"`, lines 373–374 return `Lower_CrI / Upper_CrI`.

These two tests must fail whenever brms is installed. If they don't, the CI either skips Bayesian tests by policy or tolerates failures — either way the test discipline is broken and the Bayesian path is effectively unchecked. **Fix:** update the assertions to match the current API. Then verify the file actually runs in CI (skip-tracking via `testthat::SkipReporter` or similar).

### K.2 Defensive column-name discovery masks shallow assertions — Major
**Files:** `test-tumor_growth_statistics.R` lines 91–103, 183–189; `test-bayesian_*` similar pattern

```r
contrast_col <- intersect(c("contrast", "Contrast", "comparison"), colnames(pw))[1]
est_col      <- intersect(c("estimate", "Estimate"), colnames(pw))[1]
...
if (!is.na(contrast_col) && !is.na(est_col)) {
  # actual direction assertion here
}
```
The test passes whether or not the column exists — if column names change, the `if` body simply isn't entered. The "test" then asserts nothing. This pattern recurs across many files. **Fix:** put `expect_false(is.na(contrast_col))` before the `if`, so missing columns count as a failure.

### K.3 `suppressWarnings(suppressMessages(...))` wraps almost every fit — Major
**Files:** `test-tumor_growth_statistics.R`, all Bayesian tests, several toxicity tests

Every fit is wrapped in `suppressWarnings(suppressMessages(...))`. This silences:
- `lme4` singular-fit and non-convergence warnings (which are exactly what regression tests should be catching)
- brms divergent-transition / max-treedepth / low-ESS warnings (G.1 and A.2 — silenced here too, double blind)
- `emmeans` "interaction is averaged over" warnings (sometimes statistically meaningful)

If the package starts emitting a new convergence warning because of a real regression, the test suite reports green. **Fix:** capture warnings into a vector with `withCallingHandlers()` and assert that no unexpected warnings appear; or scope `suppressWarnings()` to specific known-benign warning classes.

### K.4 No test verifies that direction-changing parameters actually change output — Major
The Round 1 critical 1.1 ("`handle_cage_effects` and `random_effects_specification` silently ignored") was *exactly* this class of bug. The Round 2 finding A.3 (`auc_method` silently ignored) is the same class. **No test in the suite would catch either**.

Specifically missing:
- `auc_method = "trapezoidal"` vs `"last_observation"` — should produce different AUCs on the same data
- `handle_cage_effects = "include_if_not_collinear"` vs `"always_include"` vs `"never_include"` — fixed-effect coefficient table should differ
- `random_effects_specification = "intercept_only"` vs `"slope"` vs `"none"` — variance components should differ
- `polynomial_degree = 1` vs `2` — number of fixed-effect rows should differ
- `extrapolation_points = 0` vs `>0` — number of rows in growth-curve plot data should differ
- `prior_strength = "skeptical"` vs `"diffuse"` (Bayesian) — posterior SDs should be different (skeptical narrower)
- `random_effects_specification = "slope"` in Bayesian — never tested
- `prior_strength = "manual"` in Bayesian — never tested

A small "parameter sensitivity" test per function (different param → different output) prevents the entire "silent ignore" bug class.

### K.5 No tests would have caught Round 2 findings — see audit-paired list

| Round 2 finding | Test that would catch it |
|---|---|
| A.1 / J.17 no `cox.zph` | Assert `is.null(res$ph_test)` is **false** for any survival result |
| A.2 / G.1 no divergence reporting | Assert `"Divergences"` column in `mcmc_diagnostics`; assert `suppressWarnings()` is not used around brm |
| A.3 `auc_method` ignored | Compare `tumor_growth_statistics(auc_method="trapezoidal")` vs `auc_method="last_observation"` — should differ |
| A.4 no LOO/Pareto-k | Assert `res$loo` exists for Bayesian results |
| B.1 extrapolation count always 0 or 1 | Run `extrapolation_points = 5`, assert `> 1` mice extrapolated |
| C.2 no posterior P(effect > 0) | Assert `"P_direction"` in Bayesian pairwise table |
| G.2 DR labels misleading | Generate clear stimulatory data, assert `model_type == "stimulation"` matches the actual slope sign |
| G.3 Bayesian DR inhibition-only | Fit on stimulatory data, assert posterior recovers it (currently can't) |
| G.7 `analyze_polynomial_trends` unequal-dose | Run with doses 0/1/100, assert linear/quadratic decomposition matches `poly(c(0,1,100), 2)` |
| J.11 `analyze_body_weight` ignores `cage_column` | Fit with and without `cage_column`, assert `VarCorr(model)` differs |
| J.13 TWM `abs(TGI)` masks negative efficacy | Pass synthetic data with negative TGI, assert TWM ≤ 0 |
| J.20 `calculate_dates` parent.frame `assign()` | Already untested |

### K.6 Bayesian convergence assertions are too permissive — Minor
All Bayesian tests use `expect_true(all(diag$Rhat < 1.1))`. The current Stan convention is `Rhat ≤ 1.01` (Vehtari et al. 2021). The permissive bound passes models that have material convergence problems. Tighten to 1.01.

Additionally, **no Bayesian test asserts** ESS thresholds (recommended: `Bulk_ESS > 400`, `Tail_ESS > 400`). This means the test suite green-lights brms fits with ESS = 30 — essentially unusable posteriors.

### K.7 Bayesian tests use `n_iter = 500` per chain — Minor (intentional speed compromise)
2 chains × 500 iter = 1000 draws. Documented as a CI-speed choice. Fine for "does it run / does it converge" but means coverage of slow-mixing scenarios is zero. Worth running a slow CI lane occasionally with `n_iter = 2000`.

### K.8 Fixture duplication — Minor
`test-toxicity_functions.R::make_weight_data()` re-implements what `helper-fixtures.R::make_bw_simple()` already provides (with different parameters but same structure). The toxicity local fixture is used in ~10 toxicity tests; using the shared `make_bw_simple()` instead would centralise fixture maintenance.

### K.9 No tests for plot return values — Minor
Plot functions are exercised indirectly (tests pass `plots = FALSE` to avoid generating them). `test-plot_functions.R` exists but I didn't deep-read; per the grep earlier the package's plot files are structurally clean. Worth confirming the file actually invokes the plot generators with realistic input.

### K.10 No coverage measurement — Architecture
There's no `covr::package_coverage()` baseline. A coverage report would surface exactly which branches are untested (e.g., `prior_strength = "manual"`, `firth_correction = FALSE`, `transform = "sqrt"`, `transform = "none"`, the `model_simplified` fallback path in `analyze_body_weight`, the Firth fallback in `survival_statistics`). Running `covr::codecov()` once and committing the coverage badge would make untested code visible.

**✅ Resolved v0.4.7** — `covr (>= 3.6.0)` added to `Suggests`; a
`coverage.R` script lives at the package root for one-line invocation
(`Rscript coverage.R`). The script excludes Bayesian entry points by
default because a full Stan compile dominates the run. Known caveat:
the first invocation surfaces pre-existing test failures
(`test-post_power_analysis.R` references a function deleted in v0.3.4;
`test-toxicity_functions.R` calls `efficacy_metric = "log_cell_kill"`
which is no longer a valid choice) that block `covr` from producing a
clean summary. Both are stale-test issues tracked under K.11 and need
to be cleaned up first — the infrastructure is in place once they are.

### K.11 No regression tests for prior fixes — Minor (process)
The Round 1 review fixed 25+ items. None of the fixes appear to have an accompanying regression test (e.g., a test for "`tumor_auc_analysis` composite ID uses `_` as separator" that would fire if someone reintroduces the old code). This is the most common reason regressions slip back in. Pattern: for every Round 1 / Round 2 fix, add a test labeled with the issue ID.

### K.12 No tests for the `me_result` class — Minor
The class exists but isn't constructed by any analysis function (J.8). The test file `test-utils_and_me_result.R` exists; I sampled it via grep but didn't deep-read. The class itself isn't exercised by the analysis functions, so even if tested in isolation the coverage is misleading.

---

## K Round-2 final test-suite summary

| ID | Issue | Severity |
|---|---|---|
| K.1 | Stale tests reference old `bayes` / `Lower_CL` API | **Critical** (Bayesian path effectively unchecked) | ✅ Fixed v0.4.5 |
| K.2 | Defensive `if(!is.na(col))` masks shallow assertions | Major | ✅ Fixed v0.4.6 (TGS tests tightened) |
| K.3 | Blanket `suppressWarnings(suppressMessages())` hides real signal | Major | ✅ Fixed v0.4.6 (`capture_warnings()` + `expect_no_unexpected_warnings()` helpers) |
| K.4 | No "parameter actually changes output" tests | Major (same bug class as Round 1 1.1) | ✅ Fixed v0.4.6 (`test-param_sensitivity.R`) |
| K.5 | None of the Round 2 findings would have been caught | Major | Partially addressed (K.1, K.6 fixed; K.4 still open) |
| K.6 | Rhat threshold 1.1 too permissive; no ESS assertions | Minor | ✅ Fixed v0.4.5 |
| K.7 | n_iter = 500 is fast but light | Minor | Open |
| K.8 | Toxicity fixture duplicates `make_bw_simple()` | Minor | Open |
| K.9 | Plot return values not tested | Minor | ✅ Fixed v0.13.0 (diagnostic plot slots asserted) |
| K.10 | No code-coverage measurement | Architecture | ✅ Fixed v0.4.7 (covr added to Suggests; `coverage.R` script written; baseline blocked by pre-existing stale tests under K.11 — fix those first to get a clean run) |
| K.11 | No regression tests for prior Round 1 / Round 2 fixes | Process | ✅ Fixed v0.13.0 |
| K.12 | `me_result` tested in isolation; not exercised end-to-end | Minor | Open |

---

# Review Round 3 (v0.4.14 — 2026-07-29)

**Reviewer:** Claude Code
**Scope:** Fresh statistical-validity audit of the whole analysis surface, independent of Rounds 1–2. Focus areas chosen to be ones the earlier rounds did *not* cover: multiplicity handling, informative dropout / survivor bias, the experimental unit, ratio-statistic uncertainty, prior scaling, and the internal consistency of the three tumour-growth model paths.

## Round-1 / Round-2 status

Most Round 1–2 items verify as genuinely resolved. **Two do not**, and are re-opened below as R3.1 and R3.2 — both are cases where a fix was written but does not take effect at runtime. Both were confirmed by executing the failing code path, not by reading it.

Findings are graded **Critical** (produces a wrong number that a user will act on), **Major** (statistically unsound or systematically biased), **Minor** (correctness-adjacent, inconsistency, or efficiency).

---

## R3-A. Critical

### R3.1 `p_adjust_method` is silently ignored in the `lme4` and `gam` paths — **Critical**
**Files:** `R/tumor_growth_statistics.R:731, 752, 1113`; `R/tgs_gam.R:299-307`

`p_adjust_method` is `match.arg`'d, documented with `"bonferroni"` as the default and described as "Method for p-value adjustment in pairwise comparisons". It is threaded into `tgs_path_auc()` and used there (`R/tgs_path_auc.R:146`). It is **never referenced again** in the `lme4` or `gam` paths — including `model_type = "lme4"`, which is the function default.

What the `lme4` path actually does:

```r
pairwise_comp <- emmeans::contrast(lsmeans_obj, method = contrasts)   # :1113
```

`emmeans::contrast()` defaults `adjust` to `"tukey"` only for `method = "pairwise"`, `"dunnettx"` for `"trt.vs.ctrl"`, and **`"none"` for a user-supplied list of contrast coefficients** — which is exactly what `contrasts` is here. Verified by execution: a 4-group LMM returns three vs-reference p-values with no adjustment and no "P value adjustment" footnote.

The `gam` path (`tgs_gam_pairwise()`) hardcodes `method = "trt.vs.ctrl", by = time_column`, so it applies Dunnett *within each of the five quantile days* and nothing across them — again independent of `p_adjust_method`.

Consequences:
- The documented default (`bonferroni`) is never applied on the default model path. A user who reads the signature and reports "Bonferroni-adjusted" in a methods section is reporting something the software did not do.
- The three model paths adjust over three different families: `lme4` → none (k−1 contrasts); `gam` → Dunnett within-day, nothing across 5 correlated days; `auc` → `p_adjust_method` over all k(k−1)/2 pairs. The same dataset gives three different multiplicity regimes depending on `model_type`.
- The dashboard does not expose `p_adjust_method` at all (grep across `mouseExperimentDashboard/R/` returns no input binding), so the argument is unreachable from the UI and inert on the default backend path — it is effectively dead except for direct `model_type = "auc"` callers.

This is the third instance of the same bug class (Round 1 §1.1 `handle_cage_effects`; Round 2 §A.3 `auc_method`; Round 2 §J.11 `cage_column`). The parameter-sensitivity tests added in v0.4.6 (`test-param_sensitivity.R`, closing K.4) did not include `p_adjust_method` and so did not catch it.

**Fix:** pass `adjust = p_adjust_method` into the `emmeans::contrast()` calls in both paths. For the GAM path also decide whether the family is per-day or across all (day × contrast) cells and adjust accordingly. Add `p_adjust_method` to `test-param_sensitivity.R`.

**Open question for the maintainer:** what should the canonical comparison family be — vs-reference only (Dunnett), or all pairs (Tukey)? The three paths currently disagree with each other *and* with the dashboard (see dashboard review R3.D1).

---

### R3.2 Round 1 §2.8 is not actually fixed — every pairwise log-rank silently falls back to the omnibus p-value — **Critical**
**File:** `R/survival_statistics.R:487-497`

Round 1 §2.8 replaced the single omnibus log-rank p-value with per-group pairwise tests. The replacement code cannot run:

```r
# in survival_statistics():
surv_obj    <- survival::Surv(df[[time_column]], df[[censor_column]])   # length = nrow(df)
cox_formula <- stats::as.formula(paste("surv_obj ~", treatment_column))
...
# in fit_survival_model(), logrank branch:
pair_data <- df[df[[treatment_column]] %in% c(reference_group, grp), ]
pair_p <- tryCatch({
  pair_diff <- survival::survdiff(cox_formula, data = pair_data)        # :493
  1 - stats::pchisq(pair_diff$chisq, df = 1L)
}, error = function(e) omnibus_p)                                       # :495
```

`surv_obj` is not a column of `pair_data`, so `model.frame()` resolves it from `environment(cox_formula)` — the full-length object — while `Treatment` comes from the subset. Reproduced directly:

```
ERROR (falls back to omnibus p): variable lengths differ (found for 'Treatment')
```

Because the `tryCatch` handler returns `omnibus_p`, the failure is invisible and **the function reproduces the exact behaviour §2.8 was written to eliminate**: one omnibus p-value stamped onto every non-reference row, presented as a per-group comparison.

The sibling Firth-convergence fallback at `:426-432` builds its formula correctly (`Surv(time_col, censor_col) ~ treatment_col` as a string), which is why that path works and this one does not.

**Fix:** build the formula from column names inside the loop, as the Firth branch does, and do not swallow the error into a silent fallback:

```r
pair_formula <- stats::as.formula(
  paste0("survival::Surv(", time_column, ", ", censor_column, ") ~ ", treatment_column)
)
pair_diff <- survival::survdiff(pair_formula, data = pair_data)
```

Add a regression test that asserts the non-reference p-values are **not** all identical when the groups genuinely differ.

---

### R3.3 AUC is integrated over each mouse's own follow-up window — unequal dropout makes the groups non-comparable — **Critical**
**Files:** `R/tumor_growth_statistics.R:481-575` (`tgs_compute_auc`), `R/tgs_path_auc.R:55-126`

`calculate_auc()` integrates from each subject's first to last observed day. `tgs_compute_auc()` records `First_Day` and `Last_Day` per mouse — and then **never uses them**. `tgs_path_auc()` feeds the raw AUCs straight into `aov(AUC ~ Treatment)` and Welch t-tests.

In a preclinical oncology study the follow-up window is not a nuisance — it is an outcome. Control animals reach the IACUC volume limit first and are euthanised; treated animals survive longer. So the control group's AUC is integrated over a *shorter* interval than the treated group's. Because the integrand is a growing quantity, extending the window always adds area. A well-tolerated, genuinely efficacious treatment can therefore accumulate a **larger** AUC than control purely because its animals lived longer, reversing the sign of the estimated effect.

Nothing in the code path detects, corrects, or warns about this. `Extrapolated` and `NumPoints` are carried through to the output table but are not used in the analysis either.

**Fix (pick one and document it):**
1. **Common window (recommended default):** integrate every mouse over `[min_day, T*]` where `T*` is the largest day at which all groups still have data, and report `T*` and the number of animals truncated.
2. **Normalise:** report AUC / (Last_Day − First_Day) (mean volume over follow-up) so the metric is duration-free.
3. **At minimum:** warn when the between-group range of `Last_Day` exceeds some fraction of the study length, and surface per-group median follow-up alongside the AUC table.

Note that the same window is what `extrapolation_points` was presumably meant to paper over — see R3.9 for why that is not an acceptable substitute.

---

### R3.4 `analyze_body_weight(model_type = "gam")` always returns an empty EMM table — **Critical**
**File:** `R/analyze_body_weight.R:120-206`, esp. `:161-168`

v0.4.11 fixed the tumour-growth GAM path by patching the `gamm4` `$gam` stub before handing it to `emmeans` — the stub's class vector lacks `"glm"`/`"lm"` and its `$call` is `NULL`, and without both `emmeans::recover_data.gam` rejects it. That patch lives in `tgs_fit_gamm4_model()` (`R/tgs_gam.R:157-165`).

`analyze_body_weight()` does **not** call `tgs_fit_gamm4_model()`. It fits `gamm4::gamm4()` inline (`:150-159`) and calls `emmeans` on the unpatched stub:

```r
emm <- tryCatch({
  em <- emmeans::emmeans(gam_fit$gam, ~ Treatment, at = list(Day = mean(wd$Day)))
  as.data.frame(em)
}, error = function(e) NULL)          # :167 — swallows the known failure
```

So the body-weight GAM path hits the exact error v0.4.11 diagnosed, the `tryCatch` converts it to `NULL`, and `emmeans_table` comes back empty with no message. The dashboard's Toxicity GAM results panel renders nothing and the user has no way to tell whether that means "no effect" or "the call failed".

Compounding this, the roxygen on `tgs_fit_gamm4_model()` (`R/tgs_gam.R:6-7`) states it is "used by `tumor_growth_statistics()` **and `analyze_body_weight()`**". It is not — `grep` finds exactly one call site, in `tumor_growth_statistics.R:851`.

**Fix:** route `analyze_body_weight()`'s GAM path through `tgs_fit_gamm4_model()` (it already accepts a generic `response_column`, which is why it was written that way), deleting the duplicated inline fit. Correct the roxygen either way. Replace the bare `error = function(e) NULL` with something that records the message.

---

## R3-B. Major — statistical validity

### R3.5 Survivor bias in every endpoint-day TGI — **Major**
**Files:** `R/therapeutic_window_metric.R:77-84`, `R/analyze_drug_synergy.R:128-143`, `R/weight_corrected_tgi.R:83-96`, `R/efficacy_toxicity_bivariate.R:93-114`, `R/analyze_drug_synergy_over_time.R:160`

The shared idiom:

```r
max_day <- max(wd$Day, na.rm = TRUE)
final   <- wd[wd$Day == max_day, ]
ctrl_mean_vol <- mean(final$Volume[final$Treatment == reference_group], na.rm = TRUE)
```

Only animals still on study at the global last day contribute. Since animals leave the study *because their tumours got large*, conditioning on survival to `max_day` selects the slowest-growing animals in every group — and most severely in the control group, which loses animals earliest. `ctrl_mean_vol` is therefore biased downward, and every TGI computed against it is biased **downward** (efficacy understated). In the limit where no control animal reaches `max_day`, `ctrl_mean_vol` is `NaN` and every TGI silently becomes `NaN`.

`R/efficacy_toxicity_bivariate.R:114` has an additional failure mode: `final_vol <- sub$Volume[sub$Day == max_day]` yields `numeric(0)` for any animal that dropped out, which will either error or drop the row depending on how it is consumed downstream.

v0.4.14 fixed precisely this in `bayesian_dose_response()` — "when `endpoint_day` is NULL, take each mouse's last observation (grouped by `id_column`, filter on per-mouse max day)". That fix was not propagated to the five frequentist siblings, and the frequentist functions do not even expose an `endpoint_day` argument.

**Fix:** add an `endpoint_day = NULL` argument to each, with the v0.4.14 semantics (per-mouse last observation when `NULL`), and report per-group *n* at the endpoint alongside every TGI so the reader can see how much of each group survived to contribute.

---

### R3.6 TGI is a ratio statistic and its denominator uncertainty is never propagated — **Major**
**Files:** all TGI consumers, including `R/bayesian_dose_response.R:250-263`

Everywhere in the package, TGI is `1 − V_treated / mean(V_control)`. The denominator is an estimate with its own sampling error, and it is treated as a known constant in every downstream calculation. Two consequences:

1. **Understated uncertainty.** In `bayesian_dose_response()`, every per-animal `TGI` row shares the same plug-in `ctrl_mean` (`:250`), so the observations handed to `brms` are mutually correlated through a source of variation the model does not see. The posterior credible intervals on `Emax`, `EC50`, and `Hill` are consequently too narrow — the Bayesian machinery propagates uncertainty faithfully through everything *except* the one quantity that was silently fixed before the model saw the data.
2. **Arithmetic vs geometric mean inconsistency.** `mean(V_control)` is the arithmetic mean of a right-skewed, approximately log-normal quantity. Every other part of the package models `log(Volume)` — i.e. it assumes the *geometric* mean is the meaningful centre. Using the arithmetic mean in the TGI denominator and the geometric mean in the LMM means the two headline numbers in a report are not describing the same population parameter.

**Fix:** for `bayesian_dose_response()`, model volume directly with the control arm as a group and derive TGI as a posterior transform, so the denominator's uncertainty is inside the model. For the frequentist TGI functions, at minimum add a bootstrap CI (resample animals within group, recompute TGI) and state which mean is used. Pick geometric or arithmetic package-wide and document the choice.

---

### R3.7 `analyze_drug_synergy()` classifies synergy from point estimates with no uncertainty at all — **Major**
**File:** `R/analyze_drug_synergy.R:141-200`

The function reduces each arm to a single group mean, forms three scalar TGIs, and then makes a categorical scientific call from hard-coded thresholds:

```r
if (bliss_difference > 0.1 && loewe_difference > 0.1)  "Strong Synergy"
...
if (ci_value < 0.85)  "Synergistic"   else if (ci_value < 1.15)  "Additive"
```

There is no standard error, no confidence interval, and no test anywhere in the frequentist synergy path. With the group sizes typical of these studies (n = 8–10), the sampling SD of a single TGI is easily 10 percentage points, so `bliss_difference` crossing 0.1 is well within noise. The function will label noise "Strong Synergy" with complete confidence, and the returned `$bliss_independence$synergy` is a bare logical (`bliss_difference > 0`) with no qualification.

Two further defects in the same block:
- `tapply(analysis_data[[volume_column]], analysis_data[[treatment_column]], mean)` (`:132`) uses the default `na.rm = FALSE`; a single missing volume at the evaluation day makes that group's mean `NA` and silently `NA`s every derived quantity.
- `group_means[control_name]` (`:135`) returns `NA` rather than erroring when the named group is absent.

`bayesian_synergy()` does this correctly (draw-wise Bliss/Loewe with credible intervals). The frequentist entry point should either gain a bootstrap CI on `bliss_difference` and `ci_value`, or its documentation should state prominently that it returns descriptive point estimates only and direct inferential use to `bayesian_synergy()`.

---

### R3.8 Bayesian priors are neither per-coefficient nor scaled to the response — **Major**
**Files:** `R/bayesian_tumor_growth.R:364-372`, `R/utils_bayes.R` (`bayes_prior_params`), and the same pattern in BW / survival / synergy

```r
selected_priors <- c(
  brms::prior_string(paste0("normal(0, ", b_sd,       ")"), class = "b"),
  brms::prior_string(paste0("normal(0, ", b_sd * 2.5, ")"), class = "Intercept"),
  ...
)
```

**(a) One prior for coefficients on incommensurable scales.** `class = "b"` applies a single `normal(0, b_sd)` to *every* fixed effect in `Volume ~ Treatment * Day`: the Treatment main effects (differences in log-volume, plausibly ±0.5), the `Day` slope (log-growth per day, ~0.10–0.25), and the `Treatment:Day` interactions (differences in growth rate, ~0.01–0.08). Under the default `prior_strength = "skeptical"` (`b_sd = 0.25`), the prior is meaningfully informative on the Treatment main effect but effectively flat on the interaction — which is the parameter the whole analysis exists to estimate. The prior-strength ladder does not do what its name promises: **"skeptical" is not skeptical about the treatment effect.**

**(b) The Intercept prior ignores the response scale.** With `skeptical`, the Intercept prior is `normal(0, 0.625)`. For the package's own `master_synthetic_data`, volumes span 9.6–4217 mm³, so log-volume spans 2.26–8.35 and the centred intercept sits near 5.5 — about **nine prior SDs** from the prior mean. brms's own default (`student_t(3, median(y), 2.5 * mad(y))`) is data-scaled for exactly this reason. With a few hundred observations the likelihood dominates and the point estimate survives, but: the prior predictive distribution is nonsense (tumours of ~1 mm³), `prior_posterior_plot` — the package's own prior-sensitivity tool — will show extreme prior/data conflict on every real dataset, and on a small pilot the shrinkage is not negligible.

**Fix:** scale the Intercept prior to the data (`normal(median(y), 2.5 * mad(y))` or leave brms's default in place), and set the `class = "b"` priors per coefficient — at minimum split the interaction terms from the main effects via `coef = `. Document the units each prior is expressed in. Re-tune the skeptical/weakly-informative/informative/diffuse ladder against the interaction scale, since that is the estimand.

**Open question:** what volume units do your real uploads use — mm³ (as in `master_synthetic_data`) or cm³ (as in `combo_treatment_synthetic_data`, where volumes are ~0.1–2)? The two differ by a factor of 1000, i.e. ~6.9 on the log scale, which changes how badly (b) bites. If both occur in practice, data-scaled priors are not optional.

---

### R3.9 `tgs_extrapolate()` is unflagged single imputation over informative dropout — **Major**
**File:** `R/tumor_growth_statistics.R:16-117`, called at `:790-793`

When `extrapolation_points > 0`, every subject whose last observation precedes the study maximum gets one synthetic row appended, produced by an OLS fit to its last ≤3 points and then treated by the LMM as an ordinary observation.

Problems, in order of severity:

1. **The dropout is informative and the imputation ignores that.** Animals are missing at the final day mostly because they were euthanised for tumour burden. Extrapolating their trajectory forward and feeding it in as data assumes MAR *within* the fitted model, which is exactly the assumption that fails here.
2. **No uncertainty inflation.** This is single imputation: the predicted value enters with the same weight as a measured one. The LMM's residual variance, standard errors, and p-values are all computed as if the imputed points were observed. Everything downstream is anti-conservative. Multiple imputation or a joint longitudinal-survival model is the statistically defensible route; a single deterministic fill is not.
3. **Linear extrapolation of an exponential process.** `tgs_extrapolate()` runs before the transform at `:817`, so `lm(Volume ~ Day)` is fitted on the **raw** scale for a quantity the rest of the package models as log-linear. The extrapolation is systematically biased low, and `max(0, ...)` at `:68` truncates at zero, creating an artificial floor that then meets the `vol[vol <= 0] <- min(vol[vol > 0])/2` fill.
4. **Covariates are copied from the wrong row.** `new_row <- subject_data[1, ]` (`:71`) clones the subject's **first** observation, so the synthetic final-day row carries day-0 values for every column other than time and volume — including `necrotic_cov_flag` when `necrotic_handling = "covariate"`.
5. **The parameter's value is ignored.** `extrapolation_points` is used only as `if (extrapolation_points > 0)`; the count never reaches `tgs_extrapolate()`, which hardcodes `n_points <- min(3, nrow(subject_data))` and appends exactly one row. `extrapolation_points = 1` and `= 50` do the same thing.
6. **The same name means something else elsewhere.** `plot_tumor_growth(extrapolation_points = "all" | <numeric>)` (`R/plot_tumor_growth.R:52`) uses the name for "how many recent points to fit", which is what a reader would assume it means here too.

**Fix:** at minimum, rename to `extrapolate_to_final_day = FALSE` (logical), fit on the transformed scale, carry the *last* row's covariates, and keep the `Extrapolated` flag in the model frame so imputed points can be excluded or down-weighted. Better: deprecate it in favour of handling the last-day imbalance in the estimand (R3.3 option 1) rather than in the data.

---

### R3.10 `analyze_body_weight()` double-adjusts for tumour burden by default — **Major**
**File:** `R/analyze_body_weight.R:66-73, 104-107`

Defaults are `adjust_tumor_weight = TRUE` and `covariates = c("volume")`. Together they:

```r
wd$Net_Weight <- wd$Weight - wd$Volume / 1000 * tumor_density   # response is now a function of Volume
...
fixed_terms <- paste("Treatment * Day", "+ Volume")             # ...and Volume is a predictor of it
```

The response has had a deterministic linear function of `Volume` subtracted from it, and `Volume` is then entered as a fixed effect predicting that response. The `Volume` coefficient no longer estimates anything interpretable — it absorbs the residual of a quantity already removed by construction — and the treatment effect is adjusted twice for the same confounder, in two different functional forms.

The two adjustments answer different questions and should be mutually exclusive: subtract tumour mass *or* condition on it, not both. As shipped, the default call does both.

**Fix:** make them mutually exclusive (warn and drop `"volume"` from `covariates` when `adjust_tumor_weight` is `TRUE`), and document which question each answers.

---

### R3.11 `analyze_body_weight()` baseline aggregation drops the composite key — **Major**
**File:** `R/analyze_body_weight.R:90-93`

```r
baseline <- stats::aggregate(Net_Weight ~ ID, data = wd, FUN = function(x) x[1])
```

Grouped by `ID` alone. This is the bug fixed in `body_weight_auc.R` (v0.3.1), in `weight_corrected_tgi.R` (Round 1 §1.8), in `therapeutic_window_metric.R` (§J.14) and in `efficacy_toxicity_bivariate.R` (§J.18) — recurring here untouched. When numeric ear-tag IDs are reused across treatment groups (the normal case), all mice sharing an ID collapse to a single `Initial_Mass`, which is then merged back onto every one of them and, if `"initial_mass" %in% covariates`, entered as a model covariate.

Note the neighbouring `weight_corrected_tgi.R:66` does use `~ ID + Treatment`, so the two files disagree within the same package.

Second, subtler issue in the same block: `Initial_Mass` is derived from the mouse's first observation, and that observation is **retained in the response vector**. Regressing a response on a covariate computed from one of its own elements gives that row an exact-fit contribution and biases the covariate's coefficient. The standard remedy is to drop the baseline occasion from the response when it is used as a covariate (constrained-baseline / ANCOVA formulation).

**Fix:** aggregate on `make_mouse_key(Treatment, ID, Cage)` like the rest of the package; drop `Day == min(Day)` rows from the response when `"initial_mass"` is in `covariates`, or document the choice not to.

---

### R3.12 `analyze_body_weight()` returns no pairwise comparisons — **Major (gap)**
**File:** `R/analyze_body_weight.R:260-263, 313`

The result list carries `emmeans_table` (one marginal mean per group) and nothing else inferential — no contrasts, no p-values, no adjustment. Every other analysis function in the package returns a pairwise-comparison table; the dashboard's Toxicity module has a "Pairwise Comparisons" tab. The frequentist body-weight path cannot answer "did this arm lose more weight than control", which is the primary toxicity question.

Also note `emmeans::emmeans(model, ~ Treatment)` at `:261` marginalises over the reference grid's `Day` values rather than an explicit `at = list(Day = ...)`, so it is not the same marginalisation the tumour-growth path uses (`:1052`, mean day). Two functions in one package answering "the group's adjusted mean" two different ways.

**Fix:** add `emmeans::contrast(emm, method = "trt.vs.ctrl", ref = ..., adjust = <p_adjust_method>)` and return it. Add a `p_adjust_method` argument for consistency with `tumor_growth_statistics()`.

---

### R3.13 The frequentist Cox model ignores cage clustering — **Major**
**File:** `R/survival_statistics.R:88-93`, `check_cage_distribution()` at `:281-303`

`cage_column` is accepted, and `check_cage_distribution()` prints a cage × treatment table and a message about collinearity. Cage then **never enters the model** — the Cox fit is `Surv(...) ~ Treatment` with no `cluster(Cage)` or `frailty(Cage)` term.

Cage is a real source of correlation in these studies (shared environment, shared food/water, social hierarchy, and cage is frequently the unit of randomisation). Ignoring it makes the standard errors and p-values anti-conservative when treatment is not perfectly confounded with cage. Where treatment *is* nested in cage, the correct response is to say so loudly — that design cannot separate cage from treatment at all, and the effective sample size is the number of cages, not the number of mice.

`bayesian_survival()` exposes `include_cage_effect`; the frequentist sibling does not. Same asymmetry as J.11.

**Fix:** add `+ cluster(<cage>)` (robust sandwich SEs) or `+ frailty(<cage>)` when cage is not nested within treatment, gated by the same structural check as R3.17; when it *is* nested, emit a warning that the design is confounded rather than a `message()`.

---

### R3.14 `survival_statistics()` requires one row per mouse but neither documents nor validates it — **Major**
**File:** `R/survival_statistics.R:89, 118, 65-66 (roxygen example)`

`Surv(df[[time_column]], df[[censor_column]])` and `survfit(... , data = df)` treat every row of `df` as an independent subject. The function's own event-counting code (`:166-190`) explicitly compensates for "possible duplicates in the data (multiple rows per subject)" — so the code knows the input may be longitudinal, corrects the summary table, and leaves the *model* uncorrected.

If a longitudinal frame is passed, each mouse contributes one row per measurement day: nine censored pseudo-subjects and one event, for a mouse measured ten times. Risk sets, hazard ratios, log-rank statistics, and the KM curve are all wrong, and n is inflated by the number of timepoints.

The dashboard reduces to one row per animal before calling in (`mod_survival.R:640-657`), so UI users are safe. Direct API users are not, and the shipped roxygen example (`:45-56`) passes `combo_treatment_synthetic_data` after `calculate_volume()` + `calculate_dates()` — the full 448-row longitudinal frame, 14 rows per mouse. (It happens to `stop()` first on the missing `Survival_Censor` column, so the example is broken in a second, unrelated way.)

**Fix:** validate at entry — if `id_column` is present and any ID appears more than once, either reduce to the per-mouse last observation or `stop()` with a clear message. Fix the roxygen example to use `master_synthetic_data` (which has `Survival_Censor`) reduced to one row per mouse. State the one-row-per-animal contract in `@param df`.

**Open question:** should the function reduce internally, or refuse and make the caller reduce? Reducing internally would let the dashboard drop its own 18-line reduction loop and remove a divergence point.

---

### R3.15 Power analysis is disconnected from the analysis it is meant to size — **Major**
**File:** `R/apriori_power_analysis.R:96-160`

Two omissions make the returned `Required_N` an underestimate of what the study needs:

1. **No multiplicity.** `alpha` is used as-is. But the analysis these studies actually run is k−1 vs-control contrasts with an adjustment — the package's own documented default is Bonferroni. A 4-arm study powered at `alpha = 0.05` will be analysed at an effective 0.0167 per comparison, and the delivered power is materially below the nominal target. There is no `n_comparisons` or `p_adjust_method` argument to bridge the two.
2. **No attrition.** `Required_N` is the number of *analysable* animals. In this setting animals are lost to euthanasia and to technical failures, and losses are differential by arm (controls first). There is no `dropout_rate` parameter, so the number a user enrols equals the number the calculation assumed would complete.

Separately, when `n_groups >= 3` the calculation answers "power for the omnibus one-way F-test", which is rarely the question — the study is designed to detect specific arm-vs-control differences. The `method_note` added in Round 1 §2.3 documents the d→f conversion caveat but not this framing mismatch.

**Fix:** add `n_comparisons = NULL` (applying the chosen adjustment to `alpha`) and `dropout_rate = 0` (inflating `Required_N` to `ceiling(N / (1 - dropout_rate))`), and report both the analysable and enrolment N. Consider making the k−1 contrast family, not the omnibus F, the default target for `n_groups >= 3`.

---

### R3.16 The AUC path never applies `transform`, but reports that it did — **Major (reporting)**
**File:** `R/tumor_growth_statistics.R:799 vs 817-826`; `R/tgs_path_auc.R:209, 225`

`auc_df <- df` is taken at `:799`, *before* the transform block at `:817`. So AUC is always computed on raw volumes regardless of `transform`. That is arguably the right default — but the summary metadata says otherwise:

```r
volume_transformation  = transform,                                        # tgs_path_auc.R:209
notes = c(if (transform != "none") paste("Volume data was", transform,
          "transformed prior to analysis") ...)                            # :225
```

With the default `transform = "log"`, an AUC run reports "Volume data was log transformed prior to analysis" in the metadata block that feeds the dashboard's methods text and the HTML report export. That statement is false for this path.

**Fix:** in `tgs_path_auc()`, report `volume_transformation = "none (AUC computed on the raw volume scale)"` and drop the note, or plumb the transform through if log-scale AUC is ever wanted.

---

### R3.17 Cage/treatment confounding is decided by a chi-square p-value on observation counts — **Major**
**File:** `R/tumor_growth_statistics.R:185-197, 837-838`

```r
cage_treatment_table <- table(analysis_df[[cage_column]], analysis_df[[treatment_column]])
cage_analysis$collinearity_test <- stats::chisq.test(cage_treatment_table)
...
cage_collinear <- isTRUE(cage_analysis$collinearity_test$p.value < 0.05)
```

`cage_collinear` then decides whether cage enters the model under the default `handle_cage_effects = "include_if_not_collinear"`. Three problems:

1. **Confounding is structural, not a hypothesis.** Whether cage is nested within treatment is a deterministic property of the design: check `all(rowSums(table(cage, treatment) > 0) == 1)`. A significance test is the wrong instrument, and its answer depends on sample size rather than on the design.
2. **The unit is the observation, not the mouse.** Counts are inflated by the number of timepoints, so the chi-square statistic is inflated by roughly that factor and will reject for arbitrarily mild imbalance. `check_cage_distribution()` in `survival_statistics.R:295-301` does the structural check correctly — the two files disagree on how to answer the same question.
3. **Sparse-table warnings.** `chisq.test` on a sparse cage × treatment table will warn about expected counts < 5 on essentially every real study; the warning is neither caught nor surfaced.

**Fix:** replace with the structural nesting check (`survival_statistics.R`'s version), keep the chi-square only as a descriptive extra, and make `handle_cage_effects = "include_if_not_collinear"` branch on the structural result.

---

### R3.18 TWM's noise-floor branch is discontinuous for any `noise_floor != 1.0` — **Major**
**File:** `R/therapeutic_window_metric.R:118-129`

```r
twm$TWM <- ifelse(twm$Mean_Pct_Weight_Loss <= noise_floor,
                  tgi_pos,                                   # units: TGI percentage points
                  tgi_pos / twm$Mean_Pct_Weight_Loss)        # units: dimensionless ratio
twm <- twm[order(-twm$TWM), ]                                # the two are then ranked together
```

The two branches return quantities on different scales, and the rows are sorted into a single ranking. They agree at the boundary **only when `noise_floor == 1.0`**, because dividing by 1 is the identity — the continuity is an accident of the default value, not a property of the formula. `noise_floor` is a user-facing argument documented as tunable ("users with experiment-specific noise estimates should tune accordingly"); setting it to 5 introduces a 5× jump discontinuity at the threshold, and a well-tolerated arm just below the floor will outrank a more effective arm just above it purely from the branch change.

Relatedly, `twm_table` carries no uncertainty of any kind — it is a ratio of two group means with no CI, no n, and no test, and is then sorted to produce what reads as a ranking of treatments. `bayesian_therapeutic_window()` does this properly.

**Fix:** make the transition continuous, e.g. `tgi_pos / pmax(Mean_Pct_Weight_Loss, noise_floor)`, which reduces to the current behaviour at `noise_floor = 1.0` and stays continuous for any value. Add per-group *n* and a bootstrap CI to `twm_table`, or mark the table descriptive-only and point to the Bayesian version for inference.

---

## R3-C. Minor

### R3.19 Growth-rate methods text says `log1p`; the code uses `log()` with a min/2 fill
**Files:** `R/tumor_growth_statistics.R:1173`, `R/tgs_path_auc.R:218` (text) vs `R/tumor_growth_statistics.R:145-146` (code)

Both `analysis_summary$methods$growth_rate_calculation` strings state growth rates are fitted to "log1p-transformed volume data". `tgs_compute_growth_rates()` actually applies `raw_vol[raw_vol <= 0] <- min(raw_vol[raw_vol > 0])/2; log(raw_vol)`. These strings are surfaced verbatim in the dashboard methods panel and the HTML report export, so the discrepancy propagates into anything a user writes up.

### R3.20 The frequentist log transform lacks the all-non-positive guard added to the Bayesian path
**File:** `R/tumor_growth_statistics.R:819-821`

```r
vol[vol <= 0] <- min(vol[vol > 0], na.rm = TRUE) / 2
```

Round 1 §B3.3 added a guard for this exact pattern in `bayesian_tumor_growth` / `bayesian_body_weight` / `bayesian_synergy`, because `min(numeric(0))` is `Inf` and the fill silently becomes `Inf`, then `log(Inf) = Inf`. The frequentist entry point still has the unguarded version, as does `tgs_compute_growth_rates()` at `:145`. Low probability, but it is the same defect the Bayesian side was hardened against, and the fix is three lines.

### R3.21 The `lme4` and `auc` paths adjust over different comparison families
Beyond R3.1: `tgs_path_auc()` builds `utils::combn(treatments, 2)` — all k(k−1)/2 pairs — and adjusts over that family, even though `reference_group` is supplied and the results are then reordered to put reference comparisons first. The `lme4` path builds only the k−1 vs-reference contrasts. For k = 5 that is 10 tests versus 4, so the same `p_adjust_method` means materially different stringency depending on `model_type`.

### R3.22 The AUC path pairs an equal-variance omnibus test with unequal-variance pairwise tests
**File:** `R/tgs_path_auc.R:55-56, 95`

`stats::aov(AUC ~ Treatment)` assumes homoscedasticity; the pairwise tests deliberately use `t.test(..., var.equal = FALSE)` because, per the function's own note, "variances between treatment groups may differ". Both cannot be right. Use `stats::oneway.test(AUC ~ Treatment, var.equal = FALSE)` (Welch ANOVA) for the omnibus so the two agree, and add a Levene / Brown–Forsythe check to the diagnostics (already listed as missing in Round 2 §C).

### R3.23 Dead `unique_id` merge in `tgs_compute_auc()`
**File:** `R/tumor_growth_statistics.R:491-501`

`unique_combinations`, the sequential `unique_id`, and the `merge()` that attaches it are computed and never used — the loop keys on `composite_id` from `make_mouse_key()`. The `merge()` also silently reorders rows and would duplicate rows if `unique_combinations` were ever non-unique. Delete lines 491-495 and index `auc_df` directly.

### R3.24 `tgs_compute_growth_rates()` splits over the full factor cross-product
**File:** `R/tumor_growth_statistics.R:135-137`

`split(auc_df, list(treatment, id, cage))` allocates one list element per *combination* of levels, not per observed combination. For 6 treatments × 60 IDs × 12 cages that is 4,320 elements of which ~60 are non-empty. Pass `drop = TRUE`, or split on `make_mouse_key(...)` directly.

### R3.25 `weight_loss_threshold()` mouse key omits cage, and the function has no cage argument
**File:** `R/weight_loss_threshold.R:57`

`make_mouse_key(wd$Treatment, wd$ID)` — two fields. `therapeutic_window_metric()` uses three (`ID|||Treatment|||Cage`), and `tumor_growth_statistics()` uses three. Same-ID mice in different cages within one treatment arm still collapse here. The function does not accept a `cage_column` at all, so a caller cannot fix it.

### R3.26 Time-to-weight-loss censoring is informative and treated as independent
**File:** `R/weight_loss_threshold.R:96-106`

Animals that never reach the threshold are censored at their last observation. But the dominant reason for a short observation record is euthanasia for tumour burden — which is not independent of the weight-loss hazard. This is a competing-risks setting, and the KM estimate here systematically overestimates weight-loss-free survival. Either move to a cumulative-incidence / Fine–Gray formulation, or document the assumption explicitly and report how many censorings were administrative versus event-driven.

### R3.27 "All events" is treated as separation, contradicting the package's own comment
**Files:** `R/weight_loss_threshold.R:156-157`, `R/survival_statistics.R:325-333`

```r
has_separation <- any(ev_by_grp == 0L) || any(ev_by_grp == n_by_grp)
```

`survival_statistics.R:331` prints "Note: Groups with all events: ... (this is not a problem for Cox models)" and then includes that case in `has_separation` anyway, routing an ordinary dataset to Firth. A group in which every animal has an event is perfectly estimable in a Cox model; only a group with *zero* events causes separation. Drop the `ev_by_grp == n_by_grp` term from both.

### R3.29 No frequentist path returns `transform_used`, so callers cannot tell what scale the results are on
**Files:** `R/tumor_growth_statistics.R:1210-1234` (lme4 return), `:927-955` (gam return), `R/tgs_path_auc.R:250-267`

Every `bayesian_*()` function returns `transform_used`. No frequentist path does — `grep -rn "transform_used" R/` matches only the Bayesian files. `treatment_effects$Adjusted_Mean` from a default `tumor_growth_statistics()` call is a log-volume with nothing in the returned object marking it as such; the only record is the free-text `summary$methods$volume_transformation` string, which is itself wrong for the AUC path (R3.16).

The dashboard works around this by overwriting the field from its own UI input, with an explicit comment saying the backend metadata "is not reliably populated for all paths" (`mouseExperimentDashboard/R/mod_tumor_growth.R:748-750`). That workaround is only available to a caller who already knows what it asked for; a downstream consumer handed a result object cannot recover the scale, which is exactly what it needs in order to back-transform correctly.

This is the concrete cost of Round 2 §B7.1 (schema inconsistency between Bayesian and frequentist returns) being left open.

**Fix:** add `transform_used` (and `model_type_used`, which the `lme4` and `auc` paths also omit while the `gam` path sets it) to all three frequentist return lists.

---

### R3.28 Magic thresholds are undocumented
`0.85` / `1.15` for the Loewe combination-index bands and `±0.1` for the Bliss/Loewe difference bands (`R/analyze_drug_synergy.R:174-200`) are asserted without citation or rationale, and are not exposed as arguments. Round 2 §I.2 made the same observation about `noise_floor`; the resolution there was to document it. Apply the same treatment: cite the source or expose the thresholds.

---

## R3-D. Cross-cutting themes

These are not individual defects so much as patterns the package should decide a policy on.

**D1. The experimental unit is never stated.** Cage appears as a fixed effect, a random effect, a chi-square test, and a printed message, in four functions, with four different treatments — and is absent from the frequentist Cox model entirely (R3.13). If cages are the randomisation unit, the effective n is the number of cages and most of the package is anti-conservative. A single documented policy, applied uniformly, would settle roughly six of the findings above.

**D2. Dropout is treated as a nuisance to be patched, not as a feature of the design.** It surfaces as extrapolation (R3.9), as survivor-biased endpoint TGI (R3.5), as incomparable AUC windows (R3.3), and as informative censoring (R3.26). Each site handles it differently and none handles it correctly. The principled options are a joint longitudinal-survival model, a common analysis window, or an explicitly-stated estimand ("volume among animals surviving to day T"). Any of the three would be defensible; the current mixture is not.

**D3. Derived ratio metrics carry no uncertainty.** TGI, TWM, Bliss difference, and the Combination Index are all reported as bare point estimates by the frequentist path, and several are used to produce categorical scientific calls or rankings. Every one of these has a Bayesian sibling that does it properly. Either add bootstrap CIs across the board or restructure the frequentist functions as descriptive-only with the inferential answer delegated to the Bayesian path.

**D4. Multiplicity has no owner.** Three model paths, the dashboard, and the power module each make their own independent choice, and none of them consults `p_adjust_method` (R3.1, R3.15, dashboard R3.D1). A single `comparison_family` policy — chosen once, threaded everywhere, and reported in the results object — would replace all of it.

**D5. "Silently ignored parameter" is now a five-time recurring bug class.** Round 1 §1.1 (`handle_cage_effects`, `random_effects_specification`, `polynomial_degree`), Round 2 §A.3 (`auc_method`), §J.4 (`baseline_sd`), §J.11 (`cage_column`), and now R3.1 (`p_adjust_method`) and R3.9 item 5 (`extrapolation_points`). The v0.4.6 parameter-sensitivity tests were the right response but cover only the arguments already known to be broken. The generalisable fix is a test that, for each exported analysis function, calls it twice with each documented argument set to two different values and asserts the results differ — driven off the formals list, so new arguments are covered automatically.

---

## R3-E. Status table — Round 3

| ID | Issue | Severity | File | Status |
|---|---|---|---|---|
| R3.1 | `p_adjust_method` ignored in `lme4` + `gam` paths (default path unadjusted) | **Critical** | `tumor_growth_statistics.R:1113`, `tgs_gam.R:299` | ✅ Fixed v0.6.0 |
| R3.2 | Pairwise log-rank always errors → omnibus p reused (Round 1 §2.8 not actually fixed) | **Critical** | `survival_statistics.R:493` | ✅ Fixed v0.5.0 |
| R3.3 | AUC integrated over per-mouse windows; unequal dropout can reverse the effect | **Critical** | `tumor_growth_statistics.R:481`, `tgs_path_auc.R` | ✅ Fixed v0.8.0 |
| R3.4 | BW GAM emmeans always NULL — v0.4.11 gamm4 patch not applied in duplicated path | **Critical** | `analyze_body_weight.R:161` | ✅ Fixed v0.6.0 |
| R3.5 | Survivor bias in every endpoint-day TGI (v0.4.14 fix not propagated) | Major | 5 files | ✅ Fixed v0.8.0 |
| R3.6 | TGI denominator uncertainty never propagated; arithmetic vs geometric mean | Major | all TGI consumers | ✅ Fixed v0.7.0 |
| R3.7 | Frequentist synergy classifies from point estimates, no uncertainty | Major | `analyze_drug_synergy.R:141` | ✅ Fixed v0.7.0 |
| R3.8 | Bayesian priors not per-coefficient and not response-scaled | Major | `bayesian_*.R`, `utils_bayes.R` | ✅ Fixed v0.9.0 |
| R3.9 | `tgs_extrapolate()` = unflagged single imputation over informative dropout | Major | `tumor_growth_statistics.R:16` | ✅ Fixed v0.9.0 (deprecated) |
| R3.10 | BW double-adjusts for tumour burden by default | Major | `analyze_body_weight.R:66,104` | ✅ Fixed v0.5.0 |
| R3.11 | BW baseline aggregated by ID only; baseline used as covariate on itself | Major | `analyze_body_weight.R:91` | ✅ Fixed v0.5.0 |
| R3.12 | BW returns no pairwise comparisons | Major | `analyze_body_weight.R:261` | ✅ Fixed v0.6.0 |
| R3.13 | Frequentist Cox ignores cage clustering | Major | `survival_statistics.R:88` | ✅ Fixed v0.7.0 |
| R3.14 | `survival_statistics()` one-row-per-mouse contract undocumented/unvalidated | Major | `survival_statistics.R:89` | ✅ Fixed v0.5.0 |
| R3.15 | Power analysis ignores multiplicity and attrition | Major | `apriori_power_analysis.R:96` | ✅ Fixed v0.7.0 |
| R3.16 | AUC path never applies `transform` but reports that it did | Major | `tgs_path_auc.R:209` | ✅ Fixed v0.5.0 |
| R3.17 | Cage confounding decided by chi-square p on observation counts | Major | `tumor_growth_statistics.R:191` | ✅ Fixed v0.6.0 |
| R3.18 | TWM noise-floor branch discontinuous unless `noise_floor == 1.0` | Major | `therapeutic_window_metric.R:119` | ✅ Fixed v0.5.0 |
| R3.19 | Methods text says `log1p`, code uses `log()` + min/2 fill | Minor | `tumor_growth_statistics.R:1173` | ✅ Fixed v0.5.0 |
| R3.20 | Frequentist log fill lacks the all-non-positive guard (cf. §B3.3) | Minor | `tumor_growth_statistics.R:820` | ✅ Fixed v0.5.0 |
| R3.21 | `auc` adjusts over all pairs, `lme4` over k−1 — different families | Minor | `tgs_path_auc.R:64` | ✅ Fixed v0.6.0 |
| R3.22 | Equal-variance `aov` omnibus + Welch pairwise in the same path | Minor | `tgs_path_auc.R:55` | ✅ Fixed v0.7.0 |
| R3.23 | Dead `unique_id` merge in `tgs_compute_auc()` | Minor | `tumor_growth_statistics.R:491` | ✅ Fixed v0.5.0 |
| R3.24 | `split()` over full factor cross-product in growth rates | Minor | `tumor_growth_statistics.R:135` | ✅ Fixed v0.7.0 |
| R3.25 | `weight_loss_threshold()` key omits cage; no cage argument | Minor | `weight_loss_threshold.R:57` | ✅ Fixed v0.5.0 |
| R3.26 | Time-to-weight-loss censoring is informative (competing risks) | Minor | `weight_loss_threshold.R:96` | ✅ Fixed v0.7.0 |
| R3.27 | "All events" wrongly treated as separation, contradicting own comment | Minor | `weight_loss_threshold.R:156`, `survival_statistics.R:331` | ✅ Fixed v0.5.0 |
| R3.28 | Undocumented magic thresholds (0.85 / 1.15 / ±0.1) | Minor | `analyze_drug_synergy.R:174` | ✅ Fixed v0.7.0 |
| R3.29 | No frequentist path returns `transform_used` / `model_type_used` | Minor | `tumor_growth_statistics.R`, `tgs_path_auc.R` | ✅ Fixed v0.5.0 |
| R3.30 | mm³ hard-coded in tumour-mass adjustment; cm³ input silently disables it | Major | `analyze_body_weight.R:69`, `weight_loss_threshold.R:50`, `therapeutic_window_metric.R:61` | ✅ Fixed v0.5.0 |
| R3.31 | Jonckheere-Terpstra hardwired to NULL; `clinfun` + 2 reporting branches dead | Major | `dose_response_statistics.R:293` | ✅ Fixed v0.5.0 |
| R3.32 | `bayesian_survival()` errored on every fit without a cage random effect | **Critical** | `bayesian_survival.R` | ✅ Fixed v0.9.0 |
| R3.33 | `test-bayesian_survival.R` used `include_frailty`, renamed in Round 1 B1.5 | Stale test | `test-bayesian_survival.R` | ✅ Fixed v0.9.0 |
| R3.34 | First R3.8 recalibration made slope priors 16 SDs too tight | Regression (caught) | `utils_bayes.R` | ✅ Fixed v0.9.0 |
| R3.35 | `bayesian_synergy()` non-functional since v0.4.6 (`re_term` not found) | **Critical** | `bayesian_synergy.R:710,1080` | ✅ Fixed v0.9.0 |
| R3.36 | BW fixture had zero between-animal variance; RE unidentifiable | Test defect | `helper-fixtures.R` | ✅ Fixed v0.9.0 |
| R3.37 | TWM efficacy-vs-safety plot always NULL (`plot_df` undefined) | Major | `bayesian_therapeutic_window.R:383` | ✅ Fixed v0.9.0 |

---

## R3-F. Open questions for the maintainer

These change what the fix should be, so they are worth answering before the work starts.

1. **What is the canonical comparison family** — vs-reference only (Dunnett) or all pairs (Tukey)? Right now `lme4`, `gam`, `auc`, and the dashboard each answer differently (R3.1, R3.21, dashboard R3.D1).
2. **Is the cage the randomisation unit** in your studies, or are animals randomised individually and merely housed together? This determines whether the package is currently anti-conservative throughout (R3-D1, R3.13, R3.17).
3. **For unequal follow-up (R3.3), which estimand do you want** — a common window truncated at the last day all groups survive to, duration-normalised AUC, or per-mouse last observation? Each is defensible; they answer different questions and give different numbers.
4. **Should `extrapolation_points` survive at all** (R3.9)? Given that the animals it imputes are almost always animals removed for tumour burden, my recommendation is to deprecate it rather than repair it — but if it is in active use for a specific study design I would want to know that design first.
5. **What volume units do real uploads use** — mm³ or cm³? Both appear in the bundled data, and the answer determines how badly the un-scaled Bayesian intercept prior bites (R3.8).
6. **Should `survival_statistics()` reduce longitudinal input to one row per mouse itself**, or refuse it (R3.14)? Reducing internally would let the dashboard delete its own reduction loop and remove a place the two can diverge.
7. **Is the frequentist path meant to be inferential or descriptive?** Several functions (`analyze_drug_synergy`, `therapeutic_window_metric`, `total_benefit_area`) produce categorical scientific calls from bare point estimates while a fully inferential Bayesian sibling exists. Declaring them descriptive-only would be a legitimate and much cheaper resolution than retrofitting bootstrap CIs onto all of them (R3-D3).

---

## R3-G. Maintainer decisions and revised recommendations (2026-07-29)

The §R3-F questions were answered by the maintainer. This section records the answers, the design consequences, and — where an answer changes the analysis — the revised finding. Two findings are **upgraded** on the strength of the answers (R3.17 → Critical, R3.5 → Critical); two are **simplified** to a settled decision (R3.9, R3.1).

---

### G.1 Comparison family — *"Users should be able to define the comparison of interest."*

Settles R3.1, R3.21, and dashboard R3.D1/R3.D3 as a single piece of work rather than a choice between them.

**Design:** add a `comparison_family` argument alongside a *working* `p_adjust_method`, threaded identically through all three model paths:

```r
comparison_family = c("vs_reference", "all_pairs", "custom")
custom_contrasts  = NULL   # named list of coefficient vectors, when "custom"
p_adjust_method   = c("bonferroni", "holm", "fdr", "dunnett", "tukey", "none")
```

Rules that make this coherent:
- The adjustment family must be the set of comparisons actually returned. Today the AUC path adjusts over all k(k−1)/2 pairs while returning a reference-ordered table, and the `lme4` path returns k−1 contrasts adjusted over nothing (R3.21). Deriving the family from `comparison_family` removes the discrepancy by construction.
- `"dunnett"` is only valid with `vs_reference`; `"tukey"` only with `all_pairs`. Validate rather than silently substituting — and note the dashboard currently passes `adjust = "dunnett"` to emmeans, which is not a recognised value and is silently downgraded to the `dunnettx` approximation (dashboard R3.D2). Exact Dunnett is `adjust = "mvt"`.
- The returned object must record what was actually applied (`$comparison_family`, `$p_adjust_method_used`), so the dashboard and the HTML report can state it rather than assert a default.
- The dashboard's existing "Post-hoc Comparisons" dropdown is the natural home for `comparison_family`; add a second control for the correction, and delete the recomputation block at `mod_tumor_growth.R:633-653` so there is exactly one implementation.

**Note on the GAM path:** for `model_type = "gam"` the contrasts are evaluated at five study-day quantiles, so the family is (k−1) × 5 or k(k−1)/2 × 5 cells, not k−1. Decide explicitly whether the day dimension is part of the family. Recommendation: adjust across all returned cells and say so in the table header, since the five days are reported together and read together.

---

### G.2 Cage structure — *"In most experiments, all mice in one cage belong to the same treatment group. Individual mice are treated independently. In some cases the cage may have mice with different treatments."*

**This upgrades R3.17 from Major to Critical**, because the answer reveals that the current default does the opposite of the right thing in the standard design.

The bundled `master_synthetic_data` is exactly the design described — and it is the informative case:

```
        Vehicle  Drug_A Low  Drug_A Mid  Drug_A High  Drug_B  Drug_A Mid + Drug_B
  C01         4           0           0            0       0                    0
  C02         4           0           0            0       0                    0
  C03         0           4           0            0       0                    0
  ...
  cages holding >1 treatment: 0 of 12
  cages per treatment: 2, 2, 2, 2, 2, 2
```

Two cages per treatment, four mice per cage, no mixed cages. There are three structurally distinct cases and they need different handling:

| Case | Structure | Cage as fixed effect | Cage as random effect | Current behaviour |
|---|---|---|---|---|
| **(a) Crossed** | cages contain multiple treatments | Estimable | Estimable | chi-square non-significant → cage included as fixed. Reasonable. |
| **(b) Nested with replication** | ≥2 cages per treatment, one treatment each | **Aliased — not estimable** | **Estimable and required** | chi-square significant → cage dropped entirely. **Wrong.** |
| **(c) Nested, no replication** | exactly 1 cage per treatment | Aliased | Not estimable | chi-square significant → cage dropped, no warning. Should warn loudly. |

Case (b) is the maintainer's stated norm and the shipped dataset's structure. In it, cage cannot enter as a fixed effect — it is perfectly aliased with treatment — but `(1 | Cage)` is fully estimable *because there are two cages per arm*, and fitting it is the statistically correct model. The current default `handle_cage_effects = "include_if_not_collinear"` resolves `cage_collinear = TRUE` and drops cage from the model altogether, discarding a variance component that the design supports estimating.

The consequence is a straightforward understatement of uncertainty. With m = 4 mice per cage, the design effect is `1 + (m − 1) · ICC = 1 + 3·ICC`. At a cage-level ICC of 0.10 the effective n per arm is 8/1.3 ≈ 6.2 rather than 8 and standard errors are understated by roughly 14 %; at ICC = 0.20 it is ~26 %. Cage-level ICCs in that range are ordinary in rodent studies (shared food/water, shared handling, cage position in the rack, social hierarchy). Every p-value and confidence interval from the default path is anti-conservative by that factor.

The maintainer's point that "individual mice are treated independently" is correct and matters — it establishes that the **mouse**, not the cage, is the experimental unit for the intervention, so the design is not pseudoreplicated in the strong sense and cage does not need to be the unit of analysis. But independent *treatment assignment* does not imply independent *outcomes*: co-housed mice share an environment, and that shared environment induces residual correlation which `(1 | Cage)` is exactly the tool for. Both statements are true simultaneously.

**Revised recommendation:**

1. Replace the chi-square test (R3.17) with the structural check already used correctly in `survival_statistics.R:295-301`, and classify into (a) / (b) / (c).
2. Change the default from `include_if_not_collinear` to a structure-aware `"auto"`:
   - case (a) → cage as fixed effect (or random; both are defensible — document the choice)
   - case (b) → `(1 | Cage)` random intercept, **added to the model, not dropped**
   - case (c) → cage omitted, with a `warning()` that cage and treatment are completely confounded and that any cage effect is absorbed into the treatment estimate
3. Make `always_include` error rather than silently produce a rank-deficient design in cases (b) and (c).
4. Apply the same logic to `survival_statistics()` (R3.13 — add `+ cluster(Cage)` or `+ frailty(Cage)` in case (b)) and to `analyze_body_weight()`, whose `re_full` already includes `(1 | Cage)` and is therefore the one function currently getting this right.
5. Report the estimated cage ICC in the diagnostics so users can see how much it mattered.

---

### G.3 Dropout — *"Mice often die earlier than the final time point due to the tumor or being euthanized due to exceeding an IACUC set maximum tumor size or general poor health. The statistical design needs to incorporate this and not discard or truncate."*

This is the right requirement, and the good news is that **the LMM/GAMM path already satisfies it**; what violates it is every derived endpoint-day metric. **R3.5 is upgraded to Critical** on this basis, and R3.3's recommended fix changes.

**Why the mechanism matters.** Euthanasia triggered by a *measured* tumour volume crossing a protocol threshold is missingness that depends only on **observed** data. That is Missing At Random (MAR), not MNAR — and likelihood-based methods (`lmer`, `gamm4`, `brms`) are valid under MAR without modelling the dropout process at all, provided the model conditions on the information that drove the decision (the trajectory up to that point, which it does). Death from general poor health not reflected in measured volume is closer to MNAR and warrants a sensitivity analysis, but the dominant mechanism here is favourable.

This splits the package cleanly into three tiers:

**Tier 1 — already correct; discards nothing.** `tumor_growth_statistics(model_type = "lme4" | "gam")` and `bayesian_tumor_growth()`. Every mouse contributes every observation it has; a mouse euthanised on day 20 still informs its group's intercept and slope. No truncation, no imputation, no exclusion. This is the right foundation and needs no change for dropout.

**Tier 2 — silently broken; used by most of the derived metrics.** Anything computed as a raw mean at a fixed day:

```r
max_day <- max(wd$Day); final <- wd[wd$Day == max_day, ]      # R3.5
ctrl_mean_vol <- mean(final$Volume[final$Treatment == reference_group])
```

These are not likelihood-based, so MAR affords them no protection. They condition on survival to `max_day` and therefore estimate "mean volume **among mice that survived to day T**" — a different quantity, biased hardest against the control arm because control animals hit the IACUC limit first. `therapeutic_window_metric()`, `analyze_drug_synergy()`, `weight_corrected_tgi()`, `efficacy_toxicity_bivariate()`, and the AUC path (R3.3) are all in this tier.

**Tier 3 — treats dropout as the outcome.** Time-to-event endpoints: time to 2× or 4× baseline volume, time to the IACUC limit. Defined for every mouse, uses the death/euthanasia as information rather than as missingness. The package already has this machinery (`survival_statistics()`, and the dashboard's volume-threshold event derivation).

**Revised recommendation — this replaces the three options offered under R3.3:**

> **Derive the endpoint metrics from the fitted model's estimated marginal means at day T, not from raw means of survivors.**

The LMM already estimates each group's mean log-volume at any day T using every observation from every mouse. Computing TGI as `1 − exp(emm_treated(T)) / exp(emm_control(T))` uses the full dataset, discards nobody, truncates nothing, and — unlike appending synthetic rows — propagates the extrapolation uncertainty into the standard error, because it is the model's own uncertainty. This is precisely the "incorporate, don't discard or truncate" behaviour requested, and it is why it also settles G.4.

Supporting changes:
- Report **n at risk at day T** per group alongside every endpoint metric, so a reader can see how much of each arm was still on study. This is the number the current output hides.
- Surface the dropout itself as a first-class result: a Kaplan–Meier or cumulative-incidence curve of time-to-removal per arm, shown next to the efficacy result rather than buried in the Survival tab.
- For AUC (R3.3): compute the model-based integral of the fitted trajectory over `[0, T]` rather than the per-mouse trapezoid over each mouse's own window. Retain the per-mouse trapezoidal AUC as a descriptive column with its `First_Day`/`Last_Day` shown, clearly marked as observed-window-dependent.
- For weight-loss endpoints (R3.26): removal for tumour burden is a **competing risk** for time-to-weight-loss. Report cumulative incidence rather than 1 − KM, and state how many censorings were administrative versus event-driven.
- Where the MNAR concern bites (death from general poor health, not volume-driven), add a documented sensitivity analysis — e.g. refit with a pattern-mixture shift on the dropouts — rather than assuming it away.

---

### G.4 Extrapolation — *"If the proper statistical designs do not need extrapolation, this functionality can be dropped. However, the ability to extrapolate for plotting purposes must remain."*

**Decided.** Under G.3 the statistical path does not need it: the model extrapolates to day T internally and carries the uncertainty, which appending an imputed row never did (R3.9 item 2).

**Action:**
- Remove `extrapolation_points` from `tumor_growth_statistics()` and delete `tgs_extrapolate()` (`R/tumor_growth_statistics.R:16-117`). Deprecate with a warning for one release rather than removing outright, pointing users to the model-based endpoint means.
- **Keep `plot_tumor_growth(extrapolation_points = ...)` unchanged** (`R/plot_tumor_growth.R:52`). It is a separate implementation with different semantics ("all" or the number of recent points to fit) and is genuinely useful for visualising a projected trajectory. The name collision (R3.9 item 6) resolves itself once the statistical one is gone.
- Plots that display extrapolated segments should render them visually distinct — dashed line, or a shaded projection band — so a reader never mistakes a projection for data. Worth checking `plot_tumor_growth()` already does this.
- Drop `Extrapolated` handling from `tgs_compute_auc()` (`:521-542`) once the source of extrapolated rows is gone.

---

### G.5 Volume units — *"Users can upload data that is either in cubic mm or cm, but mm is most common."*

**Confirms R3.8 as a real problem in the common case.** For mm³, log-volume runs roughly 2–9 (`master_synthetic_data`: 2.26–8.35). The default `prior_strength = "skeptical"` sets the Intercept prior to `normal(0, 0.625)` — about nine prior SDs from where the data actually sit. For cm³ the same prior is roughly reasonable. A fixed prior cannot serve both, and it is mis-specified for the more common of the two.

**Action:**
1. **Scale the Intercept prior to the response**, as brms does by default: `normal(median(y), 2.5 * mad(y))` computed on the modelling scale after transformation. This is unit-agnostic and eliminates the problem for both inputs.
2. **Set `class = "b"` priors per coefficient**, splitting the `Treatment:Day` interaction terms from the main effects (R3.8a). The interaction is the estimand and its plausible scale (~0.01–0.08 per day on the log scale) is unit-*independent* — a growth-rate difference does not change when volumes are rescaled — so a fixed prior is defensible there in a way it is not for the intercept. Re-tune the skeptical/weakly-informative/informative/diffuse ladder against that scale.
3. **Detect and record the unit.** A median volume below ~50 on input is almost certainly cm³; above, mm³. Surface the inference in the result object and the dashboard, and let the user override. This is worth doing independently of priors, because TGI, AUC units (mm³·day vs cm³·day), and the `Net_Weight` tumour-mass adjustment in `analyze_body_weight()` (`wd$Volume / 1000 * tumor_density`, `:69`) **all assume mm³**. A cm³ upload silently under-subtracts tumour mass by a factor of 1000, making the adjustment a no-op and the toxicity result wrong with no warning. That is a net-new finding from this answer — logged as **R3.30** below.

---

### R3.30 The tumour-mass weight adjustment hard-codes mm³ and fails silently on cm³ input — **Major (new, from G.5)**
**Files:** `R/analyze_body_weight.R:69`, `R/weight_loss_threshold.R:50`, `R/therapeutic_window_metric.R:61`

```r
wd$Tumor_Weight <- wd$Volume / 1000 * tumor_density   # mm³ → cm³ → g
```

Correct for mm³. For a cm³ upload the conversion should be `Volume * tumor_density` — the `/ 1000` makes the subtracted mass 1000× too small, so `Net_Weight` is effectively unadjusted body weight while the result is labelled "Net Weight (body − tumor)". Since the whole point of the adjustment is to stop a large tumour masking treatment-induced weight loss, a silent no-op inverts the conclusion for exactly the animals it matters most for.

The same hard-coded `/ 1000` appears in all three toxicity functions. None validates the input scale.

**Fix:** add a `volume_units = c("mm3", "cm3")` argument (or take it from the unit detection in G.5 item 3), and range-check: warn when the implied tumour mass exceeds a plausible fraction of body weight, which catches the error from either direction.

---

### G.6 Frequentist inference vs description — answered separately

The maintainer asked for more information before deciding. See the analysis returned in-session; the choice and its consequences are:

- **Option A (make them inferential):** add a nonparametric bootstrap to `analyze_drug_synergy()` and `therapeutic_window_metric()`. Resample **mice within group** (not observations), including the control arm, and recompute the entire statistic per resample. This produces a percentile CI *and* propagates the TGI denominator uncertainty (R3.6) in the same pass, since the control mean is recomputed on each resample. ~40 lines per function, no new dependency, and `tgs_boot_diff_ci()` (`R/tumor_growth_statistics.R:457`) is already the pattern to follow.
- **Option B (make them descriptive):** keep the point estimates, remove or clearly demote the categorical verdicts, and document that inference comes from `bayesian_synergy()` / `bayesian_therapeutic_window()`.

Recommendation: **A for `analyze_drug_synergy()` and `therapeutic_window_metric()`** — both produce headline results that drive decisions and figures, and both currently emit a categorical verdict from an unqualified point estimate. **B for `total_benefit_area()`, `weight_corrected_tgi()`, and `efficacy_toxicity_bivariate()`**, which are exploratory summaries. Pending confirmation.

---

### G.7 Revised severities and settled items

| ID | Change | Reason |
|---|---|---|
| R3.17 | Major → **Critical** | Default cage handling discards estimable cage variance in the maintainer's stated standard design (G.2 case b); SEs understated ~14–26 % at plausible ICC |
| R3.5 | Major → **Critical** | Confirmed against the stated dropout mechanism; endpoint-day means estimate a survivor-conditional quantity, biased hardest against control (G.3) |
| R3.3 | Fix revised | Model-based endpoint means replace the three truncation/normalisation options originally offered (G.3) |
| R3.9 | **Settled — deprecate** | Statistical extrapolation removed; `plot_tumor_growth()` extrapolation retained (G.4) |
| R3.1 | **Settled — design agreed** | `comparison_family` + working `p_adjust_method`, one implementation shared with the dashboard (G.1) |
| R3.8 | **Settled — data-scale priors** | mm³ confirmed as the common case; fixed intercept prior cannot serve both units (G.5) |
| R3.13 | Scope extended | Cox needs `cluster()`/`frailty()` in case (b), gated on the same structural check as R3.17 (G.2) |
| R3.30 | **New — Major** | mm³ hard-coded in the tumour-mass adjustment; cm³ input silently disables it (G.5) |
| R3.6 | Fix unified | Bootstrap in G.6 Option A resolves denominator uncertainty in the same pass |

---

## R3-H. Resampling strategy — where bootstrap, where permutation (2026-07-29)

**Decision recorded:** G.6 Option A is confirmed. `analyze_drug_synergy()` and `therapeutic_window_metric()` gain a mouse-level nonparametric bootstrap; `total_benefit_area()`, `weight_corrected_tgi()`, and `efficacy_toxicity_bivariate()` are documented as descriptive.

The maintainer then asked whether permutation testing is worth adding elsewhere. It is, in four specific places and not in the others — the two techniques answer different questions and are not interchangeable. The governing distinction:

> **A bootstrap estimates the sampling distribution of an estimator** — use it when you want an interval around a quantity (TGI, TWM, Bliss excess, a mean difference).
> **A permutation test generates a null distribution by re-randomising labels** — use it when the null hypothesis is genuinely "the labels carry no information", and only when the thing you permute is exchangeable under that null.

Applying that test to each candidate site:

### H.1 Dose-response trend — the Jonckheere-Terpstra test is already built and switched off — **Major (new finding, R3.31)**

The canonical permutation-based test for an ordered alternative across dose groups is Jonckheere–Terpstra, and this package already has the whole apparatus for it:

- `clinfun` is declared in `DESCRIPTION` `Suggests` **solely** for this test — nothing else in `R/` references the package.
- `dose_response_statistics()` returns `trend_test$jonckheere_test` (`R/dose_response_statistics.R:90`).
- Two reporting branches consume a non-NULL result (`:629-635`, `:675-679`).
- `tests/testthat/test-dose_response_statistics.R:126-136` calls `clinfun::jonckheere.test()` **directly** and asserts significance on the fixture.

And then:

```r
# Jonckheere-Terpstra test not run due to mentioned issues
jt_result <- NULL                                          # :293-294
```

There are no "mentioned issues" anywhere in the file — the comment refers to something that does not exist in the source. So `jonckheere_test` is permanently `NULL`, both reporting branches are unreachable, `clinfun` is a dependency the package never loads, and the test suite verifies a test the package does not run. That last point is the worst of it: the suite is green on a feature that is disabled, which is exactly the false-assurance pattern flagged in Round 2 §K.2.

This is also the cleanest available fix for Round 2 §G.7 (unequal dose spacing breaking `contr.poly`). Jonckheere–Terpstra uses only the **ordering** of the dose levels, never their spacing, so doses of 0/10/30/100 mg/kg pose it no difficulty at all. It is strictly more robust than the orthogonal-polynomial decomposition for the question "does response change monotonically with dose", and it makes no normality assumption.

**Action:** re-enable it (`clinfun::jonckheere.test(volume, dose, alternative = ...)` guarded by `requireNamespace`), pick the alternative from the observed direction rather than hardcoding, document the field in the `@return` block, and note in `@details` that it is a permutation test insensitive to dose spacing. If it was disabled for a real reason, that reason needs to be written down — as it stands the comment is unactionable.

### H.2 AUC pairwise comparisons — permutation p-value to pair with the existing bootstrap CI — **worth it**

`tgs_path_auc()` uses Welch's t-test on per-mouse AUCs, with an optional percentile bootstrap CI (`auc_bootstrap_n`, `tgs_boot_diff_ci()` at `R/tumor_growth_statistics.R:457`). At n = 8–10 per group, on a derived statistic whose distribution is right-skewed, Welch's t is precisely the approximation a permutation test improves on — and the null ("group label carries no information about a mouse's AUC") is exactly a label-exchangeability null, so permutation is licensed here.

The natural pairing is **bootstrap for the interval, permutation for the p-value**; they are not redundant. Roughly 20 lines reusing the existing helper's structure, no new dependency. Worth gating behind the same `auc_bootstrap_n`-style argument so it stays optional.

### H.3 Global test of a treatment effect on trajectory — **valuable, but blocked on one question**

Permuting treatment labels across whole mouse trajectories and refitting gives an exact test of "treatment has no effect on the growth trajectory", free of two assumptions the current path leans on: the Kenward–Roger / Satterthwaite denominator-df approximation (known to be anti-conservative at these group sizes) and normality of the random effects.

**The blocker is what to permute, and it must mirror how randomisation was actually done.** Given G.2 (one treatment per cage, ≥2 cages per arm), there are two possibilities with different consequences:

- **Mice individually randomised to treatment, then re-housed by group.** Permutation unit is the mouse; 48 mice give ample resolution. But cage then becomes a *post-randomisation* variable, and permuting mice across cages breaks the cage structure that G.2 establishes is real.
- **Cages assigned to treatments.** Permutation unit is the cage. With 12 cages across 6 arms there are 12!/(2!)^6 ≈ 7.5 million distinct assignments, so enumeration is not the constraint — but the *effective* sample size for the test is 12, not 48, and power drops accordingly.

That second number is uncomfortable and it is also honest: if cages were the unit of assignment, 12 is the real replication and the current analysis is overstating precision regardless of whether a permutation test is run. The permutation framing makes that unavoidable rather than optional, which is an argument for doing it.

**Open question:** *In your studies, are individual mice randomised to treatment and then re-housed by group, or are cages assigned to treatments?* This determines the permutation unit here and also refines the G.2 cage recommendation.

### H.4 Survival with separation — exact permutation log-rank — **worth it, and it routes around R3.2**

When a group has zero events, the Cox partial likelihood is not estimable, and the package falls back to Firth (`coxphf`) or an asymptotic log-rank whose chi-square approximation is poor at low event counts. A permutation log-rank (`coin::logrank_test(..., distribution = "exact")`) is valid in exactly that regime: it makes no large-sample appeal and needs no bias correction, because it is not estimating a hazard ratio at all.

Note the division of labour — Firth corrects the **estimate's** small-sample bias, permutation gives a valid **p-value**. They are complementary, and reporting a Firth hazard ratio alongside a permutation p-value is a defensible pairing in the separation case.

This would also make R3.2's broken pairwise fallback moot: rather than repairing a `survdiff()` call that has never executed, replace the branch with pairwise permutation log-rank tests, which are correct by construction in the regime that triggers the branch. Cost: a new `coin` dependency (well-maintained, in Suggests, gated by `requireNamespace`).

### H.5 Synergy — permutation is the **wrong** tool here

This is the case most likely to be reached for by analogy, and it does not work. The Bliss / Loewe null is not a label-exchangeability null; it is a **structural** null — "the combination arm's effect equals what Bliss (or Loewe) predicts from the two monotherapy arms". There is no permutation of treatment labels that generates a null distribution for that hypothesis, because permuting the labels destroys the monotherapy-vs-combination structure in terms of which the null is defined. Shuffling `Drug A` / `Drug B` / `A + B` / `Control` labels produces a world in which "the combination arm" is no longer the combination arm.

The bootstrap in G.6 Option A is the right and sufficient tool: it delivers a credible interval on the Bliss/Loewe excess and, because the control arm is resampled too, propagates the TGI denominator uncertainty (R3.6) in the same pass. If a formal test of the additivity null is wanted later, it needs a model with an explicit interaction term (which is what `bayesian_synergy()` already provides), not resampling.

### H.6 TWM, TGI, total benefit area — bootstrap only

These are **estimands**, not hypotheses. The question is "how large is it, and how sure are we", not "could the labels have produced this by chance". Bootstrap intervals; no permutation.

### H.7 Not a substitute for the mixed model

A permutation test returns a p-value and nothing else — no estimate, no interval, no variance components, no marginal means, and no way to compute the model-based endpoint means that G.3 depends on. It is a complement to the LMM path, never a replacement for it.

### H.8 Caveat — permutation interacts with informative dropout

Permuting treatment labels permutes each mouse's dropout pattern along with its trajectory. Under the **strong global null** (treatment affects nothing, including time on study) that is correct and the test is exact. But bolting a permutation test onto a survivor-conditional endpoint statistic — a mean at `max_day` among survivors — makes the null distribution inherit the same survivor bias as the observed statistic, so the test comes out valid for a null nobody intended. **Sequence matters: fix the estimand (G.3) first, then permute.** Do not use a permutation p-value to paper over Tier 2 metrics.

### H.9 Priority and cost

| # | Site | Technique | Cost | Priority |
|---|---|---|---|---|
| H.1 | Dose-response trend (R3.31) | Permutation (Jonckheere–Terpstra) | ~free — already built, one line disabled | **1st** |
| H.2 | AUC pairwise | Permutation p-value + existing bootstrap CI | ~20 LOC, no new dependency | 2nd |
| — | Synergy / TWM (G.6 Option A) | Bootstrap | ~40 LOC each | 2nd |
| H.4 | Survival under separation | Exact permutation log-rank | new `coin` Suggests; also retires R3.2 | 3rd |
| H.3 | Global trajectory null | Permutation of treatment labels | moderate; **blocked on randomisation unit** | 4th |

---

### R3.31 Jonckheere-Terpstra test is hardwired to NULL; `clinfun` dependency and two reporting branches are dead — **Major (new)**
**File:** `R/dose_response_statistics.R:293-294`, with consumers at `:90`, `:629-635`, `:675-679`

See H.1 above for the full analysis. Summary: the test is disabled by `jt_result <- NULL` under a comment referencing "mentioned issues" that appear nowhere in the file; `clinfun` is a `Suggests` dependency used only by the test suite; the returned `trend_test$jonckheere_test` field is always `NULL` and undocumented in the `.Rd`; two reporting branches are unreachable; and `tests/testthat/test-dose_response_statistics.R:126-136` verifies the test independently, so the suite reports green on functionality the package does not execute.


---

## R3-I. Implementation log — v0.5.0 (2026-07-29)

First batch of Round 3 fixes landed. Selection criterion: findings that are
self-contained, produce a demonstrably wrong number today, and are unblocked by
the §R3-F/§R3-G decisions.

**Closed:** R3.2, R3.10, R3.11, R3.14, R3.16, R3.18, R3.19, R3.20, R3.23,
R3.25, R3.27, R3.29, R3.30, R3.31. **Partial:** R3.1 (survival path done; the
lme4 / gam `comparison_family` work is the larger G.1 change and is still open).

Each fix has a regression test in `tests/testthat/test-code_review_round3.R`
labelled with its finding ID — closing the §K.11 gap for Round 3 at least.
R3.1 and R3.2 assert observable behaviour rather than the presence of code,
because both were cases where a fix existed in the source and never executed.

Test suite: **359 passing / 0 failing**, up from 352 passing / 7 failing. All
seven baseline failures were §K.11 stale tests referencing APIs removed in
v0.3.4 and earlier; removing or repairing them unblocks the `covr` baseline
that §K.10 flagged as blocked.

### Still open, in suggested order

| Priority | Finding | Why it is next | Blocked on |
|---|---|---|---|
| 1 | **R3.1** (lme4/gam) + G.1 | Default model path still reports unadjusted p-values as Bonferroni | — |
| 2 | **R3.17** + R3.13 (cage) | Default discards estimable cage variance; SEs understated 14–26 % | — |
| 3 | **R3.5** + R3.3 (endpoint estimand) | Survivor-biased TGI across 5 functions; needs model-based EMMs | — |
| 4 | **R3.4** (BW GAM) | Marginal-means table silently empty | — |
| 5 | **G.6 Option A** + R3.6 | Bootstrap CIs for synergy / TWM; fixes denominator uncertainty in the same pass | — |
| 6 | **R3.9** / G.4 | Deprecate statistical extrapolation, keep the plotting one | depends on 3 |
| 7 | **R3.8** / G.5 | Data-scaled Bayesian priors; per-coefficient `class = "b"` | — |
| 8 | **H.2, H.4** | Permutation p-value for AUC; permutation log-rank (retires R3.2's branch) | — |
| 9 | **H.3** | Global trajectory permutation test | **randomisation unit question** |
| — | R3.12, R3.15, R3.21, R3.22, R3.24, R3.26, R3.28 | Smaller items | — |

Dashboard items (R3.D1–R3.D5) are mostly blocked on backend G.1; R3.D5 (sort by
day before taking the per-animal last row) is unblocked and small.


---

## R3-J. Implementation log — v0.6.0 (2026-07-29)

Second batch. Two deliberate behaviour changes here, both of which alter numbers
users may already have published — flagged as BREAKING in the changelog.

**Closed:** R3.1 (all paths), R3.4, R3.12, R3.17, R3.21.
**Partial:** R3.13 — `classify_cage_structure()` now exists and gives the Cox
path everything it needs, but the `cluster()` / `frailty()` term is not yet
added to `survival_statistics()`.

### G.1 as built

`comparison_family` (`"vs_reference"` / `"all_pairs"` / `"custom"`) plus a
working `p_adjust_method` (now including `"dunnett"` → exact `mvt`, and
`"tukey"`), resolved once by `resolve_comparison_spec()` and shared by all three
tumour-growth paths and `analyze_body_weight()`. The adjustment covers exactly
the returned family, so the two can no longer diverge. Invalid pairings are
rejected: Dunnett requires `vs_reference`, Tukey requires `all_pairs`, and both
are refused on the AUC path, whose independent Welch t-tests have no joint
covariance to exploit.

For the GAM path the family is every returned (contrast × day) cell rather than
each day in isolation — the five quantile days are reported and read together.
Tukey/Dunnett cannot be re-derived across strata without the full joint
covariance, so those stay within-day and are labelled as such in
`Adjust_Scope`. Verified: Bonferroni over 15 GAM cells, 6 all-pairs, and 3
vs-reference contrasts all differ by exactly the expected factors.

### G.2 as built

`classify_cage_structure()` operates on **mice**, not observations — the old
chi-square counted rows, so its statistic was inflated by the number of
timepoints. The new `handle_cage_effects = "auto"` default maps structure to
placement: crossed → fixed, nested-with-replication → `(1|cage)`,
completely-confounded → omitted with a warning.

Measured impact on a 2-cages-per-arm / 4-mice-per-cage design with a real cage
effect (ICC 0.66): treatment-contrast SEs went from 0.141 under the old default
to 0.305 with cage restored — a factor of 2.2. At the more typical ICC of
0.1–0.2 the factor is ~1.15–1.25. Either way the old default was
anti-conservative, and it was anti-conservative *specifically* in the design the
maintainer identified as standard.

`cage_analysis$icc` now reports the cage ICC so this is visible rather than
inferred; the design effect on effective sample size is 1 + (m − 1) × ICC.

### Still open, in suggested order

| Priority | Finding | Why it is next | Blocked on |
|---|---|---|---|
| 1 | **R3.5** + R3.3 | Survivor-biased endpoint TGI in 5 functions; needs model-based EMMs at day T (G.3) | — |
| 2 | **G.6 Option A** + R3.6 | Bootstrap CIs for synergy / TWM; fixes denominator uncertainty in the same pass | — |
| 3 | **R3.13** (finish) | Add `cluster()` / `frailty()` to the Cox path, gated on the structure check | — |
| 4 | **R3.9** / G.4 | Deprecate statistical extrapolation, keep the plotting one | depends on 1 |
| 5 | **R3.8** / G.5 | Data-scaled Bayesian priors; per-coefficient `class = "b"` | — |
| 6 | **H.2, H.4** | Permutation p-value for AUC; permutation log-rank | — |
| 7 | **R3.15** | Power analysis: multiplicity + attrition | — |
| 8 | **H.3** | Global trajectory permutation test | **randomisation unit question** |
| — | R3.22, R3.24, R3.26, R3.28 | Smaller items | — |

### Dashboard

R3.D1–R3.D4 are now **unblocked** — the backend applies the adjustment and
records `comparison_family` / `p_adjust_method_used`, so the dashboard should
delete its recomputation block (`mod_tumor_growth.R:633-653`) and render
`result$pairwise_comparisons` directly. That also resolves R3.D4 (the GAM
"All Comparisons" tab) as a side effect, since the failing `emmeans()` call on
the raw `gamm4` object goes away with the block. R3.D5 remains unblocked and
small. New dashboard work: surface `cage_analysis$icc`, and relabel the
cage-handling selector for the `"auto"` default.


---

## R3-L. Findings surfaced by installing brms (2026-07-29)

Installing `brms` 2.23 and `coin` 1.4.5 locally made ~150 previously-skipped
assertions execute for the first time. **Six findings fell out immediately, two of
them Critical**, all invisible because the Bayesian test files skip wholesale when
brms is absent — a live and expensive illustration of §K.3 and §K.11.

The headline: **`bayesian_survival()` errored on every call without a cage random
effect, and `bayesian_synergy()` had been entirely non-functional since v0.4.6** —
five releases, with the dashboard advertising both. Neither would have been found
without installing brms.

**The single highest-value process change available to this project is making the
Bayesian tests run in CI.** A suite that skips its heaviest, most complex path by
default is not testing that path, and §K.3/§K.11 predicted exactly this. Adding
brms and coin to a CI lane — even a slow nightly one — is worth more than any
further review round.

### R3.32 `bayesian_survival()` errored on every fit without a cage random effect — **Critical (pre-existing)**
**File:** `R/bayesian_survival.R` (both prior branches)

The function declared a `class = "sd"` prior unconditionally, but the formula only
contains a random effect when `include_cage_effect = TRUE` and a cage column is
present. brms rejects a prior that matches no model parameter:

```
Error in .validate_prior(...): The following priors do not correspond to any
model parameter: sd ~ exponential(1)
```

So **every** `bayesian_survival()` call with `include_cage_effect = FALSE`, or with
no cage column, failed outright. Not a degradation — a hard error on a documented
code path. The `sd` prior is now conditional on `use_cage_re`.

This had been shipped since the function was written. It was invisible because
`test-bayesian_survival.R` skips without brms, and brms was not installed in the
development environment.

### R3.33 `test-bayesian_survival.R` used an argument renamed in Round 1 — **Stale test**
Round 1 §B1.5 renamed `include_frailty` to `include_cage_effect`. The test file
still passed `include_frailty`, producing `unused argument` errors on 38
assertions the moment brms became available. Same class as §K.1 (stale
`"bayes"` / `Lower_CL` assertions) and §K.11 generally: the fix landed, the test
did not follow, and nothing failed because nothing ran.

### R3.35 `bayesian_synergy()` and `bayesian_synergy_over_time()` failed on every call — **Critical (pre-existing)**
**File:** `R/bayesian_synergy.R:710, 1080`

Both exported functions referenced a bare `re_term` while assembling their
summary metadata. `re_term` is built inside `bs_fit_synergy_model()` and returned
as `fit$re_term` — the Round 2 §G.6 refactor (v0.4.6) that extracted the shared
helper moved the construction but left both consumers pointing at the old local
variable. Every call died with `object 're_term' not found` *after* the Stan fit
completed, so the user paid the full 3–12 minute fit cost and then got an error.

**`bayesian_synergy()` has therefore been completely non-functional since
v0.4.6** — through five releases, while the dashboard advertised a Bayesian
synergy mode. It was invisible because `test-bayesian_synergy.R` skips wholesale
without brms, and brms was not installed in the development environment. On
installing brms the file went from 2 passing / 24 errors to 45 passing / 0 errors
with the one-line fix.

### R3.36 The body-weight fixture had zero between-animal variance — **Test defect**
**File:** `tests/testthat/helper-fixtures.R` (`make_bw_simple()`)

Every mouse started at exactly 22 g, so the fixture contained no between-animal
variation at all. That makes the random intercept under
`random_effects_specification = "intercept_only"` unidentifiable — its true SD is
0, the sampler explores an Intercept↔sd funnel, and Intercept ESS collapses
(Bulk 281 / Tail 71 at 3000 draws) while every other parameter sits above 900.

This is the mechanism behind the ESS failures that R3.34 first surfaced, and it
explains why the old mis-located Intercept prior *passed*: a prior tight around
the wrong value pins the intercept and suppresses the funnel. A correctly-located
wider prior lets the intercept move, re-opening it. The old prior sampled better
precisely because it was informative and wrong.

Fixed by giving the fixture a realistic 0.8 g per-animal SD. A body-weight
fixture with no between-animal variation cannot exercise the very random effect
the tests assert on. Body-weight and toxicity suites both clean afterwards
(32/0/0 and 70/0/0).

### R3.37 `bayesian_therapeutic_window()`'s efficacy-vs-safety plot was always NULL — **Major (pre-existing)**
**File:** `R/bayesian_therapeutic_window.R:383-384`

The TWM=1 isoline block computed its x-range from `plot_df`, a data frame that is
never created anywhere in the function — the frame is called `scatter_df`. The
undefined variable threw inside the enclosing `tryCatch`, so `tgi_wl_plot` was
**always** `NULL` and the dashboard's TWM scatter tab was permanently empty.

Note the shape: Round 2 §J.2 flagged this very isoline as "approximate" and it
was reportedly fixed in v0.4.5 by replacing `geom_abline` with an explicit
`geom_path`. That fix introduced the `plot_df` reference. So §J.2 is a third
instance of the pattern in §R3-D5 — a fix that was written, marked resolved, and
never executed.

### R3.34 The first R3.8 prior recalibration was wrong, in the opposite direction — **caught by the tests**

Worth recording because it is the same defect I criticised, mirrored. The initial
fix reinterpreted `b_sd` as a prior SD on the *total log-fold change over the
study* and divided it by the time span to get the slope scale. That reasoning
holds on a log scale but not on a raw one, and reusing the main-effect ladder
multiplier (0.25 for "skeptical") made the slope prior 5–20× too tight. On the
package's own body-weight fixture the true interaction is 0.14 g/day and the
prior SD came out at 0.0089 — **16 prior SDs from the truth**, versus the ~9 SDs
that made the original Intercept prior a finding in the first place.

It surfaced as Bulk_ESS / Tail_ESS falling below 400 on the body-weight fits: the
prior was fighting the likelihood, degrading the geometry. Attribution was
confirmed by stashing the change and re-running (32/0/0 before, failing after) —
not inferred.

The corrected form gives rate coefficients their own scale unit — the slope that
would traverse the entire observed response range over the study, which no real
slope can much exceed — with its own multipliers (skeptical 1.0 → diffuse 5.0).
Verified against known truth on both a gram-scale response and a log-volume
response: "skeptical" now sits 1.2 and 0.2 prior SDs from the true interaction
respectively, rather than 21 and 2.8.

**Lesson for the file:** a data-scaled prior is not automatically a well-calibrated
one. The intercept fix was unambiguous (centre on the data); the slope fix needed
its own scale reasoning and empirical checking against known effect sizes, and
the first attempt failed it. Both directions of mis-scaling are defects.

---

## R3-K. Round 3 closed — final implementation log (v0.9.0, 2026-07-29)

Every Round 3 finding is now closed except **H.3**, which remains blocked on the
randomisation-unit question (see below). Shipped across five releases:

| Release | Content |
|---|---|
| v0.5.0 | R3.2 R3.10 R3.11 R3.14 R3.16 R3.18 R3.19 R3.20 R3.23 R3.25 R3.27 R3.29 R3.30 R3.31; R3.1 (survival) |
| v0.6.0 | R3.1 (all paths) R3.4 R3.12 R3.17 R3.21; G.1 + G.2 |
| v0.7.0 | R3.6 R3.7 R3.13 R3.15 R3.22 R3.24 R3.26 R3.28; G.6 Option A |
| v0.8.0 | R3.3 R3.5; G.3 |
| v0.9.0 | R3.8 R3.9; G.4 + G.5 + H.2 + H.4 |

### What the numbers moved by

Three findings changed results by amounts worth restating, because anything
published from the affected paths needs re-running:

1. **R3.5 (survivor bias).** Against ground truth on a simulation with the real
   dropout mechanism — per-animal growth rates, removal at a 2000 mm³ limit,
   60 % of controls lost by day 28 — mean absolute TGI error was **23.3
   percentage points** under the old survivor-conditional estimand and **5.3**
   under the model-based one. `last_obs` scored 28.9, i.e. worse than the old
   behaviour, which is why it is documented as a fallback rather than an equal
   option.
2. **R3.17 (cage).** On a 2-cages-per-arm, 4-mice-per-cage design with a real
   cage effect, restoring the estimable `(1|cage)` term moved treatment-contrast
   SEs from 0.141 to 0.305 — a factor of **2.2**. At the more typical ICC of
   0.1–0.2 the factor is ~1.15–1.25.
3. **R3.1 (multiplicity).** The default `lme4` path reported unadjusted p-values
   while documenting Bonferroni. With three vs-control contrasts, adjusted
   p-values are 3× the previously-reported ones under Bonferroni.

### Two fixes that had never executed

R3.1 and R3.2 were both written in earlier rounds and never ran — R3.2 because a
formula referenced a full-length `Surv` object against subsetted data and the
error was swallowed into a fallback, R3.1 because `emmeans::contrast()` defaults
to no adjustment for a coefficient list. Both are now covered by tests asserting
observable behaviour rather than the presence of code. That distinction is the
single most transferable lesson from this round and is recorded in
[[code-review-rounds]] terms in §R3-D5: **verify a claimed fix by running it.**

### Test surface

- **Backend:** 352 passing / 7 failing at the start of Round 3 → **644 passing /
  0 failing / 0 errors / 3 skipped**, verified on the full suite. Skips fell from
  112 to 3 because `brms` 2.23 and `coin` 1.4.5 are now installed, so the
  Bayesian and permutation paths actually execute rather than skipping — which is
  how §R3-L's six findings surfaced in the first place. The seven baseline
  failures were §K.11 stale tests referencing APIs removed in v0.3.4 and earlier;
  clearing them also unblocks the `covr` baseline §K.10 flagged.
- **Dashboard:** 210 passing / 0 failing.
- Every Round 3 fix has a regression test in
  `tests/testthat/test-code_review_round3.R`, labelled with its finding ID —
  closing the §K.11 process gap for this round.

### The one item still open

**H.3 — permutation test of the global "no treatment effect on trajectory"
null.** Still blocked, and deliberately so. A permutation test is a
*randomisation* test and must mirror how randomisation was actually performed:

> Are individual mice randomised to treatment and then re-housed by group, or are
> cages assigned to treatments?

If mice, the permutation unit is the mouse and 48 animals give ample resolution —
but cage then becomes a post-randomisation variable, and permuting mice across
cages breaks the structure §G.2 establishes is real. If cages, the unit is the
cage, and with 12 cages across 6 arms the effective sample size for the test is
12, not 48. That second number is uncomfortable and also honest: if cages were
the unit of assignment, 12 is the real replication and the analysis overstates
precision whether or not a permutation test is ever run.

Implementing this on a guess would produce a test that looks rigorous and is
calibrated for the wrong design, which is worse than not having it.

### Recommended follow-ups (not Round 3 findings)

- **Run the `covr` baseline** now that §K.11 is clear — §K.10's blocker is gone.
- **Add `coin` (and `clinfun`) to the VPS Shiny image.** Both are `Suggests`, so
  the permutation log-rank and the Jonckheere-Terpstra trend test degrade to a
  skip-with-message when absent. They will silently not run in production
  otherwise.
- **Re-check the Bayesian prior-posterior plots on a real mm³ dataset.** The
  data-scaled Intercept prior (R3.8) should remove the prior/data conflict that
  was previously visible on every real study; that plot is now a meaningful
  sensitivity check rather than a guaranteed red flag.
- **B7.1 / B7.2** (Bayesian vs frequentist result-schema harmonisation) remain
  open from Round 1 and are now the largest consistency gap left.


---

# Review Round 4 — Dependency declarations (2026-07-29)

**Scope:** `DESCRIPTION` correctness in both R packages, prompted by the maintainer's
decision to make the statistical dependencies required rather than optional. The
audit turned up defects in both directions — undeclared packages that are used,
and declared packages that are not.

The motivating problem is §R3-L: `brms` sat in `Suggests`, the Bayesian tests
skipped wholesale without it, and two Critical bugs survived five releases behind
that skip. Optionality was not free — it was the mechanism.

---

## R4.1 Packages used in `R/` but declared nowhere — **Critical**

| Package | Use | Consequence |
|---|---|---|
| `posterior` | `posterior::as_draws_array()` in 4 Bayesian files | MCMC trace / posterior-density plots |
| `rstan` | `rstan::get_bfmi()` in the E-BFMI NUTS diagnostic | Energy diagnostic (§A.2) |
| `tools` | `tools::toTitleCase()` in `bayesian_survival()` | Family label formatting |

All three worked only because they arrive transitively — `posterior` and `rstan`
via brms, `tools` because it ships with R but is not attached by default. Relying
on a transitive dependency is fragile: brms is free to drop `posterior` from its
own Imports at any release, and `R CMD check` flags all three. `posterior` is
the one that matters most — v0.4.13 specifically switched the trace-plot code
*to* `posterior::as_draws_array` because `brms::as.array` was withdrawn, so the
package now depends directly on an interface it never declared.

Note `loo` appears in a `\code{loo::loo_compare()}` documentation reference only.
That is not a dependency and is correctly left undeclared.

## R4.2 Packages declared in `Imports` and used nowhere — **Major**

`cowplot`, `MASS`, and `survminer` were in `Imports` with **no** `pkg::` call, no
bare call, no `NAMESPACE` entry and no `@import`. They forced three installs for
nothing (`survminer` is not cheap — it pulls its own dependency tree).

`survminer` turned out to be used by `vignettes/mouseExperiment_combo_demo.qmd`
(`survminer::ggsurvplot`), so it moved to `Suggests` rather than being dropped —
vignette-only dependencies belong there. `cowplot` and `MASS` are used nowhere at
all and were removed.

## R4.3 `importFrom(ggpubr, ggarrange)` in NAMESPACE while ggpubr sat in Suggests — **Major**

An `@importFrom` on a `Suggests` package is an `R CMD check` violation
("Namespace dependency not required"). It also meant the package's declared
namespace imports and its declared dependencies disagreed with each other.
Resolved by moving `ggpubr` to `Imports`, which is where its usage always implied
it belonged.

## R4.4 `pwr` was never installed here, so the ANOVA power path had never run — **Major**

Discovered while verifying the new `Imports` were installable: `pwr` was absent
from the development environment. `apriori_power_analysis()` with
`n_groups >= 3` therefore always took its fallback — a hand-rolled non-central F
approximation — and the `pwr` branch had *never executed*.

The two branches return **different numbers**. Whether a user had `pwr` installed
silently changed the reported power and required N. This is the same
silent-numerical-difference class as §R3.16 (AUC claiming a transform it did not
apply) and §R3.19 (`log1p` vs `log`), and it is exactly what "optional
dependency with a fallback" buys you.

The same shape appeared for `car`: its dead fallback ran `stats::anova()` instead
of `car::Anova(type = "III")`, which for a `merMod` is a **different hypothesis
test**, not a different formatting. And for `ggpubr`, whose fallback returned a
*different plot* (trend only, not the combined figure).

## R4.5 The dashboard test suite was running against a stale installed backend — **Major (process)**

`devtools::load_all()` on the dashboard resolves `Imports: mouseExperiment` against
the **installed** library, not the sibling source tree. The installed version was
**0.4.10** while the source under review was 0.9.0 — six releases apart.

So the dashboard's "210 passing" was passing against a backend from before the
entire Round 3 effort. Any dashboard test that exercises backend behaviour was
testing code nobody had changed. This is the dashboard analogue of the brms skip:
a green suite that is not testing what it appears to test.

**Fix:** install the backend from source before running dashboard tests, and add
that step to any CI lane. Consider `Remotes:` or a documented
`devtools::install("../mouseExperiment")` preamble so the coupling is explicit.

---

## R4.6 Resolution

**Moved `Suggests` → `Imports`** (statistical functionality; silent degradation
was the failure mode): `bayesplot`, `brms`, `clinfun`, `coin`, `gamm4`, `mgcv`,
`pwr`, `ggpubr`. **Added to `Imports`** (were undeclared): `posterior`, `rstan`,
`tools`.

**Kept in `Suggests`** (genuinely optional at runtime): `covr`, `knitr`,
`rmarkdown`, `testthat`, `withr` — build and test tooling, correctly optional —
plus `survminer` (vignette-only) and `cmdstanr`. `cmdstanr` stays optional because
it is a *user-selected alternative* Stan backend, is not on CRAN, and the code
already fails loudly with install instructions when it is chosen and missing.
`Additional_repositories: https://stan-dev.r-universe.dev` was added so tooling
can resolve it.

**Removed** (used nowhere): `cowplot`, `MASS`.

**Dashboard:** `brms`, `bayesplot`, `future`, `promises` moved to `Imports` — the
async Bayesian path is not optional if the app advertises Bayesian modes — and the
`mouseExperiment` floor raised to `>= 0.10.0`.

### Dead code removed with the guards

Making a package required makes its `requireNamespace()` guard unreachable.
Removed: 14 `if (!requireNamespace(x)) stop(...)` blocks, 6 single-line
`return(NULL)` guards, 4 dead clauses inside compound conditions, and 5 dead
"install brms" banners in the dashboard. Every fallback branch that computed a
*different answer* — `pwr`, `car`, `ggpubr`, `clinfun`, `coin` — was removed so
there is one numerical path.

**Deliberately left:** 9 `if (requireNamespace(x)) { build plot } else { NULL }`
blocks in the Bayesian plot sections. Their dead branch yields a NULL plot, so
they are inert rather than wrong.

A mechanical collapse was attempted in v0.13.0 and **reverted**: the guards sit
inside assignment expressions (`x <- if (...) { ... } else NULL`), so replacing the
condition with a bare block does not substitute cleanly and the package stopped
parsing. Each site needs an individual edit, and the payoff is dead-code removal
with no behavioural change. Not worth the churn against a live release; recorded
here so a future reader knows it was considered and why it was declined.

### The change that actually delivers

**26 `skip_if_not_installed()` calls removed and all 7 `skip_bayes_*` / `skip_gam`
helpers neutralised to no-ops.** No test in the suite can now silently skip a
required dependency. This is the point of the exercise: the DESCRIPTION edit alone
would have left the suite free to keep skipping the paths where the bugs live.

| ID | Issue | Severity | Status |
|---|---|---|---|
| R4.1 | `posterior`, `rstan`, `tools` used but declared nowhere | **Critical** | ✅ Fixed v0.10.0 |
| R4.2 | `cowplot`, `MASS`, `survminer` declared but unused | Major | ✅ Fixed v0.10.0 |
| R4.3 | `importFrom(ggpubr)` while ggpubr in Suggests | Major | ✅ Fixed v0.10.0 |
| R4.4 | `pwr` never installed; ANOVA power path never ran; fallbacks give different numbers | Major | ✅ Fixed v0.10.0 |
| R4.5 | Dashboard suite ran against installed backend 0.4.10, not the source | Major (process) | ⚠ Documented; needs a CI step |
| R4.6 | 26 test skips + 29 dead guards removed | Process | ✅ Fixed v0.10.0 |


---

# Round 5 — H.3 closed: randomisation test with a declared unit (2026-07-30)

H.3 was the one Round 3 finding deliberately left open, blocked on how the studies
actually randomise. **Maintainer answer:** mice are most often randomised to
treatment groups, though it varies.

That answer points at the right design: rather than the package picking a unit, the
**caller declares it** and the test is built to match. `perm_spec(unit = "mouse")`
is the default because it is the stated norm; `unit = "cage"` is available and
validated against the design.

## R5.1 What was built

`perm_spec(unit, n_perm, seed)` — a config helper following the established
`tg_priors()` / `tg_mcmc()` pattern (Round 2 §D.2) — plus
`trajectory_permutation_test()`, and a `permutation_test =` argument on
`tumor_growth_statistics()` that runs it and returns the result.

Statistic: the ML likelihood-ratio for the interaction, full
(`y ~ trt * time + (1|id)`) against reduced (`y ~ trt + time + (1|id)`). Its own
distributional properties are irrelevant — it only ranks permutations, which is the
point of the approach.

Guards, because the unit choice is what makes or breaks validity:
- `unit = "cage"` on a **crossed** design is rejected (a cage holding several
  treatments has no single label to permute), with the error pointing at
  `unit = "mouse"`.
- A bare list is rejected in favour of `perm_spec()` — the choice is too
  consequential to accept implicitly.
- Units carrying more than one label are rejected.
- `lrt_p_asymptotic` is returned alongside, so the two can be compared.

## R5.2 Why the test earns its keep

On a 3-arm, 24-mouse fixture with a real interaction:

| method | p-value |
|---|---|
| asymptotic chi-square LRT | 3.35e-28 |
| randomisation test, `unit = "mouse"` | 0.0033 |
| randomisation test, `unit = "cage"` | 0.0667 |

The asymptotic LRT is off by roughly **25 orders of magnitude**. That is the
Kenward-Roger / Satterthwaite-adjacent problem the review has flagged since Round 2
§C, made concrete: at n = 24 animals the chi-square approximation to the mixed-model
LRT is not merely imprecise, it is meaningless.

The mouse-vs-cage gap (0.0033 vs 0.0667) is the second lesson. If cages were the
unit of assignment, this dataset gives the **most extreme result the design can
produce** and it is still 0.067. Declaring the unit is not bookkeeping; it changes
the conclusion.

## R5.3 Null calibration — and the bug it exposed

Validity was checked rather than assumed: 60 datasets simulated under the strict
null (no treatment effect, real cage effect present).

| method | P(p<0.05) | P(p<0.10) | mean p |
|---|---|---|---|
| randomisation, `unit = "mouse"` | **0.050** | 0.083 | 0.491 |
| randomisation, `unit = "cage"` | 0.000 | 0.000 | 0.561 |
| asymptotic chi-square LRT | 0.050 | 0.150 | 0.478 |

The mouse-level test is essentially exactly calibrated. The cage-level column
looked like over-conservatism and was in fact **a bug in the reported resolution
floor**:

> The interaction statistic depends only on the *partition* of units into groups,
> not on which label each group receives. So with `g` equal-sized groups, `g!`
> assignments tie with the observed one. For 6 cages in 3 arms of 2 there are 90
> distinct assignments but only **15 distinct statistic values**, so the floor is
> `6/90 = 0.067`, not the `1/90 = 0.011` originally reported — and **p < 0.05 is
> unattainable**. The 0/60 was not conservatism; it was arithmetic.

Fixed: `min_attainable_p = n_sym / n_assign` where `n_sym` is the product of
factorials of the counts of equal group sizes, plus `n_distinct_statistics` in the
return value and a warning that names the floor explicitly (and says outright when
p < 0.05 cannot be reached).

## R5.4 Exact enumeration for small designs

Correcting the floor surfaced a second problem: a Monte-Carlo p-value can land
*below* the exact floor, purely because too few sampled relabellings happened to
tie with the observed one. A test reported 0.040 against a 0.067 floor.

So when the number of distinct assignments is small (≤ 2000, or ≤ `n_perm`), the
test now **enumerates every distinct assignment** instead of sampling. This is
exact, deterministic, respects the floor by construction, and is frequently
*cheaper* — 90 assignments versus a 999-permutation run. `exhaustive` in the return
value says which route was taken. The cage case above now returns exactly 0.0667,
the floor, which is the honest answer.

## R5.5 Status

| ID | Issue | Severity | Status |
|---|---|---|---|
| H.3 | Global trajectory permutation test | Enhancement | ✅ Fixed v0.11.0 |
| R5.3 | Resolution floor understated by a factor of g! | Major (caught pre-release) | ✅ Fixed v0.11.0 |
| R5.4 | Monte-Carlo p-value could fall below the exact floor | Major (caught pre-release) | ✅ Fixed v0.11.0 |

**Round 3 is now fully closed.** Nothing in Rounds 3–5 remains open.

Two notes for whoever reads this next. First, R5.3 and R5.4 were both found by the
null-calibration run, not by inspection — the same lesson as §R3-L, that a
statistical routine has to be *exercised* against known truth before it is trusted.
Second, the cage-level result sitting exactly on its floor is worth remembering when
designing studies: **two cages per arm cannot produce a significant randomisation
test at the cage level, no matter how large the effect.** If cage is the unit of
assignment, three or more cages per arm is the minimum for this test to be able to
say anything.


---

# Round 6 — B7.1 / B7.2 resolved as provenance, not renaming (2026-07-30)

## R6.1 Why renaming would have been the wrong fix

B7.1 asked for the treatment-effects schema to be harmonised between the
frequentist and Bayesian functions, the difference being `Lower_CL` versus
`Lower_CrI`.

Renaming one onto the other would trade a discoverability problem for a
correctness problem. A confidence limit and a credible interval are different
objects with different interpretations, and Round 1 §B1.4 separated them
*deliberately* — that finding exists because the Bayesian functions were
originally mislabelling credible intervals as `_CL`. Undoing it to make a `grep`
easier would reintroduce the defect.

The real defect is that a consumer cannot tell which it holds without guessing.

## R6.2 What was built

Every analysis entry point now returns `$meta`, a small uniform block:

```
<me_meta>
  analysis      : Linear mixed-effects model
  model_type    : lme4
  inference     : frequentist
  intervals     : confidence (Lower_CL / Upper_CL)
  transform     : log
  estimate scale: log volume
  comparisons   : vs_reference (bonferroni)
  built by      : mouseExperiment 0.12.0
```

`meta$interval_columns` names the columns actually used, so a consumer branches on
a declaration rather than sniffing. `meta$estimate_scale` is what a caller needs to
back-transform correctly — the AUC path reports
`"AUC (volume x day, raw scale)"` and `transform_used = "none"`, which is the
§R3.16 truth rather than the requested transform.

`me_interval_cols()` reads a result's interval columns via that declaration and
**warns** when a result's `meta` disagrees with its own columns, because that is a
bug in the analysis function rather than something the caller should paper over.

Purely additive: no existing field renamed or removed. **B7.2** falls out — every
function reports `transform_used`, with `"none"` meaning none was applied, so
"no transform" is now distinguishable from "field absent". `bayesian_survival()`
reports `"none"` and `estimate_scale = "log time ratio"`; survival also carries an
`interval_columns_override` because it reports hazard ratios in `CI_Lower` /
`CI_Upper` rather than marginal means.

## R6.3 The sniffing had already failed (dashboard R4.D5)

Building the accessor immediately found a live bug. The dashboard's
treatment-effects plot resolved its error bars with:

```r
intersect(c("lower.CL", "lower_CL", "Lower", "lower"), colnames(effects_df))[1]
```

`treatment_effects` contains **`Lower_CL`**, which matches none of those four. So
`has_ci` was always `FALSE` and the plot silently fell back to SE-derived bars
instead of the model's confidence interval — for as long as that plot has existed.

This is the §K.2 pattern with a concrete cost: a failed sniff yields `NA`, the
calling code takes a fallback, and nothing fails. It is also why the accessor
returns a warning on mismatch rather than `NULL`.

## R6.4 A limitation worth recording

The dashboard's new version-skew check (§R4.D2) did **not** catch this round's
feature addition, because I added `meta` to the backend without bumping the
version — installed and source both read 0.11.0, so there was no skew to detect.
The dashboard's contract tests caught it instead, failing on the missing field.

The lesson is that version-based skew detection only works if versions are bumped
when behaviour changes, and that the contract tests are the stronger of the two
mechanisms because they check capability rather than a number.

| ID | Issue | Severity | Status |
|---|---|---|---|
| B7.1 | Bayesian/frequentist schema inconsistency | Minor | ✅ Fixed v0.12.0 — `$meta` provenance |
| B7.2 | `transform_used` absent from some functions | Minor | ✅ Fixed v0.12.0 |
| R6.3 | Dashboard error bars were SE-derived, not the model CI | Major | ✅ Fixed (dashboard R4.D5) |


---

# Round 7 — K.11 closed, K.2 skips removed (v0.13.0, 2026-07-30)

## R7.1 K.11: regression tests for the Round 1/2 fixes

K.11 flagged that ~40 Round 1/2 fixes shipped without regression tests. Round 3 then
demonstrated the cost twice: **R3.35** (`bayesian_synergy()` non-functional across
five releases, because the §G.6 refactor moved a variable and left both consumers
pointing at the old local) and **R3.37** (the TWM scatter plot always `NULL`,
because the v0.4.5 fix for §J.2 introduced a reference to a data frame that does not
exist). Both were *fixes that stopped working*, and neither had a test.

`test-code_review_rounds12.R` adds 42 assertions, selected on one criterion:
**fixes whose failure mode is silent**. A fix that fails loudly announces itself; one
that quietly returns a wrong number or an empty result does not, and those are the
ones that survived five releases.

Covered: composite mouse keys round-tripping through every separator that occurs in
real labels (§1.5 / §3.1); same-ID-different-arm remaining two animals (§1.8 and its
four re-occurrences); `calculate_auc()` as the single implementation, checked against
a hand computation including unsorted input and NA handling (§3.6); LOCF AUC
returning an *area* — pinned by requiring a carried-forward animal to land on exactly
the same area as animals that ran the full course (§2.5); baselines invariant to row
order (§1.7); the shared Bliss formula including its documented ceiling (§2.4 / §I.1);
the gamm4 stub patch actually enabling emmeans dispatch (§G.6 / R3.35); diagnostic
plot slots holding ggplots rather than silent `NULL`s (§J.2 / R3.37); `in_place`
not mutating the caller's environment (§3.3 / §J.20); and `cox.zph()` plus the
C-index surviving on the Cox path (§A.1 / §E.2).

## R7.2 K.2: content-based skips removed

Three `skip()` calls remained that keyed on *result content* rather than package
availability:

```r
if (!is.null(res$model)) { ... } else skip("model not available in ... result")
```

`return_model = TRUE` is the default, so a missing model is a regression — but the
skip made it indistinguishable from a pass. Same for `growth_rates` (the fixture has
≥ 3 timepoints per animal, so growth rates *must* be produced) and for `ph_test`.

All three are now assertions. The `ph_test` one asserts the actual contract in both
directions: `ph_test` present exactly when the Cox path ran, and the non-Cox path
identifying itself. **No live `skip()` call remains anywhere in the test suite.**

## R7.3 R4.6: the cosmetic guard collapse was attempted and reverted

Recorded under §R4.6 — a mechanical collapse of the 9 remaining
`if (requireNamespace(x)) { plot } else { NULL }` blocks broke the parse, because the
guards sit inside assignment expressions where a bare block does not substitute.
Reverted. Each site needs an individual edit for dead-code removal with no
behavioural change; declined as not worth the churn, and noted so it is not
re-attempted blindly.

## R7.4 K.10: the coverage caveat is resolved

`coverage.R`'s "known caveat" described stale tests that blocked `covr` — those were
removed or repaired in v0.5.0, so the script runs. The note now warns about something
more important: the script **excludes the seven Bayesian entry points by default**,
which is the package's heaviest and most defect-prone surface — §R3-L found two
Critical bugs there that survived five releases. A headline number computed with them
excluded flatters the package, so the printed figure should be read as "coverage of
the non-Bayesian surface".

| ID | Issue | Status |
|---|---|---|
| K.11 | No regression tests for Round 1/2 fixes | ✅ Fixed v0.13.0 — 42 assertions |
| K.2 | Content-based skips masking regressions | ✅ Fixed v0.13.0 — no live skips remain |
| K.9 | Plot return values untested | ✅ Fixed v0.13.0 |
| K.10 | Coverage baseline blocked | ✅ Unblocked; caveat rewritten |
| R4.6 | 9 cosmetic guards | Declined — attempt recorded |

---

# Review Round 8 (v0.14.0 — 2026-07-30)

**Reviewer:** Claude Code
**Scope:** Follow-through on the first working coverage baseline. Round 7 finally
got `covr` to produce a number — **54.4 % line coverage of the non-Bayesian
surface** — and the per-file breakdown named one file at exactly **0.00 %**:
`R/apriori_power_simulation.R`. Everything below came out of writing that file's
first tests.

The pattern is by now familiar and worth stating plainly: *this is the third time
a fix marked "✅ Fixed" turned out never to have worked.* R3.35 and R3.37 were the
first two. In each case nothing exercised the code, so the claim went unchallenged.

## R8.1 K.13: `apriori_power_simulation()` had zero tests — Major

Exported, wired into the dashboard's Power module, and the target of three
substantive prior fixes: §2.2 rewrote its data-generating model from the linear to
the log scale, §3.7 inverted a p-value extraction whose LRT branch was
unreachable, and §J.4 promoted `baseline_sd` from ghost parameter to functional.
Three corrections to a function no test ever called.

Now covered by 29 assertions: structure, monotonicity in N and in effect size,
type-I error under the null, argument validation, reproducibility, and the
parameter-sensitivity checks that §K.4 established as the house pattern.

## R8.2 K.14: the §J.4 `baseline_sd` fix does not do what it claims — Major

§J.4 wired `baseline_sd` into the simulation with the source comment *"This makes
the baseline_sd argument materially affect the simulation"*. It does not, and no
wiring could. Measured:

| `baseline_sd` | Power |
|---|---|
| 1 | 0.6000 |
| 20 | 0.6000 |
| 60 | 0.6000 |
| 200 | 0.6000 |

The reason is structural rather than a coding error. The test is on
`Treatment:Day` — a contrast of growth **rates** — while `baseline_sd` injects
only per-mouse **intercept** variation, which the `(Day | ID)` random intercept
absorbs exactly. In a balanced design the slope contrast is orthogonal to
per-mouse intercepts. Fitting the same data at `baseline_sd` = 1 and 200
reproduces the `Treatment:Day` p-value to ten significant figures
(2.270866651519e-06 vs 2.270866651580e-06; the residual difference is optimiser
noise).

`random_intercept_sd` is inert for the same reason, over a 30-fold range:

| `random_intercept_sd` | Power | | `random_slope_sd` | Power |
|---|---|---|---|---|
| 0.05 | 0.6667 | | 0.01 | 1.0000 |
| 0.20 | 0.6667 | | 0.05 | 0.6667 |
| 0.60 | 0.6667 | | 0.15 | 0.1500 |
| 1.50 | 0.6667 | | | |

The two are also **aliased with each other** — both are drawn independently and
summed into the same per-mouse offset, so only their root-sum-square is
identifiable.

This mattered because the dashboard was actively directing users at the wrong
dial. Its Method panel claimed *"Random intercept SD … Higher values require
larger N"* — false — while describing `random_slope_sd`, which moves power from
1.00 to 0.15, as merely "between-animal variability in growth rate".

**Resolution.** No attempt to force the parameter to matter, which would be
fabricating an effect. The invariance is documented as a property of the estimand
in a new *Baseline variability* roxygen section, the dashboard text is corrected
to name `random_slope_sd` as the dominant driver, and the tests **pin the
invariance** so a future change to the fitted model surfaces rather than hides.

## R8.3 K.14b: `sd = 0` silently reshuffled the RNG stream — Minor

Found while testing the aliasing. R's `rnorm()` returns `mu` *without calling*
`norm_rand()` when `sigma == 0`:

```c
if(sigma == 0 || !R_FINITE(mu)) return mu;
```

So `baseline_sd = 0` consumed `n` fewer draws per group per replicate than any
non-zero value, shifting every subsequent draw and making zero a discontinuity
rather than the limiting case it reads as. This is what made `baseline_sd = 0`
appear to change power (0.5667 vs 0.6000) when nothing else did — an RNG artefact
that would have been easy to misread as evidence the parameter worked.

Fixed by drawing standard normals and scaling (`sd * rnorm(n)`), which consumes
the stream identically at every SD. Bit-identical to the old form for `sd > 0`,
so no existing result changes.

## R8.4 K.15: the power simulation assumed zero dropout — Major

Every animal contributed every timepoint. Round 3 established that attrition is
the defining feature of these studies — animals are euthanised on an IACUC volume
limit — and the survivor-bias work (§R3.4) turned entirely on it. A power
calculation that assumes complete data is therefore optimistic for every study
the package is built to plan.

Quantified on a two-arm design (control 0.13/day, effect 0.018/day, 400
replicates per cell):

| Observations lost | Power (n=8) | Power (n=12) |
|---|---|---|
| 0 % | 0.770 | 0.917 |
| 21 % | 0.738 | 0.905 |
| 30 % | 0.708 | 0.890 |
| 39 % | 0.645 | 0.835 |

The optimism is real but graceful, and the reason is worth recording: this
dropout is MAR given the observed trajectory, so the LMM likelihood stays
unbiased and power degrades through lost information alone. A design reported at
0.77 is really running near 0.71 at 30 % attrition — enough to justify an extra
animal or two per arm, not enough to invalidate the exercise. **This is a case
where the honest quantification argued against alarm**, and it is recorded so the
next reviewer does not re-litigate it.

New `dropout_limit` argument (default `Inf`, preserving existing behaviour), a
returned `attrition` table, and dashboard controls. The Summary tab now states
the assumption even when no dropout is modelled, so a complete-data power figure
is never read as unconditional.

## R8.5 D.4: dashboard fallbacks encoded the abandoned parameter scale — Major

`mod_power.R` passed `%||%` fallbacks from the **percent-scale** parameterisation
that §2.2 abandoned when the data-generating model moved to the log scale:

```r
control_growth_rate = input$pw_lmm_ctrl_rate     %||% 15,   # should be 0.15
treatment_effect    = input$pw_lmm_tx_effect     %||% 10,   # should be 0.10
random_slope_sd     = input$pw_lmm_rand_slope_sd %||% 3,    # should be 0.05
```

All six input IDs exist with correct log-scale UI defaults, so the fallbacks only
fire when an input reads `NULL` — transiently before the client syncs. Had one
fired, `control_growth_rate = 15` makes `exp(15 · t)` overflow to `Inf` by day 14
and the fit dies with an opaque error. Latent, but a live landmine and a
one-character-per-line fix. Corrected to match the backend defaults.

| ID | Issue | Severity | Status |
|---|---|---|---|
| K.13 | `apriori_power_simulation()` at 0.00 % coverage | Major | ✅ Fixed v0.14.0 — 29 assertions |
| K.14 | §J.4 `baseline_sd` fix is inert for the estimand | Major | ✅ Fixed v0.14.0 — documented + pinned |
| K.14b | `rnorm(sd = 0)` discontinuity in the RNG stream | Minor | ✅ Fixed v0.14.0 |
| K.15 | Power simulation assumed complete data | Major | ✅ Fixed v0.14.0 — `dropout_limit` |
| D.4 | Dashboard fallbacks on the abandoned percent scale | Major | ✅ Fixed v26.07.005 |

## R8.6 K.2 again: a sniffed p-value turned an assertion into a permanent skip — Major

Round 7 reported *"No live `skip()` call remains anywhere in the test suite."* That
was true of bare `skip()`, but the full-suite run for this round still reported
three skips. One of them is a §K.2 name-sniff of exactly the kind Round 7 was
removing:

```r
p_fields <- c("p.value", "p_value", "P_Value", "pvalue", "statistic_p", "Pr(>F)")
...
skip_if(length(all_p) == 0, "No p-values found in dose_response_statistics output")
expect_true(any(all_p < 0.01, na.rm = TRUE))
```

`dose_response_statistics()` names its p-values `linear_pvalue`,
`linear_trend_pvalue` and `quadratic_trend_pvalue`. None matches the sniff list, so
`all_p` was always empty, the skip always fired, and **the assertion beneath it had
never once executed** — in a test named *"trend test detects significant
dose-response (p < 0.01)"*.

The values were never the problem. All four are strongly significant on the
fixture: linear 5.0e-06, linear-trend 6.0e-12, quadratic 3.1e-08, Jonckheere–
Terpstra 1.6e-08. The test would have passed for its whole life had it run. That is
what makes this worth recording rather than quietly fixing: **a skip that fires on
every run is indistinguishable from a pass in the summary line**, and no amount of
green told anyone the dose-response trend test was unverified.

Rewritten against the real field names, plus a direction assertion (`slope < 0`) —
a significant p-value with the wrong sign was previously uncatchable here.

## R8.7 A test that had skipped on every run since it was written — Major

```r
demo_path <- system.file("sample_data", "combo_treatment_synthetic_data.csv", ...)
skip_if_not(nzchar(demo_path) && file.exists(demo_path), "Demo data not installed")
```

Nothing has ever shipped under `inst/sample_data/`; the demo CSVs live in `data/`.
`system.file()` returned `""`, the guard read that as a legitimate "not installed"
condition, and the test skipped unconditionally — reporting an environment problem
that did not exist while the file sat in the repository the whole time.

The second guard (`skip_if_not("Date" %in% colnames(raw))`) was unreachable, and
would have been wrong too: the CSV carries a UTF-8 BOM, which was worth confirming
does not break column detection. It does not — modern `read.csv()` strips it — but
that had never been verified either.

Both guards are now hard assertions: the file is in the repository, so its absence
is a packaging regression rather than a reason to stand down. Added a check that
`Day` actually varies, since the original three assertions would all pass on a
column of zeros.

## R8.8 The one remaining skip is legitimate

`test-bayesian_tumor_growth.R` skips *"brms is installed — cannot test
missing-package path"*. This is an inverse environment guard: the test exercises the
error raised when **brms is absent**, and cannot run where it is present. Correct as
written, and left alone. Recorded here so the next reviewer does not spend time on
it.

| ID | Issue | Severity | Status |
|---|---|---|---|
| R8.6 | Sniffed p-value made a trend-test assertion a permanent skip | Major | ✅ Fixed v0.14.0 |
| R8.7 | Demo-data test skipped on every run since written | Major | ✅ Fixed v0.14.0 |
| R8.8 | brms missing-package guard | — | Legitimate; no action |

---

# Review Round 12 (v0.15.0 — 2026-07-30)

## D.15 resolved: `plot_treatments()` removed, dosing moved onto the plots

D.15 was left open as needing a product decision. The decision: remove it, and
put the information it carried into the plots themselves.

**Why removal was right.** `plot_treatments()` produced a separate panel meant to
be stacked under a growth curve with manually aligned x-axes. It required a
schedule uploaded as its own file; the dashboard never exposed it; and the two
schedule CSVs sat in the dashboard's `inst/sample_data/` for months with nothing
able to open them (§D.12). A visualisation nobody can reach is not a feature.

**The constraint that shaped the replacement**, established by measurement rather
than assumption: dosing timing is not in the data. Across every dataset this
package ships, `Dose` is constant within an animal — 0 of 48 animals in
`master_synthetic_data` have it vary across days. It records *how much*, not
*when*. And the schedule's dosing days (1, 5, 9, 13) are not on the measurement
grid (0, 2, 4, 6, …), so they cannot be inferred from which days were measured
either.

That result is what makes the text-field input correct rather than a shortcut.
Since the user must supply the timing regardless, the design problem is getting a
handful of integers out of them with the least ceremony — not building a richer
import path. A file upload for four numbers is the ceremony that made the old
approach unsmooth.

**What replaced it.** `parse_dose_schedule()` accepts either a bare list applying
to every arm or one line per arm; `dose_schedule_style()` chooses between
discrete marks and a dosing window; `annotate_dose_schedule()` draws the result
in a strip below the panel of any time-axis plot.

Three design points worth recording:

- **Below the panel, not across it.** Vertical lines at dose days cross the data
  and compete with the curves — which is precisely why the original used a
  separate panel. A margin strip keeps that separation without a second plot.
- **Density-adaptive.** Twenty-one daily doses drawn as twenty-one triangles is
  noise; the same schedule as a shaded window reads instantly. Conversely a band
  spanning four intermittent doses hides that dosing was intermittent. The switch
  is automatic at eight doses or ≤1-day spacing, and overridable.
- **Stack only when schedules differ.** The bare input form expands to one entry
  per group, so counting groups would draw N identical rows and imply a per-arm
  difference that does not exist. The check is on the days themselves, which also
  collapses a per-group spec whose arms happen to coincide. This was a real bug,
  caught by a test asserting row counts rather than by reading the code.

**Placement across scales.** The strip is positioned by inverting the y-scale
transform, so it sits below the data on linear, log and sqrt axes alike. This is
the part most likely to be silently wrong — a mark landing among the curves —
and it is asserted on all three.

**The statistical caveat is documented, not omitted.** Marking dose days invites
reading "the curve bent after dose 3" off the picture. With four doses and eight
measurement days some separation will fall near some dose by chance, and growth
curves diverge steadily whether or not anything was given that week. Onset timing
is a claim needing a model with time-varying terms — the GAMM path, or per-day
contrasts — not a visual coincidence. The Info tab says so.

| ID | Issue | Severity | Status |
|---|---|---|---|
| D.15 | Schedule data unreachable; `plot_treatments()` unexposed | Enhancement | ✅ Resolved v0.15.0 — removed and replaced |

Backend suite: +50 assertions. Dashboard: +102.

---

# Review Round 13 (v0.16.0 — 2026-07-30)

## D.16 The dosing-schedule annotation is withdrawn

Added in v0.15.0 (§D.15), removed here. It did not work in practice, and the
decision was to withdraw rather than patch it. `plot_treatments()` and the
schedule datasets stay removed, so the package now carries no dosing-schedule
functionality at all.

**The part worth keeping from this.** The feature shipped with 50 backend and 102
dashboard assertions, all passing. They checked that annotation layers were
added, that marks were positioned below the data range on linear, log and sqrt
scales, that the automatic rug/band switch fired at the right density, that
per-arm rows stacked only when schedules genuinely differed, and that the plot
rendered to a PNG without error.

None of that established the thing that mattered. Every assertion was about the
*construction* of the plot object — layer counts, coordinate values, absence of
errors — and none about what the result looked like to someone using it. A ggplot
layer can be present, correctly positioned in data space, and render without
complaint while still being unusable on screen.

That is a distinction this review has otherwise been good about: §R3.35 and §R3.37
were found precisely by *running* code rather than reading it, and §D.7 by
noticing that the existing testServer assertions verified the harness rather than
the module. The same standard was not met here. The render check produced a PNG
and asserted it was non-empty; it never checked what the PNG contained, and I
inspected the three example images by eye and judged them fine. That judgement
was the weakest link in the chain and it was not treated as such.

For any future plotting feature: an assertion that a layer exists is not evidence
the plot works, and a rendered file of non-zero size is not evidence it is
legible. Either verify against the running app, or treat the feature as
unvalidated regardless of the assertion count.

| ID | Issue | Severity | Status |
|---|---|---|---|
| D.16 | Dosing-schedule annotation non-functional in practice | — | ✅ Removed v0.16.0 |
| D.15 | `plot_treatments()` / schedule datasets | Enhancement | Remains removed |

---

# Review Round 14 (v0.17.0 — 2026-07-30)

**Scope:** Statistical-correctness audit of the analysis surface, driven by
known-answer tests rather than reading. Every finding below survived twelve
previous rounds because the code runs without error and produces output the
dashboard renders.

## R14.1 Every dose-response curve parameter was NA — **Critical**

`dose_response_statistics()` reported `ec50`, `hill_slope`, `lower_limit` and
`upper_limit` as `NA` on every run since the §G.2 rename. The `LL.4()`/`LL.5()`
calls pass `names = c("Slope", "Lower Limit", "Upper Limit", "EC50")`, so the
fitted object carries those; the extraction looked up the drc defaults
`b:(Intercept)`, `c:(Intercept)`, `d:(Intercept)`, `e:(Intercept)`. **Zero of
four matched.**

The tell was in the same file: the direction check twenty lines earlier reads
`coef(dr_model)["Slope:(Intercept)"]` — updated when the names were introduced.
The parameter block was not.

A second bug sat underneath: `statistics$ec50 <- exp(params[...])`. In `LL.4` the
`e` parameter is the EC50 on the natural dose scale, so once the lookup started
working this would have returned ~1e13. (`LL2.4` is the log-parameterised variant
where `exp()` is correct.) Fixing only the names would have replaced NA with a
number wrong by twelve orders of magnitude.

The dashboard rendered all four verbatim — "EC50: NA" in the summary and a table
of NAs — so the entire non-linear dose-response output was dead on screen.

**Fixed.** Parameters are now read by position with a name-based fast path, so a
future relabelling cannot reintroduce this. Verified by simulating from a known
curve (EC50 25, slope 1.5, top 1000) and recovering 29.8 / 1.24 / 997.

**Added:** an EC50 confidence interval. `drc::ED(model, 50, interval = "delta")`
supplies it from the same fit at no cost, and a potency estimate published
without one is a point estimate presented as a fact. The worked example gives
EC50 29.8, 95 % CI [24.4, 35.2].

## R14.2 A harmful single agent was reported as synergy — **Critical**

Fractional effect is `1 − treated/control`, so an arm that *accelerates* growth
has FE < 0. The Loewe index is `min(FE_A + FE_B, 1) / FE_combo`, and the verdict
thresholds are one-sided: `CI < 0.85 ⇒ synergistic`. A negative CI therefore
always cleared the synergy threshold.

Worked case, run end to end: DrugA accelerating growth (rate 0.130 vs control
0.100), DrugB inert, combination near control. Result: **CI = −29.19,
"Synergistic (CI < 0.85)"**. The Bliss difference was +1.24 and the Loewe
difference +1.15, so the combined label logic agreed. The verdict is exactly
inverted, on the arm configuration a reviewer would scrutinise hardest.

Both models are defined for inhibitory agents — Bliss multiplies surviving
fractions, Loewe adds dose-equivalents — so neither has a meaning at negative
effect. The honest output is that the analysis does not apply, not a number
pushed through a threshold.

**Fixed.** When either single agent fails to inhibit, the CI is `NA`, the
interpretation reads "Not evaluable — a single agent did not inhibit growth
relative to control", the overall assessment matches, and a warning fires. This
also removes an inconsistency: the Toxicity path already took this view via
`max(TGI, 0)`, while synergy did not — a disagreement between two modules about
the same edge case is itself evidence one had not considered it.

## R14.3 The Tumor Growth tab claimed a metric it does not produce — **Major**

The Info panel stated *"All modes compute Tumor Growth Inhibition (TGI) for each
treatment group relative to the reference."* `tumor_growth_statistics()` returns
no TGI field, and the tab renders none. TGI is produced only by
`therapeutic_window_metric()` and `weight_corrected_tgi()`, and computed
independently inside `analyze_drug_synergy()`.

The claim predates this review (it read "Both modes…" before Round 11 widened it
to "All"), and Round 11 propagated it without checking — the exact failure that
round was convened to fix.

**Fixed**, and the replacement text says where TGI actually lives and why a
trajectory model does not report it: collapsing a trajectory to a one-day ratio
of group means discards most of what was measured, and a ratio of endpoint means
is precisely where early removals bias the answer.

## R14.4 `pairwise_comparisons` returns three different classes — **Major**

| `model_type` | class of `pairwise_comparisons` |
|---|---|
| `lme4` (default) | `emmGrid` — **not a data frame** |
| `gam` | `summary_emm`, `data.frame` |
| `auc` | `data.frame` |

Consumers written against one shape misbehave on another, silently. The live
instance: `comparisons_title()` guards with `is.data.frame()` before reading
`Adjust_Scope`, so on the **default** path the adjustment-scope suffix is
silently dropped from the table header — the header states the correction but
omits the scope it was applied over, which is the more useful half.

Not fixed here: normalising the return type is a contract change across three
model paths and their tests, and it needs its own round rather than being folded
into a correctness audit. Recorded with the evidence so it is not rediscovered.

## R14.5 Loewe and Bliss disagree structurally, and only one is shown — **Major**

Not a coding error; a property of the linear-Loewe approximation that users are
not told about. For two agents each at fractional effect *f*, Bliss expects
`2f − f²` and linear-Loewe expects `min(2f, 1)`. Setting the combination to
**exactly Bliss-additive** and asking what the Loewe index says:

| FE each | Bliss expected | Loewe expected | CI | verdict |
|---|---|---|---|---|
| 0.20 | 0.360 | 0.400 | 1.11 | additive |
| 0.30 | 0.510 | 0.600 | 1.18 | **antagonistic** |
| 0.40 | 0.640 | 0.800 | 1.25 | **antagonistic** |
| 0.50 | 0.750 | 1.000 | 1.33 | **antagonistic** |
| 0.60 | 0.840 | 1.000 | 1.19 | **antagonistic** |
| 0.70 | 0.910 | 1.000 | 1.10 | additive |

So across roughly FE 0.25–0.65 — the range most active single agents occupy — a
combination that is exactly additive under Bliss is labelled antagonistic by the
index. On a real fitted example the two differences pointed in opposite
directions on identical data: Bliss +0.085, Loewe −0.067.

The dashboard renders only `combination_index$interpretation`. The
`overall_assessment` field, which requires both models to agree before claiming
synergy, is computed and returned but **never displayed** — so users see the
single verdict most prone to this bias and not the conservative one.

Recorded rather than fixed: which model to headline is a scientific choice for
the package owner, not a defect to patch silently.

| ID | Issue | Severity | Status |
|---|---|---|---|
| R14.1 | All four dose-response parameters NA; spurious `exp()` | **Critical** | ✅ Fixed v0.17.0 |
| R14.2 | Harmful single agent reported as synergy | **Critical** | ✅ Fixed v0.17.0 |
| R14.3 | Tumor Growth tab claims TGI it does not produce | Major | ✅ Fixed (dashboard) |
| R14.4 | `pairwise_comparisons` has three return classes | Major | Open — needs its own round |
| R14.5 | Loewe/Bliss structural disagreement; conservative label hidden | Major | Open — owner's call |

---

# Review Round 15 (v0.18.0 — 2026-07-30)

## R14.4 / R14.6 `pairwise_comparisons` normalised — **Fixed**

Round 14 recorded three return classes and left it open. Closing it surfaced a
worse problem underneath.

The three paths returned:

| path | class | contrast column | p-value column | meaning |
|---|---|---|---|---|
| `lme4` | `emmGrid` | `contrast` | `p.value` | **adjusted** |
| `gam` | `summary_emm`/`data.frame` | `contrast` | `p_value` | **adjusted** |
| `auc` | `data.frame` | `comparison` | `p_value` | **raw** |

**R14.6 is the serious half:** the same name `p_value` held the adjusted p-value
on the GAM path and the *raw* one on AUC. The dashboard's forest plot sniffed
`intersect(c("p.value", "p_value", ...))` and never listed `p_adjusted`, so
significance markers came from **unadjusted** p-values on the AUC path and
adjusted ones on GAM — the same plot, the same legend, two different multiplicity
regimes depending on a model selection the reader cannot see from the figure.

Fixed additively, following the B7.1 precedent of declaring rather than renaming:
every path now returns a data frame carrying `contrast`, `P_Value_Adjusted`,
`P_Value_Raw` (where the path reports one), `Adjust_Scope`, `Comparison_Family`
and `P_Adjust_Method`, with all original columns preserved. The dashboard prefers
`P_Value_Adjusted` and keeps the old list only as a fallback for older backends.

Closing R14.4 also fixed its stated consequence: `comparisons_title()` guards with
`is.data.frame()` before reading `Adjust_Scope`, so the default path now gets its
adjustment scope in the header instead of silently dropping it.

## R14.5 The consensus synergy verdict is now shown — **Fixed (dashboard)**

`overall_assessment` — which requires Bliss **and** Loewe to agree before claiming
synergy — was computed, returned, and never displayed. The tab showed only the
Combination Index verdict, which Round 14 measured as reading "antagonistic" for a
genuinely Bliss-additive combination across roughly FE 0.25–0.65.

It now appears above the CI verdict, styled by outcome, with an explicit note that
the CI verdict below reflects Loewe alone. When the two models point in opposite
directions the panel says so, rather than leaving a reader to reconcile two
contradictory labels: they encode different null hypotheses, so disagreement is
information rather than a bug.

## R14.7 Bayesian intervals were mislabelled — **Fixed (dashboard)**

The Info tab stated results are *"posterior medians with 95 % highest posterior
density (HPD) credible intervals"*. Verified against brms directly:

```
brms summary Estimate    = 3.89831
posterior MEAN           = 3.89831   <- matches
posterior MEDIAN         = 3.89553   <- does not
summary CI               = [3.54830, 4.27719]
equal-tailed quantile CI = [3.54830, 4.27719]   <- identical
```

So the point estimate is the posterior **mean**, and the interval is
**equal-tailed**, not HPD.

The subtler issue is that *both* interval types ship under the same column names.
`posterior_summary` comes from `summary(brmsfit)` and is equal-tailed; the
`treatment_effects` and `pairwise_comparisons` tables come from emmeans, which
returns genuine `lower.HPD`/`upper.HPD` — and both are relabelled
`Lower_95_CrI`/`Upper_95_CrI`. One name, two meanings, which is the R14.6 pattern
in a different module.

They coincide for symmetric posteriors and diverge for skewed ones — variance
components, and the back-transformed time ratios in the Bayesian survival model,
where it matters most. The tab now says which table is which.

## Verified correct (recorded so it is not re-audited)

`bayesian_tumor_growth()` recovers a known truth. Simulated at control 0.120/day
against treated 0.070/day (true interaction −0.050), 20 animals, 2 chains:

```
TreatmentDrugA:Day   estimate -0.0487   95% CrI [-0.0514, -0.0459]   Rhat 1.001
Day                  estimate  0.1202   95% CrI [ 0.1183,  0.1222]
```

Both intervals contain the truth, Rhat ≤ 1.01, bulk ESS > 3600. The prior scaling
repaired under §R3.34 is not distorting the posterior.

**No ROPE implementation exists** anywhere in the package. The Help tab claimed
it until Round 11 removed the claim; nothing claims it now. If it is wanted, it is
an addition, not a repair.

**Correction (Round 17):** the sentence above originally also claimed probability
of direction was absent. That was wrong. `emm_p_direction()`
(`utils_bayes.R`) computes it as `max(P(θ>0), P(θ<0))` from the posterior draws,
and it is reported as the `P_direction` column of the pairwise tables in both
`bayesian_tumor_growth()` and `bayesian_body_weight()`. The Round 15 probe
printed `posterior_summary` and `treatment_effects` but not
`pairwise_comparisons`, so the column was never in view. Recorded rather than
quietly edited, because "I looked and it is not there" is a claim a reader would
otherwise act on.

| ID | Issue | Severity | Status |
|---|---|---|---|
| R14.4 | `pairwise_comparisons` had three return classes | Major | ✅ Fixed v0.18.0 |
| R14.6 | `p_value` meant adjusted on GAM, raw on AUC | **Critical** | ✅ Fixed v0.18.0 |
| R14.5 | Consensus synergy verdict computed but never shown | Major | ✅ Fixed (dashboard) |
| R14.7 | Bayesian intervals labelled median/HPD; are mean/equal-tailed | Major | ✅ Fixed (dashboard) |
| — | Bayesian growth recovers known truth | — | Verified |

---

# Review Round 16 (v0.19.0 — 2026-07-30)

**Scope:** the surface Round 15 left unaudited — survival, the toxicity metrics,
and the analytic power path. Two defects found, both reachable from the dashboard
with ordinary data.

## R15.1 Survival could not run without a cage column — **Major**

`survival_statistics()` defaults `cage_column = "Cage"` and used it in three
unguarded places. Both ways of expressing "no cage" failed:

| call | error |
|---|---|
| `cage_column = NULL` (what the dashboard passes) | `argument is of length zero` |
| `cage_column = "Cage"`, column absent | `undefined columns selected` |

`NULL %in% colnames(df)` is `logical(0)`, so `if (cage_column %in% colnames(df))`
errors rather than skipping. The dashboard passes `NULL` whenever the user has not
mapped a cage column, so **the Survival tab failed for every such upload**, with a
message pointing nowhere near the cause.

Notably `classify_cage_structure()` — added later, under §G.2 — guards correctly
with `is.null(cage_column) || !cage_column %in% names(df)`. The newer code knew;
the older code was never revisited.

Fixed by normalising once, early: a `cage_column` naming a column that is not
present becomes `NULL`, and every downstream use guards `NULL`. Verified the
hazard ratio is identical across all three spellings, and that a genuine cage
column is still classified rather than discarded by the new guard.

## R15.2 Weight-loss baselines silently dropped animals — **Critical**

Four functions computed a baseline as `data[data$Day == min(data$Day), ]` — the
**global** earliest study day:

- `therapeutic_window_metric.R`
- `weight_corrected_tgi.R`
- `efficacy_toxicity_bivariate.R`
- `total_benefit_area.R`

Any animal without an observation on that exact day was dropped by the subsequent
merge (therapeutic window) or given an `NA` baseline that propagated into every
percentage derived from it (the other three). Staggered enrolment, a missed first
weighing, or an animal added after the study opened all produce it.

**The bias has a direction, and it is the dangerous one.** Excluded animals leave
the toxicity *denominator*, so reported weight loss is understated and the
therapeutic window reads safer than it is. Worked case — six animals per arm, two
enrolling on day 3 and losing 30 % against 10 % for the rest:

```
reported                 10.000   <- exactly the mean of the four retained animals
truth (all six)          15.622
```

The two most-toxic animals in the arm vanished from the safety metric without a
warning.

The replacement uses **each animal's own first observation**, which is the correct
estimand anyway: percentage weight change is a within-animal quantity, and
anchoring it to a day the animal was not measured on is meaningless even when the
row happens to exist. Note the corrected figure is 15.622 rather than 16.667 —
the late animals' true observable loss is measured from day 3 (26.9 %), not from a
day-0 weight they never had. A test asserting 16.667 would be asserting an
unobservable quantity.

## Verified correct (recorded so it is not re-audited)

**Survival estimates.** Exponential survival simulated at 0.10/day against
0.05/day (true HR 0.5, n = 60/arm): estimated HR **0.5216**, 95 % CI
[0.345, 0.788] containing the truth. Median survival matched `survfit` exactly
(9.699 for both), and the KM median CI [6.63, 13.74] contains the theoretical
6.93 — the apparent gap from the theoretical median is sampling variability in
that draw, not a defect.

**Analytic power.** Matches `stats::power.t.test` to the printed precision across
every cell tested:

| d | n | package | `power.t.test` | diff |
|---|---|---|---|---|
| 0.5 | 10 | 0.18384 | 0.18384 | 0.00000 |
| 0.5 | 20 | 0.33771 | 0.33771 | 0.00000 |
| 0.8 | 10 | 0.39494 | 0.39494 | 0.00000 |
| 0.8 | 20 | 0.69340 | 0.69340 | 0.00000 |
| 1.0 | 10 | 0.56198 | 0.56198 | 0.00000 |
| 1.0 | 20 | 0.86895 | 0.86895 | 0.00000 |

| ID | Issue | Severity | Status |
|---|---|---|---|
| R15.2 | Weight-loss baselines dropped animals; understated toxicity | **Critical** | ✅ Fixed v0.19.0 |
| R15.1 | Survival could not run without a cage column | Major | ✅ Fixed v0.19.0 |
| — | Survival HR / median / median CI | — | Verified correct |
| — | Analytic power vs `power.t.test` | — | Verified exact |

---

# Review Round 17 (v0.20.0 — 2026-07-31)

**Scope:** the survival internals and Bayesian modules flagged as unaudited. One
defect, and a good deal verified correct.

## R16.1 The max-treedepth diagnostic counted healthy sampling as saturation — **Major**

```r
max_td_val <- max(td, na.rm = TRUE)             # the OBSERVED maximum
n_maxtd    <- sum(td >= max_td_val, na.rm = TRUE)
```

The count compared each draw against the maximum treedepth the sampler *happened
to reach*, not against the configured `max_treedepth` limit. When sampling is
healthy and never approaches the limit, this counts every draw at the modal depth
as a hit.

Measured on a two-parameter Weibull AFT:

```
treedepth distribution:   1 -> 106 draws,  2 -> 1469,  3 -> 1425
configured limit:         10
draws at the limit:       0          <- the true diagnostic
reported:                 1425       <- 95% of draws, apparently alarming
```

**This is the first finding in the review that errs toward false alarm rather
than silence**, and the cost is the same in the end. A number that is always
large is one nobody can act on, and it hides the genuine saturation the metric
exists to detect. A user seeing "1425 iterations hit max treedepth" would
reasonably raise the treedepth or start reparameterising a model that was
sampling perfectly.

Fixed by reading the configured limit from the fitted object, defensively across
backends, falling back to Stan's default of 10 rather than inferring it from the
draws. Reported count on the same model: **0**.

A documentation mismatch surfaced alongside. The roxygen claimed
*"`clean = TRUE` iff all three pass (no divergences, no max-treedepth hits,
E-BFMI ≥ 0.3)"*, but `clean_flag` has never included treedepth. The code is right
— hitting the limit makes sampling slow, not wrong, so an inefficient run should
not be labelled untrustworthy — so the documentation was corrected to match.

## Verified correct (recorded so none of this is re-audited)

**Competing risks / Aalen-Johansen.** Built a case with heavy tumour-burden
removals and compared against Kaplan-Meier:

| arm | 1 − KM | Aalen-Johansen | competing removals |
|---|---|---|---|
| Control | 0.4366 | 0.30 | 8 |
| DrugA | 0.3190 | 0.25 | 7 |

KM overstates weight-loss incidence by 14 and 7 percentage points — exactly the
direction and magnitude the AJ estimator exists to correct. The `pstate` rows sum
to 1.0, the internal consistency check for a multi-state fit, and the states are
correctly labelled `(s0) / weight_loss / removed`.

**Firth correction.** Under monotone likelihood (one arm with zero events, where
the standard partial likelihood diverges to −∞): finite HR 0.0066, 95 % CI
[0.00033, 0.133], `method_used = "coxphf"`. With `firth_correction = FALSE` it
degrades to a log-rank test rather than reporting a broken Cox fit.

**Proportional-hazards test.** Correct in both directions — `cox.zph` global
p = 0.426 on PH-holding data (not flagged), p = 0.011 on deliberately crossing
hazards (flagged).

**Bayesian survival.** Weibull AFT on exponential data with a true time ratio of
2.0 and true HR 0.5: time ratio **1.798**, 95 % CrI [1.259, 2.490]; HR **0.549**.
Posterior-predictive coverage is near-nominal (0.5125 / 0.800 / 0.975 against
0.50 / 0.80 / 0.95), zero divergences.

**Bayesian synergy.** True interaction terms −0.030 / −0.025 / −0.070 recovered
as −0.0319 / −0.0272 / −0.0727. Bliss excess carries a credible interval
(median 0.071, lower bound 0.040 excluding zero), so the Bayesian path answers the
"does the interval exclude zero" question directly rather than by resampling.

Worth noting this run reproduces §R14.5 independently: with FE_A ≈ 0.49 and
FE_B ≈ 0.44 the observed combination TGI of 78.7 % exceeds the Bliss expectation
of 71.6 % (synergy) while falling below the linear-Loewe expectation of 93.2 %
(antagonism). The structural disagreement is not confined to the frequentist path.

## Recorded, not fixed

**API inconsistency.** `survival_statistics()` takes `censor_column`;
`bayesian_survival()` takes `event_column` for the same quantity. The dashboard
passes each correctly so nothing is broken, but a user moving between the two
functions has to know. Renaming is a breaking change and belongs in a deliberate
API pass, not a correctness audit.

| ID | Issue | Severity | Status |
|---|---|---|---|
| R16.1 | Max-treedepth counted against the observed max, not the limit | Major | ✅ Fixed v0.20.0 |
| R16.2 | `censor_column` vs `event_column` across survival entry points | Minor | Recorded |
| — | Competing risks / Aalen-Johansen | — | Verified correct |
| — | Firth correction under monotone likelihood | — | Verified correct |
| — | `cox.zph`, both directions | — | Verified correct |
| — | Bayesian survival recovery + PPC calibration | — | Verified correct |
| — | Bayesian synergy recovery + Bliss interval | — | Verified correct |

## Round 17 addendum — the last two Bayesian modules

**Bayesian dose-response.** Simulated from a known Emax curve (EC50 25, Hill 1.5,
top 1000, bottom 100):

| parameter | truth | posterior median | 95 % CrI |
|---|---|---|---|
| EC50 | 25 | **25.65** | [22.27, 29.66] |
| Hill | 1.5 | **1.48** | [1.28, 1.74] |
| Emax | 0.90 | **0.902** | [0.848, 0.952] |

All three intervals contain the truth, Bayesian R² 0.957, zero divergences.

Worth noting against §R14.1: on the *same* generating curve the frequentist `drc`
fit returned EC50 29.83, 95 % CI [24.4, 35.2] — also containing the truth, but
shifted high and wider. The Bayesian path is the better-behaved of the two here,
which is the opposite of the usual assumption that the frequentist fit is the
conservative default.

**Bayesian body weight.** True control slope −0.02 g/day against −0.10 for the
treated arm (true interaction −0.08): interaction estimated **−0.0845**, 95 % CrI
[−0.0908, −0.0783]; control slope −0.0165, CrI [−0.0208, −0.0122]. Both contain
the truth.

`n_max_treedepth` reads **0** on both modules, confirming the §R16.1 fix on models
other than the one it was found on.

**Probability of direction is implemented and correct.** `emm_p_direction()`
returns `max(P(θ>0), P(θ<0))` from `emmeans::as.mcmc.emmGrid` draws — the standard
definition, correctly bounded to [0.5, 1] — and appears as `P_direction` in the
pairwise tables of `bayesian_tumor_growth()` and `bayesian_body_weight()`.

### Audit coverage at the close of Round 17

Every analysis entry point has now been either verified against a known answer or
repaired:

| Surface | Outcome |
|---|---|
| Tumour growth (lme4 / GAMM / AUC) | Verified; R14.4 / R14.6 fixed |
| Dose-response (frequentist) | R14.1 fixed (all four parameters were NA) |
| Drug synergy | R14.2 fixed; R14.5 recorded as a design choice |
| Therapeutic window / weight loss | R15.2 fixed (animals silently dropped) |
| Survival (Cox / KM / Firth / PH / competing risks) | Verified; R15.1 fixed |
| Analytic power | Verified exact against `power.t.test` |
| LMM power simulation | K.13–K.15 fixed in an earlier round |
| Bayesian tumour growth | Verified |
| Bayesian survival | Verified; R16.1 fixed |
| Bayesian synergy | Verified |
| Bayesian dose-response | Verified |
| Bayesian body weight | Verified |

---

# Review Round 18 (v0.21.0 — 2026-07-31)

## R17.2 The Loewe / Combination Index path is removed — **breaking**

R14.5 recorded that the index disagreed with Bliss and left the decision open.
Mapping the disagreement made the call obvious. Setting the combination to
*exactly* Bliss-additive across the (FE_A, FE_B) grid:

```
      0.1   0.2   0.3   0.4   0.5   0.6   0.7   0.8   0.9
0.2     .    .    .    X    X    X    X    X    .
0.3     .    .    X    X    X    X    X    X    .
0.5     .    X    X    X    X    X    X    .    .
0.7     .    X    X    X    X    .    .    .    .
```

**42 % of cells disagree, and every disagreement is antagonistic. Not one cell
reads synergistic.**

The cause is that what was labelled "Loewe" was not Loewe. True Loewe additivity
is dose-equivalence, \eqn{CI = d_A/D_A + d_B/D_B}, which requires a dose-response
curve per agent — data these single-dose designs do not collect, as the package's
own documentation acknowledged. The stand-in, `min(FE_A + FE_B, 1) / FE_combo`, is
**response additivity**: a different null, and one that fails the sham-combination
test. Combine a drug with itself and response additivity predicts twice the
fractional effect, so an agent at FE = 0.5 should reach 100 % inhibition. It will
not, so the method calls a drug antagonistic with itself. Any null that fails that
test will label genuine combinations antagonistic, which is exactly the pattern
above.

Removed: `loewe_additivity`, `combination_index`, `Loewe_CI` (bootstrap draw),
`loewe_summary` (Bayesian), the `Loewe Expected` rows, `Loewe_Difference` and
`Combination_Index` over-time columns, `peak_ci_synergy`, and the exported
`plot_combination_index()`. `plot_synergy_combined()` went too — its only job was
stacking the CI plot beneath the trend plot, and a "combined" plot that combines
nothing is worse than no function.

The verdict is now Bliss alone. On a worked example the change is visible: a
combination the CI called *antagonistic* is now correctly labelled **Synergy**.

Bliss is retained because it has a defensible probabilistic reading — independent
action on the surviving fraction — and because its excess already carries a
bootstrap interval, so the label can be read against uncertainty rather than a
threshold alone. If a Loewe analysis is genuinely needed, it requires collecting
per-agent dose-response curves; that is a study-design change, not a code change.

**A second definition surfaced during removal.** `plot_combination_index()` was
defined twice — once in `R/plot_combination_index.R` and again inside
`R/analyze_drug_synergy_over_time.R`. Whichever file R sourced last won. Nothing
detected it, and it is the kind of thing that makes a "fix" appear not to take.

## R17.3 Three dashboard calls pointed at functions that do not exist — **Major**

| call | why it failed |
|---|---|
| `mouseExperiment::plot_survival` | removed from the backend in `ace5b94` |
| `mouseExperiment::prepare_dose_data` | internal helper, never exported |
| `mouseExperiment::generate_summary_statistics` | internal helper, never exported |

All three sat inside `tryCatch`, so every survival and dose-response run threw,
logged a caught error, and took a fallback. Users saw output, so nothing looked
wrong — the classic silent degradation this review keeps finding.

The consequences were not cosmetic:

- **Dose-response:** `result$analysis_data` was never set, so three plot
  renderers hit a silent `req(ad)` and **the scatter, box and trend plots all
  rendered blank**.
- **Survival:** the comment reads *"Use the exported plot_survival() function
  from the package (matches demo notebook approach)"*. That intended plot has
  never once been drawn; every user has been looking at the fallback.

Fixed by returning `analysis_data` from `dose_response_statistics()` — the frame
the analysis actually ran on, rather than a re-derivation that could drift from it
(the §R14.4 principle) — and by building the KM plot directly in the dashboard.

A permanent guard now scans every `mouseExperiment::` call in the dashboard and
fails if any does not resolve to an exported function. It strips comments first,
because comments naming a removed function are wanted; only live calls matter. The
check is four lines and would have caught all three the day they broke. This is
the same cross-repo staleness as §R4.D2, where the suite passed against a backend
six releases old.

| ID | Issue | Severity | Status |
|---|---|---|---|
| R17.2 | Loewe/CI computed response additivity; biased to antagonism | Major | ✅ Removed v0.21.0 |
| R17.3 | Three dashboard calls to non-existent backend functions | Major | ✅ Fixed + guarded |
| — | `plot_combination_index()` defined twice | Minor | ✅ Resolved by removal |

---

# Review Round 19 (v0.22.0 — 2026-08-05)

**Scope:** the surfaces listed as "not investigated" — plus `R CMD check`, which
had never been run during this review and immediately found what `testthat`
structurally cannot.

## R18.1 Five `pkg::fn` calls could never resolve — **Major**, four of them live

`::` requires the object to be **exported**. These five are visible inside their
namespaces via imports, but not exported, so every call throws:

| call | where it actually lives | consequence |
|---|---|---|
| `lme4::influence` | `influence` is a stats generic; lme4 registers the *method* | Cook's distance and DFBETAS **NULL on every lme4 run** |
| `stats::make.names` | base | error in the Bayesian survival coefficient fallback |
| `brms::Gamma` | stats | error whenever `family = "gamma"` |
| `brms::update` | stats generic | error in the Bayesian power simulation |
| `brms::ebfmi` | not exported by brms at all | guarded by `exists()`, so never live |

The influence case is the one that matters. `build_lmm_influence()` wraps the call
in `tryCatch`, so the failure was silent and `diag_cooks_distance` /
`diag_dfbetas` came back `NULL` on **every** run — while the dashboard Info tab,
written in Round 11, advertised them: *"Influence measures (Cook's distance,
DFBETAS) are also available: they identify individual animals whose removal would
materially change the conclusion."* Documented in Round 11, never once produced.

**Fixing the namespace was not sufficient.** `influence.merMod` works by
case-deletion refitting, which re-evaluates the original model call. That call
records `data = analysis_df` — a local of the fitting function that no longer
exists once a caller holds the result — so the refit failed with
`object 'analysis_df' not found`. The repair refits once from the stored model
frame, where the data is in scope, and takes influence from that. The extra fit
is negligible against the n refits influence performs anyway.

## R18.2 Roxygen markdown mode corrupted six help files — **Major**

`DESCRIPTION` sets `Roxygen: list(markdown = TRUE)`. In markdown mode `\%` is a
*markdown* escape, so roxygen emits a literal backslash **plus** an escaped
percent — `\\%` — which Rd cannot parse. The failure is not local: the error
cascades, and every subsequent `\item` and section header in the file is lost.

`apriori_power_simulation.Rd` was the worst affected — 17 parse warnings, and
`R CMD check` reported **ten parameters as undocumented** because their `\item`
entries had been swallowed. Six help files carried the malformed form.

The correction has a boundary worth recording, because I got it wrong first time:
roxygen does **not** escape `%` inside literal Rd macros (`\code{}`, `\eqn{}`,
`\deqn{}`), so there it must stay `\%`. A blanket unescape broke three of those,
turning the percent into an Rd comment that ate the rest of the line. Both
directions are now pinned by tests.

`R CMD check` went from **8 WARNINGs / 5 NOTEs** to **5 / 5**, with the remaining
warnings cosmetic (non-ASCII source, import masking, vignette packaging).

## Verified against known answers (recorded so none is re-audited)

| Surface | Check | Result |
|---|---|---|
| `calculate_volume()` | all six formulas vs hand calculation, plus the height fallback | exact |
| `tumor_doubling_time()` | vs `ln(2)/r` at r = 0.05 / 0.10 / 0.20 | exact to 1e-6, R² = 1 |
| `tumor_auc_analysis()` | trapezoid on a linear curve with a closed-form integral | 4000 / 3000 exactly |
| `volume_to_mass()` | 1000 mm³ and 1 cm³ at density 1.0 | both 1.0 g |
| `detect_volume_units()` | mm³-scale and cm³-scale magnitudes | correct both ways |
| `cage_icc()` | vs a manual `VarCorr` computation | agrees to 1e-8 |
| GAMM | recovery of a plateauing trajectory | RMSE 0.038; effect absent at day 0–6 (p = 0.62, 0.28), present at day 14 (p = 7e-4) |
| `efficacy_toxicity_bivariate()` | vs simulated 2 % / 12 % weight loss and hand-computed TGI | 2.14 / 12.00; TGI 65.01 vs 64.9 |
| `weight_loss_threshold()` | KM events and log-rank on a separable design | 0 vs 8 events, p = 4.9e-05 |
| `build_html_report()` (dashboard) | builds, self-contained, inlines five tables | smoke-verified |

**A caveat on all of the above.** Every verification used data I constructed. That
catches wrong formulas and broken plumbing, which is what it found. It does not
catch a formula that is right for a simulation and wrong for a real assay, so
these are necessary rather than sufficient — worth one spot-check against a
dataset whose answer is already known.

| ID | Issue | Severity | Status |
|---|---|---|---|
| R18.1 | Five unresolvable `pkg::fn` calls; influence diagnostics always NULL | **Major** | ✅ Fixed v0.22.0 |
| R18.2 | Markdown-mode percent escaping corrupted six Rd files | Major | ✅ Fixed v0.22.0 |
| R18.3 | Two datasets shipped without `.rda` or documentation | Minor | ✅ Fixed v0.22.0 |
| — | Nine analysis surfaces verified against known answers | — | Verified |

## R19.1–R19.5 The five exports with no test — closed

Scanning exports against the test corpus found 37 of 42 referenced and five not:
`bayesian_power_analysis`, `bayesian_synergy_over_time`, `bayesian_twm_from_data`,
`tg_mcmc`, `tg_priors`.

That list was not academic. `bayesian_power_analysis()` had carried the
unresolvable `brms::update` call fixed under §R18.1 — a shape test alone would
have failed loudly on it.

**Writing the tests immediately found a second live bug.** The §R17.2 Loewe
removal had left a trailing comma in `bayesian_synergy_over_time()`:

```r
peak_synergy = list(
  bliss = peak_bliss_day,      # <- dangling
)
```

`argument 2 is empty` on every call. It survived the Round 18 suite because the
function had no test at all, which is precisely the gap this round exists to
close. Two of the five untested exports were therefore broken, not merely
unverified — a 40 % defect rate in the untested set, against a suite that was
otherwise green at 906.

`tg_mcmc()` and `tg_priors()` get behavioural rather than shape tests: their whole
job is to override the individual arguments, and a silent failure to do so is the
§K.4 class — the user's sampler settings would be ignored with no symptom. Both
override correctly, and both reject a bare list rather than half-applying it.

A standing scan now asserts that **every export is referenced by at least one
test**, so a new export cannot be added without one.

| ID | Issue | Severity | Status |
|---|---|---|---|
| R19.3 | Trailing comma from the Loewe removal broke `bayesian_synergy_over_time()` | **Major** | ✅ Fixed v0.22.0 |
| R19.1–5 | Five exports with no test | Process | ✅ Fixed — 40 assertions + a standing scan |


---

# Review Round 20 (v0.22.0 — 2026-09-29)

**Scope.** A full re-audit of `R/`, the shipped datasets, examples, vignettes and README. Seven reviewers ran in parallel and a lead consolidated their findings, with roughly 200 executed reproduction scripts. The lead independently re-ran every Critical below, or confirmed it line by line where marked, before recording it. Nothing is recorded on one reviewer's word.

**What was different this time.** Rounds 15–19 verified each estimator against a known answer on *clean* simulated data, and the Round 19 caveat said so. This round fed the same functions the defects that real preclinical exports carry:

- ear-tag IDs reused in every arm;
- animals removed at the volume limit;
- animal-to-animal growth-rate variance;
- Gompertzian rather than exponential growth;
- two or three cages per arm;
- staggered enrolment;
- column names with spaces.

Almost every Critical below is invisible on clean data and appears immediately on realistic data. That is the main finding of the round, and the reason earlier verification tables, all correct for what they tested, did not catch these.

**Baseline at HEAD (`7c2ebc4`).**

| Check | Result |
|---|---|
| `devtools::test()` | 986 expectations, 0 failures, 1 legitimate skip, **39 unasserted warnings**; 8.8 min, of which about 340 s is Stan compilation |
| Line coverage (`Rscript coverage.R --bayes`) | 81.0 % overall. Lowest: `plot_tumor_growth.R` 28 %, `calculate_dates.R` 41 %, `bayesian_config.R` 53 %, `bayesian_tumor_growth.R` 56 %, `apriori_power_analysis.R` 56 %, `bayesian_survival.R` 57 % |
| Bayesian tests | every one runs with `plots = FALSE`, so no Bayesian plotting code has ever executed under test |
| `R CMD build` | **fails**: the registered vignette does not knit (R20.49) |
| `R CMD check --as-cran --ignore-vignettes` | **1 ERROR** (examples, R20.50), 3 WARNINGs, 7 NOTEs. The Round 19 figure of "5 WARNINGs / 5 NOTEs" does not reproduce |
| `R CMD INSTALL` into an empty library | OK |

## R20-A Cross-cutting themes

Five patterns account for most of the findings. Fixing each at its root is cheaper and more durable than fixing the sites one by one.

### T1. Animal identity comes from the raw ID column (Critical in eight places)

§R3.11 introduced `make_mouse_key(treatment, id, cage)` and called IDs reused across groups "the normal case". It was applied to the baseline, AUC, endpoint and permutation paths, and to none of the models. Wherever a random effect or a per-animal reduction is keyed on the raw ID, mouse "1" in Control and mouse "1" in DrugA become one animal. Nothing on screen says so, because the summaries count animals with the composite key.

| Site | Consequence (executed) | Item |
|---|---|---|
| `tumor_growth_statistics()` (lme4 and GAM random effects) | SE 0.097 → 0.030, df 36 → 383. Null false-positive rate per contrast is 0.52 (vs 0.06) | R20.3 |
| `analyze_body_weight()` | null familywise rejection 0.71 vs 0.05 | R20.3 |
| `bayesian_tumor_growth()`, `bayesian_body_weight()`, `bayesian_synergy()` | CrI width 0.18, vs 0.64 with unique IDs | R20.3 |
| `bayesian_dose_response()` last-observation reduction | a control mouse is dropped whenever an ID-mate in another arm lived longer | R20.3 |
| `repeated_measures_anova()`, `build_lmm_influence()` | same pooling | R20.3 |
| `analyze_drug_synergy()` (cage not in the key) | 4 "animals" per arm instead of 8 on the shipped demo | R20.3 |
| `survival_statistics()`, `analyze_drug_synergy_over_time()` | require a column literally named `ID`. The over-time function has no `id_column`, so every animal in an arm gets the key `"Arm\|\|\|"` | R20.15 |
| dashboard survival reduction | 32 animals become 8 records | dashboard R20.D2 |

**Root fix:** build one internal grouping column from `make_mouse_key(treatment, id, cage)` at the top of every entry point. Use it for every random effect and every per-animal reduction. Make `make_mouse_key()` reject NULL or zero-length parts; today `paste()` silently recycles them. Add one test that runs every entry point on reused versus unique IDs and asserts identical output.

### T2. Dropout is handled per site, and several sites still condition on survival

§R3-G chose a likelihood-based estimand, valid under MAR, and wrote `model_endpoint_means()` for it. The sites below do one of three things wrong:

- they don't use it;
- they use it for the point estimate but not the interval;
- they rely on a model form that cannot extrapolate.

| Site | Mechanism | Direction | Item |
|---|---|---|---|
| `analyze_drug_synergy()` default | log-linear LMM extrapolates the removed control arm to 28,544 mm³ (about 3,000 mm³ observed) | TGI ↑; synergy invented or erased | R20.1 |
| synergy and TWM intervals | last-observation bootstrap around a model-based point estimate | point estimate falls outside its own CI | R20.2 |
| AUC path of `tumor_growth_statistics()` | each animal integrated over its own follow-up (R3.3 never applied) | can reverse the sign of the effect | R20.4 |
| `efficacy_toxicity_bivariate()` | an animal's day-6 volume vs the control's day-21 mean | a lethal, inactive arm scores as most efficacious | R20.9 |
| `body_weight_auc()` | per-animal AUC truncated at euthanasia | the lethal arm scores safest | R20.10 |
| `total_benefit_area()` | per-day survivor mean | an arm that loses half its animals ranks #1 | R20.11 |
| `dose_response_statistics()` | each animal's own last day; missing volumes imputed as min/2 | EC50 7.5 vs 2.2 true; fabricated shrinkage | R20.14, R20.17 |
| `repeated_measures_anova()` | NA volumes imputed as min/2 | efficacy exaggerated | R20.26 |
| `model_endpoint_means()` | random intercept only | TGI −6 points under informative dropout | R20.29 |

### T3. The default inference is not calibrated

| Test | Nominal | Measured | Item |
|---|---|---|---|
| Treatment × Day in the default intercept-only LMM (slope SD 0.02) | 0.05 | **0.73** | R20.5 |
| Survival Cox with `cluster(cage)`, 2 cages × 5 mice per arm | 0.05 | **0.28** | R20.6 |
| Analytic ANOVA power, k = 3, d = 1, n = 8 | 0.80 claimed | **0.37** | R20.7 |
| GAM contrasts (residual df ≈ number of observations) | 0.05 | 0.12–0.22 | R20.28 |
| Jonckheere–Terpstra with the direction chosen from the data | 0.05 | 0.096 | R20.20 |
| Power-simulation LRT, n = 5 per arm | 0.05 | 0.09 | R20.33 |

### T4. Fixes recorded as done that are not in the code

This review's longest-running failure mode, a fix that never executes, recurs in a new form. Either the status table says ✅ and the code at that site never changed, or it changed at one site and not at its siblings.

| Earlier item | Recorded | Actual | Item |
|---|---|---|---|
| R3.3: AUC over each animal's own window | ✅ Fixed v0.8.0 | the v0.8.0 commit `df435d5` never touched the AUC path | R20.4 |
| R3.6: control-arm uncertainty in dose-response | ✅ Fixed v0.7.0 | not applied to `bayesian_dose_response()` | R20.36 |
| R3.14: one row per animal for survival | ✅ | not applied to `bayesian_survival()` | R20.39 |
| R3.30: volume units resolved, not assumed | ✅ | mm³ still hard-coded in five functions | R20.27 |
| R3.8: prior-vs-posterior plot | ✅ | has no prior layer for TG, BW or synergy | R20.40 |
| R14.2: harmful agent reported as synergy | ✅ Fixed v0.17.0 | fixed in the label only | R20.8 |
| §A.4: LOO / Pareto-k diagnostics | ✅ | NULL whenever any k > 0.7, which is exactly when it matters | R20.35 |
| Round 19: R CMD check status | 5 WARNINGs / 5 NOTEs | 1 ERROR (examples); build fails (vignette) | R20.49, R20.50 |
| `7c2ebc4`: vignette "now knits cleanly" | ✅ | 12 errors | R20.49 |
| Round 17: Firth CI verified | verified | that was the Wald interval, not the profile interval | R20.24 |

**Process fix:** a status entry is closed by a test that fails on the pre-fix code, not by a commit message. For sibling sites (R3.14, R3.30, R3.6), the closing test should iterate over every function in the family.

### T4b. Documented arguments that change nothing

- `necrotic_handling = "exclude"` on the AUC, growth-rate and permutation paths
- `dose_column` in `tumor_growth_statistics()` and in `survival_statistics()`
- `control_group_name` in `dose_response_statistics()`
- `random_effects_specification` on the GAM path
- `reference_group` in `body_weight_auc()`
- `calculate_volume()`'s formula whenever a `Volume` column already exists
- `extrapolation_points = 0` in `tumor_auc_analysis()`
- `n_comparisons` when `p_adjust_method = "none"`

Details are in R20.30 and the Minor table. The Round 7 parameter-sensitivity pattern (§K.4) catches all of these. Extending `test-param_sensitivity.R` to every documented argument is the durable fix.

---

## R20-B Critical

### R20.1 Synergy's default estimand extrapolates the removed control arm; TGI is overstated by about 50 points and real synergy is erased — **Critical**

`R/utils_endpoint.R:193,202` (`model_endpoint_means`), reached from `analyze_drug_synergy()` with its default `endpoint_method = "model"`. The default evaluation day is the last day in the data (`analyze_drug_synergy.R:148-150`).

```r
d$.logv <- log(pmax(d$Volume, min(pos) / 2))
lme4::lmer(.logv ~ Treatment * Day + (1 | MouseKey), ...)
```

The model forces log-volume to be linear in Day within each arm. Real xenograft growth decelerates on the log scale (Gompertzian). The control arm leaves the study at the volume limit, so at the default evaluation day its mean is a straight-line extrapolation past its own data. That pushes every TGI and the Bliss expectation toward 100 % and compresses any real excess toward zero. The same misfit biases the excess even on days when controls are still observed.

On the dashboard's own demo, `combo_treatment_synthetic_data.csv` (lead re-run):

```
model control mean, day 32      28,544 mm³
observed control, day 32        ~3,000 mm³ (one animal left; largest ever 3,188)
reported TGI                    aPD1 88.2 %   HDACi 84.8 %   combo 100 %   → "Synergy"
```

Gompertz truth (K = 6000), 60 studies, evaluated on the default day 28:

| Quantity | Truth | Reported |
|---|---|---|
| Control volume | 4,678 | 46,028 |
| TGI A / B / combo | 27.9 / 22.3 / 59.8 | 80.8 / 75.0 / 94.4 |
| Bliss excess | +0.157 | −0.004 (labelled Additivity in 44 of 60) |
| Bliss excess at day 14, controls still on study | +0.078 | −0.005 |

A spline time basis, `ns(Day, 3) × Treatment`, recovers +0.073 at day 14. The R3-K validation (5.3 pp error) passed because its simulator used per-animal exponential growth, which is the fitted model's own form.

**Fix:**
- Use a spline (or Gompertz) time basis per arm.
- Never evaluate an arm beyond its last day with at least about 50 % of its animals observed. Default the evaluation day to the minimum of that day across arms; otherwise stop, or report the extrapolation distance.
- Don't floor pre-palpable zeros at min/2 on the log scale.
- Add a Gompertz-truth test.

The same helper backs the endpoint TGIs in `therapeutic_window_metric()`, `weight_corrected_tgi()` and `efficacy_toxicity_bivariate()`.

### R20.2 Synergy and TWM intervals describe a different estimator from their point estimates — **Critical**

`R/analyze_drug_synergy.R:174-185, 222-235, 303-311, 375-420`; `R/therapeutic_window_metric.R:133-143, 202-205, 244-268`; `R/utils_synergy.R:107`.

Under the default `endpoint_method = "model"`, the headline TGI, Bliss difference and TWM are model-based geometric means at the evaluation day. The following are instead computed from each animal's own last observation, which is a different day per animal, averaged arithmetically:

- `synergy_ci`
- the Welch t-tests
- the QQ and box diagnostics
- `twm_ci`

`utils_endpoint.R:52-56` itself calls this the most biased estimator. The TWM code says so directly: *"The model path has no per-mouse draw, so resample the last-observation values"*. `utils_synergy.R:107` also reports the bootstrap median instead of the point estimate.

```
dashboard demo (lead re-run)   aPD1 TGI 88.2 %          its "95 % CI" [22.8, 53.5]
                               Bliss difference +0.018  Bliss_Excess_FE CI [0.279, 0.755]
volume-limit dropout, no tox   Drug TGI 72.1            CI [33.2, 66.6]
                               TWM 8.52                 CI [3.88, 8.04]
```

With a Bliss-additive truth and removal at 2,000 mm³, the TGI_A interval covers the truth in only 43–59 % of studies (92 % without dropout). The dashboard tells users to trust the interval over the label, and renders a green "excludes zero" note from it. Its TWM "separable" verdict (`mod_toxicity.R:1605`) is built on `TWM_Lower`/`TWM_Upper`.

**Fix:**
- Bootstrap the statistic actually reported: resample animals within arm and refit each resample (200–500 reps is enough). Alternatively, use a delta-method or parametric interval from the EMM vcov on the log scale.
- Report the point estimate, not the bootstrap median.
- Base the tests and diagnostics on the same estimand.
- For TWM, resample each animal's (volume, weight-loss) pair jointly. Today they are drawn independently, which inflates or shrinks the width depending on the sign of their correlation.

### R20.3 Random effects and per-animal reductions key on the raw ID, so reused IDs pool different mice — **Critical**

See T1 for the site list. Locations:
- `tumor_growth_statistics.R:224,228`
- `tgs_gam.R:71-77`
- `analyze_body_weight.R:84,212-216,306-307`
- `bayesian_tumor_growth.R:321-335`
- `bayesian_body_weight.R:237-252`
- `bayesian_synergy.R:61-69`
- `bayesian_dose_response.R:229-234`
- `me_result.R:346`
- `analyze_drug_synergy.R:168-185`

```r
paste0("(1|", bt(id_column), ")")          # tumor_growth_statistics.R:224
ID = as.factor(df[[id_column]])            # analyze_body_weight.R:84
```

Same data, with IDs numbered 1–10 within each arm versus globally unique (lead re-run):

```
                    SE      df    "B − A" adj. p    random-effect levels
unique IDs        0.097     36         1.00                40
reused IDs        0.030    383         0.004               10
```

Across simulations:
- **Null false-positive rate per contrast** (no cage column): lme4 0.52 vs 0.06; GAM 0.51 vs 0.07.
- **Body weight:** familywise rejection 0.71 vs 0.05; SE ratio 0.30; `n_subjects` reported as 8 for 24 mice.
- **Bayesian tumour growth:** CrI width 0.18 (reused) vs 0.64 (unique) vs 0.91 (lmer with correct grouping).

The shipped `combo_treatment_synthetic_data.csv`, which is also the dashboard demo, reuses the codes L/R/N/LR in every cage. The defect therefore fires on the package's own data: 4 ID levels for 32 animals.

**Fix:** T1's root fix.

### R20.4 The AUC path still integrates each animal over its own follow-up: R3.3 was never applied — **Critical**

`R/tumor_growth_statistics.R:470`; `R/tgs_path_auc.R:136-137,165`.

```r
auc_value <- calculate_auc(subject_data[[time_column]], subject_data[[volume_column]])
```

R3.3 is recorded as "✅ Fixed v0.8.0" (status table, line 2070). The v0.8.0 commit `df435d5` ("endpoint estimand (R3.5/R3.3/G.3)") changed the synergy, TWM, weight-corrected-TGI and bivariate functions and `utils_endpoint.R`. It never touched `tumor_growth_statistics.R` or `tgs_path_auc.R`. Raw per-animal AUCs still go straight into Welch tests, and the control animals, removed first, integrate over the shortest windows.

Executed: control grows at 0.15/day and the drug at 0.08/day, with a 2,000 mm³ endpoint.
- Over 200 studies, the drug looks worse than control in 53.5 %.
- In one dataset, control AUC is 17,743 and drug AUC is 21,461 (p = 0.27), while the lme4 interaction χ² is 256.
- The lme4 slope model detects the effect in 100 % of studies.

**Fix:** implement what R3-G.3 recommended: a model-based integral of the fitted trajectory over a common [0, T], keeping the trapezoid only as a descriptive column. Otherwise, hard-warn on `model_type = "auc"`. R3.3's status is reverted in R20-H.

### R20.5 The default random-intercept-only model gives a 73 % false-positive rate for Treatment × Day — **Critical**

`R/tumor_growth_statistics.R:740` (default `random_effects_specification = "intercept_only"`), `:223-225`, and `:1133` (`car::Anova(type = "III")`, a Wald χ²). The dashboard default is the same (`ui_modules.R:478-483`).

Animals grow at different rates. Forcing one slope per arm moves that between-animal slope variance into the residual, and the interaction test becomes badly anti-conservative. The dashboard's ANOVA tab calls this row "the most biologically informative".

Null data, 4 arms × 10 mice × 10 time points. Rejection rate at α = 0.05 by between-animal slope SD (log-volume/day):

| Model | SD 0 | SD 0.01 | SD 0.02 | SD 0.03 |
|---|---|---|---|---|
| intercept only | 0.065 | 0.40 | **0.73** (lead re-run, 60 reps) | 0.76 |
| random slope | — | — | 0.05 (lead re-run) | — |

Switching the intercept-only model to a Kenward–Roger F-test does not help (0.78). Random slopes with KR give 0.07. The vs-reference EMM contrasts at the mean day are not inflated (raw 1.3–5.3 %). `apriori_power_simulation()` powers a random-slope analysis while the default analysis is intercept-only (R20.34).

**Fix:** make `(Day | animal)` the default, falling back with a warning. Report the ANOVA as a KR or Satterthwaite F (`car::Anova(test.statistic = "F")` or lmerTest).

### R20.6 Survival with a cage column uses cluster-robust SEs from 4–10 clusters, giving 28 % false positives — **Critical**

`R/survival_statistics.R:147-150,517-525`. The message at `:462` says *"Using Treatment only in the model"* while `+ cluster(.cage_cluster)` is being added.

The sandwich variance is badly downward-biased with few clusters. This path fires whenever a cage column is mapped with at least 2 cages per arm (or crossed cages) and every arm has an event. Null data (HR = 1), lead re-run with 300 simulations:

```
2 cages × 5 mice   package 0.283 (== coxph + cluster in 100 % of sims)   naive coxph 0.050
3 cages × 4 mice   package 0.213                                          naive coxph 0.070
```

**Fix:**
- No `cluster()` below about 30–40 clusters.
- For nested designs, use a frailty or `coxme` random effect, or model-based SEs with a stated caveat. A cage-level permutation test is the design-faithful option (open question 3).
- Remove the contradictory message.

### R20.7 Analytic power for k ≥ 3 converts d to f as d/√2, so the required N is 2.6–4× too small — **Critical**

`R/apriori_power_analysis.R:172,194,283`; roxygen `:7-18`; comment `:166-171`.

```r
f_val <- effect_size / sqrt(2)
```

The comment says this conversion is exact when two groups sit at ±d/2 and the rest at the grand mean. For that configuration f = d/√(2k); the code leaves out the k. Round 1 §2.3 "fixed" this by documenting it. The dashboard exposes k = 2–6.

Lead re-run, k = 3, d = 1, target power 0.80:

```
package Required_N              8
pwr at the true f = 0.408      20.3
simulated power at n = 8        0.373   (MCSE 0.009)
```

| k | d | package N | correct N (omnibus F) | each arm vs control, Bonferroni |
|---|---|---|---|---|
| 3 | 0.5 | 27 | 79 | 78 |
| 3 | 1.0 | 8 | 21 | 21 |
| 4 | 0.8 | 10 | 36 | 35 |
| 4 | 1.0 | 7 | 23 | 23 |

Two related problems:
- **The docs contradict themselves.** `effect_size` is described as Cohen's f, and "delta + pooled_sd uses the two-group t-test path", which is false for k ≥ 3.
- **The Bonferroni per-comparison α is applied to an omnibus F-test.** For k = 4, d = 1 it recommends N 9, but 23 are needed.

**Fix:**
- Power the k − 1 vs-control comparisons, which is how the study will actually be analysed: `power.t.test(sig.level = alpha/(k-1))` or exact Dunnett.
- If an omnibus test is kept, use f = d/√(2k) and label it as such.
- Add a regression test: k = 3, d = 1, n = 8 should give about 0.35–0.37.

### R20.8 R14.2 was fixed only in the label: a harmful agent is still reported as synergy by three other outputs — **Critical**

`R/analyze_drug_synergy.R:440` (`synergy = bliss_difference > 0`) and `:232-235` (`synergy_ci` is not gated); `R/analyze_drug_synergy_over_time.R:208` (peak) and `:307-313` (ribbons); dashboard `mod_synergy.R:837,849,936-960`.

Scenario: DrugA accelerates growth (0.13/day vs control 0.10), DrugB is inert, and the combination equals control. Lead re-ran the reviewer's script:

```
overall_assessment            "Not evaluable (a single agent did not inhibit growth)"   ✓
bliss_independence$synergy    TRUE         → dashboard prints "Synergistic: TRUE"
Bliss_Excess_FE CI            [0.80, 3.79] → green note "excludes zero … synergistic direction"
peak_bliss_synergy            day 28, difference 173.8 %  → "Peak Bliss synergy at timepoint: 28"
plot_synergy_trend            green "Synergy" ribbon drawn on all 9 days
```

**Fix:**
- When an agent is not inhibitory, set the difference, expectation, synergy flag and excess CI to NA.
- Compute the peak over evaluable days only.
- Draw no ribbon for non-evaluable rows.

### R20.9 `efficacy_toxicity_bivariate()` scores early-removed animals as highly efficacious — **Critical**

`R/efficacy_toxicity_bivariate.R:133-153`, against the denominator at `:101-109`.

```r
final_vol <- in_window$Volume[nrow(in_window)]
(1 - final_vol[1] / ctrl_mean_final_vol) * 100
```

An animal removed on day 6 is scored on its day-6 volume against the control arm's model-based day-21 mean. The `tumor_auc` metric likewise compares a truncated per-animal AUC with the control's full-length AUC.

Executed: a "Toxic" arm with **no anti-tumour effect** (same growth as vehicle), every animal removed for weight loss by day 6.
- `Efficacy_Mean` is 87.6 %, vs 74.3 % for a genuinely active arm.
- With the `tumor_auc` metric: 91.5 % vs 59.1 %.
- TWM's model-based TGI for the same Toxic arm is 8.0 %.

**Fix:** score per-animal efficacy at `ep_day` from the same log-LMM (fixed-effect plus BLUP prediction), or exclude and flag animals not followed to the endpoint. Use a common window for `tumor_auc`.

### R20.10 `body_weight_auc()` truncates each animal's AUC at euthanasia, so a lethal arm scores as safer — **Critical**

`R/body_weight_auc.R:65-78,98-117`. `AUC_Pct_Change = calculate_auc(sub$Day, sub$Pct_Change)` integrates over each animal's own days, and the result feeds Welch tests. These tests are the function's only inferential output, and the dashboard shows them with BH adjustment.

Executed: DrugA loses 0.5 %/day through day 21; DrugB loses 4 %/day and every animal is removed at ≥ 20 % loss by day 6.
- `AUC_Mean` is −106.5 for A and −52.6 for B.
- Welch "A − B" = −53.9, p = 4e-06. The mild drug is "significantly more toxic" than the lethal one.
- `Nadir_Mean` (−10.6 vs −20.7) is correct but never tested.

This is the same defect class as R20.4.

**Fix:** integrate over a common window, carrying the last % change forward after removal, or use a worst-rank or composite "loss or death" endpoint (open question 4). Add nadir and time-to-threshold comparisons.

### R20.11 `total_benefit_area()` takes toxicity from a survivor-conditioned group mean — **Critical**

`R/total_benefit_area.R:112-121` (efficacy at `:67-83`).

```r
aggregate(Net_Weight ~ Treatment + Day, FUN = mean)
pmax((Baseline - Net) / Baseline * 100, 0)
```

The per-day mean covers survivors only, so the group "recovers" as animals that lost weight are euthanised. Losses are also averaged against gains before clamping.

Executed:
- In an arm where 3 of 6 animals lose 4 %/day and are removed on days 5–6, `Toxicity_AUC` is 42.0, versus 132.3 for a uniformly mild arm. The first arm is **ranked #1**.
- Three animals at −14.7 % and three at +14.7 % give `Toxicity_AUC` = 0.

Efficacy is the per-day survivor mean too. That is the R3.5 class, and this file was not in R3.5's list.

**Fix:** compute per-animal % loss from each animal's own baseline, clamp per animal, carry forward after removal, and average over all enrolled animals on a common day grid. Take efficacy from model-based per-day EMMs.

### R20.12 `bayesian_dose_response()` always fails, after the fit, on its default `endpoint_day = NULL` — **Critical**

`R/bayesian_dose_response.R:219-235,252,650`; introduced in `e225814` (v0.4.14). Confirmed line by line by the lead and executed by the reviewer.

`ep_day` is assigned only in the non-NULL branch (`:220`). The NULL branch builds `ep_df` but never sets `ep_day`, and `:650` then reads `endpoint_day = ep_day`. Every call without an endpoint day compiles, samples, and then stops with `object 'ep_day' not found`.

The dashboard's default time point ("All dates") maps to NULL (`mod_dose_response.R:640-684` → `dr_resume.R:51`). So **every default Bayesian dose-response run in the dashboard fails at the end of its 3–12 minute fit**. The README example has no `endpoint_day` either. Every package test passes `endpoint_day = 21L`, which is why this never surfaced.

**Fix:** set `ep_day <- NA_real_` in the NULL branch and use `ep_label` at `:252` and `:650`. Add a test with `endpoint_day = NULL`. See also open question 8: the NULL path compares control and treated volumes on different days.

### R20.13 Bayesian TWM treats weight gain as toxicity — **Critical**

`R/bayesian_therapeutic_window.R:232,258`. Confirmed line by line by the lead and executed by the reviewer.

```r
wl_mat <- (wts_last - wts_first) / wts_first * 100    # signed change
denom  <- pmax(abs(wl_draws), noise_floor) / 100      # abs(): +8 % counts like −8 %
```

Two arms with identical TGI (0.79):
- DrugGain (+8 % weight) scores TWM 9.81 [8.57, 11.48].
- DrugLoss (−7.5 %) scores 10.60 [9.25, 12.26].

The toxic arm ranks higher. The frequentist `therapeutic_window_metric()` clamps gain to 0 and uses the mean per-animal nadir, so on the same data it gives 79.3 and 10.3. The same metric name means two different things.

**Fix:** use `denom <- pmax(-wl_draws, noise_floor) / 100` and align the definition with the frequentist one (nadir-based), or rename the Bayesian metric.

---

## R20-C Major

### Dose-response

#### R20.14 One animal with no usable volume aborts the whole analysis; missing volumes are imputed as half the animal's minimum — **Major**

`R/dose_response_statistics.R:532-554` (`analyze_growth_rate`, called at `:291` with no `tryCatch`).

```r
if (length(pos) > 0L) v[!(is.finite(v) & v > 0)] <- min(pos) / 2
growth_rate = if (dplyr::n() >= 3) { ... stats::lm(lv ~ dv) }
```

`n()` counts rows, not usable observations. An animal with no positive finite volume makes `lm.fit` error, and the whole call fails. That animal could be a non-take (all zeros, which is common) or have a negative day-0 value followed by NaN. The package's own `dose_levels_synthetic_data.rda` has four such animals (IDs 01, 15, 16, 31), so the README example fails with `0 (non-NA) cases`. The dashboard passes `processed_data` unfiltered, so any such upload fails.

NA and NaN are also replaced with min/2, so post-death NA rows in a full-grid export become half-baseline "shrinkage". In a scenario with two toxic deaths at day 6:
- true growth rates +0.083 and +0.038 become −0.048 and −0.046;
- the dose slope on growth rate is −0.00117 with the NA rows present vs −0.00079 with them deleted.

The answer therefore depends on the export format, and the bias exaggerates efficacy. Separately, an NA on an animal's last day drops the animal from the endpoint analysis, because `prepare_dose_data` (`:144`) takes `max(Day)` regardless of NA.

**Fix:**
- Use finite positive volumes only, and require at least 3 usable observations.
- Never impute NA.
- Wrap the growth-rate sub-analysis in `tryCatch`.
- Use each animal's last non-missing volume.
- Key animals by treatment + dose + ID.

#### R20.15 `survival_statistics()` and `analyze_drug_synergy_over_time()` need a column literally named `ID` — **Major**

`R/survival_statistics.R:261,267` (and `classify_cage_structure()` via `:147`); `R/analyze_drug_synergy_over_time.R:148-159` (no `id_column` parameter); `R/utils_auc.R:12`.

The dashboard never passes `id_column` to either function (`mod_survival.R:806-815`, `mod_synergy.R:694-704`), yet its column detector maps `mouse_id`, `animal_id`, `subject`, `ear tag` and `tag` as ID columns (`helpers_data.R:295-296`).
- **Survival** fails with `undefined columns selected`.
- **Over-time synergy** gives every animal in an arm the key `"Arm|||"`, because `paste()` recycles the zero-length ID. Each arm then has one "mouse", every per-day t-test fails, and the function stops with the misleading "Could not calculate synergy for any time points". The dashboard's default "All dates" synergy mode takes this path.

Same class as R15.1. Related: in "All dates" mode the dashboard's endpoint-estimand and bootstrap inputs are silently ignored, because the over-time function accepts neither.

**Fix:**
- Pass `id_column` from both dashboard calls.
- Add `id_column`, `cage_column`, `endpoint_method`, `n_boot` and `boot_seed` to the over-time function.
- Validate that the ID column exists.
- Have `make_mouse_key()` reject zero-length parts (T1).

#### R20.16 Dose-response pools every treatment onto one dose axis, and `control_group_name` is ignored — **Major**

`R/dose_response_statistics.R:52` (never used), `:163-164, 244, 258, 362-373` (dose only), `:533` (growth-rate key is Dose + ID).

- `control_group_name = "Vehicle"` and `= "does-not-exist"` give identical output.
- A vehicle arm with dose NA is dropped silently.
- With two drugs, X active and Y inert, both are fitted as one curve: EC50 11.6 vs 8.14 for X alone.
- On the master demo, which the dashboard advertises as reaching every module, Drug_B and "Drug_A Mid + Drug_B" are fitted as Drug_A doses: EC50 12.90 [11.28, 14.53], slope 8.30, vs 16.08 [−1.36, 33.51], slope 1.60 for Vehicle + Drug_A only.

**Fix:** require a single agent plus control, or add a treatment filter. Use `control_group_name` (dose 0, validated). Stop when multiple dose-response series are present.

#### R20.17 The dose-response endpoint is each animal's own last observation, and `time_point` silently drops arms with no survivors — **Major**

`R/dose_response_statistics.R:135-146`. The docs say "uses last time point".

Controls removed at the volume limit contribute capped, earlier-day volumes. In one simulated study, the control mean is 2,617 vs a true 6,669 at day 21. EC50 comes out at 7.49 [5.61, 9.37] vs a true 2.16; the same design without removals gives 2.20.

With `time_point = 21`, an arm with nobody left on that day disappears, and the curve is fitted without a control and without a warning. The dashboard's default "All dates" uses this path.

**Fix:** use a common day with a sound estimand (after R20.1), or restrict to days on which every arm has at least k animals. Stop when the control is absent. Report per-arm n and the days used.

#### R20.18 EC50 point estimate and CI describe different quantities under LL.5; intervals are symmetric on the dose scale and can be negative — **Major**

`R/dose_response_statistics.R:362-384` (AIC choice between LL.4 and LL.5), `:424-432` (ec50 = parameter e), `:436-440` (`ED(..., "delta")`).

Under LL.5, parameter e is not the ED50.
- **Single dataset, true EC50 20:** LL.5 is chosen, the reported ec50 is 5.28, `ED(model, 50)` is 52.28, and the CI is [−108.4, 212.9].
- **150 simulations with an LL.4 truth:** LL.5 is chosen in 15 %. When it is, the median |ec50 − ED50| is 41, and 82 % of CI lower bounds are below 0.
- **Three doses:** CI [−5415, 5506].
- **Dashboard demo** (4 doses × 4 animals): EC50 98.9 at a top dose of 100, CI [−394.7, 592.5].

The LL.4 path itself is sound (99 % coverage).

**Fix:**
- Report `ED(model, 50)` as the EC50, with its interval computed on log dose.
- Constrain the lower asymptote to ≥ 0.
- Consider LL.5 only with at least 6 doses.
- Flag an EC50 outside the tested range, and fits with as many parameters as doses.

### Synergy

#### R20.19 Synergy label bands are asymmetric — **Major**

`R/analyze_drug_synergy.R:287-299`. Any positive excess is "Synergy", while negatives down to −0.1 are "Additivity". Until R17.2, "Synergy" also required `loewe_difference > 0`; removing Loewe unmasked the asymmetry.

With a Bliss-additive truth, the Strong Synergy / Synergy / Additivity / Antagonism split was 13/43/41/3 % across one set of studies, 10/35/53/2 % and 12/41/45/2 % in two others. The dashboard shows "Synergy" in green.

**Fix:** use symmetric bands, and base the verdict on the interval once R20.2 is fixed.

#### R20.20 The Jonckheere–Terpstra direction is chosen from the data — **Major**

`R/dose_response_statistics.R:612-623`: `alternative <- if (slope > 0) "increasing" else "decreasing"`.

On null data (4 doses × 6, 2,000 simulations), P(p < 0.05) is 0.096; a two-sided test gives 0.046. The result feeds the report's "CONCLUSION". This design was recommended in R3.31.

**Fix:** use a two-sided test or a pre-specified direction.

### Survival and weight-loss threshold

#### R20.21 `weight_loss_threshold()`: the Firth fallback never runs, and a non-converged Cox fit is returned as "cox" — **Major**

`R/weight_loss_threshold.R:120,130` (`Baseline_Weight = bw`, where `bw` is a named vector) and `:230-243`.

The named vector turns the data's row names into mouse keys. `coxphf` does `id <- as.numeric(rownames(obj$resp))`, fails, and the error is caught. `cox_method` stays NA and the plain `coxph` fit is reported, typically for a toxic arm against a vehicle with zero events.

Executed: Toxic 10/10 events vs Vehicle 0/10 is reported as "cox" with HR 6.09e9 and p = 0.999, while the log-rank p is 1.1e-5. After `rownames(ed) <- NULL`, `coxphf` returns coefficient 3.63. No test checks `cox_method`.

**Fix:** use `unname(bw)` or reset the row names, and add a test that the Firth path runs.

#### R20.22 Weight rows without a same-day volume are discarded, so nadirs are missed (six functions) — **Major**

Two mechanisms, both dropping weight rows:
- **Filter on volume even when not adjusting.** `therapeutic_window_metric.R:108`, `weight_corrected_tgi.R:56`, `efficacy_toxicity_bivariate.R:57` and `total_benefit_area.R:55` filter on `!is.na(Volume)` even with `adjust_tumor_weight = FALSE`.
- **Net weight becomes NA when adjusting.** With `adjust = TRUE`, which is the dashboard default, net weight is NA and the row is dropped in `body_weight_auc.R:44-49`, `analyze_body_weight.R:98-110,150` and `weight_loss_threshold.R:73-82`.

Animals are weighed daily but callipered two or three times a week. Scenario: daily weights, callipers twice a week, −22 % dips the day after weekly doses, true mean per-animal maximum loss 22.6 %.
- TWM reports 12.4 % and ETB 12.41.
- WCTGI excludes 0 of 6 animals at a 20 % threshold, although all 6 crossed it.
- `body_weight_auc` nadir is −22.64 unadjusted vs −12.82 adjusted.
- The LMM uses 84 of 264 rows.
- In `weight_loss_threshold`, a transient 23 % dip on a non-calliper day is detected in 6/6 animals without adjustment and 0/6 with it.

The direction is always toward "safer".

**Fix:** never filter weight rows on volume. For the mass correction, interpolate each animal's log-volume between calliper days, or carry the last value forward.

#### R20.23 `weight_loss_threshold()` treats any record ending before the global last day as a competing "removal" — **Major**

`R/weight_loss_threshold.R:148-157`. Staggered enrolment, or a data cut, becomes a competing risk.

With half the animals followed only to day 14:
- the Aalen–Johansen incidence for Toxic at day 21 falls from 1.0 to 0.5, while 1 − KM stays at 1.0;
- 10 animals count as competing events;
- the message says KM "will overstate" incidence, when here it is the AJ estimate that is biased.

**Fix:** take a removal-reason or planned-end column; otherwise treat these records as administrative censoring (open question 10).

#### R20.24 Survival's Firth path reports a Wald CI beside a profile-likelihood p, and a Firth failure leaves an empty table and then a crash — **Major**

`R/survival_statistics.R:561-562`: `exp(confint(model))`. `coxphf` has no `confint` method, so `confint.default` (Wald) is used, while `p_values <- model$prob` is profile likelihood.

- On one dataset: Wald [0.0013, 0.590] vs profile [0.0002, 0.232].
- In 4.3 % of 300 Firth runs the CI and p disagree, e.g. CI [0.071, 1.031] with p = 0.035.
- **The Firth CI recorded as verified in Round 17 (0.00033–0.133) was this Wald interval.**

`R/survival_statistics.R:620-633, 293-296`: when `coxphf` fails, the "log-rank fallback" is `results <- data.frame()`, and the median loop then crashes with `missing value where TRUE/FALSE needed`. No log-rank runs, and with `firth_correction = TRUE` (always set by the dashboard) the H.4 permutation log-rank is unreachable. Triggers:
- any NA in the event indicator, which makes `check_separation` report "Groups with no events: NA, NA" and forces Firth;
- an event at time ≤ 0 together with a zero-event arm.

**Fix:**
- Use `model$ci.lower` and `model$ci.upper`.
- On Firth failure, fall through to the pairwise log-rank branch.
- Validate or drop NA status with a clear message.
- The median fallback at `:293-335` is dead code, because a KM median always exists when more than 50 % of animals have events.

### Tumour growth

#### R20.25 One single-cage arm or one unused factor level drops `(1|Cage)` for the whole model; more than 3,000 rows crashes the default path — **Major**

`R/utils_cage.R:62-75,181-187`; `R/tumor_growth_statistics.R:807,1179`. `table()` keeps unused factor levels, and one arm with fewer than 2 cages classifies the whole study as `nested_confounded`. Cage is then dropped for every arm, overriding an explicit `as_random_effect` request.

| Trigger | SE (with (1\|Cage) → dropped) | p (with → dropped) |
|---|---|---|
| Unused factor level | 0.283 → 0.184 | 0.369 → 0.030 |
| Satellite arm in one cage | 0.283 → 0.182 | 0.553 → 0.040 |

Null false-positive rate with cage dropped is 0.163 at ICC 0.21 and 0.292 at ICC 0.51, against 0.020 and 0.035 with the cage random effect kept. With `reference_group = NULL`, a factor treatment column that has an unused level errors (`level sets of factors are different`).

`R/tumor_growth_statistics.R:1174-1175` and `R/utils_endpoint.R:226-227`: above 3,000 rows emmeans switches to asymptotic df and names its CI columns `asymp.LCL`/`asymp.UCL`. The code reads only `lower.CL`, gets NULL and fails with `arguments imply differing number of rows: 10, 0`. In `utils_endpoint.R` the failing line is outside the `tryCatch`, so the default endpoint method of four toxicity/synergy functions also fails on large data (3,220 rows fails; 2,760 is fine).

**Fix:**
- `droplevels()` the treatment column.
- Keep `(1|Cage)` whenever at least one arm has two or more cages, and warn only about the confounded arms.
- Never override an explicit request.
- Read `summary(emm, infer = TRUE)` without assuming column names, or set `lmer.df`/`pbkrtest.limit` explicitly and record the df method in `meta`.

#### R20.26 `repeated_measures_anova()` imputes NA volumes as min/2 — **Major**

`R/me_result.R:334`: `v[!(is.finite(v) & v > 0)] <- min(pos) / 2`. NA passes the test, so rows kept for dead animals become tiny tumours: 24 NA rows imputed out of 192.
- Treatment p = 1.5e-03 vs 0.874 with those rows removed.
- Treatment:Day p = 1.7e-42 vs 4.6e-05.

The formula at `:346` pastes names without backticks and uses the raw ID (T1). `export_diagnostics()`'s `results$anova_p` branch never fires, so the ANOVA p-value is never exported.

**Fix:** use `v[is.finite(v) & v <= 0]`, backticks, the composite key, and export the `anova_table` p-values.

#### R20.27 Volume units: R3.30 was applied to one function, and mm³ is still hard-coded in five — **Major**

`body_weight_auc.R:46`, `weight_corrected_tgi.R:68`, `efficacy_toxicity_bivariate.R:70`, `total_benefit_area.R:87` and `bayesian_body_weight.R:201-205`; also dashboard `mod_toxicity.R:1358`. All use `Weight - (Volume / 1000 * tumor_density)`.

For an 817 mm³ tumour, `body_weight_auc` net weight is 22.148 from mm³ input and 22.964 from the same data in cm³. `analyze_body_weight()` handles cm³ correctly (22.148). On a cm³ upload, the Bayesian body-weight model subtracts 0.004 g where the frequentist path subtracts 3.811 g, and the dashboard's default is `adjust = TRUE`.

**Fix:** use `resolve_volume_units()`, `volume_to_mass()` and `check_tumor_mass_plausible()` everywhere, and add a `volume_units` argument to the Bayesian function.

#### R20.28 The GAM path is anti-conservative, and `random_effects_specification` is ignored there — **Major**

`R/tgs_gam.R:30-38,71-77`; call site `tumor_growth_statistics.R:929-934`.

The random part is only `(1|ID)` or `(1|Cage) + (1|ID)`, and emmeans on the gamm4 `$gam` stub uses `df.residual`, about 390 when the cage-nested comparison has about 4.
- Null, no random slopes, cage SD 0.3: 0.117 per cell.
- Null with random-slope SD 0.02: last-day false-positive rate 0.18–0.22; Bonferroni familywise over 15 cells 0.13–0.21.

SEs are identical for `intercept_only`, `slope` and `none`, and the dashboard passes all three.

**Fix:** pass the specification through (gamm4 supports `(Day | ID)`; alternatively `s(Day, ID, bs = "fs")`). Take df from the mer part (KR), or at least `n_animals − k`. Warn when a request is unsupported.

#### R20.29 `model_endpoint_means()` uses a random intercept only, leaving TGI bias under informative dropout — **Major**

`R/utils_endpoint.R:202`. The file's MAR-validity argument requires a correctly specified covariance. Dropout depends on each animal's own slope, so omitting that slope biases TGI downward.

With 67 % of controls lost (true TGI 59.3 / 83.5):
- shipped model bias: −6.4 / −5.0 points;
- with `(Day | MouseKey)`: −1.9 / −1.3.

This is the residual gap visible in the v0.8.0 CHANGELOG table (58.5 vs 65.6; 79.5 vs 83.0).

**Fix:** use `(Day | MouseKey)` with an intercept-only fallback. Do this together with R20.1's time basis.

#### R20.30 Documented arguments that change nothing (T4b) — **Major**

| Argument | Location | Evidence (executed) |
|---|---|---|
| `necrotic_handling = "exclude"` | `tumor_growth_statistics.R:851` (`auc_df <- df` taken before the necrosis block), `:890, 1100, 1331` | the lme4 estimate changes (0.150 → −0.338). AUC (4151.8 → 4151.8), growth rates and the permutation statistic (32.36, all rows) do not. `necrosis_summary` still reports the rows as handled |
| `dose_column` | `tumor_growth_statistics.R:553-554,737` | `all.equal` with and without it; with `dose_levels_synthetic_data` it errors (`contrasts can be applied only to factors with 2 or more levels`). The dashboard passes it |
| `dose_column` | `survival_statistics()` | identical output with and without it |
| `reference_group` | `body_weight_auc.R:25` | output `identical()` for "Vehicle", "Drug A 10 mg/kg" and "no such group"; comparison sign follows alphabetical order |
| formula choice when `Volume` already exists | `calculate_volume.R:129` (`cbind(df_result, Volume)`) | a second `Volume` column is appended; `$Volume` and `[["Volume"]]` return the old one (54, 98.4, 155.3 vs the correct 51.5, 93.95, 148.3). Tibble input fails (`non-numeric argument to binary operator`) |
| `n_comparisons` | `apriori_power_analysis.R:141-153` | silently ignored with `p_adjust_method = "none"` but echoed as `N_Comparisons = 5` |

**Fix:** implement or remove each argument, and extend `test-param_sensitivity.R` so that every documented argument has a changes-the-output assertion.

#### R20.31 The Type III ANOVA "Treatment" row tests the day-0 difference, so it depends on the time origin — **Major**

`R/tumor_growth_statistics.R:168-170,1133`: `Volume ~ Day * Treatment` with `contr.treatment` and Day uncentred, then `car::Anova(type = "III")`.

The "Treatment" row is the group difference at Day 0. Counting the same data from implantation rather than randomisation moves its p from 0.970 to 0.138, while the interaction p is unchanged. A strongly efficacious drug shows Treatment p = 0.23. The dashboard describes the row as testing whether treatment "significantly explains variance".

**Fix:** centre time and use `contr.sum` for the Type III table, or report only the interaction plus EMM contrasts. Label the statistic as a Wald test.

#### R20.32 The log-transform zero offset depends on the data (half the smallest positive volume anywhere) and is undocumented — **Major**

`R/tumor_growth_statistics.R:875-882`: `vol[vol <= 0] <- min(positive_vals) / 2`.

Adding one control animal with a 1 mm³ day-0 reading moves the value assigned to a complete regression from 4.05 to 0.5 mm³. The contrast for the complete-regression arm goes from −3.16 to −4.09 (p from 2e-5 to 2.4e-3), with that arm's own data unchanged. The offset is at least scale-invariant (mm³ and cm³ agree to 1e-13).

**Fix:** use a fixed, user-settable detection limit (e.g. `zero_floor`, defaulting to calliper resolution), documented and reported in `meta`. Better still, a likelihood censored at the LLOQ (open question 6).

### Power

#### R20.33 The simulation's χ² LRT is anti-conservative at the sample sizes the tool is used for, and it reports omnibus power for k ≥ 3 — **Major**

`R/apriori_power_simulation.R:256-291`.

Closed-form size for the balanced design: 0.089 (n = 5), 0.072 (n = 8), 0.061 (n = 15). Measured with the package's own data-generating process, independently replicated so that `N_Significant` matches on the same seed:

| Condition | Package LRT | Exact per-animal-slope t-test / Satterthwaite |
|---|---|---|
| Null, n = 5 | 0.090 | 0.060 |
| Alternative, n = 5 | 0.385 | 0.305 (analytic 0.283) |

For k ≥ 3 the reported number is omnibus power. With k = 4, effect 0.04 and n = 8:
- package: 0.36;
- a given arm vs control at α/3: 0.18;
- all three arms detected: 0.05.

Hygiene issues in the same file:
- `set.seed(seed)` at `:166` clobbers the caller's RNG and never restores it.
- Each α level is re-simulated, so power is non-monotone in α (0.233 at 0.05 vs 0.217 at 0.06).
- Failed replicates leave the denominator.
- `SE_Power` is 0 at 0 or 1.

**Fix:**
- One REML fit with `lmerTest` Satterthwaite F on Treatment:Day (already an Import; exact here, and it halves the fits).
- Report per-arm, any-arm and all-arm power at α/(k−1).
- Use `withr::with_seed`.
- Share each replicate's p-value across α levels.
- Count failures.
- Wilson intervals.

#### R20.34 The simulation claims to fit "the same LMM as `tumor_growth_statistics()`", which is false under defaults — **Major**

`R/apriori_power_simulation.R:3-6,18` vs `tumor_growth_statistics.R:740`. The simulation's data-generating process has random slopes, and it analyses with `(Day | ID)`; the default analysis is intercept-only. Under the simulation's own default DGP with no effect, the default analysis rejects Treatment:Day in 60.5 % of datasets (R20.5). The power reported is therefore for an analysis the user will not run by default.

**Fix:** state which analysis is being powered, and warn when the tumour-growth setting differs. Resolving R20.5 resolves most of this.

### Bayesian

#### R20.35 `bayes_loo()`, `bayes_r2_summary()` and `bayes_ppc_coverage()` return NULL on any warning, so LOO vanishes exactly when observations are influential — **Major**

`R/utils_bayes.R:357-360` (and `:321`, `:250`):

```r
tryCatch(brms::loo(model, save_psis = TRUE), error = function(e) NULL, warning = function(w) NULL)
```

brms/loo warn whenever any Pareto k exceeds 0.7, so the whole result becomes NULL and `n_high_k` can only ever be reported as 0. The dashboard's influential-observation tables and Pareto-k histogram come up empty precisely when they should show something.

Executed with one planted 50× outlier: `loo_diagnostics` is NULL, while `brms::loo()` called directly gives 2 observations with k > 0.7 (max 3.58, at the outlier's row).

**Fix:** record warnings with `withCallingHandlers()` and `invokeRestart("muffleWarning")`, and keep the result. When fixed, use loo's sample-size-dependent k threshold (0.667 at S = 1,000) rather than a fixed 0.7.

#### R20.36 R3.6 ("✅ Fixed v0.7.0") was never applied to `bayesian_dose_response()` — **Major**

`R/bayesian_dose_response.R:237-261`: `ctrl_mean <- mean(ctrl_vols)`, then `TGI = 1 - V / ctrl_mean`. The control mean enters as a plug-in constant, and as an arithmetic mean where the rest of the package uses geometric means. The model data contain only the treated animals, so control-arm uncertainty never reaches the EC50, Emax or Hill intervals.

True EC50 5, n = 6, CV 30 %:
- **EC50:** reported CrI [2.01, 4.34], which excludes the truth; with the control mean propagated (bootstrap × `update(recompile = FALSE)`), [1.47, 7.31], 2.5× wider.
- **Hill:** [0.85, 1.83] vs [0.83, 2.32].

The last-observation reduction also groups by ID only (T1).

**Fix:** model control and treated volumes jointly, as R3.6 prescribed, or draw the control mean per posterior draw. R3.6's status is corrected in R20-H.

#### R20.37 Per-animal Bayesian growth rates use the control slope whenever brms renames the treatment label — **Major**

`R/bayesian_tumor_growth.R:788-800` (`tg_brms_per_animal_growth_rates`). The code greps the fixed-effect names for `^<treatment_column><raw label>:<time>$`. brms sanitises labels ("DrugA 10" becomes `DrugA10`, `+` becomes `P`, `-` becomes `M`), so nothing matches, and the code silently uses `treat_slope_draws <- ref_slope_draws`.

| Group | Truth | Package mean rate | Per-animal OLS |
|---|---|---|---|
| DrugA 10 | 0.10 | 0.151 | 0.102 |
| DrugA 30 | 0.05 | 0.151 | 0.054 |

Animal M017 (true slope 0.037) is reported as 0.144 [0.118, 0.164]. The dashboard's labels always contain a space once a dose column is mapped (`paste(treatment, dose)`).

It is Major rather than Critical only because this path runs just when the user picks "Intercept + Slope". **It becomes a default-path Critical as soon as R20.5 lands.** With clean labels the function is correct (r = 0.997 against OLS).

**Fix:** map levels to coefficients by position, as `bs_build_treatment_table()` already does, or take per-animal slopes from `posterior_linpred` differences with no name matching. Add a test with labels containing spaces and `+`.

#### R20.38 The Weibull/gamma shape prior `exponential(exp_rate)` shrinks the shape and pulls the HR toward 1 — **Major**

`R/bayesian_survival.R:314-327` (rates from `utils_bayes.R:176-179`; skeptical `exp_rate = 2`, prior mean 0.5). Time-to-endpoint data usually have shape well above 1. The ladder rate meant for treatment effects is applied to a nuisance parameter, and HR = exp(−shape·b) is attenuated along with it.

Weibull data with shape 6 and true HR 0.088 (survreg 0.068, coxph 0.143):

| Setting | Posterior shape | HR |
|---|---|---|
| skeptical (default) | 3.86 [2.44, 5.89], excludes the truth | 0.246 |
| weakly_informative | 4.75 | 0.125 |
| diffuse | 5.32 | 0.098 |
| skeptical b prior + brms default shape prior | 5.65 | 0.115 |

Under `family = "gamma"` the shape posterior is 3.92 against a moment estimate of about 47. The time-ratio CrI [0.88, 1.71] includes 1, although the truth is 1.5 and survreg gives [1.33, 1.79]. In-sample predictive coverage at the nominal 50 % is 0.70–0.82. Round 17's recovery check used exponential data (shape 1), where this prior does no harm.

**Fix:** give shape (and sigma) a weakly informative prior independent of the ladder (open question 11), and add a recovery test at shape ≈ 6.

#### R20.39 `bayesian_survival()` accepts longitudinal data: R3.14 was not propagated — **Major**

`R/bayesian_survival.R:204-212`. On `master_synthetic_data`, 619 rows for 48 animals go to brms (600 of them "censored"). `survival_statistics()` rejects the same input. The same factor-coded event column also inverts censoring (see R20.62).

**Fix:** reuse the duplicate-subject check.

#### R20.40 The prior-vs-posterior plot has no prior layer for tumour growth, body weight and synergy (an R3.8 regression) — **Major**

`R/utils_bayes.R:412`: `prior_col <- if ("prior_b" %in% names(post)) post$prior_b else NULL`. With per-coefficient priors, brms names the prior draws `prior_b_<coef>`, so the plot the dashboard shows as "Prior vs. Posterior" contains the posterior only. Survival is unaffected (class-level prior).

**Fix:** look up `prior_b_<coef>` per column, falling back to `prior_b`.

#### R20.41 Bayesian GAM smooth-trend coefficients get the blanket `normal(0, 0.25)`, and the main-effect prior is not scaled for `transform = "none"`/`"sqrt"` — **Major**

**GAM prior** (`utils_bayes.R:640-641`, `bayesian_tumor_growth.R:339-346`). The rate-coefficient regex misses `sDay:Treatment*_1`, whose natural scale is about 5, and the posteriors land at 0.40 and 0.28. The day-21 treatment difference comes out at 1.212 (truth 1.47, mgcv 1.541), and a spurious 0.165 difference appears at day 0.

**Main-effect prior** (`utils_bayes.R:598,636`). With `transform = "none"`, `normal(0, 0.25)` is in raw units: the treatment main effect is pinned at 0.003 on mm³ data vs 225 on the same data in cm³ (lmer 323). The contrast at the mean day is −735 vs −593 (lmer −531). The log scale, which the dashboard always uses, is invariant.

**Fix:** scale the null-space coefficients by rate unit × span / range(Xs), or leave them at the brms default. Multiply `b_sd_total` by `y_mad` when the response is not on the log scale.

#### R20.42 `bayesian_power_analysis()` swallows every fit failure and reports power 0 — **Major**

`R/bayesian_power_analysis.R:241-269,304`. A broken toolchain produces `Bayes_Power = 0` for every N with no warning, and `n_used` is computed but never returned. In the same function, `set.seed()` inside `sim_data` (`:176`) resets the caller's RNG, and `seed * 1000L` (`:236`) overflows for seeds above 2,147,483.

**Fix:** return and report failures, warn when any occur, and stop when all fail. Use `withr::with_seed` and double arithmetic.

### Toxicity

#### R20.43 Column names are pasted into model formulas unquoted — **Major**

Formulas are built by string pasting in many places (for example `survival_statistics.R:211`, `dose_response_statistics.R:244,258`, `me_result.R:346`, `bayesian_tumor_growth.R:348`). Some paths wrap names in `bt()` and others do not.

Lead sweep of 18 exported frequentist entry points, renaming columns to "Study Day", "Tumor Volume", "Animal ID" and so on:

| Entry point | Result |
|---|---|
| `survival_statistics()` | `unexpected symbol` |
| GAM path of `tumor_growth_statistics()` | `attempt to set an attribute on NULL` |
| `dose_response_statistics()` | `unexpected symbol` |
| `analyze_drug_synergy_over_time()` | misleading "Could not calculate synergy for any time points" |
| `repeated_measures_anova()` | `unexpected symbol` |

The other 13 work. The package's own `weight_synthetic_data` has names with spaces ("Ear Tag", "Tumor Volume", "Mouse Weight"). The dashboard is unaffected on upload, because `read.csv(check.names = TRUE)` sanitises names. brms separately rejects double underscores, so the dashboard's derived `.__DerivedTime`/`.__DerivedEvent` columns make every Bayesian survival run from volume-derived events fail (dashboard R20.D8).

**Fix:** copy the user's columns into fixed internal syntactic names at the top of each entry point (the same place as T1's key), and build every formula from those.

#### R20.44 Body-weight model: pre-implant weighings crash it, an NA first weight drops the animal, and the default contrast is grams at the mean day — **Major**

`R/analyze_body_weight.R:139-147` computes `Initial_Mass` unconditionally, before the NA filter.
- **Pre-implant weighings:** under dashboard defaults (`adjust = TRUE`, `covariates = "volume"`), day −3 weights with NA volume make the function fail with `no rows to aggregate`. The other five toxicity functions run on the same data.
- **NA first weight:** one NA day-0 weight makes lmer drop all seven of that animal's rows, while `model_info` still reports `n_obs` 95 (actual 88) and 12 subjects (actual 11). This is the R15.2 class recurring.

`:354-362`: the "pairwise comparison" is a level in grams at the mean day, not weight change. When the drug loses 1.05 g more than vehicle (n = 8), power is 0.14 for the default contrast, 0.60 with `initial_mass`, and 0.84 for the Treatment:Day contrast from the same model. A +1.5 g baseline imbalance with identical change produces an "effect" of +0.99 g.

**Fix:** compute `Initial_Mass` only when requested, after the NA filter, via `me_per_mouse_baseline()`. Report `nobs()`/`ngrps()`. Make the primary contrast `emtrends(~Treatment, var = "Day")`, and/or % change from own baseline with baseline as a covariate (open question 12).

#### R20.45 `weight_corrected_tgi()` drops the most toxic arm from its comparison table — **Major**

`R/weight_corrected_tgi.R:139-144` (inner merge), `:106-126` (error swallowed). An arm in which every animal crossed the threshold disappears from `comparison`, uncorrected TGI included, and the dashboard's CSV writes `comparison`. If the control arm is fully excluded, every corrected TGI becomes NA.

**Fix:** use an `all.x` merge with `TGI_Corrected = NA` and `N_Corrected = 0`, and surface the error.

### Cross-cutting

#### R20.46 Reference-group defaults pick a treated arm silently — **Major** (API; the dashboard passes an explicit reference)

- **Tumour growth, body weight and Bayesian survival** default to the alphabetically first level via `sort()`, which is locale-dependent. For the shipped combo data it picks "aPD1" under en_US and "Control" under C collation. In the lead's re-run the reference was "A", not "Vehicle".
- **The TG roxygen promises Control/Vehicle auto-detection**, but only the Bayesian dose-response function does it.
- **Four toxicity functions** match six exact tokens only, so "Vehicle (10% DMSO)" is not recognised: `therapeutic_window_metric()` picks "Active" and reports Vehicle TGI **−217 %** without returning the reference it used.
- **`analyze_body_weight(reference_group = "vehicle")`** silently uses another arm.
- **Numeric treatment codes** crash lme4 (`argument is of length zero`).

**Fix:** coerce to character or factor; use one shared detector (the dashboard's `pick_reference_group()` is a good model); message the choice and return it; `stop()` on an unknown reference.

#### R20.47 `tumor_auc_analysis()` always extrapolates linearly on the raw scale, can't be turned off, and produces negative AUCs — **Major**

`R/tumor_auc_analysis.R:88-91,175-192`. Any `extrapolation_points < 2` warns and resets to 3, and the extrapolated volume has no floor at 0. A regressing tumour lost to follow-up gets negative area: AUC −3,815, where its observed-window AUC is 910 and its extrapolated volume −388 mm³. The imputed values go into `aov`/`TukeyHSD` as if measured. This is the single imputation deprecated in R3.9, still alive here.

**Fix:** make 0 mean off and the default; floor at 0 and extrapolate on the log scale; or deprecate it the same way as R3.9.

#### R20.48 `plot_synergy_trend()` attaches legend labels to the wrong colours — **Major**

`R/analyze_drug_synergy_over_time.R:315-319`: `labels = c(drug_a_name, drug_b_name, combo_name, "Bliss Expected")` is unnamed, so ggplot applies it to the breaks in alphabetical order, and the Drug A line is labelled "Combo". The function is exported, though the dashboard does not use it.

**Fix:** drop `labels =`, or set `breaks = names(color_values)`.

---

## R20-D Build, documentation and process

#### R20.49 The registered vignette has never built, and commit `7c2ebc4` says it "now knits cleanly" — **Major**

`vignettes/mouseExperiment.Rmd` is registered (knitr engine), so `R CMD build` runs it and fails at the `volume` chunk. Knitting with `error = TRUE` lists twelve errors:
- `data(survival_synthetic_data)` and `data(single_treatment_synthetic_data)`: neither dataset ships;
- `calculate_volume(length_column = "Length")`: the column does not exist;
- `plot_growth_rate(treatment_column =, growth_rate_column =)`: unused arguments;
- `plot_auc(treatment_column =)`: unused argument;
- `bliss_independence()`: does not exist;
- `plot_bliss(ylab =)`: unused argument;
- and six cascading "object not found" errors.

The two `.qmd` demos are not registered, and only run on the maintainer's machine:
- `mouseExperiment_dose_demo.qmd` installs the package from a hard-coded iCloud path and reads a `./data/*.csv` that does not exist.
- `mouseExperiment_combo_demo.qmd` runs `install_github()` from a different org, `SciOmicsLab`, and references an iCloud logo path. Installing packages as a side effect of rendering should go.

`vignettes/mouseExperiment_combo_demo.html` (4.2 MB, 17 April) is tracked and ships in the tarball. It still concludes that *"Combination Index modeling showed … synergistic effects"*, the method withdrawn in R17.2 as biased.

**Fix:** rewrite the Rmd against `master_synthetic_data` (R20.52). Build it in CI (R20.53). Delete the stale HTML. Make the `.qmd` files self-contained or move them out of `vignettes/`.

#### R20.50 R CMD check fails at the examples, and has done since March 2025 — **Major**

`man/analyze_drug_synergy.Rd`, `man/analyze_drug_synergy_over_time.Rd` and `man/tumor_growth_statistics.Rd` all call `calculate_volume(combo_treatment_synthetic_data)`. That dataset lost its `Length`, `Width` and `Survival_Censor` columns in `e8a7901` (2025-03-27).

Of 28 examples sections, 9 run, 3 fail and 16 are wrapped entirely in `\dontrun{}`. With `\dontrun` expanded, the examples for `calculate_volume`, `calculate_dates`, `plot_tumor_growth` and `tumor_auc_analysis` fail the same way, and `plot_growth_rate`/`plot_caterpillar` reference undefined objects. Round 19's reported check status cannot have included examples.

The remaining check output:
- **Install WARNING.** `import(dplyr)` + `import(drc)` + `import(stats)` produce five "replacing previous import" warnings; `stats::lag` replaces `dplyr::lag` in the namespace. No live use was found, but it is a trap.
- **Non-ASCII characters** in 15 R files.
- **Rd mismatches.** Undocumented: `point_size`, `cage_column` (`tumor_doubling_time`), `necrotic_column`, `necrotic_handling`. Documented but absent: `auc_method`.
- **"License stub is invalid DCF".** For `MIT + file LICENSE`, the LICENSE file must be the two-line YEAR/COPYRIGHT HOLDER stub, and it currently names "mouseExperiment Contributors" while DESCRIPTION names David Woods.
- **Stale `Date` field.**

**Fix:** point examples at shipped data; replace blanket `\dontrun` with `\donttest` where the example is merely slow; use `importFrom` rather than whole-package imports; fix the Rd and LICENSE.

#### R20.51 Most README usage examples do not run — **Major**

Executed against v0.22.0:

| Example | Problem |
|---|---|
| `bayesian_twm_from_data(df_tg =, df_bw =, priors =, mcmc =)` | the arguments are `tg_df`/`bw_df`, and it accepts neither `priors` nor `mcmc`, which contradicts CONTRIBUTING's Bayesian convention #1 and means no dashboard backend choice reaches it |
| `apriori_power_analysis(effect_sizes = c(0.5, 0.8, 1.2))` | the argument is `effect_size`, and it rejects vectors |
| `apriori_power_simulation(n_sim =)`, `bayesian_power_analysis(n_sim =, mcmc =)` | the argument is `n_simulations`; the Bayesian function has no `mcmc` |
| `plot_tumor_growth(results$tumor_growth_plot)` | the field does not exist |
| survival example | "Missing required columns: Survival_Censor", because the dataset has none |
| synergy example | arms "DrugA"/"DrugB"/"Combo" vs the data's "Control/aPD1/HDACi/HDACi + PD1" |
| body-weight example | `weight_data` is undefined |
| dose-response example | fails (R20.14), and its Bayesian twin hits R20.12 |

Stale content elsewhere in the README:
- **Status table:** v0.11.0, 644 tests, Rounds 1–5.
- **Dataset table:** claims combo data has body-weight and survival columns.
- **Install notes:** call brms and bayesplot optional; both are Imports.
- **Coverage caveat:** describes a problem resolved in K.10.
- **Code block:** a shell command sits inside an R code block.

The Bayesian result fields the README names all exist, and `tg_mcmc(chains = 4, warmup = 1000, iter = 500)` is valid (`iter` means post-warmup draws; brms receives 1,500/1,000).

**Fix:** make every README block a tested script (e.g. a `tests/testthat/test-readme.R` that extracts and runs the non-Bayesian blocks).

#### R20.52 Shipped datasets contain impossible values, and several names carry two different datasets — **Major**

- **`combo_treatment_synthetic_data.rda`:** volumes on a 0–7.24 scale (median 0.146; `detect_volume_units` says cm³; `data.R` states no unit), two negative day-0 volumes (M10, M13) and 26 NaN.
- **`dose_levels_synthetic_data.rda`:** four negative day-0 volumes followed by NaN for every later day (M01, M15, M16, M31; 52 NaN), on a 0–2.6 scale.
- **Same name, different data:** the `.csv` files with these names in `data/` are completely different datasets. The combo CSV is 458 × 7 with Length/Width/Survival_Censor; the dose CSV is 172 × 8, Control/HDACi. `data()` loads the `.rda`, and the dashboard demo is the CSV.
- **Reused IDs:** `necrotic_synthetic_data` and `weight_synthetic_data` reuse IDs across arms and have column names with spaces. Both ship as `.rda` and `.csv`, though `data.R` says CSV only, and the installed package has no CSVs, so the `data.R` examples fail. `data.R` says "Drug A+B" where the data say "Drug A + B".
- **Crossed cages:** `synthetic_data` has crossed cages (all four cages hold several arms), which is not documented.
- **Clean:** `master_synthetic_data`.

**Fix:** regenerate the `.rda` files from `data-raw/`: clamp at 0, drop NaN rows, state units, one dataset per name, unique animal keys. Point every example and README block at `master_synthetic_data`.

#### R20.53 No CI in any of the three repos; CONTRIBUTING describes a process that does not run — **Major (process)**

There is no `.github/` (or other CI) in any repo. Both CONTRIBUTING files say *"CI runs (test suite + R CMD check)"*. This is how an examples error lived for 18 months and a vignette never built.

CONTRIBUTING also contradicts itself on skips. It says "do not add `skip_if_not_installed()` for a package in Imports", and also "5. brms skip: wrap with `skip_if_not_installed('brms')`" and "Bayesian tests skip when brms isn't installed. This is intentional". It still quotes "644 tests" and describes a coverage blocker resolved in K.10.

`build.R` deletes `NAMESPACE` and writes one that exports `forest_plot`, `plot_survival` and `post_power_analysis`, none of which exist. Anyone who runs a file called `build.R` breaks the package. `temp/validate_*.R` (April) are stale.

**Fix:**
- Add a GitHub Actions workflow using `r-lib/actions/check-r-package`, run on push and nightly, the nightly run catching upstream CRAN changes (see VPS V3). It needs a brms-capable runner, and the Bayesian tests can be a separate nightly job.
- Delete `build.R` and `temp/`, and correct CONTRIBUTING.

#### R20.54 Build hygiene — **Minor**

- `.Rbuildignore` misses `.claude`, `.waylog`, `docs`, `data-raw`, `coverage.R` and `CONTRIBUTING.md`. Any locally built tarball includes `.waylog/`, the AI session transcripts, including this review's.
- `tests/testthat/Rplots.pdf` is tracked.
- `Depends: R (>= 3.5)`, but `deparse1()` (`analyze_body_weight.R:293`) needs R 4.0 and the dependency stack needs more.
- `x %||% NULL` no-ops at `bayesian_therapeutic_window.R:445-450`.

#### R20.55 Test-suite gaps — **Major (process)**

- **Warnings are never asserted.** 39 of them are passed through silently, including a ggplot2 deprecation (numeric `legend.position` in `plot_tumor_growth`, which will become an error), "NAs introduced by coercion" in `weight_loss_threshold`, and the model-based endpoint silently falling back to `last_obs` in the `weight_corrected_tgi` test. A suite-level `options(warn = 2)` for package code, or `expect_no_warning()` on the happy path, would have surfaced several findings above.
- **Bayesian tests always pass `plots = FALSE`**, so no Bayesian plot or `random_effects_specification = "slope"` path had run under test before this round.
- **Every Bayesian dose-response test passes `endpoint_day`**, which hid R20.12.
- **No fixture reuses IDs across arms or has informative dropout**, which hid T1 and T2.
- **About 340 s of the 530 s runtime is Stan compilation.** Caching compiled models across tests (one compile per model structure) would cut it sharply.

**Fix:** add a "realistic data" fixture (reused IDs, dropout at the volume limit, slope variance, two cages per arm, spaced column names) and run every entry point on it; that single fixture reproduces most of the Criticals above.

---

## R20-E Minor

| ID | Location | Issue | Fix |
|---|---|---|---|
| R20.56 | `tgs_path_auc.R:192,258-266` | one single-observation animal makes `Mean_AUC`/`estimate` NA; N counts it; bootstrap uses only resamples that exclude it | `x[is.finite(x)]` throughout |
| R20.57 | `tumor_growth_statistics.R:286-324,894` | `data_summary$mean_volume` and cage `mean_volume` are on the log scale (6.97 vs 1,456) and shown as-is; AUC path reports `transform_used = "none"` over log-scale summaries; `n = nrow()` counts NA rows (SEM 0.437 vs 0.618) | label scale; count non-NA |
| R20.58 | `tumor_growth_statistics.R` metadata | `random_effects` says `(1\| ID )` when the model also has `(1 \| Cage)`; AUC `meta$interval_columns` names columns that do not exist; animals with NA cage silently dropped (21 of 24) while `subjects` = 24; `model_selection` promises "lowest BIC" but selects nothing; `plots = FALSE` still builds diagnostic ggplots, contradicting the README | make `meta` describe the fit actually run |
| R20.59 | `utils_contrasts.R:100` | Dunnett (the dashboard default) maps to `mvt`: not reproducible (0.000413/0.000402/0.000337 on three runs), adjusted p can fall below raw, and it advances the global RNG | `withr::with_seed` |
| R20.60 | `tgs_gam.R:309-320` | GAM "anova" is smooth-term significance (p = 0 for every arm under the null), not a treatment test, and is shown under the LMM ANOVA explainer | relabel or replace |
| R20.61 | `plot_tumor_growth.R:368,384,387`; `plot_auc.R:205`; `plot_caterpillar.R:73` | mean line is survivor-biased (control plotted mean falls 2,479 → 1,696 as n goes 8 → 1 while the true mean rises to 4,949); `limits = c(0, NA)` silently drops pre-treatment days; y-label hard-codes mm³; `plot_auc` "CI" is 1.96·SEM (31 % too narrow at n = 6); caterpillar uses df = nobs − p (CI [−0.73, 1.07] vs KR [−1.25, 1.59]) | model-based means; t quantiles; unit from data |
| R20.62 | `bayesian_survival.R:209,239` | a factor event column is accepted, then `1L - as.integer(factor)` uses level codes: events become −1 and censored animals events (medians 2.1/2.3 days vs 19.1/27.3) | `as.integer(as.character(x))`, validate 0/1 |
| R20.63 | `survival_statistics.R` | event coding: 1/2 sums codes into `Events` (Event_Rate 1.8); "Dead"/"Alive", "1"/"0" and factors error; an inverted indicator silently moves HR 0.413 → 0.765 (the dashboard auto-maps columns named "censor") | validate 0/1 as the Bayesian path does; warn when most events fall on the last day |
| R20.64 | `survival_statistics.R` | `verbose = FALSE` still emits 11+ messages; with no events in any arm, Firth reports HR 1, CI [1, 1], p = 1 as an estimate | honour `verbose`; report "not estimable" |
| R20.65 | `weight_loss_threshold.R:114`; cuminc | `baseline_day` rows before the baseline can register events (weight gain during acclimatisation gives an "event" at day −7); cuminc strata alphabetical while KM strata reference-first | filter `Day >= baseline_day`; consistent order |
| R20.66 | `dose_response_statistics.R:169,485-487,561-562` | summary `n = n()` counts NA volumes (SEM 35.4 vs 50); `return(NULL)` inside `tryCatch` discards every statistic (practically unreachable); `analyze_growth_rate` emits its `lm` summary regardless of `verbose` | `sum(!is.na())`; restructure; add `verbose` |
| R20.67 | `plot_bliss.R`; `utils_synergy.R:50,57`; over-time | `plot_bliss` labels lines "Drug A"/"Drug B"/"Combination" instead of the analysed names, and its example calls `synergy_stats()` (does not exist); `ci_floor_frac` unused (Loewe leftover); over-time per-day p-values unadjusted across days and last-obs based, with no per-day n or CI; `bayesian_synergy_over_time()` plot still duplicates rows for a Loewe reference line at y = 1; `bayesian_synergy(plots = FALSE)` still builds three plots | remove leftovers; honour `plots` |
| R20.68 | `utils_cage.R:221-225` | `cage_icc` with random slopes sums the per-day² slope variance into the total, so the ICC depends on time units (0.513 in days vs 0.395 in weeks) | evaluate at a stated time |
| R20.69 | `tumor_growth_statistics.R:1099-1102` | `tgs_compute_auc` computed and discarded with diagnostics on, and crashes the path (`no rows to aggregate`) when every animal has one time point; collinearity χ² warns on nearly every nested design; duplicate ID × Day rows accepted silently | remove; validate duplicates |
| R20.70 | toxicity | `Pct_Loss` is a fraction in `weight_corrected_tgi` (0.201) and a percentage in TWM (20.1); duplicate first-day rows make `body_weight_auc` baselines order-dependent (AUC 16.4 vs 123.8); one n = 1 arm sets `twm_ci` to NULL for every arm; TWM `noise_floor` (1 %) is below scale noise for safe arms (1.3–2.3 %); `total_benefit_area` ranks arms whose control has no matching days | one unit; `me_per_mouse_baseline()`; per-arm CI; data-derived floor |
| R20.71 | `apriori_power_analysis.R` | sensitivity table uses unadjusted `min(alpha)` and ignores dropout (17 vs 23); find_power curve uses analysable n while the table uses enrolled n (0.406 vs 0.562); floating point: `ceiling(21/(1-0.3))` = 31 | one n definition; round before ceiling |
| R20.72 | `apriori_power_simulation.R:263-273,282` | the warning fallback refits the full model with `(1\|ID)` but keeps `(Day\|ID)` in the reduced model (non-nested LRT, p < 0.05 in 100/100 null datasets when reached; reachable only with contrived scaling) | match the reduced model, or count as failed |
| R20.73 | `analyze_body_weight.R:321-325,370,379` | any warning aborts the full fit, yet the summary says "simplified due to sample size"; label ignores the cage random effect; EMMs at `mean(Day)` over rows (pulled early under dropout) | report the real reason; EMMs at a stated day |
| R20.74 | Bayesian misc | manual-prior guard `any(is.null(c(...)))` fires only when every value is NULL (opaque `set_prior` error otherwise); `tg_mcmc()` docs say cmdstanr "falls back to rstan" (it does not), and a `tg_mcmc(backend =)` value bypasses `resolve_brms_backend()`; `priors` documented as a named list of `brms::prior()` but only a `tg_priors()` object works; `bayesian_synergy_over_time()` has no `priors`/`mcmc`; `twm_from_data(prior_strength = "manual")` cannot receive manual priors; power docs say Wilson CI, code is Wald; survival metadata reports the wrong intercept prior and omits the shape prior; `residuals_plot` NULL whenever any Volume is NA; PPC coverage treats censored times as observed and uses the global RNG; growth-rate output hard-codes a "Cage" column | per item |
| R20.75 | `utils_endpoint.R:111-112` | the attrition message "Animals lost… (Control: 1/4)" prints `N_At_Endpoint/N_Enrolled`, reading as a count lost | reword |

---

## R20-F Efficiency

| ID | Where | Cost (executed) | Fix |
|---|---|---|---|
| R20.76 | `utils_diagnostics.R:205` `stats::influence(refit, obs = TRUE)`, from `tumor_growth_statistics.R:1316` and `analyze_body_weight.R:406` | `influence.merMod` has no `obs` argument, so it is swallowed with a "disregarded additional arguments" warning on every lme4 run (11 in the suite). With `groups` omitted it refits once **per row**: **97–99 % of runtime**. TG 1,080 rows: 20.2 s vs 0.4 s without; 2,400 rows, slope model: 140 s; BW 2,088 rows: 56 s. The dashboard always passes `include_diagnostics = TRUE` and runs this synchronously on the single Shiny process. `Obs` is the model-frame position, not the input row; there are no ID/Day/Treatment columns; the 4/n cut flags 5.9 % of observations in correctly specified data; singular refits print 3,319 console lines | `groups = <composite animal key>` (13–15× cheaper, and the question users actually ask), threshold 4/n_animals, label rows by animal and arm, per-observation as opt-in, suppress refit messages |
| R20.77 | `apriori_power_simulation.R:180-181,199-242,256-288` | 18–27 ms per replicate; defaults 55 s, dashboard default (two α) about 110 s. `lmer` 79 %, `model.frame`/`na.omit` about 30 %. A prototype with vectorised generation (same RNG order), `refit(fit, newresp)` and p-values shared across α reproduced `N_Significant` exactly at 2.9–3.3× | adopt the prototype; R20.33's single-fit test halves it again; replicates are embarrassingly parallel (`future.apply`) |
| R20.78 | every `bayesian_*` | compilation dominates (TG 27 s, dose-response 22 s, survival 21 s, GAM 26 s; sampling about 1 s per chain). Data-scaled prior values are pasted into the Stan code as literals, so no two datasets ever share a compiled model | pass hyperparameters as data (`stanvars`) and cache one compiled model per structure: about 20 s saved per dashboard run |
| R20.79 | `bayesian_power_analysis.R` | one compile per N (doubled with `null_calibration`); every `update()` runs with `cores = 1` and `seed = NA` (2 N × 5 sims = 46 s) | one compile; parallel chains |
| R20.80 | Bayesian results | a brmsfit serialises to 31 MB; the result list **without** `$model` still serialises to 30.8 MB because the ggplot objects' `plot_env` holds the model (0.01 MB once plots are removed). The dashboard's `result$model <- NULL; gc()` therefore frees nothing | build plots from data frames, not closures over the model; or store plots as grobs |
| R20.81 | `analyze_drug_synergy_over_time()` | refits the same LMM and runs a 2,000-draw bootstrap at every timepoint, then drops the CIs (60 mice × 22 days: 3.2 s, 1.43 s of it identical fits; one fit plus one `emmeans(~Treatment \| Day)` takes 0.037 s); Kenward–Roger df is 37 % of profile time | fit once; asymptotic df for per-day EMMs; bootstrap on request |
| R20.82 | `permutation_trajectory.R:346-353` | exhaustive enumeration refits every relabelling although the statistic is invariant to relabelling equal-sized groups (90 refit pairs for 15 distinct statistics); 999 permutations at 1,080 rows take about 21 s synchronously | enumerate set partitions |

**Enhancements** worth recording:
- expose `control = list(adapt_delta, max_treedepth)`, since the dashboard's NUTS alert tells users to "raise adapt_delta", which no argument allows;
- a cage-level permutation log-rank for small nested survival designs (R20.6);
- a censored-at-LLOQ likelihood for pre-palpable and regressed tumours (R20.32);
- a ROPE option (still absent, as recorded in Round 15).

---

## R20-G Verified correct (recorded so it is not re-audited)

**Tumour growth**
- lme4 contrasts are identical in mm³ and cm³ (max |Δ| 1.1e-13), and log-scale Bayesian priors are unit-invariant.
- `p_adjust_method` is honoured on the lme4 path (none/bonferroni/holm/fdr/dunnett all differ). The AUC path rejects tukey/dunnett. `all_pairs + tukey` gives 3 contrasts.
- `extrapolation_points` > 0 in `tumor_growth_statistics()` warns and has no effect, as deprecated.
- Treatment *values* with spaces, `+`, `-`, parentheses and leading digits work on every frequentist path. Non-integer days and NA volumes are fine on lme4.
- The AUC path holds its size under the null (0.048–0.070, with and without dropout). Its defect is bias under dropout (R20.4), not size.
- GAM extrapolation past early control dropout is reasonable.
- No path carries the last observation forward by default.

**Permutation test**
- It restores the caller's RNG.
- The exhaustive p sits exactly on the documented floor (0.0667).
- The (b+1)/(B+1) estimator is correct and ties are counted.

**Survival**
- With 0/1 and logical coding, the HR matches `coxph`.
- Bonferroni is exactly ×(k−1).
- Factor treatment columns, explicit references and tied times work.
- Firth handles a zero-event arm plus an n = 1 arm.
- The backend keys animals by ID + treatment (+ cage).

**Synergy and dose-response**
- The Bliss formula matches a hand calculation to 1e-7.
- Model group means equal a by-hand `lmer` + `emmeans`.
- The bootstrap CI is reproduced exactly by independent code.
- The R14.2 label guard works.
- drc LL.4 recovers parameters with 99 % coverage.
- clinfun's two-sided JT holds 0.046.

**Toxicity and power**
- The power-simulation DGP matches its documentation: an independent replica gives identical `N_Significant` on the same seed.
- With an exact test, simulation and analytic power agree in the two-arm case.
- Dropout bookkeeping is monotone in the limit.
- The four R15.2 functions plus `body_weight_auc` keep an animal whose day-0 weight is NA.
- Composite keys handle reused IDs in TWM, ETB, WCTGI, TBA and `body_weight_auc`. The defect is only where T1 lists it.
- `analyze_body_weight` detects cm³.
- `endpoint_volumes("model")` is sound for an early-removed arm (TGI 8.0 % for an inactive arm).

**Bayesian**
- `tg_mcmc()`'s `iter` means post-warmup draws, and the README call reaches brms as `iter = 1500, warmup = 1000`.
- Censoring direction is correct (`cens = 1` is censored; a protective effect keeps HR < 1).
- Manual survival priors pass through exactly.
- Priors attach for labels with spaces and `+`. The Stan code shows them; `prior_summary()` displays those rows as "(flat)", which is a brms display quirk, so don't verify priors with it.
- E-BFMI matches `rstan::get_bfmi`, and treedepth hits were 0.
- `stats::Gamma` runs under brms (the R18.1 fix executes).
- The same seed gives identical output.
- The necrotic-covariate path runs, and `update(recompile = FALSE)` works.
- The power success criterion uses the right parameter and sign.
- Choosing cmdstanr via `backend =` gives a clear install error.
- With `plots = TRUE`, all tumour-growth and survival plots are non-NULL and render, including the KM overlay.

**Build**
- `R CMD INSTALL` into an empty library succeeds.

---

## R20-H Corrections to earlier rounds

Recorded in place here rather than by editing the earlier text, following the Round 15/17 precedent.

| Earlier entry | Correction |
|---|---|
| R3.3 "✅ Fixed v0.8.0" (status table, line 2070) | **Reopened.** The AUC path was never changed; see R20.4. |
| R3.6 "✅ Fixed v0.7.0" | **Partial.** Not applied to `bayesian_dose_response()`; see R20.36. |
| R3.14 / R3.30 / R3.8 | **Partial.** Applied to one sibling each; see R20.39 / R20.27 / R20.40. |
| R14.2 "✅ Fixed v0.17.0" | **Partial.** The label is fixed; three other outputs still say synergy (R20.8). |
| Round 17 "Firth correction … 95 % CI [0.00033, 0.133]" | That was the Wald interval from `confint.default`, not the profile-likelihood interval that matches the reported p (R20.24). |
| Round 19 "R CMD check … 5 WARNINGs / 5 NOTEs" | Not reproducible at HEAD: 1 ERROR at examples (dataset changed in `e8a7901`, 2025-03-27), and the vignette build fails (R20.49, R20.50). |
| `7c2ebc4` "it now knits cleanly" | It does not (R20.49). |
| Round 1 §2.3 (ANOVA effect-size conversion) | Documenting the conversion did not make it right; the documented configuration contradicts the formula (R20.7). |

---

## R20-I Open questions for the maintainer

1. **Synergy/TGI estimand once the control arm has left the study.** A hypothetical (extrapolated) volume, or the observed range only? Should the default evaluation day be the last day with at least 50 % of controls on study? (R20.1)
2. **Default random-effects structure.** Make `(Day | animal)` the default, with a Kenward–Roger or Satterthwaite ANOVA? (R20.5, R20.34, R20.37)
3. **Unit of randomisation for survival with 2–3 cages per arm.** Cage or mouse? This decides between frailty/cage-level inference and mouse-level SEs (the same question as H.3). (R20.6)
4. **Time-integrated toxicity after euthanasia.** LOCF, worst rank, or a composite "loss or death" endpoint? (R20.10, R20.11)
5. **Reused cage labels.** Should every model enforce the composite animal key (recommended), and how should reused cage labels ("1"/"2" in every arm) be declared? (T1)
6. **Zero volumes.** What detection limit should replace the min/2 offset? (R20.32)
7. **Dose-response scope.** Single agent plus vehicle only? And should the response be raw volume, % of control, or growth rate? (R20.16)
8. **Bayesian dose-response with `endpoint_day = NULL`.** It compares control volumes at their own last day (e.g. day 14) with treated volumes at day 28. Intended? (R20.12)
9. **Power target for k ≥ 3.** Should it become the k−1 vs-control family, analytically and in simulation? (R20.7, R20.33)
10. **Removal reasons.** Do real uploads carry a removal-reason or planned-end column that `weight_loss_threshold()` could use? (R20.23)
11. **Scope of the prior ladder.** Should it apply to treatment effects only, leaving shape/sigma weakly informative? And should the Bayesian TWM adopt the frequentist (loss-only, nadir) definition? (R20.13, R20.38)
12. **Primary body-weight estimand.** Is raw grams at the mean day intended, or change from baseline? And is `weight_corrected_tgi()`'s per-protocol estimand (it excludes animals by a post-randomisation outcome) intended, and should it be labelled so? (R20.44)
13. **R5.2 and the permutation docs.** R5.2 compares a permutation p at its Monte-Carlo floor with an exact asymptotic tail. The docs (`permutation_trajectory.R:17-21,108-114`) say Kenward–Roger is anti-conservative at 8–10 per arm. In this round KR contrasts were nominal or conservative, and the inflation came from the missing random slope (R20.5). Worth re-reading before it is cited again.

---

## R20-J Status — Round 20

| ID | Issue | Severity | Status |
|---|---|---|---|
| R20.1 | Synergy default extrapolates the removed control; TGI overstated, synergy erased | **Critical** | ✅ Fixed v0.26.0 (R20-O) |
| R20.2 | Synergy/TWM intervals describe a different estimator from the point estimate | **Critical** | ✅ Fixed: synergy v0.26.0 (R20-O); the TWM ratio replaced by the two-axis summary v0.27.0 (R20-P) |
| R20.3 | Random effects and reductions key on raw ID (8 sites) | **Critical** | ✅ Fixed v0.25.0 (R20-N) |
| R20.4 | AUC over each animal's own window; R3.3 never applied | **Critical** | ✅ Fixed v0.26.0 (R20-O) |
| R20.5 | Default intercept-only LMM: 73 % false positives on Treatment × Day | **Critical** | ✅ Fixed v0.26.0 (R20-O) |
| R20.6 | Survival `cluster(cage)` with 4–10 clusters: 28 % false positives | **Critical** | ✅ Fixed v0.25.0 (R20-N) |
| R20.7 | Analytic power k ≥ 3: required N 2.6–4× too small | **Critical** | ✅ Fixed v0.24.0 (R20-M) |
| R20.8 | R14.2 fixed in the label only | **Critical** | ✅ Fixed v0.24.0 (R20-M) |
| R20.9 | ETB scores early-removed animals as efficacious | **Critical** | ✅ Closed by removal v0.23.0 (R20-L) |
| R20.10 | `body_weight_auc` truncation: lethal arm scores safer | **Critical** | ✅ Closed by removal v0.23.0 (R20-L) |
| R20.11 | TBA survivor-conditioned toxicity; rank inverted | **Critical** | ✅ Closed by removal v0.23.0 (R20-L) |
| R20.12 | Bayesian dose-response fails on default `endpoint_day = NULL` | **Critical** | ✅ Closed by removal v0.23.0 (R20-L) |
| R20.13 | Bayesian TWM treats weight gain as toxicity | **Critical** | ✅ Closed by removal v0.23.0 (R20-L) |
| R20.14–R20.48 | Dose-response, synergy, survival/weight-loss, tumour growth, power, Bayesian, toxicity, cross-cutting (35 items) | Major | ✅ All closed. R20.24, R20.25, R20.30, R20.31, R20.32, R20.33, R20.44, R20.46, R20.48 fixed v0.30.0 (R20-T). Earlier: R20.15 (R20-N); R20.17, R20.29, R20.34, R20.37 (R20-O); R20.14, R20.16, R20.18, R20.19, R20.20, R20.21, R20.22, R20.23 (R20-P); R20.35, R20.38, R20.39, R20.40, R20.41 (R20-Q); closed by removal v0.23.0 (R20-L) but not marked until R20-S: R20.26, R20.27, R20.28, R20.36, R20.42, R20.45, R20.47; R20.43 fixed v0.25.0 (R20-N) |
| R20.49–R20.53, R20.55 | Vignette, examples, README, datasets, CI/process, test-suite gaps | Major | ✅ R20.49–R20.53 fixed v0.29.0 (R20-S). R20.55 in part: the source-reading tests skip under R CMD check instead of passing vacuously, and CI runs them from source; the suite's remaining warnings (the Firth survival path) go with R20.24/R20.64 |
| R20.54 | Build hygiene | Minor | ✅ Fixed v0.29.0 (R20-S) |
| R20.56–R20.75 | Minor (20 items) | Minor | ✅ All closed. R20.58, R20.59, R20.61, R20.65, R20.66, R20.67, R20.68, R20.69, R20.71, R20.75 fixed v0.32.0 (R20-V); R20.56 and R20.62 found already fixed (R20-V); R20.57 v0.31.0 (R20-U); R20.63, R20.64, R20.72, R20.73 v0.30.0 (R20-T); R20.74 v0.28.0 (R20-Q); R20.70 v0.27.0 (R20-P); R20.60 closed by removal v0.23.0 (R20-L) |
| R20.76–R20.82 | Efficiency (7 items; R20.76 blocks the dashboard for 20–140 s) | Efficiency | R20.76 ✅ v0.26.0 (R20-O); R20.78, R20.80 ✅ v0.28.0 (R20-Q); R20.79 closed by removal (R20-L); R20.81 ✅ found fixed, R20.82 ✅ fixed v0.32.0 (R20-V); R20.77 in part (R20.33 halved it; see R20-V) |
| R3.3, R3.6, R3.8, R3.14, R3.30, R14.2 | Earlier ✅ entries corrected (R20-H) | — | Reopened / partial |

**Suggested order of work:**
1. **T1 key plus R20.43 internal column names in one pass.** They touch the same lines at the top of every entry point.
2. **The one-line and near-one-line Criticals.** R20.12 (`ep_day`), R20.13 (`abs`), R20.7 (√k), R20.8 (gating).
3. **R20.5 default random slopes**, then R20.37, since it becomes default-path once R20.5 lands.
4. **The estimand decisions in open questions 1 and 4.** They gate R20.1, R20.2, R20.4 and R20.9–R20.11.
5. **CI (R20.53)**, so the fixes stay fixed.

## Round 20 addendum — findings from the dashboard audit that live in this package

The dashboard audit (dashboard Round 21) traced four more defects back to this package. They are recorded here so the fixes land in the right repo.

#### R20.83 `detect_volume_units()` classes small-tumour mm³ studies as cm³, so tumour-mass correction is 1000× too large — **Critical**

`R/utils_volume.R:25-32`:

```r
if (stats::median(v) < 20) "cm3" else "mm3"
```

The median is taken over *every* observation. In a study with many early or non-palpable measurements, the median of a genuinely mm³ column is small.

The dashboard's own `weight_synthetic_data.csv` has volumes 0.1–1,092.6 mm³ with a median of 6.21, and is detected as **cm³** (lead re-run). `analyze_body_weight()`, `weight_loss_threshold()` and `therapeutic_window_metric()` default to `volume_units = NULL` (auto), so the dashboard's default Toxicity run subtracts 1,092.6 g from a 22.2 g mouse. The net weight is −1,070.4 g; the correct value is 21.1 g. Dashboard consequences, executed:

| Quantity | As the dashboard runs it | With units given as mm³ |
|---|---|---|
| Body-weight EMMs, DMSO arm | −173 g | positive |
| Animals flagged at ≥ 20 % weight loss | 20 of 20 | 0 of 20 |
| Mean % loss, DMSO | 4016 % | 5.7 % |
| Top-ranked arm by TWM | Drug A+B | Drug B |

`check_tumor_mass_plausible()` does warn ("exceeds 50 % of body weight … off by 1000x"), but warnings do not stop the run, and the dashboard discards them (dashboard R20.D34).

Round 19 recorded `detect_volume_units()` as "correct both ways" on well-separated mm³ and cm³ magnitudes; the realistic case was not tested.

**Fix:** stop inferring. Make `volume_units` required whenever tumour-mass adjustment is on, and add `volume_units` to the four functions that hard-code mm³ (R20.27). If a heuristic is kept, use a high quantile (e.g. the 90th percentile) rather than the median, and turn the plausibility check into an error.

#### R20.84 Q-Q plots draw y = x against unstandardised residuals and BLUPs — **Major**

`R/utils_diagnostics.R:45-53,138`. Residual and random-effect Q-Q plots overlay `geom_abline(0, 1)` on raw residuals (SD 0.163 on the master demo) and BLUPs (SD 0.277). The points therefore follow a slope of about 0.16 and always look non-normal: only 4.7 % lie within ±0.05 of the line. The help text tells users to "revisit the transformation" on the strength of a scaling artefact. With `ragg` installed, drawing the RE Q-Q for a singular fit (BLUPs ≈ 1e-16) hangs the R process in C code (dev installs; the production image does not pull `ragg`).

**Fix:** standardise, or use a `qqline`-style reference (intercept = median, slope = IQR/1.349). Skip the RE Q-Q when the RE variance is below 1e-10.

#### R20.85 Pairwise contrasts carry no (simultaneous) intervals, so consumers pair unadjusted CIs with adjusted p-values — **Major**

The lme4 `pairwise_comparisons` table has no CI columns, so the dashboard builds `estimate ± qt(.975, df)·SE`. The AUC path returns raw Welch `ci_lower` next to `p_adjusted`. Master demo, interim data, Dunnett: the forest plot shows "Drug_A Mid [−0.555, −0.031], p = 0.111". The interval clears zero while the annotation says not significant.

**Fix:** return intervals adjusted consistently with the p-values: `summary(contrast, infer = TRUE, adjust = method)` for emmeans, and Bonferroni/Holm-consistent intervals on the AUC path. Name them explicitly (`CI_Adjusted_*`).

#### R20.86 Minor

- The `analyze_drug_synergy()` summary's "Bliss Expected" row carries the control's row name ("Control", or "Vehicle" in another dataset); seen in the lead's re-run.
- `data_summary` is on the transformed scale even when `transform_used = "none"` (AUC path); see R20.57.

| ID | Issue | Severity | Status |
|---|---|---|---|
| R20.83 | Unit heuristic classes mm³ data as cm³; 1000× mass correction | **Critical** | ✅ Fixed v0.25.0 (R20-N) |
| R20.84 | Q-Q plots against a y = x line on unstandardised values | Major | ✅ Fixed v0.31.0 (R20-U) |
| R20.85 | No adjusted intervals on contrasts; unadjusted CIs shown with adjusted p | Major | ✅ Fixed v0.31.0 (R20-U) |
| R20.86 | Bliss row name; data_summary scale | Minor | Row name ✅ fixed v0.26.0 (R20-O); data_summary scale ✅ fixed v0.31.0 (R20-U) |

Round 19 correction, added to R20-H: "`detect_volume_units()` — correct both ways" held only for well-separated magnitudes (R20.83).

## R20-K Maintainer decisions (2026-09-29)

| Question | Decision | Consequence for the fixes |
|---|---|---|
| Open question 1: synergy/TGI once the control arm has left | **Report only days with enough controls on study** | No extrapolation beyond observed support. The default evaluation day becomes the last day on which every arm is evaluable; the over-time output shows only evaluable days (R20.1). The threshold for "enough" is in the note below, confirmed 2026-09-30. |
| Open question 3: unit of randomisation for survival with 2–3 cages per arm | **Either is possible; the user declares it** | `survival_statistics()` gains a declared unit, as `perm_spec(unit =)` does for tumour growth. "mouse": Cox/Firth with model-based SEs, with a cage frailty only as a sensitivity analysis, and no `cluster()`. "cage": cage-level permutation log-rank with exact enumeration and a reported resolution floor (R20.6). |
| Volume units (R20.83, dashboard R20.D34) | **Users declare units; no inference** | `volume_units` becomes required wherever tumour mass is used. The heuristic is kept only as a mismatch warning. The dashboard adds a mm³/cm³ selector on Data Upload. |
| Open question 2: default random-effects structure | **Correlated random slopes `(Day \| animal)` with automatic fallback** to uncorrelated, then intercept-only, with a visible warning; Satterthwaite (or KR) F-tests; the structure used is recorded in `meta` | Intercept-only stays available, labelled "assumes all animals in an arm grow at the same rate". Resolves R20.5 and R20.34. R20.37 (Bayesian per-animal slopes) must be fixed first, because it becomes the default path. |
| Dashboard and package scope (decided 2026-09-29) | **Bayesian: keep tumour growth (LMM) and survival only. Remove GAMM. Keep AUC. Remove body-weight AUC, Total Benefit Area, Efficacy–Toxicity bivariate and weight-corrected TGI.** The package removes these outright: it has no external users, so breaking changes are acceptable. | Package removals: `bayesian_synergy()`, `bayesian_synergy_over_time()`, `bayesian_dose_response()`, `bayesian_body_weight()`, `bayesian_therapeutic_window()`, `bayesian_twm_from_data()`, `bayesian_power_analysis()`, `body_weight_auc()`, `total_benefit_area()`, `efficacy_toxicity_bivariate()`, `weight_corrected_tgi()`; the GAMM paths (`tgs_gam.R`, `model_type = "gam"` in `tumor_growth_statistics()`, `analyze_body_weight()` and `bayesian_tumor_growth()`); and helpers, tests, docs and README sections left orphaned. R20.9–R20.13, R20.36, R20.41 (GAM prior), R20.42, R20.45 and the related Minor items close by removal. Because AUC is kept, R20.4 must be fixed by redefining AUC as the area under each arm's fitted curve over the common evaluable window. |
| Therapeutic window (decided 2026-09-29) | **Two-axis summary replaces the ratio** | `therapeutic_window_metric()` reports, per arm, model-based TGI at the evaluable day and worst (nadir) weight loss from each animal's own baseline, each with an interval from a bootstrap of animals, plus a tolerability flag at a declared threshold. The TGI ÷ loss ratio and its noise floor are removed, which closes R20.2's TWM half and R20.70's floor and pairing issues. |
| Further package removals (decided 2026-09-29) | **Remove `tumor_auc_analysis()` and `repeated_measures_anova()`. Bayesian survival keeps the Weibull and log-normal families; exponential and gamma are removed.** | AUC lives only in `tumor_growth_statistics(model_type = "auc")`, redefined as above; `plot_auc()` stays only if that path still uses it. This closes R20.26 and R20.47, and the gamma half of R20.38 (the Weibull shape prior still needs its own weakly informative prior). |
| Removal reasons (decided 2026-09-29) | **An optional removal-reason column** | When mapped, natural deaths can count as survival events, and weight-loss removals are separated from other removals in `weight_loss_threshold()` (R20.23). When absent, each tab states its assumption; the dashboard's "natural death as event" checkbox appears only when the column is mapped (dashboard R20.D13). |

**The resolution floor matters for the cage option.** With c cages per arm and two arms there are C(2c, c) distinct cage assignments, so the smallest attainable two-sided p is 2/C(2c, c): **0.33 for 2 cages per arm, 0.10 for 3, 0.029 for 4.** A cage-randomised comparison with 2–3 cages per arm cannot reach p < 0.05 by a design-faithful test, and the output must say so rather than fall back to a mouse-level p-value.

**Rule for "enough animals" (confirmed 2026-09-30).** An arm is evaluable on day *t* when at least 50 % of its enrolled animals, and at least 3 animals, are still on study. The same rule applies to every endpoint TGI (synergy, the therapeutic window and the dose-response endpoint) so the tabs agree. Weight-corrected TGI and the bivariate metric were removed in v0.23.0. The maintainer also asked that the rule be **stated to dashboard users**. Every result that uses an evaluable day must say which rule applied and which days and arms it excluded, so the package returns that record for the dashboard to render.

**Simulation behind open question 2** (200 studies per cell; 4 arms, 8 time points over 21 days, removal at 2,000 mm³; Treatment × Day test):

| | slope SD 0 | slope SD 0.02 (realistic) |
|---|---|---|
| Type I, intercept only + Wald χ² (current default) | 0.05–0.085 | **0.64–0.68** |
| Type I, correlated random slope `(Day \| ID)` + Satterthwaite F | 0.015–0.045 | 0.055–0.06 |
| Type I, uncorrelated random slope `(Day \|\| ID)` + Satterthwaite F | 0.01–0.05 | 0.06–0.065 |
| Type I, two-stage per-animal slopes + one-way ANOVA | 0.04–0.085 | 0.055–0.07 |
| Power, treated slope 0.13 vs 0.15, n = 5 / 8 / 10 per arm | ≈ 1.0 for all methods | random slope 0.26 / 0.43 / 0.55; intercept-only "0.92 / 0.96 / 0.95" (the inflation, not power) |
| Singular fits, random-slope models | 50–60 % (the true slope variance is 0, so this is benign) | 0 % |
| Time per fit | 17–30 ms, all models | 17–30 ms |


---

## R20-L Implementation log — v0.23.0, step 1: removals (2026-09-29)

The first of the steps agreed in R20-K: remove what the maintainer decided to drop, before fixing what stays. Nothing here changes a number that a kept function returns.

**Removed exports (15):** `bayesian_synergy()`, `bayesian_synergy_over_time()`, `bayesian_dose_response()`, `bayesian_body_weight()`, `bayesian_therapeutic_window()`, `bayesian_twm_from_data()`, `bayesian_power_analysis()`, `body_weight_auc()`, `total_benefit_area()`, `efficacy_toxicity_bivariate()`, `weight_corrected_tgi()`, `tumor_auc_analysis()`, `repeated_measures_anova()`, `export_diagnostics()` and `new_me_result()`. The `me_result` class and its `print`, `summary` and `plot` methods went with them, because nothing returned one any more. 27 exports remain.

**Removed paths:**
- GAMM, from `tumor_growth_statistics()` (`model_type` is now `"lme4"` or `"auc"`), `analyze_body_weight()` and `bayesian_tumor_growth()` (both lose `model_type`).
- The exponential and gamma families, from `bayesian_survival()`; Weibull and log-normal remain.
- `gamm4` and `mgcv`, from Imports.
- Helpers left with no caller: `bayes_backtransform()`, `build_posterior_summary()` and `me_adjust_across_by()`. `build_requested_contrasts()` loses `by`, which only the GAM path used.

`tumor_doubling_time()` moved to its own file, unchanged except that `cage_column` is now documented.

The vignette's AUC section called `tumor_auc_analysis()`. It now uses `tumor_growth_statistics(model_type = "auc", p_adjust_method = "holm")`, verified on `master_synthetic_data`. The vignette as a whole still fails from its first data chunk, as R20.49 records; that item stays open.

**Closed by removal:** R20.9, R20.10, R20.11, R20.12, R20.13 (Critical); R20.26, R20.28, R20.36, R20.42, R20.45, R20.47 (Major); R20.60 (Minor); R20.79 (Efficiency).

**Partly closed; the rest stays open:**

| ID | Gone with the removals | Still open |
|---|---|---|
| R20.22 | ETB, TBA, WCTGI and `body_weight_auc` | `therapeutic_window_metric()`, `analyze_body_weight()` and `weight_loss_threshold()` still drop weight rows |
| R20.30 | the `body_weight_auc` `reference_group` row | the other rows |
| R20.38 | the gamma shape prior | the Weibull shape prior |
| R20.40 | the body-weight and synergy plots | tumour growth |
| R20.41 | the GAM smooth-term prior | main-effect prior scaling for `transform = "none"` / `"sqrt"` |
| R20.70 | the `weight_corrected_tgi` fraction and the `body_weight_auc` baselines | the TWM parts, which the two-axis redesign replaces |
| R20.78 | five of the seven compiled entry points | compilation cost for tumour growth and survival |

**Verification (executed):**
- `devtools::test()`: 23 files, 267 tests, 703 expectations, 0 failed. One skip, which is legitimate.
- `R CMD check --no-tests --no-manual --ignore-vignettes --as-cran`: 1 ERROR, 3 WARNINGs, 9 NOTEs, the same status as v0.22.0. The ERROR is the pre-existing `analyze_drug_synergy` example (R20.50). Against v0.22.0, the detailed output differs only by disappearances: the undocumented `cage_column` in `tumor_doubling_time.Rd`, the stale `auc_method` in `tumor_growth_statistics.Rd`, the `me_result` Rd mismatches, and the removed functions' global-variable notes.
- Dashboard 26.09.001 was built and exercised against this version; see its R20-D.I.

**Next:** step 2, the one-line and near-one-line bugs, then the study-design panel with the animal key and declared units (T1, R20.3, R20.43, R20.83).


---

## R20-M Implementation log — v0.24.0, step 2: near-one-line Criticals (2026-09-30)

The two remaining items from R20-J's "one-line and near-one-line Criticals" (R20.12 and R20.13 closed by removal in step 1).

**R20.7 — ✅ Fixed.** `apriori_power_analysis()` powers each treated-vs-control comparison: `stats::power.t.test` at the per-comparison alpha. k enters only through that alpha.
- `p_adjust_method` now defaults to `"bonferroni"` with `n_comparisons = k − 1`, matching `tumor_growth_statistics()`'s own default. With two groups this is the identity.
- The omnibus ANOVA path (f = d/√2) is gone, and with it the `pwr` import.
- The SD sensitivity table uses the same per-comparison alpha, which closes that part of R20.71.
- Executed:
  - Required N matches the review's Bonferroni reference exactly: 78, 21, 35 and 23 for (k, d) = (3, 0.5), (3, 1), (4, 0.8), (4, 1). The old path gave 27, 8, 10 and 7.
  - A 20,000-study simulation of three arms at d = 1 with Bonferroni t-tests against control gives per-arm power 0.816 at the new N = 21, and 0.338 at the old recommendation of 8. The analytic value at n = 8 is also 0.338.
- The dashboard half is R20.D17 (dashboard R20-D.J).

**R20.8 — ✅ Fixed.** When a single agent does not inhibit growth, `analyze_drug_synergy()` returns every Bliss quantity as NA: the expectation, the difference, the `synergy` flag, the "Bliss Expected" summary row and the `Bliss_Excess_FE` interval. A new `evaluable` element says why.
- `analyze_drug_synergy_over_time()` gains an `Evaluable` column and takes the peak over evaluable days only; with no evaluable day the peak is a 0-row frame.
- `plot_synergy_trend()` draws ribbons only where Bliss applies.
- Executed on the R20.8 scenario (DrugA 0.13/day vs control 0.10, DrugB inert, combination equal to control), with the old value in brackets:
  - The flag is NA [TRUE].
  - The excess interval is NA [0.80, 3.79].
  - 0 of 9 days are evaluable, and there is no peak [day 28, 173.8 %].
  - 0 ribbon rows are drawn [9 days].
- An inhibitory case is unchanged: synergy, excess interval [0.008, 0.112], 8 of 9 days evaluable (day 0 is not), peak on day 17.5.

**Also recorded:** the evaluable-day rule is confirmed (R20-K note), along with the requirement that the dashboard state it. It lands with step 4.

**Tests:** `test-code_review_round20.R` holds 5 tests and 25 expectations. Run against the v0.23.0 source, four of the five fail, 17 expectations in all: the R20.7 sample-size and sensitivity tests, and both R20.8 tests. The two-group guard passes there by design, because the old default was already "none". The R3.15 test now asks for `p_adjust_method = "none"` explicitly for its unadjusted baseline.

**Verification (executed):** `devtools::test()`: 272 tests, 728 expectations, 0 failed. The one skip is legitimate, and per-file warning counts are unchanged from v0.23.0.


---

## R20-N Implementation log — v0.25.0, step 3 (package): animal key, column names, units, survival unit (2026-09-30)

Two commits: the key and names first, then units and survival.

**T1 / R20.3 — ✅ Fixed.** Every entry point now groups animals by treatment + ID + cage.
- **`tumor_growth_statistics()`:** the model data carry the key in the ID column, so the random effects, the cage classification and the diagnostics group by animal. The growth-rate and AUC tables keep the original ID.
- **`analyze_body_weight()`:** groups on an `Animal` factor.
- **`bayesian_tumor_growth()`:** groups on an `Animal` key. Its per-animal growth-rate table matches on the key and shows the original ID.
- **Synergy, over-time synergy and dose-response:** these gain `cage_column`, and dose-response groups on the key.
- **`make_mouse_key()`:** rejects NULL or zero-length parts; recycling them away was the R20.15 mechanism.
- **Executed on a fixture with IDs restarting in each arm:**
  - Tumour-growth fixed effects match the unique-ID fit to 6e-14. The vcov matches to 1e-9, the optimiser noise from differently ordered levels. The model now has 32 groups, not 8.
  - Body-weight `n_subjects` is 32, not 8.
  - Synergy counts 8 animals per arm, not 4.
  - Bayesian tumour growth fits 32 `Animal` levels.

**R20.15 — ✅ Fixed (package side).** Synergy and survival require the ID column and name it in the error. `analyze_drug_synergy_over_time()` gains `id_column`, `cage_column`, `endpoint_method`, `n_boot` and `boot_seed`. The dashboard half is R20.D14.

**R20.43 — ✅ Fixed.** `survival_statistics()`, `bayesian_tumor_growth()` and `bayesian_survival()` copy their columns into fixed internal names; dose-response quotes names with `me_bt()`.
- **Executed:** with columns named "Study Day", "Tumor Volume", "Animal ID", "Treatment Group", "Cage No", "Days On Study" and "Death Event", tumour growth, survival, dose-response and over-time synergy all run, and match the canonical-name fits.
- **Dashboard R20.D8:** a Bayesian survival fit on `.__DerivedTime` / `.__DerivedEvent` columns now runs; brms rejected those names before.

**R20.62 — ✅ Fixed (incidentally).** `bayesian_survival()` reads a factor event through `as.character()`.

**R20.83 — ✅ Fixed.**
- `volume_units` is required whenever tumour mass is subtracted, in `analyze_body_weight()`, `weight_loss_threshold()` and `therapeutic_window_metric()`.
- `detect_volume_units()` uses the 90th percentile and serves only as a mismatch warning. A weight-demo-like study, with a median of 6 mm³ and a maximum of 1,093, now reads as mm³.
- `check_tumor_mass_plausible()` stops instead of warning.
- R20.27 was already closed: the five functions that hard-coded mm³ were removed in v0.23.0.

**R20.6 — ✅ Fixed.** `survival_statistics(randomisation_unit = c("mouse", "cage"))` no longer adds `cluster()`. Simulated null rejection rates (300 datasets per row, α = 0.05):

| Design per arm | Cage frailty SD | `cluster(cage)` (before) | `"mouse"` | `"cage"` permutation |
|---|---|---|---|---|
| 2 cages × 5 | 0.8 | 0.287 | 0.190 | 0.000 |
| 3 cages × 4 | 0.8 | 0.150 | 0.167 | 0.000 |
| 4 cages × 4 | 0.8 | 0.110 | 0.160 | 0.013 |
| 2 cages × 5 | 0 | 0.320 | 0.040 | 0.000 |
| 4 cages × 4 | 0 | 0.080 | 0.020 | 0.013 |

- **The cage permutation is exact and never exceeds α.** Its floor (1/3, 0.1, 0.029) is reported in `cage_permutation`, with a warning when it exceeds 0.05. Cages holding more than one treatment are refused.
- **The mouse-level analysis is calibrated only when cage-mates are not alike.** With a real cage effect in by-arm housing it gives 16–19 % false positives, which is inherent to the design. So results with one arm per cage carry `cage_caveat` for the dashboard to show.
- **The decision records a cage frailty only as a sensitivity analysis.** It is not implemented; with 2–3 cages per arm its variance estimate would be unstable.

**Verification (executed):**
- `devtools::test()`: 285 tests, 777 expectations, 0 failed. The one skip is legitimate.
- 13 new tests: 8 for the key and names, 2 for units, 3 for survival. All 13 fail or error on v0.24.0.
- Four existing tests now declare `volume_units = "mm3"`.

**v0.25.1 follow-up (found while wiring the dashboard, 2026-09-30).** The stricter `make_mouse_key()` also refused a frame with no rows, whose parts are all empty. It told the user to "check that the ID, treatment and cage columns exist", which is misleading, and `weight_loss_threshold()` reached it whenever no row had a usable day. An all-empty key is now `character(0)`; an empty part beside non-empty ones, or a NULL part, still errors. One test, which fails on v0.25.0.

**v0.25.2 follow-up: spurious warnings (2026-09-30).** Once the dashboard surfaced backend warnings (its R20.D34), two appeared on every tumour-growth run:
- **"disregarded additional arguments" (R20.76, warning only):** `influence.merMod()` has no `obs` argument, so dropping it changes no result. R20.76 itself, per-animal influence and its 13–15× speed-up, stays open.
- **"Chi-squared approximation may be incorrect":** a cage × treatment chi-square on measurement rows. Its p-value counted repeated measures as independent, and its only reader, the dead `cage_collinear` flag, had not been used since R3.17. It is removed, along with `cage_analysis$collinearity_test`.

One test, which fails on v0.25.1.

## R20-O Implementation log — v0.26.0, step 4 (package): evaluable days, one endpoint model, AUC, random slopes (2026-09-30)

**R20-K rule — ✅ implemented.** `evaluable_days()` is exported so the dashboard applies the same rule. An arm is evaluable on a day when at least 50 % of its enrolled animals, and at least 3, are still on study, meaning measured on that day or later. That makes each arm's evaluable days run from the first day, and so do the days on which every arm is evaluable.
- The endpoint helpers, synergy (single day and over time), the therapeutic window, dose-response and the AUC all use it.
- **Default day:** the last day on which every arm compared is evaluable.
- **Requested day:** it must be evaluable. The error names the arms and counts, for example "Day 28 is not evaluable: Control has 4 of 10 animals on study", and gives the last evaluable day.
- **Record:** each result carries `evaluability`, with the rule, the days, `excluded` (days with the failing arms) and the full per-arm table, for the dashboard to show.

**R20.1 / R20.29 — ✅ Fixed.** `me_endpoint_model()` replaces `model_endpoint_means()`.
- **Model:** log volume on a natural spline in time (3 df) per arm, or a straight line if any arm has fewer than 4 measured days.
- **Random effects:** correlated per-animal slopes, falling back to uncorrelated slopes and then to a random intercept on an error or a convergence failure. The Master demo falls back to uncorrelated slopes (max|grad| 0.11); the Combo demo keeps correlated slopes.
- **Zero volumes:** those measured before an animal's first positive volume (pre-palpable) are left out rather than floored at min/2. A zero after a positive volume (a regression) is set to the smallest positive volume, the detection limit.
- **Over time:** one fit serves every day of an over-time analysis.
- **Executed, Combo demo:** the control at the default day (28, 4 of 8 on study) is 2,993 mm³. Before, day 32 gave 28,544. The 4 survivors' geometric mean is 1,778, lower as survivor selection predicts.
- **Executed, Gompertz truth (K = 6000; 10 per arm; removal at 2,000; 30 studies):** evaluated on the default day (14 or 17):

| Quantity | Estimate (mean) | Truth (mean) |
|---|---|---|
| Control volume | 2,340 | 2,480 |
| TGI A | 54.6 | 57.6 |
| TGI Combo | 79.1 | 80.6 |
| Bliss excess | 0.031 | 0.016 |

**R20.2 (synergy half) — ✅ Fixed.**
- **Model estimand:** intervals are quantiles of the metric over draws of the endpoint model's fixed effects, N(β̂, V̂). The combination-versus-agent tests are Wald tests of the log volume ratio at the evaluation day, and the diagnostics are the model's residual Q-Q by arm plus each arm's fitted curve over its data (`diag_fit_plot`).
- **Per-animal estimands:** they keep the per-animal bootstrap, t-tests and Q-Q.
- **Point estimates:** every interval table reports the point estimate, not the median of the draws.
- **Executed, 60 Gompertz studies:** coverage 93 % (TGI A), 92 % (TGI Combo) and 93 % (Bliss excess), against 43–59 % recorded in R20.2. All estimates lie inside their own intervals.
- **Therapeutic window:** its TGI intervals come from the same draws and its weight-loss intervals from a bootstrap of animals. The TWM ratio's interval is NA under the model estimand, with `interval_note` saying why. The ratio itself goes with the two-axis summary (R20-K, step 5).

**R20.4 — ✅ Fixed (and R3.3 with it).** `tgs_path_auc()` integrates each arm's fitted geometric-mean curve over [first study day, last day every arm is evaluable].
- **Comparisons:** arms are compared by the AUC ratio, and the difference is reported too, with intervals and Wald p-values from 4,000 model draws. The omnibus is a Wald test of equal log AUC.
- **Descriptive table:** per-animal trapezoids stay in `auc_analysis$individual`.
- **Scale labels:** `transform_used` stays "none", because every reported number is volume × day.
- **Ignored arguments:** `auc_bootstrap_n` and `auc_permutations` now warn that they are ignored.
- **Executed on the review's case** (control 0.15/day, drug 0.08/day, removal at 2,000): the per-animal trapezoid means put the drug above control, while the model-based ratio is below 1 with its upper bound below 1 and p < 0.05.

**R20.5 — ✅ Fixed.**
- **Default:** `tumor_growth_statistics(random_effects_specification =)` now defaults to "slope", and gains "slope_uncorrelated". The fallback chain is slope → uncorrelated → intercept only, with a warning that names the failure, and `random_effects` records requested, used and fallback.
- **ANOVA:** Satterthwaite F-tests via `lmerTest::as_lmerModLmerTest()`, with car's Wald χ² only if that fails. `anova_method` says which.
- **Master demo:** correlated slopes converge, and the fit takes 0.9 s.

**Also fixed:**
- **R20.17 — ✅:** dose-response analyses the last evaluable day across dose groups (day 18 on the Dose Levels demo, where the control has 3 of 4 on study), and a requested day that is not evaluable errors. `tgi_table` gives TGI per dose with model-draw intervals. `control_group_name`, previously inert (T4b), chooses the reference dose group.
- **R20.37 — ✅:** Bayesian per-animal slopes map arms to coefficients by position. The Bayesian test now uses labels with spaces and "+", and the combination arm's mean rate is its own (the control's before). `bayesian_tumor_growth()` also defaults to random slopes.
- **R20.34 — ✅:** the power simulation documents that it powers the default random-slope analysis.
- **R20.86 (first half) — ✅:** the "Bliss Expected" row no longer carries the control's row name.
- **`%||%` removed:** base R ≥ 4.4 only, while the package declares R ≥ 3.5. It had been used in `tumor_growth_statistics()`.
- **R20.76 — ✅ Fixed (follow-up commit):** random slopes made the per-observation influence refits slower still. On the Master demo a slope fit with diagnostics took 12.8 s, of which 12.3 s was influence. `build_lmm_influence(model, groups =)` now leaves out one animal at a time: the animal key for tumour growth, `Animal` for body weight. Rows are labelled by arm, ID and cage, and the threshold is 4 / n_animals. The same run now takes 2.0 s, and the intercept-only run 1.0 s (was 7.4 s). The R18 influence test now asserts one row per animal.
- **Renamed to avoid two meanings of "evaluable":** the synergy flag for "Bliss does not apply" (R20.8) is now `bliss_applies`, and its over-time column `Bliss_Applies`; they were `evaluable` / `Evaluable`. It was added in a follow-up commit, when the dashboard showed "Evaluable = FALSE" on an evaluable day.

**Tests:**
- **New:** 9 tests (R20-K rule, R20.1 ×4, R20.2, R20.17, R20.4, R20.5), plus the R20.37 assertions in the existing Bayesian test. All fail or error on v0.25.2.
- **Updated to the new contract, not weakened:**
  - R3.22 → R20.4: the AUC omnibus is a model Wald test.
  - H.2 → R20.4: `auc_permutations` warns that it is ignored.
  - `auc_bootstrap_n`: warns that it is ignored.
  - R3.5 synergy: the default day is the last evaluable one, and the survivor bias is still shown.
  - R3.5 TWM: the truth is computed at the evaluation day.
  - R1-1.7: the fixture has 3 animals, the rule's minimum.

**Verification (executed):**
- `devtools::test()`: 295 tests, 817 expectations, 0 failed. The one skip is legitimate.
- R CMD check: 1 ERROR (examples, R20.49, pre-existing), 3 WARNINGs and 9 NOTEs, in the same categories as the step-2 baseline plus the environmental "future file timestamps". No new R-code NOTE tokens.
- The first draft of the `random_effects_specification` docs had a `%` inside `\item{}{}`, which Rd reads as a comment; it was caught by checkRd and reworded.

---

## R20-P Implementation log — v0.27.0, step 5 (package): two-axis therapeutic window, synergy verdict, dose-response, removal reasons (2026-09-30)

**R20-K therapeutic window — ✅ implemented; closes R20.2 (TWM half) and R20.70.** `therapeutic_window_metric()` returns `window_table`, one row per arm, reference first:
- **Efficacy:** TGI at the last evaluable day, from the endpoint model, with intervals from its draws, or from a bootstrap of animals under the per-animal estimands.
- **Tolerability:** each animal's worst loss from its own first weighing, over its whole record. The arm reports the mean (`Worst_Loss`) with an animal-bootstrap interval, and `N_Over_Threshold`, the animals that crossed on their own.
- **Flag:** "Tolerated" when the weight-loss interval lies below `tolerability_threshold` (percent, default 20), "Not tolerated" when at or above it, "Unclear" otherwise, `NA` without an interval. A threshold of 1 or less is refused as a probable fraction.
- **Removed:** the TWM ratio, `noise_floor`, `twm_table`, `twm_ci` and the ranking. The n = 1 part of R20.70 is moot: an arm needs 3 animals on study to have an evaluable day, and the error names the arm.

**R20.19 — ✅ Fixed.** The synergy verdict comes from the 95 % interval for the Bliss excess: "Synergy" above 0, "Antagonism" below, "Additive (no departure from Bliss detected)" otherwise. Without an interval, symmetric bands of ± `additivity_margin` (0.1), and the label says it has no interval. `verdict_rule` states the rule. `strong_synergy_delta` and "Strong Synergy" are replaced. `bliss_independence$synergy` is TRUE only when the verdict is synergy. When an agent did not inhibit growth the label is "Bliss does not apply (...)"; "Not evaluable" had two meanings after R20-K.

**R20.16 — ✅ Fixed.** `dose_response_statistics()` analyses one agent's series.
- **`treatments`** names the agent's arms. Without it, more than one arm besides the control is an error, since nothing distinguishes one agent named per dose from several agents. A dose held by two arms is always an error. On the Master demo both errors fire.
- **`control_group_name`** defaults to `NULL`, meaning the dose-0 rows. A named control must exist and have dose 0; a missing dose is read as 0 (the vehicle-with-NA case was dropped silently).
- `series` records the arms analysed. Four existing tests passed several agents as one series; they now name the arms.

**R20.18 — ✅ Fixed.**
- `ec50` is `ED(model, 50)`, with `ec50_ci` computed on log dose from the delta-method SE, so it is positive and symmetric in log.
- The LL.4 lower asymptote is constrained to ≥ 0. LL.5 is considered only with ≥ 6 dose levels, and rejected when its lower asymptote is negative: L-BFGS-B did not converge for it.
- `ec50_in_range` and `ec50_note` flag an EC50 outside the tested doses and a curve with as many parameters as dose levels. Its lack-of-fit test, which then has no degrees of freedom and returned NaN with a warning, is not run.
- **Executed, Master demo (Vehicle + Drug_A, 4 dose levels):** EC50 2.40 [1.16, 4.98], flagged as below the lowest dose (5) and as 4 parameters for 4 levels.
- **Executed, the package's dose-levels demo:** EC50 12.2 [6.6, 22.7]. It had failed outright (R20.14).

**R20.20 — ✅ Fixed.** The Jonckheere–Terpstra test is two-sided; `direction` reports the trend of the dose-group means. The R3.31 tests asserted the data-chosen alternative and now assert the two-sided one.

**R20.14 — ✅ Fixed.**
- **Growth rates:** positive measured volumes only, three distinct days per animal, no imputation. `growth_rate_animals_left_out` counts the rest (4 on the dose-levels demo, its non-takes).
- **Failure isolation:** the growth-rate step is wrapped, so it can no longer end the analysis.
- **Keys and endpoint rows:** animals are keyed by treatment, dose, ID and cage, and the endpoint analysis takes measured volumes only.
- **Executed:** with NA rows after two deaths, the growth-rate model equals the one with those rows deleted (it differed before).

**R20.21 — ✅ Fixed.** `Baseline_Weight` is unnamed and the event rows are renumbered, so `coxphf()` runs. Under separation standard Cox is no longer fitted first, so its non-convergence warning is gone.
- **Executed, a 0-event vehicle against 10/10 events:** `cox_method = "coxphf"`, with a finite coefficient.

**R20.22 — ✅ Fixed.** `me_fill_volume()` interpolates each animal's volume between its calliper days, and holds the nearest value outside them, for the mass correction in all three weight functions. No weight row is filtered on volume.
- **Executed, the review's scenario** (daily weights, callipers twice a week, dips to 78 % the day after dosing):
  - worst loss read above 20 %, where it read about 1 % before;
  - 6 of 6 animals crossed the threshold (0 before);
  - the body-weight model used all 264 rows (84 before).

**R20.23 — ✅ Fixed.**
- **Without a reason column:** an early end is administrative censoring. With half the animals followed to day 12, the Aalen-Johansen incidence for the toxic arm is 1.0, where it was 0.5.
- **With `removal_reason_column`:**
  - reasons in `weight_loss_reasons` are events at the last day;
  - reasons in `planned_end_reasons` are censoring;
  - other non-empty reasons are competing removals.
- `Censor_Type` is "event", "administrative" or "competing_removal", and `assumption` states the rule applied.

**Tests:**
- **New:** 11 tests in `test-code_review_round20.R`: R20.22, R20.21, R20.23 ×2, R20-K, R20.19, R20.14, R20.16, R20.18 and R20.20. All fail or error on v0.26.0.
- **Updated to the new contract:**
  - R3.18 (the floor is gone), R3.6/R3.7 (intervals on both axes), R15.2 (`Worst_Loss`);
  - J.13 (a harmful arm's negative TGI is reported as is), the toxicity structure tests;
  - R14.1 and R14.2 (named series; ED50; "Bliss does not apply");
  - R3.31 (two-sided), R20.3 / R20.43 (named series).

**Verification (executed):**
- `devtools::test()`: 305 tests, 888 expectations, 0 failed. The one skip is legitimate.
- R CMD check: 1 ERROR (examples, R20.49, pre-existing), 3 WARNINGs and 9 NOTEs, as in step 4. Against the step-4 log, the only difference is two fewer "no visible binding" notes (`log_volume`, `growth_rate`), gone with the rewritten growth-rate step.

---

## R20-Q Implementation log — v0.28.0, step 6 (package): Bayesian robustness (2026-10-01)

The maintainer kept the Bayesian tumour-growth and survival models (R20-K) and asked that they be made robust. This step fixes the Major and Efficiency items that apply to them. Open question 11, whether the prior ladder should apply to treatment effects only, was not decided. This step follows the review's recommendation, which the maintainer can reverse: the shape and sigma priors no longer follow the ladder.

**R20.78 — ✅ Fixed.** Compiled Stan models are reused.
- **Priors as data:** the data-scaled prior values (`me_int_mu`, `me_b_sd`, `me_rate_sd`, …) are passed to Stan with `stanvars` instead of being pasted into the code. Models with the same structure therefore have identical Stan code, across arm labels and datasets.
- **`me_brm()`:** hashes the generated code with the backend. When a model with the same hash was compiled earlier in the R session, it refits through `update(recompile = FALSE)` on a copy of that fit with its draws removed (at most six models are kept). Otherwise it compiles with `brm()`.
- **Executed:**
  - rstan recompiles identical code on every `brm()` call (19.2 s for the second fit).
  - The cached refit took 0.7 s, against 20.2 s for a fresh fit, and its draws were identical (max |difference| 0).
  - A second tumour-growth fit with other labels and a missing volume took 1.5 s, against 22.6 s.
- **Controls:** results carry `model_reused`; `clear_compiled_model_cache()` (exported) empties the cache; `options(mouseExperiment.cache_compiled_models = FALSE)` turns it off.

**R20.80 — ✅ Fixed.** Plots no longer hold the fitted model.
- Every plot is built by a helper that receives only data frames or a small draws subset: credible intervals, residuals, predictive check, posterior areas, trace, prior-vs-posterior and survival curves.
- **Executed:** a tumour-growth result without its model serialises to 7.9 MB, against 29.0 MB with it (the review measured 30.8 MB without it). What remains is ggplot2's own overhead (a trivial ggplot is 0.6 MB); each plot's environment is about 1 kB.
- `posterior_draws` returns the headline draws (fixed effects, SDs, correlations, sigma or shape) as a `draws_array`, so trace and rank plots no longer need the model.

**R20.35 — ✅ Fixed.**
- `bayes_loo()`, `bayes_r2_summary()` and `bayes_ppc_coverage()` record warnings with `withCallingHandlers()` and keep their results; `loo_diagnostics$warnings` lists the warnings.
- The Pareto-k threshold is min(1 − 1/log10 S, 0.7) (`k_threshold`): 0.64 at 600 draws.
- **Executed:** with a planted 50× outlier, LOO is returned with `n_high_k` ≥ 1 (it was NULL).

**R20.38 — ✅ Fixed.**
- **New priors:** the Weibull shape has `lognormal(1, 1)` and the log-normal sigma `exponential(1)`, under every preset.
- **Executed** (8 animals per arm, true shape 6, HR 0.088):

  | Version | Shape | HR |
  |---|---|---|
  | v0.27.0 | 3.21 [1.66, 5.45] | 0.242 |
  | v0.28.0 | 5.53 [3.04, 9.09] | 0.071 |

  On three other seeds and designs the old HR was 0.26–0.30 and the new 0.03–0.13. With 15 animals per arm and no censoring the data dominate (shape 5.3 against 6.8).

**R20.39 — ✅ Fixed.** `bayesian_survival()` requires one row per animal; the check is `validate_one_row_per_subject()`, shared with `survival_statistics()`.

**R20.40 — ✅ Fixed.** brms names per-coefficient prior draws `prior_b_<coef>` (confirmed: `prior_b_TreatmentDrugX`, `prior_b_Day`, …), so the plot found no `prior_b` and had no prior layer. Each coefficient now takes its own prior draws, falling back to `prior_b`.

**R20.41 — ✅ Fixed (the part left after R20-L).** With `transform = "sqrt"` or `"none"`, the main-effect width is the ladder value times MAD(y).

**R20.74 — ✅ Fixed for the kept models.**
- A manual prior missing an argument names it.
- A backend from `tg_mcmc()` goes through `resolve_brms_backend()`.
- Survival metadata reports the priors actually used (data-scaled intercept, shape or sigma prior), with the Stan data values filled in.
- The residuals plot uses the rows brms kept, so a missing volume no longer blanks it.
- Survival predictive coverage and its density overlay use uncensored times only.
- Predictive draws and the survival-curve sample come from the fit's seed.
- The documentation of `priors` (a `tg_priors()` object), `tg_mcmc(backend =)` (no fallback to rstan) and the preset priors is corrected in the Rd files and `docs/BAYESIAN.md`. The guide's example of overriding one prior of a preset never had any effect.

**Also closed:** dashboard R20.D8 (Bayesian survival on volume-derived events). Since v0.25.0 the backend copies user columns to internal names before building the brms formula; the R20.43 test fits `.__DerivedTime` / `.__DerivedEvent`.

**Tests:**
- **New:** 8 tests in `test-code_review_round20_step6.R`: R20.78 (reuse, plus identical draws to an uncached fit), R20.80 / R20.40 / R20.74 (no plot reaches a brmsfit, prior layer, residuals with an NA volume), R20.35, R20.38 / R20.74, R20.39, R20.41, R20.74 and `clear_compiled_model_cache()`. All fail on v0.27.0.
- **Guard:** R19.5, every export must be referenced by a test, caught the new export before its test existed.

**Verification (executed):**
- **Full suite** (`NOT_CRAN=true`): 313 tests, 920 expectations, 0 failed. The one skip is legitimate.
- **R CMD check:** 1 ERROR (examples, R20.49, pre-existing), 3 WARNINGs and 9 NOTEs. Against a check of v0.27.0 built from `git archive`, the only differences are two NOTEs from local, untracked folders (`.claude`, `.waylog`) that a working-tree build includes. There are no new R-code or Rd notes.

## R20-R Step 7 note — the package against the deployment image's package versions (2026-10-01)

Step 7 moved the VPS image to `rocker/r-ver:4.5.2`, whose CRAN is a frozen Posit snapshot (noble, 2026-03-10; VPS CODE_REVIEW.md V3.3). That snapshot carries **ggplot2 4.0.2, dplyr 1.2.0, vctrs 0.7.1, purrr 1.2.1, xml2 1.5.2 and survival 3.8-6**, where development has ggplot2 3.5.2 and dplyr 1.1.4. 62 of the 190 packages in both packages' dependency closure differ.

**Executed:** the 54 differing versions that build on this Mac were installed ahead of the development library. The other eight are patch-level and failed only because of a local gfortran/clang mismatch. The full suite (`NOT_CRAN=true`) then ran 313 tests: 0 failed and 1 error.

**The error was in a test, not the package.** `holds_brmsfit()`, the walker in the R20.80 test that proves no plot reaches a `brmsfit`, iterated with `for (el in o)`. ggplot2 4's S7 objects hold an empty symbol in a list, and binding it to `el` makes forcing it fail ("argument "el" is missing"). The walker now iterates by index. With ggplot2 4.0.2 and with 3.5.2, the step 6 file passes (8 tests, 32 expectations), so the property R20.80 checks holds under the image's ggplot2 too. No package code changed and the version stays 0.28.0.

## R20-S Implementation log — v0.29.0: R CMD check passes, and CI (2026-10-09)

The Round 20 process items, done together because they depend on each other: the examples need clean datasets, CI needs a passing check, and the check needs the vignette to build.

**Starting point.** `R CMD build` failed at the vignette. Built without it, `R CMD check` gave 1 ERROR (examples), 3 WARNINGs and 3 NOTEs.

| Item | Fix |
|---|---|
| R20.50 examples | Every `@examples` block was rewritten against shipped data, mostly `master_synthetic_data`, and runs. `\dontrun{}` is gone. The Bayesian examples are `\donttest{}` because they compile Stan. Exported functions without examples gained them (body weight, weight-loss threshold, therapeutic window, both power functions, both Bayesian entry points, `clear_compiled_model_cache()`). The 33 examples sections run in 14 s with no warnings; the synergy-over-time examples start at day 2, since day 0 has no growth to inhibit. |
| R20.50 install warnings | `import(drc)` became `importFrom(drc, drm, LL.4, LL.5, ED, modelFit)`, and `import(stats)` became `import(stats, except = c(filter, lag))`. No package code calls `lag()`, `gaussian()` or `getInitial()` unqualified, and `filter()` already resolved to dplyr's, so no behaviour changes. |
| R20.50 other findings | Non-ASCII characters in code strings (`×`, `—`, `–`, `→`) became `\u` escapes; they print the same. The ggplot/dplyr column names were declared with `utils::globalVariables()`. `necrotic_column`, `necrotic_handling` and `point_size` are documented, and the nested lists in `tumor_growth_statistics()`'s `@return` are `\describe`. LICENSE became the DCF stub, with the full text in `LICENSE.md`; the stale `Date` field was removed. |
| R20.49 vignette | Rewritten as a complete analysis of `master_synthetic_data`. It renders in 4 s. Its one printed warning is `coxph` on two arms with no events, and the text explains that the Firth estimate reported stays finite. The 4.2 MB stale HTML was deleted. The two `.qmd` demos moved to `dev/demos/` (not built, with a README saying why they do not run). |
| R20.51 README | Usage rewritten against `master_synthetic_data`. The status, install and dataset sections were corrected (brms is in Imports, there is one vignette, the coverage caveat is resolved). `tests/testthat/test-readme.R` runs all 8 non-Bayesian Usage blocks. |
| R20.52 datasets | Each name is one dataset, built by `data-raw/create_datasets.R` from CSVs that are the dashboard's demos. `combo_treatment_synthetic_data` and `dose_levels_synthetic_data` replace `.rda` files that had volumes on a 0–7 scale, negative day-0 volumes and NaN. They contain dates, ear-punch IDs, caliper length and width, and survival events; no NA, nothing negative. `synthetic_data` (crossed cages, random values) and `necrotic_synthetic_data` were removed, in line with the maintainer's removal of those dashboard demos (2026-10-09); `master_synthetic_data` covers necrosis. `data.R` states formats, units and the reused-ID convention. The two tests that used the old files were adapted: the R20.14 test builds its own four never-measurable animals. |
| R20.53 CI | `.github/workflows/R-CMD-check.yaml` runs on every push to staging/production, on every PR and nightly. It runs `R CMD check --no-manual` with the vignette and the full suite (Bayesian included), failing on warnings, then the source-tree tests. `build.R` and `temp/` were deleted. CONTRIBUTING was corrected: the CI it described now exists, its brms skip advice contradicted the no-skip rule, and the examples guidance now says `\donttest` and never `\dontrun`. |
| R20.54 hygiene | `.Rbuildignore` gained `.claude`, `.waylog`, `docs`, `data-raw`, `dev`, `coverage.R`, `CONTRIBUTING.md` and `LICENSE.md`; a local tarball had included the AI session transcripts. `Depends: R (>= 4.1.0)`, since the code uses `\|>`. The tracked `Rplots.pdf` and the `R/data/` stubs were removed. |
| R20.55 (in part) | Three tests read `R/` sources. Under R CMD check, which runs against the installed package, one failed to open its file and two passed on an empty file list without checking anything. They now skip there via `pkg_source_files()` (`helper-source.R`), and CI runs them from the source tree with the README test. |

**Verification (executed):**
- **Build:** `R CMD build` (vignette included) succeeds.
- **Check:** `R CMD check --no-manual` has no warnings and no notes. The examples and the vignette re-build pass.
- **Tests under check:** 891 passed and 4 skipped. The one failure was the source-reading test above, fixed here.
- **Source-tree tests and README:** run separately; 8 README blocks pass.

**Not done here:** R20.55's remaining warnings come from the Firth path of `weight_loss_threshold()` and `survival_statistics()` (R20.24, R20.64), and are left to that work.

## R20-T Implementation log — v0.30.0: the last nine Majors (2026-10-09)

This step closes every Major still open in R20.14–R20.48. Four of them needed an estimand chosen, and the maintainer decided them on 2026-10-09:

| Item | Decision |
|---|---|
| R20.31 ANOVA | Growth rate first: `Treatment:Day` leads, and Treatment is tested at the mean study day |
| R20.32 zero offset | A fixed floor of 2 mm³, settable (`zero_floor`), not a censored likelihood |
| R20.44 body weight | The primary comparison is the rate of weight change (g/day) |
| R20.46 reference arm | Detect the control by name; otherwise stop and ask |

| Item | Fix |
|---|---|
| R20.46 reference | `me_resolve_reference()` (`R/utils_reference.R`) is the one rule for tumour growth, survival, body weight, both Bayesian entry points, `therapeutic_window_metric()` and `weight_loss_threshold()`. Control names (control, ctrl, vehicle, DMSO, PBS, saline, untreated, placebo, isotype, IgG…) match as whole words inside longer names. A combination ("Drug A + Vehicle") loses to a single arm. None or several matches stop with the arms listed, and an unknown `reference_group` is an error. The choice is messaged, and the two toxicity functions now return `reference_group`. Arms become labels before lme4 sees them (numeric codes crashed it). The dashboard passes an explicit reference, so it does not depend on detection. |
| R20.24 Firth survival | The interval is `cbind(model$ci.lower, model$ci.upper)`, coxphf's profile limits. A Firth failure, or `firth_correction = FALSE`, runs the pairwise log-rank tests (`run_logrank()`), so the H.4 permutation log-rank is reachable again. The standard Cox fit is skipped when an arm has no events. The dead median fallback is removed. |
| R20.63 events | The event column must be 0/1 (logical accepted). Coding 1/2 and text codes stop with a message that says what was found. Rows with a missing time or event are dropped with a warning; they used to force Firth through "Groups with no events: NA". |
| R20.64 verbose, no events | `verbose = FALSE` prints nothing; `check_cage_distribution()` and `check_separation()` take `verbose`. Data with no events stop instead of reporting HR 1 [1, 1], p = 1. |
| R20.25 cage | `classify_cage_structure()` counts arms as labels, so an unused factor level is not an arm. A new structure, `nested_partial` (some arms in two or more cages, others in one), keeps `(1\|Cage)` and warns with the single-cage arms named. An explicit `as_random_effect` that cannot be fitted (every arm in one cage) is refused with a warning that says so. `me_emm_limits()` reads emmeans' interval columns under either name (`lower.CL`, `asymp.LCL`, `lower.HPD`), so the default path runs above 3,000 rows. Survival warns for `nested_partial` too. |
| R20.30 arguments | `necrotic_handling = "exclude"` sets `auc_df` after the exclusion, so AUC, growth rates and the permutation test see it. `dose_column` splits a treatment given at several doses into one arm per dose (`me_arms_with_dose()`), in tumour growth, survival and both Bayesian functions; a treatment at one dose keeps its label, so the dashboard's "HDACi 10" is unchanged. `calculate_volume()` replaces `Volume` and takes tibbles. `apriori_power_analysis()` warns when `n_comparisons` has no effect. `body_weight_auc` went in v0.23.0. |
| R20.32 zero floor | `me_zero_floor()` and `me_floor_zeros()` (`R/utils_volume.R`): 2 mm³, half a just-palpable 2 × 2 mm tumour, or 0.002 cm³, from the new `volume_units` and `zero_floor` arguments. Used by the mixed model, growth rates, the Bayesian model and `trajectory_permutation_test()` (new `zero_floor`, which `tumor_growth_statistics()` passes). Reported as `$zero_floor` (value, units, number floored). It warns when the median volume is within 10× of the floor (wrong units) and when more than 20% of volumes are zero (suggesting `transform = "sqrt"`). The methods text states the floor. |
| R20.31 ANOVA | `tgs_growth_first_anova()` builds the table from linear hypotheses on the fitted model (`lmerTest::contest`, Satterthwaite; Wald, or lm's F, as fallbacks). In order: `Treatment:Day`, "Treatment (at day X)" at the mean study day (the day the adjusted means use), and Day averaged over arms. Each row has a plain-language `Tests` column. Cage and necrosis rows are kept as adjustment terms. The rows no longer depend on the contrast coding, and Treatment no longer depends on the time origin. |
| R20.33 simulation | `apriori_power_simulation()` fits `tumor_growth_statistics()`'s default model (REML; correlated slopes, then uncorrelated, then intercept-only) once per simulated study. It tests each arm against the control with a Satterthwaite t at α/(k−1) (`p_adjust_method = "none"` available). It reports `Power` with a Wilson interval, `Power_Any`, `Power_All`, `Power_Omnibus` (joint F) and `N_Failed`. The seed is restored on exit, and every α uses the same simulated studies. This also closes R20.72: the fallback's mismatched reduced model is gone with the LRT. |
| R20.44 body weight | The primary comparison is `emtrends()` on Treatment × Day: `emmeans_table` holds `Weight_Change_Per_Day`, and `pairwise_comparisons` the slope differences. The level at the mean day is kept as `level_means` and `level_comparisons`, and `estimand` says which is which. `Initial_Mass` is computed after the NA filter and only when it is a covariate. `n_obs` and `n_subjects` come from `nobs()` and `ngrps()`. Pre-implant weighings with no volume already ran on v0.29.0 (volume filling, R20.22); checked again here. |
| R20.73 fallback | Only a failure, a singular fit or non-convergence moves the body-weight model to a random intercept. The reason is recorded (`simplify_reason`) and other warnings pass through. |
| R20.48 legend | `breaks = names(color_values)`, so each line carries its own label. |

**Executed:**
- **R20.31:** on the same data, counting time from randomisation or from implantation gave Treatment p = 0.86 and 7e-26 before. The new row is unchanged by the shift, and so is `Treatment:Day`.
- **R20.32:** one 2.5 mm³ control reading moved the floor of a complete-regression arm to 1.25 mm³; it now stays at 2. On the shipped data with complete regressions in one arm, the permutation statistic was 322 with the old offset and 183 with the model's floor.
- **R20.33:** null size at n = 5 is 0.050 (Wilson 0.033–0.076), against 0.090 for the LRT. A study takes about 20 ms.
- **R20.44:** a +1.5 g baseline offset with identical weight change turned a 0.40 g level difference into 1.90 g; the slope difference does not move.
- **R20.25:** the null false-positive rate with cage dropped was 0.16–0.29, against 0.02–0.035 with cage kept. Both triggers now keep it.

**Tests:** 29 in `test-code_review_round20_majors.R`. Each fails on v0.29.0, which was checked by running the file against a copy of that version. The R20.32 tests read the floor from the fitted model, because `$zero_floor` does not exist on v0.29.0 and a comparison of it passed vacuously. Three existing tests were adapted to the new messages: the unknown Bayesian reference (R20.46), all-zero volumes (R20.32) and a `\%` in new roxygen text that R18.2's guard caught.

**Found by CI (the first run on this branch).**
- **The failure.** The R20.44 test fits body weight twice: on the shipped data, and with 1.5 g added to one arm. In CI (lme4 2.0-6), one fit kept its random slopes and the other fell back to a random intercept. The Drug_B rate difference was −0.0111 in one and −0.0068 g/day in the other.
- **The cause.** lme4's gradient check warned "failed to converge", and R20.73 treats non-convergence as a reason to simplify. Every fit had reached the same optimum: log-likelihood −451.2811 and the same slopes, whether restarted or not. Locally, under lme4 2.0.1, both fits fell back, so the test passed with both at −0.0068.
- **The fix.** `me_lmer_restart()` (`R/utils_lmer.R`) applies lme4's documented checks before the fallback, in tumour growth and body weight:
  1. Restart from the estimates, and keep the restart if it is clean.
  2. Otherwise refit with another optimizer (bobyqa for lme4's default nloptwrap). Use that fit if it converges cleanly. If it warns too but reaches practically the same optimum, keep the fit with the higher log-likelihood. "Practically the same" is lme4's `allFit()` sense: log-likelihoods within 0.01, fixed effects within 0.1 SE. Tighter limits (0.001 and 0.01 SE) still rejected the shipped data's fits on Linux.
  - `model_info$convergence_note` says how the warning was checked, or why it was upheld.
- **Result.** Both fits now keep their random slopes under both lme4 versions (−0.011120 and −0.011120, 4e-7 apart). The test tolerance is now the optimizer's (1e-3 relative), and the test asserts that neither fit simplified. The power simulation is unaffected: it fits with `calc.derivs = FALSE`, so the check never runs.

**Follow-ups, not done here:**
- **The endpoint model still floors at the smallest positive volume.** `me_endpoint_model()` (`R/utils_endpoint.R`) sets a regression to zero at the study's smallest positive volume. It serves the AUC path, endpoint estimates, synergy and dose-response, and the last two have no units argument. Moving it to the fixed floor needs `volume_units` there.
- **Centre time inside the tumour-growth fit.** With correlated random slopes on uncentred time, the optimiser can stop short: after a 14-day shift the log-likelihood was 366.45 against 365.93, which moves standard errors slightly. The R20.31 time-origin test therefore uses intercept-only random effects.
- **Dashboard.** It needs to show the ANOVA `Tests` column, label body-weight slopes as g/day, show the new simulation columns, pass `volume_units` to both tumour-growth functions, and show `nested_partial`.

**Status:** every Major in R20.14–R20.48 is now closed. Of the Minors, R20.63, R20.64, R20.72 and R20.73 close here.

## R20-U Implementation log — v0.31.0: the dashboard audit's package findings (2026-10-09)

The dashboard audit traced four defects to this package (the Round 20 addendum). R20.83 was fixed in v0.25.0. This step fixes the other three, which dashboard R20.D42, R20.D43 and R20.D45 depend on.

| Item | Fix |
|---|---|
| R20.84 Q-Q plots | `me_qq_frame()` (`R/utils_diagnostics.R`) standardises the values before `qqnorm()`, so the y = x reference fits. It is used for the residual Q-Q (tumour growth, AUC model, body weight) and for each random-effect component. Values with no spread (SD below 1e-10, a singular fit's BLUPs) return NULL: that component is left out, and with none left there is no plot. Before, they could hang the device under `ragg`. |
| R20.85 adjusted intervals | `me_pairwise_frame()` asks emmeans for intervals (`infer = c(TRUE, TRUE)`) and adds `CI_Adjusted_Lower`, `CI_Adjusted_Upper` and `CI_Adjustment`, the latter from emmeans' own note. emmeans adjusts intervals exactly for Dunnett (mvt), Tukey and Bonferroni, and uses Bonferroni-level intervals for Holm and BH, since those have none of their own; the column says so. On the AUC path, `me_auc_ci_adjustment()` sets the level: 1 − 0.05/m for Bonferroni and Holm, 0.95 otherwise, with the label saying BH has no simultaneous interval. The difference gets percentile intervals from the model draws at that level. The ratio gets Wald intervals on the log scale of the test (`Ratio_CI_Adjusted_*`), which agree exactly with the Bonferroni p-values. |
| R20.57 / R20.86 data summary | `tgs_compute_summary()` takes the untransformed rows the model used: `auc_df` in `tumor_growth_statistics()`, and a copy taken before the transform in `bayesian_tumor_growth()`. It reports the mean, SD, SEM and `n` over measured volumes; `n` counted rows, so NA rows shrank the SEM. With a log transform it adds `geometric_mean_volume` (zeros at the floor), which is the model's scale back-transformed. The cage table's means are taken from the untransformed rows too. |

**Executed (shipped data; v0.30.0 → v0.31.0):**
- **Residual Q-Q:** the SD of the plotted values went from 0.090 to 1. The share of points within 0.05 of y = x went from 4.4% to 81.4%; within 0.25, from 21.6% to 99.8%.
- **Vehicle, last day (one animal left):** the summary's mean went from 8.29 (log scale) to 3,991.6 mm³.
- **Interim data (days ≤ 10), Dunnett, Drug_A Mid vs Vehicle:** estimate −0.535, adjusted p 0.013. The unadjusted t interval is [−0.825, −0.245]. The new adjusted interval is [−0.938, −0.131]: wider, and it agrees with the p-value.

**Tests:** 6 in `test-code_review_round20_addendum.R`. Each fails on v0.30.0, which was checked by running the file against a worktree of that version. They check:
- the standardised residual and random-effect Q-Q, and the singular case;
- that the lme4 intervals exclude zero exactly when the adjusted p is below 0.05, for Dunnett, Bonferroni and none;
- that the AUC ratio intervals agree with the Bonferroni p-values and are wider than the unadjusted ones;
- the volume-scale summary with its geometric mean;
- `n` over measured volumes.

**Also fixed:** the roxygen block of `tgs_fit_lme4_models()` had ended up above `tgs_growth_first_anova()` in v0.30.0; it is back above its function.

**Status:** R20.84 and R20.85 are closed, and so are R20.57 and the data_summary part of R20.86. Every item in the Round 20 addendum is now closed.

## R20-V Implementation log — v0.32.0: the remaining Minors and two efficiency items (2026-10-10)

After this step every Round 20 Minor (R20.56–R20.75) is closed. Two were already fixed and are recorded here; the rest are fixed in this step.

| Item | Fix |
|---|---|
| R20.56 single-observation AUC | Found fixed by the v0.26.0 rewrite (R20-O). The bootstrap is gone. An animal with one measurement has `AUC = NA` and drops out of the descriptive summary's mean and N. The model-based AUC does not use these values. |
| R20.58 metadata | `summary$model_specification$random_effects` names the whole random part, `+ (1 \| Cage)` included. `subjects` counts the animals in the fitted model (`ngrps()`), so animals dropped for a missing cage no longer count. Rows the model drops for a missing cage, day or covariate draw a warning with the number. The documentation no longer promises a "lowest BIC" selection: `selected_model` is the structure used. The README says `plots = FALSE` skips the figures while diagnostics follow `include_diagnostics`. The AUC path's `meta$interval_columns` already named existing columns. |
| R20.59 Dunnett | `me_contrast_summary()` runs every contrast summary under a fixed seed and restores the caller's RNG (`me_with_seed()`). Dunnett is emmeans' Monte Carlo `mvt` adjustment, and its p-values changed on every call (0.000413, 0.000402, 0.000337). The mixed-model table also reports `P_Value_Raw`, and the adjusted p is never below it. |
| R20.61 plots | **`plot_tumor_growth()`:** each arm's mean line ends on the last day at least half its animals, and at least 3, are measured (the evaluable-day rule), with a caption; the survivors' mean fell as large tumours left. The x axis keeps pre-treatment days, and a new `volume_units` argument sets the label (it was always mm³). **`plot_auc()`:** "CI" uses t with n − 1 df instead of 1.96 (31 % too narrow at n = 6). **`plot_caterpillar()`:** each coefficient's Satterthwaite df instead of nobs − p, or z for glmer. |
| R20.62 factor events (Bayesian survival) | Found fixed in v0.25.0 (R20-N): the event column is read through its labels and validated as 0/1. |
| R20.65 weight-loss threshold | Weighings before an animal's baseline day are no longer at risk; a low acclimatisation weight was an event at day −7. The cumulative incidence is fitted after the reference arm is set, so its strata are ordered like the Kaplan–Meier fit's. |
| R20.66 dose-response | The summary's `n` counts measured volumes (it counted rows, so SEM 35.4 where it is 50). The other two parts were fixed with R20.14: the `tryCatch` no longer discards the statistics, and the growth-rate model honours `verbose`. |
| R20.67 synergy | `plot_bliss()` takes the whole `analyze_drug_synergy_over_time()` result and labels the lines with the arms analysed (they were "Drug A", "Drug B", "Combination"). Its documentation no longer points at a `synergy_stats()` that does not exist. The over-time summary adds Holm-adjusted `P_Value_vs_Drug_A_Holm`/`_B_Holm` across days. `synergy_bootstrap()` loses the unused `ci_floor_frac`. `bayesian_synergy_over_time()` went in v0.23.0. |
| R20.68 cage ICC | With random slopes the animal variance is evaluated at the mean study day, z'Σz with z = (1, t), the day the Treatment test uses (`At_Day` in the result). Adding the per-day² slope variance made the ICC depend on the time units (0.513 in days, 0.395 in weeks). |
| R20.69 tumour growth | The per-animal AUC table is computed only on the AUC path; it was computed and discarded with diagnostics on. A failure there is a warning, not a crash ("no rows to aggregate" with one time point per animal). Repeated animal-by-day rows draw a warning. |
| R20.71 analytic power | One definition of n: `N_Per_Group` in the power curve is the number enrolled, as in the find_power table, with `N_Analysable` beside it. They disagreed (0.562 against 0.406 at 30 % dropout). The sensitivity table gains `Enroll_N`. Enrolment rounds before `ceiling()`: 21 / 0.7 is 30.000000000000004, which `ceiling()` made 31. |
| R20.75 attrition message | It says "Vehicle: 7 of 8 still on study"; "7/8" read as a count lost. |
| R20.81 synergy over time | Found fixed. The endpoint model is fitted once (R20-O) and the per-day intervals are kept (R20.2). On the shipped data the analysis takes 0.28 s with 2,000 resamples (3.2 s in the review). |
| R20.82 exact randomisation test | `me_partition_representatives()` keeps one labelling per partition of the units: swapping the labels of equal-sized arms does not change the statistic. Six cages in three arms of two: 15 refits instead of 90, 0.2 s instead of 1.0 s, and the same p (1/15). |
| R20.77 power simulation | In part. R20.33 fits once per simulated study and shares the studies across α, which halves the work. The review's prototype (vectorised generation and `refit()` on a fixed design) does not carry over: dropout gives each replicate its own design. The dashboard runs the simulation on its background worker (dashboard R20.D6). |

**Tests:** 12 in `test-code_review_round20_minors.R`. Each fails on v0.31.0, which was checked by running the file against a worktree of that version.

## R20-W Implementation log — v0.33.0: the endpoint model's floor, and centred time (2026-10-10)

The two follow-ups recorded in R20-T.

**The endpoint model's zero floor.**
- **The problem.** `me_endpoint_model()` set a regression to zero (a zero after a positive measurement) to the smallest positive volume in the study. That value moves with any small reading in any arm, which R20.32 had removed from tumour growth.
- **The fix.** It now uses `me_floor_zeros()` with the fixed floor, so the regression takes 2 mm³ (0.002 cm³) and R20.32's warnings about units and many zeros apply. Only non-positive values are floored: a measured 0.5 mm³ is kept, where `pmax()` would have raised it.
- **Where the floor comes from:**
  - `endpoint_volumes()` takes `zero_floor` and `volume_units`;
  - the tumour-growth AUC path passes its own floor;
  - `analyze_drug_synergy()`, `analyze_drug_synergy_over_time()` and `dose_response_statistics()` gain `volume_units` (default mm³) and `zero_floor`;
  - `therapeutic_window_metric()` gains `zero_floor` and uses its `volume_units`, mm³ when that is `NULL`.
- **Metadata.** `endpoint_model$detection_limit` reports the floor.

**Centred time in the tumour-growth fit.**
- **The problem.** With correlated random slopes on uncentred time, the intercept and slope are strongly correlated and the optimizer could stop short.
- **The fix.** For the default `slope` structure, `me_centred_start()` (`R/utils_lmer.R`):
  1. fits the same model with time centred at the mean study day;
  2. maps its random-effect covariance back to the original origin (b0 = b0' − c·b1, so Σ = AΣ'Aᵀ with A = [[1, −c], [0, 1]]);
  3. passes the result as the starting theta to the model as written.
- **What does not change.** The model, its coefficients, contrasts and ANOVA keep their meaning; only the optimizer's starting point changes. Uncorrelated slopes are not centred, because centring would change that model.

**Executed (shipped data, counted from randomisation and from implantation, +14 days):**

| | Log-likelihood | Treatment-row F | Max slope difference |
|---|---|---|---|
| v0.32.0 | 366.4457 / 365.9319 | 92.06 / 112.69 | 1.2e-5 |
| v0.33.0 | 366.4457 / 366.4457 | 92.07 / 92.07 | 1.2e-8 |

**Tests:**
- **New:** 4 in `test-code_review_round20_followups.R`, each failing on v0.32.0:
  - the default fit is the same counted from either origin;
  - the starting theta reproduces the plain fit's optimum;
  - a regression takes 2 mm³ while a measured 0.5 mm³ is kept;
  - the floor reaches synergy's estimate, and the new arguments exist.
- **Adapted:** the R20.3 reused-ID test compared two equivalent fits' covariance at 1e-6. Both fits now start at the optimum and stop within the optimizer's tolerance, so they differ by about 6e-6 while their log-likelihoods agree to 1e-9. The test now checks the log-likelihood at 1e-8 and the covariance at 1e-4.

**Also (dashboard R20.D60):** `analyze_drug_synergy()$synergy_metrics` reported the Bliss difference as a raw fraction in a text column. The row is now "Bliss Difference (percentage points)", formatted to one decimal. A fifth test checks it.

**Status:** both follow-ups from R20-T are closed. R20.77 stays in part (R20-V).

## R20-X Two warnings the dashboard showed users (v0.33.1, 2026-10-22)

Both were reported from the dashboard while using the All Features demo.

**1. Survival: "Convergence in estimating profile likelihood CI or p-values not attained for all variables."**
- **When Firth is used.** Two of the demo's six arms have no events (0 of 8), so `survival_statistics()` uses Firth's model (`coxphf`).
- **What went wrong.** With coxphf's defaults (`maxit = 50`, `maxstep = 0.5`), the profile-likelihood p-values of those two arms did not converge. coxphf warned and returned `NA`.
- **What the fallback then did.**
  - The fallback computed pairwise log-rank p-values instead, **rounded to 4 decimals**. Holm then multiplied them, so both arms read exactly 0.0005.
  - Nothing in the table said a different test had produced them. Their confidence intervals had converged.
- **The fix:**
  - `coxphf(..., maxit = 1000, maxstep = 0.05)`. On the demo every p-value converges (3.1e-7 and 1.9e-7 unadjusted) and the warning is gone.
  - Across six synthetic studies, hazard ratios agree with the defaults' to within 6e-8 wherever the defaults converged.
  - The fallback, still there for harder data, keeps full precision and writes "p: pairwise log-rank (Firth's p-value did not converge)" in the arm's Note. The arms are carried in an attribute of the model results.

**2. Dose-response: "method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'."**
- **The cause.** R20.18 bounded the LL.4 lower asymptote at 0 (`lowerl`), which makes drc fit with L-BFGS-B. drc still passes its `relTol` to `optim()` as `reltol`, which only the unbounded method uses, so every fit warned.
- **The fix.** `me_muffle_lbfgsb_tol()` muffles exactly that message around the bounded `drm()` call. The fit is unchanged, and any other warning passes through.

**Tests.** `test-firth_drc_warnings.R`, 3 tests, all failing on v0.33.0:
- a synthetic study shaped like the demo has no convergence warning, no `NA` p-values, and p-values equal to coxphf's with the new settings;
- with coxphf mocked to fail one arm, the fallback p-value equals the exact log-rank p, unrounded, and the Note names the test;
- a dose-response fit raises no L-BFGS-B warning, the muffler stops only that message, and another warning still passes.

**Verification (executed).** The full suite with Bayesian fits skipped, as the staging gate runs it: 370 tests, 0 failed, 31 skipped. CI runs the Bayesian tests.

**Addendum: how early deaths move the model-based AUC (simulation, 2026-10-22).**
- **The question,** from the maintainer: "Wouldn't early deaths cause an underestimate of a group's AUC?"
- **The script:** `dev/sim_auc_dropout.R`, built on `tumor_growth_statistics(model_type = "auc")`.
  - **Design:** two arms of 10, log-linear growth with per-animal intercepts and slopes, measured every 3 days to day 30. Each of 200 studies was generated once.
  - **Pairing:** every dropout mechanism was applied to the same treated animals, so each shift below is paired.
  - **The truth:** the area under the treated arm's population geometric-mean curve over the reported window.

| Treated-arm dropout | Animals lost | Model-based AUC, shift from the deaths | Survivors' daily geometric mean, shift |
|---|---|---|---|
| Random, unrelated to the tumour | 30 % | +0.2 % (SE 0.3) | +1.3 % (SE 0.8) |
| Removed at 1,000 mm³ (after the measurement) | 31 % | −0.2 % (SE 0.2) | −13.0 % (SE 0.7) |
| Die just before the measurement that would exceed 1,000 mm³ | 41 % | −2.8 % (SE 0.3) | −17.6 % (SE 0.8) |
| The most aggressive 30 % die on days 9–18, whatever their volume | 30 % | −4.7 % (SE 0.5) | −21.1 % (SE 0.9) |

- **Removal at the volume limit is handled.** Dropout that depends on measured values (missing at random) leaves the mixed model essentially unbiased. Each removed animal's measurements fix its growth rate, and its fitted curve carries on.
- **Deaths that the measurements only partly foreshadow** (missing not at random) leave a small underestimate. That is the limit of any analysis of volume alone.
- **Back-transformation bias.** With no dropout, both estimators read about 3 % high against the population curve: the back-transformed mean of log volume over 10 animals is biased upward. It is the same in every arm, so a ratio between arms is barely affected.
- **In the dashboard.** The dashboard (26.10.007) now states this in the AUC help.


## R20-Y The dashboard joins the package (v0.34.0, 2026-10-22)

**The decision,** from the maintainer: the whole project should be open source, and users should be able to run the dashboard locally. Choices made:
- MIT licence for all of it;
- keep the dashboard's history;
- aim for CRAN (preparation comes last, after the reproducible R-script download);
- no usage analytics in local runs.

**History.** The dashboard's 398 commits are part of this repository's history. They were rewritten with `git filter-repo` on a fresh clone before the merge:
- **Paths moved so nothing collides.** The dashboard's top-level documents (README, CHANGELOG, CODE_REVIEW, CONTRIBUTING and older notes) and its `docs/` now live in `docs/dashboard/` in every commit. Its `DESCRIPTION`, `NAMESPACE`, `LICENSE`, ignore files and workflow sit there too, and the merge deletes them.
- **Two strings replaced in every commit:**
  - the contact address of a company that no longer exists, replaced by the current one;
  - a server login in a deployment note, replaced by a placeholder.
- **Audited before publishing.** No commit holds credentials or real study data; the data files are the synthetic demo sets.
- **The merge.** `git merge --allow-unrelated-histories` (7263de0), 706 commits in all. Because the paths were rewritten in every commit, `git log` on a dashboard file shows its whole history under its current path.

**The package:**
- **The entry point.** `run_dashboard()` (exported) replaces `mouseExperimentDashboard::runDashboard()`.
- **Dependencies.**
  - `shiny` is an Import (`@import shiny`), and the other 14 dashboard packages are Suggests.
  - `dashboard_packages()` lists them, and `run_dashboard()` checks them with `rlang::check_installed()`.
  - This keeps the non-default Imports at 19, under the 20 that draws a CRAN NOTE, and installing for the analysis functions pulls in no Shiny stack.
  - Calls into a Suggests package must name it, so the 150 bare `datatable()`, `DTOutput()` and `renderDT()` calls in the code, tests and test apps became `DT::` calls.
- **Analytics.** The Umami script tag is emitted only when `dashboard_analytics()` is true, which requires `MOUSEEXPERIMENT_ANALYTICS=true` or `options(mouseExperiment.analytics = TRUE)`. Production sets the variable (sciOmicsVPS, the next step).
- **Removed:**
  - the dashboard's `.onLoad()`, which loaded shiny, logger and the backend's namespaces and warned when the backend was missing;
  - the backend-version test (R4.D2);
  - R19.6, which checked that every `NAMESPACE` import from the backend resolved. There is no separate backend any more.
- **The About tab** shows one package: its version, build date, source (MIT) and how to run it locally.
- **Download Results READMEs** list mouseExperiment's version only.
- **Two user-facing strings** no longer refer to a separate backend: "(backend v0.27.0)" in the Synergy Info tab, and "This backend version does not return analysis_data" in Dose Response.
- **Help-page fixes.** Regenerating the help pages exposed misplaced documentation blocks in the dashboard's code:
  - Sixteen files opened with a `#'` header followed by a blank line. Roxygen joins such a header to the next block, so `data_upload_server`'s page was titled "Server modules for the mouseExperiment dashboard / Data Upload Server Logic". The headers are now plain `#` comments, and three internal objects they had documented as datasets (`.job_registry`, `.SESSION_COOKIE_RE`, `.sweeper_state`) no longer have pages.
  - `translate_error` carried `safe_analysis`'s block; each now has its own.
  - `build_mcmc_rank_plot` documented an argument it does not have.
  - In `helpers_format.R` and `mod_power.R`, three blocks sat above the wrong function, so a page described another function and keywords came from prose.
  - `logging.R` and `mod_log_session.R` each had a file-level `@name` block without `NULL`, which absorbed the next block.
  - `bayes_diagnostics_panel` showed `\%`.
  - Every page now parses cleanly, and the only keywords are `internal` and `datasets`.
- **R CMD check.** The first check of the merged package gave 4 WARNINGs and 1 NOTE. CI fails on a warning (`error-on: "warning"`), so all of them are fixed here:
  - **Non-ASCII characters in code (WARNING).** 203 string literals in 18 dashboard files held characters such as mm³, ×, −, — and ≥. R's parser located each literal, and its non-ASCII characters were rewritten as `\u` escapes. Each file parses to identical code before and after (`identical()` on the parsed expressions), so every string the app shows is unchanged. Comments keep their characters, since the check ignores comments.
  - **Rd (3 WARNINGs).**
    - Unescaped braces in `build_html_report`.
    - `[12.3, 18.9]` read as a link in `fmt_interval`.
    - The usage mismatches in `build_mcmc_rank_plot`, `tab_info` and `translate_error`.
    - `%||%` is now `@noRd`.
  - **Undefined globals (NOTE).** The dashboard's old hand-kept `NAMESPACE` never imported `png`, `dev.off`, `plot.new`, `title`, `capture.output` or `write.csv`, and never declared its plot columns. Both are now declared: the imports by `importFrom`, the 27 column names in `R/globals.R`.
- **Documentation:**
  - The README has a Dashboard section.
  - The dashboard's README, CONTRIBUTING, ARCHITECTURE and DATA_FORMAT describe one package. CONTRIBUTING's "install the sibling backend first" section is gone.
  - The unused Shiny Server files (`shiny-server-app.R`, `shiny-server-conf.template`) are deleted; deployment uses Docker.
  - `docs/dashboard/DEPLOYMENT.md` describes the one-package image of the VPS switch (sciOmicsVPS #20, V3-S), which deploys together with this release.
- **CI.** `R-CMD-check.yaml` installs the dashboard's Suggests, plus shinytest2 and chromote, so the dashboard's tests run on every pull request.

**Verification (executed):**
- **The test suite,** the package's and the dashboard's together, from the source tree with every Bayesian fit skipped, as the staging gate runs it: 684 tests, 0 failed, 31 skipped. CI runs the Bayesian fits.
- **`R CMD build`** (vignette included), then **`R CMD check --no-manual --no-tests`:** Status OK, with no WARNINGs or NOTEs.
- **Installed from that tarball into an empty library,** `run_dashboard()`:
  - serves HTTP 200;
  - loads all 43 local scripts, stylesheets and images the page references;
  - shows the new About tab;
  - loads no external script.
- **With `MOUSEEXPERIMENT_ANALYTICS=true`,** the Umami tag is present.

**Not done here:**
- **The VPS switch** (sciOmicsVPS): one package in the image, one repository for the webhook and the gate, and `MOUSEEXPERIMENT_ANALYTICS=true` in production.
- **Archiving** `mouseExperimentDashboard`.
- **CRAN preparation:**
  - `skip_if_not_installed()` for the Suggests in the dashboard's tests;
  - help titles ending in a period;
  - the check's runtime.

## R20-Z The R script download, piloted on Tumor Growth (v0.35.0, 2026-10-23)

**The request,** from the maintainer: download an R script of the analysis, with all function calls, so that a user can reproduce it with mouseExperiment. The agreed design:
- capture the call at run time, not rebuild it from the sidebar;
- Level 1 first, from the data as analysed;
- a round-trip test;
- pilot on Tumor Growth, then roll out to the other tabs.

**The design:**
- **`record_call()`** (`R/reproduce_script.R`) keeps the function name, every argument exactly as passed, the data, and the time. Tumor Growth records:
  - the frequentist call (`tumor_growth_statistics()`, the `do.call()` arguments);
  - the randomisation test's call, which is the same call with `permutation_test`;
  - the Bayesian worker's call (`bayesian_tumor_growth()`, from `.tg_bayes_task()`).
  - `perm_spec()` is now built as a call and evaluated, so the script writes that same call instead of a deparsed object.
- **`tg_reproduce_script()`** writes the script:
  - a header with the version, the commit when the package came from GitHub, and how to install it;
  - a version check;
  - the data;
  - the recorded call with every argument, explicit `NULL`s included (`cage_column = NULL` is not the default `"Cage"`);
  - the main tables, the randomisation test once its result is in, and `sessionInfo()`.
- **Download Results:**
  - **New items:** an "R script" group with `analysis.R`, and an exact copy of the data (`data/analysed_data.rds`).
  - **`dl_item(requires =)`** puts the script's data into the ZIP even when it is not ticked.
  - **"Analysed data"** is now the frame the run recorded. `rv$processed_data`, which it used before, is rewritten whenever another tab prepares the data.

**What the round trip found:**
- **CSV is not exact.** `write.csv()` keeps 15 significant digits, and a calculated volume needs 17.
  - Even 17-digit text does not always read back exactly: R's parser is not correctly rounded on every platform. On this Mac, `as.numeric(sprintf("%.17g", 2^-30))` is one unit in the last place off.
  - So the script reads the `.rds`. The CSV stays for other software.
- **A real bug: the endpoint model changed structure on a borderline gradient check.**
  - The calculated volumes read back from 17-digit text (98 of 604 values about 1e-13 off) failed lme4's gradient check for the correlated random-slope model, at max|grad| 0.0086 against a tolerance of 0.002. The original data passed it.
  - `me_endpoint_model()` then fell back to uncorrelated slopes, and the AUC intervals moved by up to 5%.
  - The main model and the body-weight model have retried from the estimates since R20-T; the endpoint model never did. It now calls `me_lmer_restart()`.
  - Across five perturbations of about 1e-13, the structure stays correlated and the results agree to 1.3e-5 at most, against 5% before.
  - The endpoint model is shared by the AUC, synergy, dose-response and the therapeutic window.

**Tests** (`test-reproduce-script.R`, 5 tests). Each runs the tab through `testServer()`, downloads only the script, unzips, runs `analysis.R` in a clean environment, and compares it with the dashboard's own result:
- **LME4:** ANOVA, comparisons and treatment effects equal to 1e-8. The ZIP holds the script and both data files.
- **AUC** on volumes calculated from three calipers, with necrotic observations excluded: equal to 1e-8.
- **The randomisation test** (19 permutations): the script writes `perm_spec(unit = "mouse", n_perm = 19L, seed = 20260730L)`, and its p-value equals the dashboard's. Before the result arrives, the script says so instead of running the test.
- **Bayesian:** the script parses, and its call has exactly the worker's arguments. No fit is run here; the Bayesian tests cover the model.
- **The endpoint model on the 17-digit copy:** the AUC agrees with the original to 1e-4. It fails without the restart, and skips where the parser reads 17 digits back exactly.

**Verification (executed):**
- The full suite, Bayesian fits skipped: 689 tests, 0 failed. The endpoint-model restart changed no existing test's numbers.
- `R CMD check --no-manual --no-tests`: Status OK.

**Still to do:** roll the script out to Survival, Toxicity, Drug Synergy, Dose Response and Power. Level 2, from the original upload, needs the data preparation (subset filter, arm labels, survival events) as exported functions.

## R20-AA The R script on every analysis tab (v0.36.0, 2026-10-23)

The Tumor Growth pilot (R20-Z) was merged, which accepted the script's shape, and it rolls out to the other five tabs.

**The framework (`R/reproduce_script.R`):**
- **Steps.** A script is a list of `script_step()`s, one per recorded call.
  - Each step reads its data from a file in `data/`; steps that share a file share the data.
  - `record_call(data_arg = NULL)` records a call that takes no data (Power).
- **`script_bundle()`** returns the script's lines and the data frames to write. `write_script_bundle()` writes `analysis.R`, plus an `.rds` and a `.csv` for each data file.
- **The script reads data through `read_analysed()`,** a five-line helper written into it: the `.rds` if present, else the `.csv`.
- **Download Results.** A new item kind, `"files"`, writes several files and reports them. The script is now one item, "R script, with the data it reads".
  - `dl_item(requires =)` and the separate `.rds` item from R20-Z are removed: a script can no longer be downloaded without its data.
  - The README lists each data file as read by `analysis.R`, and a file two items both write is listed once.

**The tabs.** Each call is now an argument list passed to `do.call()`, recorded where it is made:

| Tab | Calls recorded | Where |
|---|---|---|
| Survival | `survival_statistics()`; `bayesian_survival()` | `mod_survival.R`; `.surv_bayes_task()` via the job context |
| Toxicity | `analyze_body_weight()` + `weight_loss_threshold()`; `therapeutic_window_metric()` | the pending run (so a resumed run keeps them); `mod_toxicity.R` |
| Drug Synergy | `analyze_drug_synergy()` or `_over_time()` | `mod_synergy.R` |
| Dose Response | `dose_response_statistics()` | `mod_dose_response.R` |
| Power | `apriori_power_analysis()`, once per effect size; `apriori_power_simulation()` | `mod_power.R`; the simulation via the job context |

- **Notes in the scripts:**
  - **Survival:** when the dashboard derived the events, from the volume limit or the removal reasons, the script says which columns hold them.
  - **Toxicity (window) and Synergy:** the bootstrap seed is in the call.
  - **Power:** no data is needed.

**Found along the way: the LMM power simulation was never seeded.**
- `apriori_power_simulation(seed = NULL)` draws a new random-number stream, and the dashboard passed no seed.
- So the same design gave a slightly different power on every run, and no script could have reproduced it.
- It now passes `seed = 20260730L`, the seed the dashboard's other resampling uses.

**Tests** (`test-reproduce-script-tabs.R`, 10 tests). Each runs the tab through `testServer()`, downloads only the script, runs it in a clean environment, and requires the dashboard's tables to 1e-8:

| Test | Compared |
|---|---|
| Survival, Cox | hazard ratios |
| Survival, events from a 1,500 mm³ volume limit | hazard ratios; the script names the limit |
| Toxicity, body weight | fixed effects, rate comparisons and weight-loss events; both calls read one data file |
| Toxicity, therapeutic window (200 bootstraps) | the window table |
| Drug Synergy, one day (50 bootstraps), on days and volumes computed from dates and calipers | metrics and intervals |
| Drug Synergy, every evaluable day | the summary |
| Dose Response | TGI and the statistics table |
| Power, analytic with two effect sizes | the stacked scenario table; the ZIP holds no data |
| Power, delta and SD | scenarios and SD sensitivity |
| Power, LMM simulation (20 simulations) | simulated power; the seed is in the script |

**Verification (executed):**
- The full suite, Bayesian fits skipped: 699 tests, 0 failed.
- `R CMD check --no-manual --no-tests`: Status OK.

**Still to do.** Level 2, scripts from the original upload, needs the data preparation as exported package functions:
- the subset filter;
- the arm labels;
- dates to days;
- the survival events from the volume limit and the removal reasons.

## R20-AB The dashboard's data preparation as package functions (v0.37.0, 2026-10-23)

**The decision,** from the maintainer, after the R script (R20-Z, R20-AA):
- scripts should be able to start from the uploaded file ("Level 2"), with the file in the ZIP only when the user ticks it;
- this comes before CRAN preparation, so the exported API is settled once.

This is step 1: the preparation becomes package functions that the dashboard calls. Step 2 records the steps and writes them into the script.

**The functions** (`R/prepare_study.R`, exported). Each was a dashboard helper:

| Function | Was | Notes |
|---|---|---|
| `read_study_csv()` | `read_study_csv()` (internal) | moved unchanged |
| `apply_exclusions()` | the core of `apply_subset_filter(df, rv)` | Shiny-free. `animals` is a data frame of `arm`, `id` and `cage`, so a script shows which animals were removed. `apply_subset_filter()` now converts the stored keys and calls it. |
| `study_days()` | `study_days()` (internal, returned a list) | Returns the data, and raises the notes as a warning. The list version is now `study_days_info()`, which the dashboard uses to show the notes as a notification. |
| `label_arms()` | `paste(treatment, dose)` in three modules | |
| `survival_events()` | `survival_animal_rows()` + `volume_threshold_events()` + the removal-reason deaths, inline in `mod_survival.R` | Returns one row per animal with `Time` and `Event`, which `survival_statistics()` now reads. The number of deaths added is the attribute `death_events_added`. |

**A path dependence removed.**
- Tumor Growth, with a dose column, wrote its "TreatmentGroup" labels into the shared `rv$processed_data` and set `rv$tx_col <- "TreatmentGroup"`.
- `ensure_preprocessed()` returns that cache, so Toxicity and Dose Response analysed "Drug_A Low 5"-style arms after Tumor Growth had run, and "Drug_A Low" otherwise.
- Tumor Growth now labels its own copy. The shared data and `rv$tx_col` are always the treatment column.
- **Toxicity labels arms by dose (maintainer's decision, 2026-10-23).**
  - Without Tumor Growth's labels, Toxicity would never have split arms by dose. A study with one treatment name at every dose would then have its doses pooled into one arm, as already happened when Toxicity ran first.
  - The maintainer chose to label Toxicity's arms by treatment and dose when a dose column is mapped, as Tumor Growth, Survival and Synergy do. That covers the reference note and the run.
  - Dose Response keeps the treatment column: its dose is the x-axis, and its series is chosen by arm.
  - A new test gives "Drug_A" at three doses and requires three Toxicity arms, with "Vehicle 0" as the reference.
  - Two existing tests, which map a dose column and expected the reference "Vehicle", now expect "Vehicle 0" (R20-K's summary line, R20.D31's reference argument).

**Smaller fixes:**
- `ensure_preprocessed()`'s fallback volume formula was `"modified_ellipsoid"`, while Tumor Growth and `calculate_volume()` use `"ellipsoid"`. The upload page always sets the formula, so the two never met; the fallback now agrees.

**Tests** (`test-prepare-study.R`, 8 tests):
- `read_study_csv()`: semicolons with decimal commas, and the line-numbered error.
- `apply_exclusions()`:
  - an ear tag removed in one arm and cage only;
  - arm labels with doses;
  - arms and cages;
  - the error for missing columns.
- The subset filter equals `apply_exclusions()` with the stored settings.
- `study_days()`: returns the data, warns about unreadable values, and stops on ambiguous dates unless the order is given.
- `label_arms()`.
- `survival_events()`:
  - first flagged day;
  - volume limit;
  - a death from another cause becoming an event;
  - its two errors.
- The existing tests of the internals still pass, with `study_days_info()` where they read the list.
- **One existing test changed.** R20.D36's test asserted that `rv$tx_col` is "TreatmentGroup" after a Tumor Growth run, which was the path dependence itself. It now asserts that the shared data keep the treatment column. Its purpose is unchanged: Synergy still runs on its own dose-labelled choices.

**Verification (executed):**
- The full suite, Bayesian fits skipped: 706 tests, 0 failed, with Toxicity's labels.
- `R CMD check --no-manual --no-tests`: Status OK, including the new examples.

## R20-AC R scripts that start from the uploaded file (v0.38.0, 2026-10-23)

Level 2, step 2 (step 1 is R20-AB).

**What the user gets.** Download Results has "Include my original file, so the R script starts from it", unticked by default and absent on Power, which reads no data. Ticked:
- **The ZIP** holds `data/original_upload.csv`: the exact bytes uploaded, or the demo file.
- **The script** gains a section, "From your original file":
  - `read_study_csv()` on that file;
  - every preparation step the run made, as package calls with the arguments used;
  - a check that the rebuilt data equal the analysed data (`all.equal(..., check.attributes = FALSE)`; it stops otherwise);
  - then `df <- prepared`, so the analysis runs on data rebuilt from the user's file.

**How:**
- **The file.** The upload and demo handlers keep the file's name and bytes (`source_file_record()`), and each run's result carries them.
- **The shared preparation.** `prepare_upload()` performs the exclusions, then study days, then volume, each with the exported function, and records each as a call (`record_call(keep_data = FALSE)`: the replay needs only its arguments).
  - Tumor Growth and `ensure_preprocessed()` both use it.
  - The cache keeps its steps (`rv$processed_steps`). Applying or clearing the filter clears the cache, so the steps hold the current exclusions.
- **Each tab's own steps** are recorded where they are made:
  - Tumor Growth, Survival and Toxicity: `label_arms()`;
  - Survival: `survival_events()`;
  - Synergy: `label_arms()` and its numeric coercions;
  - Dose Response: its dose coercion.
  - A coercion is a line of R (`record_code()`), written with the script's variable.
  - Bayesian and background runs carry the steps through the job context.
- **Exclusions in the script.** Excluded animals are written as `data.frame(arm = ..., id = ..., cage = ...)`: `script_value()` now writes data frames that way.
- **Download Results** passes the tick to "files" items (`opts`).

**Tests** (`test-reproduce-upload.R`, 7). Each tab is run on an upload read as the dashboard reads one (`read_study_csv()`, with the file kept). Then it downloads the script with the file and runs it.

| Tab | What it covers | Compared |
|---|---|---|
| Tumor Growth | one animal and one cage excluded, arms labelled by dose | three tables to 1e-8 |
| Tumor Growth | one value of the original file altered | the script stops with "differ from data/analysed_data.rds" |
| Tumor Growth | box unticked | no original file in the ZIP |
| Survival | events from a 1,500 mm³ volume limit, with exclusions | hazard ratios |
| Toxicity, body weight | arms labelled by dose | fixed effects and weight-loss events |
| Drug Synergy | days from dates, volumes from calipers, the numeric coercions | metrics and intervals |
| Dose Response | the dose coercion | TGI |

The seventh test checks that Power offers no file.

**Verification (executed):**
- The full suite, Bayesian fits skipped: 713 tests, 0 failed.
- `R CMD check --no-manual --no-tests`: Status OK.

## Round 22 — whole-project audit after the merge and the R script (2026-10-23)

**Scope.** Branch `feature/script-from-upload` (0.38.0, with PRs #19 and #20): 75 R files (32,942 lines), 67 test files, 35 exports.

**How:**
- **Static checks:**
  - functions defined but never called (from R's parse data);
  - declared dependencies against use;
  - `codetools::checkUsage` on every function.
- **The docs** compared with the code: README, vignette, `docs/`, `docs/dashboard/`, and the Help and Info text.
- **A messy study** (`audit/messy_study.R`, 48 animals):
  - ear tags and cage labels reused in every arm;
  - one treatment name at three doses;
  - removal at 1,500 mm³, deaths from other causes, a weight-loss removal;
  - missing calipers, a regressed tumour, necrosis flags;
  - day-first dates, in a semicolon CSV with decimal commas.
- **The study through every entry point:**
  - every exported function;
  - every dashboard tab, followed by its R script from the original file;
  - both Bayesian fits.
- **Swallowed errors.** A build in which all 116 `error = function(e) NULL/NA` handlers record when they fire, run through the same batteries.
- **Seeded runs** on a real `multisession` worker against an R session.
- **`R CMD check --as-cran`.**

**What held up:**
- Every exported function and every tab ran on the messy study, with plausible results.
- Every tab's R script from the original file reproduced the dashboard's tables (TG LME4 with the randomisation test, TG AUC, Survival from a column with deaths and from a volume limit, both Toxicity modes, Synergy, Dose Response).
- None of the 116 swallowed-error handlers fired in any battery, Bayesian fits included.
- Reused ear tags are keyed correctly: the model sees 48 animals.
- The job context, which now carries the uploaded file, is not sent to the worker (`globals = list(fun, args)`).
- Analytics calls are safe without Umami.
- `--as-cran` raised one WARNING and one environmental NOTE, and nothing else: no note on the number of imports.

### Major

**R22.1 — A seeded analysis gives different numbers on the dashboard's worker than in an R session.** `R/job_registry.R:242-247` runs background jobs with `future(..., seed = TRUE)`, which switches the job's generator to L'Ecuyer-CMRG. The package seeds with `set.seed(seed)` and no `kind` at these call sites:
- `apriori_power_simulation.R:210`;
- `permutation_trajectory.R:368`;
- `utils_endpoint.R:398`, `utils_contrasts.R:183` and `utils_synergy.R:66`;
- `survival_statistics.R:554` and `:811`;
- `tumor_growth_statistics.R:503` and `:544`.

The same seed therefore draws different streams.
- **Executed** (`audit/rng_check.R`): `apriori_power_simulation(seed = 20260730)` gave power 0.933 in a session and 0.833 on a worker. `trajectory_permutation_test(seed = 20260730)` drew different permutation statistics; the p-value agreed only because both hit the floor.
- **Affected:** the randomisation test and the LMM power simulation, both of which run on the worker. Their R scripts (R20-Z, R20-AA) cannot reproduce the dashboard's numbers, and neither can a user's own call.
- **Why the round-trip tests missed it:** they run the script in the dashboard's own session (R22.19).
- **Fix:** seed with an explicit kind, `set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")`, through one helper. `me_with_seed()` already restores `.Random.seed`, and with it the caller's kind. A seeded result is then the same wherever it runs. Route the nine sites above through that helper.

**R22.2 — After a Bayesian survival run, the effects table cannot be downloaded, the forest plot is empty, and the R script prints `NULL`.** `bayesian_survival()` returns `treatment_effects` and no `results` (`R/bayesian_survival.R:536`). The on-screen table reads `treatment_effects`; four other places read `results`:
- `download_items.R:24-28`: the Download Results item, labelled "Treatment effects" for Bayesian runs, is never offered;
- `mod_survival_downloads.R:55`: the CSV button beside the table writes no file, so the download fails;
- `mod_survival_downloads.R:114`: `surv_forest_plot_styled()` returns NULL;
- `reproduce_script.R:344`: the script prints `result$results`.

Executed (`audit/bayes_surv_dl.R`): the items offered were `plot_km, diag_influential, data`, the forest plot was NULL, and Shiny reported that the CSV download "did not write a file". Fix: read `treatment_effects` when `model_type_used == "bayes"` in all four places, with a test on a Bayesian-shaped result.

**R22.3 — Cage labels reused across arms are treated as cages that hold several arms.**
- **The setup.** With cages numbered within each arm (C1/C2 in every arm), `classify_cage_structure()` (`utils_cage.R:48`) calls the design "crossed".
- **What happens:**
  - `tumor_growth_statistics()` enters Cage as a two-level fixed effect (`Volume ~ Day * Arm + Cage + (Day | ID)`) instead of a random effect for each physical cage;
  - the cage-level randomisation test is skipped;
  - Survival's cage frailty and cage exclusion (R22.16) pool those cages across arms.
- **The effect** (messy study, executed: `audit/cage_check.R`): with the same 12 cages labelled uniquely, the model is `(1 | Cage)` and the p-values are larger:

| Comparison | p, labels reused | p, unique labels |
|---|---|---|
| combination | 5.2e-7 | 3.0e-5 |
| Drug A 20 | 0.0029 | 0.0079 |

  The reused labels make the results look more certain than they are.
- **Why the package can't settle it.** From labels alone, "numbered within arm" and "really shared cages" look the same.
- **Fix:**
  - a Study Design question, "Are cage labels unique across the study, or numbered within each arm?". With "within each arm", cages are keyed by arm and cage, as animals already are.
  - a package argument for the same choice (e.g. a `label_cages()` step);
  - a warning when every arm uses the same set of cage labels.

  Open question 1.

**R22.4 — `weight_loss_threshold()` fits Firth's model with coxphf's defaults.** R20-X fixed `survival_statistics()` (`maxit = 1000, maxstep = 0.05`, `survival_statistics.R:864`). The sibling call at `weight_loss_threshold.R:291-294` was not changed, so its profile-likelihood intervals and p-values can fail to converge in the same way.
- **Executed:** on the messy study it warned "Convergence ... not attained", and every interval was NA.
- **Fix:** the same settings, plus R20-X's test pattern on a weight-loss study with event-free arms.

This is failure mode 3 of the review notes: a fix applied to one sibling only.

**R22.5 — CI never runs about 45 tests.**
- **The cause.** Tests that read the R sources, the Help text or `man/` skip under R CMD check, which runs on an installed copy. Locally they run.
- **The scale.** The latest green run skipped 50 tests, 49 of them for that reason.
- **What should catch them doesn't.** The workflow's "Source-tree tests" step (`R-CMD-check.yaml:88-89`) runs only `readme|code_review_round16|code_review_round18`.
- **What never runs in CI:**
  - `test-docs-current.R`, whose Help and Info text checks are 14+ tests;
  - `test-power-params.R`;
  - `test-backend-calls-resolve.R`;
  - the dashboard's source-reading checks.
- **Fix:** the step should run every file that reads sources (`grep -l "dash_source\|test_path(\"..\", \"..\"" tests/testthat`), or the whole suite from source with Bayesian fits traced to skip, which takes about 6 minutes.

**R22.6 — The README and the vignette teach a per-animal reduction that merges animals with reused ear tags.**
- **The code.** `README.md:129`, `:142` and `vignettes/mouseExperiment.Rmd:147` reduce the data with `mm[!duplicated(mm$ID, fromLast = TRUE), ]`.
- **Why it hasn't shown.** It is correct on `master_synthetic_data`, whose 48 IDs are unique.
- **The risk.** On the common data with tags 1–8 in every arm, it keeps one row per tag, not per animal. It also takes the last row instead of the first flagged day.
- **The guidance it contradicts.** The package itself documents that IDs may restart in each arm (`docs/METHODS.md:40`).
- **Fix:** use `survival_events()` (0.37.0) in all three examples.

**R22.7 — Argument names are inconsistent across the exported functions, and CRAN is the time to settle them.**

| Concept | Most functions | Outliers |
|---|---|---|
| Animal ID | `id_column` (15 functions) | `ID_column` in `plot_tumor_growth()` |
| Study day | `time_column` (13) | `day_column` in `plot_tumor_growth()` and `dose_response_statistics()` |
| Event flag | `event_column` (2) | `censor_column` in `survival_statistics()`; `survival_column` in `plot_tumor_growth()` |
| Control arm | `reference_group` (7) | `control_group_name` in Dose Response; `control_name` in the synergy functions |
| Seed | `seed` (5) | `boot_seed` (3); `auc_bootstrap_seed` |

After the first CRAN release, renaming any of these breaks users' code. Fix: the majority name everywhere, with the old names kept for one or two releases as deprecated aliases that warn. Open question 2.

### Minor

**R22.8 — The weight-loss Cox model is reported when the data cannot support it.**
- **Example.** On the messy study, the only weight-loss event fell on day 31. By then every Vehicle animal had been removed at the volume limit, so no hazard ratio against Vehicle is identifiable.
- **What was reported anyway:** coefficients such as −2.08 for an event-free arm, with p = 0.33, which come from Firth's penalty alone.
- **Fix:** below a minimum number of events, or when the reference arm is not at risk at any event time, report the Kaplan-Meier curves and the counts without a Cox table, and say why.

**R22.9 — `ggpubr` is a hard dependency that nothing calls.** The only reference is `@importFrom ggpubr ggarrange` at `analyze_drug_synergy_over_time.R:85`. `ggarrange()` is called nowhere. The package brings 85 packages with it into every install and the server image. Fix: drop it from `Imports`, and from the dependency notes in `README.md:32` and `CONTRIBUTING.md:27`.

**R22.10 — Duplicated helpers:**
- **`me_with_seed()` is defined twice**, at `utils_contrasts.R:172` and `utils_endpoint.R:387`. The later file wins at load. The two agree except on a NULL seed, so this is confusing rather than wrong.
- **Two animal-key functions:** `animal_key()` (`helpers_data.R:31`) and `make_mouse_key()` (`utils_auc.R:13`). Only `make_mouse_key()` guards against a missing column (T1/R20.15), and every current caller of `animal_key()` checks its columns first. The dashboard's copy predates the merge.
- **Two exported date readers:** `calculate_dates()` (one given format) and `study_days()` (whole-column detection). Fix: one of them should call the other, or `calculate_dates()` should point to `study_days()`.

**R22.11 — Dead code:**
- **Never called:** `group_order_ui()` (`helpers_plot.R:207`) and `tgs_boot_diff_ci()` (`tumor_growth_statistics.R:531`).
- **Called only by their own tests:** `tgs_perm_diff_p()` (`:492`), `format_number()` (`helpers_format.R:20`), `back_transform()` (`:154`) and `me_interval_cols()` (`utils_result_meta.R:124`).
- **JavaScript never called:** `trackPlotGenerated`, `trackReferenceGroupSelected` and `trackFeatureAccess` in `umami-events.js`.
- **Locals assigned but never read:**
  - `poly_summary` (`dose_response_statistics.R:960`);
  - `dose_effect_detected` (`:1014`);
  - `extrapolation_method`, `log_volumes` and `max_day` (`plot_tumor_growth.R:128-203`);
  - `ci_lower_na`/`ci_upper_na` (`survival_statistics.R:1055`);
  - `vol_col` (`mod_data_upload.R:368`);
  - `method` (`mod_survival.R:1203`).

**R22.12 — Stale documentation:**
- **README:**
  - "Round 20 is the latest" (`:26`);
  - `ggpubr` listed as required (`:32`).
- **CONTRIBUTING.md:**
  - lists `pwr` and `ggpubr` as dependencies (`:27`);
  - says to pin the backend version in the dashboard repository (`:299`).
- **`docs/DIAGNOSTICS.md:16`** says the TG Diagnostics tab is broken; the same file later records it fixed.
- **`docs/dashboard/ARCHITECTURE.md`, `README.md:194` and `CONTRIBUTING.md:122`** cite `R/helpers.R`, split long ago into `helpers_data/format/plot/ui.R`. ARCHITECTURE's tree also omits every analysis file and the download, script and preparation files.
- **`docs/dashboard/README.md:18`, `:68`** still describe "Download All".
- **`docs/dashboard/DATA_FORMAT.md:262`** names `calculate_dates()` as the dashboard's date conversion; it is `study_days()`.
- **`docs/dashboard/SECURITY.md:33`** says uploads are read with `read.csv`. It does not mention that the uploaded file is now kept in memory for the session and goes into the ZIP when ticked (R20-AC).
- **Neither the vignette nor `docs/METHODS.md`** mentions the preparation functions (R20-AB), the dashboard, or the R script.

**R22.13 — The Bayesian posterior-summary table shows brms's internal names,** such as `TreatmentDrugAPDrugB10` for "Drug A + Drug B 10" (`bayesian_tumor_growth.R:480`). Fix: map them back to the arm labels, as the comparisons table already does.

**R22.14 — The Synergy help cites a version** ("removed in v0.21.0", `ui_modules.R:1672`). The Power help dropped its version history earlier (26.10.009); this should match.

**R22.15 — `tumor_doubling_time()` returns row names such as "times" and "times1".** Fix: `rownames(out) <- NULL`.

**R22.16 — The subset filter cannot exclude one dose arm.** Treatments are excluded by the raw treatment value, so with one name at several doses only the whole drug, or animals one at a time, can go. Cage exclusion matches raw labels, so with labels reused across arms it removes that cage label from every arm (see R22.3). Fix: offer arms (treatment and dose) as well as treatments, once R22.3 is settled.

**R22.17 — CRAN blockers outside the dashboard:**
- **No `skip_on_cran()` on the Bayesian test files.** `test-bayesian_tumor_growth.R` (11 tests), `test-bayesian_survival.R`, `test-code_review_round20_step6.R` and others compile and sample Stan models. Only 2 of 67 test files use `skip_on_cran()`, so CRAN's check would take far over its time limit.
- **`htmltools::` in tests is not declared** (the `--as-cran` WARNING).
- **DESCRIPTION has no `URL` or `BugReports`.**

**R22.18 — Hygiene:**
- `.Rbuildignore` lists files that no longer exist: `plan.md`, `update_namespace.R`, `NOTES.md`, `DASHBOARD_PLAN.md`, `build.R` and `temp`.
- Eight R files end without a newline.
- `umami-events.js` polls for Umami for 5 s, and logs every event to the console, even when analytics are off. Fix: include the script only when `dashboard_analytics()` is true.

**R22.19 — The round-trip tests run each script in the dashboard's own session.** That hid R22.1, because the session's generator state was shared. Fix: run each script in a fresh R process (`callr::r()` with the package's library path), or at least reset `RNGkind("default")` before sourcing it.

### Improvements and features (proposals, not defects)

| # | Proposal | Why |
|---|---|---|
| F1 | **Response categories (mRECIST: CR/PR/SD/PD) and a best-response waterfall** of the % change in volume | The standard per-animal summary in PDX studies (Gao et al. 2015); the growth-rate waterfall exists already |
| F2 | **Tumour growth delay** (T − C, median time to a volume) with an interval | A classic endpoint that `survival_events()` (volume limit) almost provides |
| F3 | **%T/C beside TGI** | Many reports and the NCI criteria use T/C; it is 100 − TGI with the same interval |
| F4 | **A report for every tab** (and a combined study report) | Only Tumor Growth has the HTML report |
| F5 | **A data-quality check on upload**, with a report | Duplicate rows, implausible jumps, shrinking calipers, gaps in the schedule, weight outliers |
| F6 | **Power for survival endpoints** (Schoenfeld / log-rank) and **Dunnett** in the analytic power | The Power tab covers volume endpoints only, with Bonferroni or none |
| F7 | **GraphPad Prism export** (`.pzfx`) of the main tables | What most bench scientists plot in |
| F8 | **Result classes with `print()`/`summary()` methods** | The analysis functions return bare lists, so a console user sees a wall of fields |
| F9 | **Plot code in the R script, with the dashboard's styling** ("Level 3") | The script repeats the numbers but not the figures |
| F10 | **Every package version in the ZIP** (an `renv`-style lock) beside `sessionInfo()` | So the environment can be rebuilt, not just the package |
| F11 | **Split `ui_modules.R` (1,794 lines)** so the Help content stands apart from the UI modules; factor out the record/prep/source boilerplate repeated in six run handlers | Maintainability |

### Status

| Item | Severity | Status |
|---|---|---|
| R22.1 RNG kind on the worker | Major | ✅ Fixed v0.39.0 |
| R22.2 Bayesian survival downloads and script | Major | ✅ Fixed v0.39.0 |
| R22.3 Reused cage labels | Major | ✅ Fixed v0.41.0 |
| R22.4 Firth defaults in `weight_loss_threshold()` | Major | ✅ Fixed v0.39.0 |
| R22.5 CI skips the source-reading tests | Major | ✅ Fixed v0.39.0 |
| R22.6 README/vignette per-animal reduction | Major | ✅ Fixed v0.39.0 |
| R22.7 API naming before CRAN | Major | ✅ Fixed v0.40.0 (no aliases) |
| R22.19 Round trips in the dashboard's session | Minor | ✅ Fixed v0.39.0 |
| R22.10 Duplicated helpers | Minor | ✅ Fixed v0.39.0 (`me_with_seed()`) and v0.42.0 (the rest) |
| R22.8, R22.9, R22.11–R22.18 | Minor | ✅ Fixed v0.42.0 |
| F1–F3 | Proposals | ✅ Added v0.43.0 |
| F7 Prism export | Proposal | Declined by the maintainer (2026-10-23) |
| F6 | Proposal | ✅ Added v0.44.0 |
| F5 | Proposal | ✅ Added v0.45.0 |
| F4, F10 | Proposals | ✅ Added v0.46.0 |
| F8 | Proposal | ✅ Added v0.47.0 |
| F9 | Proposal | ✅ Added v0.48.0 (the plots from exported plotting functions) |
| F11 | Proposal | ✅ Done v0.49.0 |

### Open questions for the maintainer

1. **Cage labels (R22.3).** Should the dashboard ask at Study Design whether cage labels are unique or numbered within each arm? My recommendation is yes, plus a warning when every arm shares one set of labels.
   - **Answer (2026-10-23):** yes, as recommended. Done in 0.41.0 (R22-C).
2. **Argument names (R22.7).** Harmonise now, before CRAN, keeping the old names as deprecated aliases for two releases?
   - **Answer (2026-10-23):** harmonise, without aliases: the package has no users yet. Done in 0.40.0 (R22-B).
3. **Which proposals (F1–F11)?** They are worth scheduling after the Major items and before or after CRAN. My suggestion is F1–F3 first: they are the endpoints reviewers ask for.

**Suggested order:**
- **Release fixes:** R22.1, R22.2, R22.4 and R22.6, with R22.19, as one release.
- **Next:** R22.5 (CI), then R22.3 and R22.7 once the questions are answered.
- **Cleanup:** the Minor items as one cleanup release.
- **Then CRAN:** R22.17 and R22.9 are part of the CRAN preparation.

## R22-A Implementation log — v0.39.0: the Round 22 fixes that needed no decision (2026-10-23)

**R22.1 — seeded results no longer depend on the generator kind:**
- **The fix.** `me_set_seed()` (`utils_endpoint.R`) seeds with `kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection"`. All nine `set.seed()` sites call it:
  - the power simulation;
  - the trajectory and survival randomisation tests;
  - the log-rank fallback;
  - the per-animal AUC tests;
  - the synergy bootstrap;
  - `me_with_seed()`, used by the endpoint-model draws and the contrast summaries.
- **The caller's state.** Each site still restores `.Random.seed`, and with it the caller's kind.
- **What changes for users.** On the dashboard, the randomisation test and the LMM power simulation now give the numbers an R session gives for the same seed. The values they showed before were valid, but drawn from a different stream.
- **R22.10, in part.** The second definition of `me_with_seed()` (`utils_contrasts.R`) is removed.

**R22.2 — Bayesian survival effects.** `surv_effects()` (`mod_survival_downloads.R`) returns a run's effects and what they measure: hazard ratios from `results` for Cox, and time ratios with credible intervals from `treatment_effects` for the Bayesian AFT model. Five places that read only `results` now use it:
- the Download Results table;
- the CSV button;
- the forest plot, on screen and downloaded;
- the R script.

The forest plot takes the measure as a parameter: its title, axis and labels say time ratio for a Bayesian run. The on-screen plot is now drawn by the same function as the download. The plot's heading becomes "Forest Plot".

**R22.4 — Firth settings.** `weight_loss_threshold()` calls `coxphf(..., maxit = 1000, maxstep = 0.05)`, as `survival_statistics()` has since R20-X.

**R22.5 — CI.** The source-tree step selects every test file that reads sources, by the helpers it calls (`dash_source`, `dash_all_sources`, `pkg_source_files`) or the skip it has. That is 11 files, against 3 before, and 74 tests run from the source tree, all passing locally.

**R22.6 — per-animal survival data.** The README's two survival examples and the vignette use `survival_events()`. On `master_synthetic_data` the hazard ratios, p-values and event counts are identical to the old reduction's, since its IDs are unique; only the row order differs.

**R22.19 — round trips:**
- The three round-trip runners run each script under R's default generator.
- The randomisation-test round trip compares the permutation draws, not only the p-value, which often ties at its floor.
- The LMM power round trip uses a design whose power is between 0.1 and 0.9 and says so, so a different stream shows.
- **Verified both ways.** With `me_set_seed()` reverted to `set.seed(seed)`, both round trips fail; with it, they pass. The old weak versions passed either way.

**Tests** (`test-round22-fixes.R`, 8 tests; 7 fail on 0.38.0):
- **R22.1:** the power simulation, the randomisation test, the synergy bootstrap and the AUC draws, each under Mersenne-Twister and under L'Ecuyer-CMRG; the caller's kind and stream are unchanged.
- **R22.2:** for a Bayesian-shaped result,
  - the effects and forest items are offered;
  - the forest plot is titled with time ratios;
  - a Cox run still says hazard ratios;
  - the CSV button writes the time ratios;
  - the script prints `treatment_effects`.
- **R22.4:** a weight-loss study with two event-free arms has no convergence warning and no NA p-value (arm A's was NA), and the p-values equal coxphf's with the new settings.

**Verification (executed):**
- The full suite, Bayesian fits skipped: 721 tests, 0 failed.
- `R CMD check --no-manual --no-tests`: Status OK, including the vignette's new `survival_events()` example.
- The CI source-tree step's commands, run locally: 11 files, 74 tests, none failing.

## R22-B Implementation log — v0.40.0: one name per argument role (2026-10-23)

**R22.7 — the renames.** The maintainer chose to rename without deprecated aliases, since the package has no users yet.

| Function | Old | New |
|---|---|---|
| `analyze_drug_synergy()` | `control_name`, `boot_seed`, `eval_time_point` | `reference_group`, `seed`, `endpoint_day` |
| `analyze_drug_synergy_over_time()` | `control_name`, `boot_seed`, `min_time_point`, `max_time_point` | `reference_group`, `seed`, `min_day`, `max_day` |
| `dose_response_statistics()` | `day_column`, `control_group_name`, `time_point` | `time_column`, `reference_group`, `endpoint_day` |
| `survival_statistics()` | `censor_column` | `event_column` |
| `plot_tumor_growth()` | `ID_column`, `day_column`, `survival_column` | `id_column`, `time_column`, `event_column` |
| `therapeutic_window_metric()` | `boot_seed` | `seed` |
| `tumor_growth_statistics()` | `auc_bootstrap_seed` | `seed` |
| `calculate_dates()` | `start_date` | `reference_date` |
| `plot_drug_synergy()`, `plot_synergy_trend()` | `custom_title`, `custom_colors` | `title`, `colors` |

**How:**
- **A parser-based rename.** R's parse data located each formal, each use of it inside the function, and each named argument in a call to the function, anywhere in `R/` and `tests/`: 225 edits in 32 files. Text replacement would also have hit the internal helpers that share these names, and result fields such as the synergy result's `eval_time_point`.
- **By hand, where the parser cannot see the callee:**
  - the dashboard's `do.call()` argument lists (Dose Response, Synergy, Survival, Toxicity);
  - the roxygen examples, which R CMD check runs;
  - the messages that name an argument, e.g. Dose Response's "Name the control with `reference_group`";
  - the R script's notes;
  - README, the vignette and `docs/METHODS.md`.
- **Not renamed:** internal helpers' parameters, and the fields of returned results.

**Removed, not renamed:** `tumor_growth_statistics()`'s `n_boot` and `auc_permutations`.
- They have done nothing since 0.26.0 (R20.4), when the model-based AUC replaced the per-animal t-tests they configured. They only warned.
- Their help still described the bootstrap and the permutation p-values, and `seed`'s help said it seeded that bootstrap. It now says what it does: it seeds the AUC model's draws, and without it a fixed seed is used.

**Tests:**
- **`test-round22-arguments.R` (3 tests):**
  - no exported function takes a retired name;
  - the shared roles (`reference_group`, `event_column`, `endpoint_day`, `seed`, `title`) are taken by the functions that have them;
  - the dashboard's argument lists, as text, use the new names.
- **Rewritten:**
  - the R20.4 test that `n_boot` warns now checks that the AUC intervals hold their estimates and that `seed` fixes them;
  - the H.2 test that `auc_permutations` warns is removed.
- **Updated:** the existing tests' calls (by the rename), the mocked Dose Response call's `reference_group`, and the R script's `seed = 20260730L`.


**Also in 0.40.0: bug reports and feature requests go to GitHub Issues** (the maintainer's request).
- The About tab's Contact section links to the repository's Issues instead of an email address. It asks people not to attach unpublished study data, since issues are public.
- The README has a Support section saying the same.
- New issues open with a bug-report form (where, version, what happened, steps, `sessionInfo()`) or a feature-request form.
- A contact link sends security problems to `SECURITY.md`, which still asks for a private report.
- **Test:** `test-ui-notes.R` checks that the About tab links to Issues and has no `mailto:` link.

**Verification (executed):**
- The full suite, Bayesian fits skipped: 723 tests, 0 failed.
- `R CMD check --no-manual --no-tests`: Status OK, with every example and the vignette under the new names.

## R22-C Implementation log — v0.41.0: cages numbered within each arm (2026-10-23)

**R22.3**, as the maintainer approved: a Study Design question, a package step, and a warning.

**The package:**
- **`label_cages(df, cage_column, treatment_column, dose_column)`** (`prepare_study.R`, exported) puts each cage's arm in front of its label. The arm is the treatment, or "Treatment Dose" as `label_arms()` writes it. A missing cage stays missing.
- **`apply_exclusions(cages = )`** also takes a data frame with `arm` and `cage`, which removes one arm's cage. A character vector still removes a whole cage, in every arm.
- **`reused_cage_labels(cage, arm)`** (`utils_cage.R`) flags the pattern: at least two arms share a label, and one arm's labels include every other arm's. So Vehicle C1–C3 with C1–C2 elsewhere counts. Unique labels do not count, nor do cages that each hold a different pair of arms.
- **The warning, `warn_reused_cage_labels()`,** comes from the five analyses that model cage:
  - `tumor_growth_statistics()`;
  - `survival_statistics()`;
  - `analyze_body_weight()`;
  - `bayesian_tumor_growth()` and `bayesian_survival()`, when they include the cage effect.

  The cage-level randomisation test adds the same text when it stops on a crossed design.

**The dashboard:**
- **Study Design** asks "Cage labels are: Unique across the study / Numbered within each arm" when a cage column is mapped (`cage_labels_ui()`).
  - **The default.** When the labels show the pattern, "within each arm" is preselected, because that side's error is the conservative one: a random intercept for each arm's cage, rather than a fixed effect across arms. A preset's answer wins.
  - **The note.** Beside the question, a note names the reused labels. If "unique" is chosen for such labels, the note is a warning.
  - **Settings and presets.** `rv$settings$cage_labels` carries the answer, and presets save and load it. Changing it clears the preparation cache.
- **Preparation** (`prepare_upload()`). With "within each arm", `label_cages()` runs after `apply_exclusions()` and before the dates and volumes, and is recorded for the R script. The exclusions run first because the Subset Filter names cages as they were uploaded, so its animal keys stay valid under either answer.
- **The Subset Filter** (`cage_filter_choices()`, `cage_exclusions()`).
  - **The choices.** With "within each arm", each arm's cage is a choice, "Vehicle C1", stored as `animal_key(arm, cage)`.
  - **Changing the answer loses nothing.** A whole cage stored under "unique" shows as each arm's cage. One arm's cage stored under "within each arm" stays a choice of its own under "unique".
  - **The same rows either way.** An exclusion removes the same rows under either answer.

**Tests** (`test-round22-cages.R`, 11 tests):
- **`label_cages()`:** with and without a dose, a missing cage, a missing column.
- **The pattern:** identical sets, nested sets, numeric ordering, unique labels, pair-crossed cages and a single arm.
- **Tumour growth:**
  - it warns on reused labels;
  - the cage structure is crossed with them and nested and replicated after `label_cages()`;
  - the estimates and SEs then equal those from the original C01–C12 labels;
  - every p-value was smaller with the reused labels.
- **The other warnings:** Survival and the body-weight model warn; the randomisation test's stop names `label_cages()`.
- **`apply_exclusions()`:** removes one arm's cage, given arm and cage.
- **`prepare_upload()`:** records `apply_exclusions` then `label_cages`, and labels the cages; with "unique", it does not.
- **The Subset Filter:** its choices and selections under both answers, and the same rows excluded either way.
- **Study Design:** the guess, the preset answer, the warning note, and the settings, which fall back to "unique" without a cage column.
- **The R script from the original file:**
  - it has `label_cages()` and the arm's cage exclusion;
  - it runs;
  - it reproduces the dashboard's comparisons.

**Also:** `study_days_info()`'s roxygen had text after `@inheritParams`, which roxygen read as a topic name. The text now sits in the description.


**Verification (executed):**
- The full suite, Bayesian fits skipped: 733 tests, 0 failed.
- `R CMD check --no-manual --no-tests`: Status OK, including `label_cages()`'s example and the vignette's.

## R22-D Implementation log — v0.42.0: the Minor items (2026-10-23)

**R22.8 — the weight-loss Cox guard.** `weight_loss_threshold()` fits no Cox model when there are fewer than 3 events, or when no reference animal is at risk at any event time. `cox_model` and `cox_summary` are then `NULL`, and the new `cox_skipped` gives the reason. The dashboard never showed this table; the change is for package users and the result.

**R22.9 — `ggpubr`** is gone from Imports, and from the dependency lists in the README and CONTRIBUTING.
- **Correction to the finding.** It said 85 packages came with `ggpubr`. Measured against the other imports' closure on CRAN, it adds 6 (`ggrepel`, `ggsci`, `ggsignif`, `polynom`, `rstatix`, `corrplot`), so that is what a package install saves.
- **The server image** still installs `ggpubr`, because `survminer`, which the dashboard uses for its Kaplan-Meier plots, depends on it. So the VPS Dockerfile is unchanged.

**R22.10, the rest:**
- **One animal key.** `animal_key()` calls `make_mouse_key()`, so it stops on a missing column (T1/R20.15) instead of giving every animal of an arm one key.
- **`calculate_dates()`** is documented as the reader for dates in one known format, and points to `study_days()` for the rest. Its errors name `reference_date`.
- **`in_place` is removed** from `calculate_dates()` and `calculate_volume()`. It was a deprecated no-op that only warned; the package has no users yet.

**R22.11 — dead code:**
- **Removed functions:** `group_order_ui()`, `tgs_boot_diff_ci()`, `tgs_perm_diff_p()`, `format_number()`, `back_transform()` and `me_interval_cols()`. With them went their tests (H.2's resolution warning, D.9's back-transform tests) and an orphaned roxygen block ("Calculate area under the curve for each subject"), whose function no longer exists; it caused a roxygen warning.
- **B7.1's test now checks the meta contract directly:** the result's `meta$interval_columns` name columns the result has.
- **Removed JavaScript:** `trackPlotGenerated`, `trackReferenceGroupSelected` and `trackFeatureAccess`.
- **Removed locals:** eleven unused local variables, re-checked with `codetools::checkUsage`. The four it still lists (`log_vol`, `times`, `log_volume`, `log_volumes`) are used inside model formulas, which it cannot see.
- **Also removed, as deprecated no-ops:** `tumor_growth_statistics(extrapolation_points)` and `analyze_drug_synergy(ci_thresholds)`. `plot_tumor_growth()` keeps its own `extrapolation_points`, which works. `test-round22-arguments.R` now lists both removed arguments, and `in_place`, as retired names.

**R22.12 — documentation:**
- **README:** the review row no longer names a round.
- **CONTRIBUTING:** no version pin for the dashboard.
- **`docs/dashboard/`:**
  - ARCHITECTURE: the directory tree is rebuilt, with the package's files in a table; the helpers section is split by file.
  - README: Download Results replaces "Download All", and the file table is current.
  - CONTRIBUTING: helpers go in the `helpers_*.R` file for their topic.
  - DATA_FORMAT: names the preparation functions.
  - SECURITY: uploads are read by `read_study_csv()`, and a new row says how long the uploaded file is kept and where it goes.
- **DIAGNOSTICS:** the TL;DR and two notes say the TG Diagnostics bug was fixed.
- **The vignette:**
  - it starts from the CSV with `read_study_csv()` and `study_days()`, and lists the preparation functions in order;
  - it ends with a section on the dashboard and its R script.
- **METHODS:** "Utilities" becomes "Data preparation and utilities". It drops `calculate_dates()`'s invented "direct"/"computed" methods.
- **Roxygen:** five more warnings are fixed, so `roxygenise()` now runs with none: a markdown block quote, a bracketed index read as a link, and four links to undocumented internal functions.

**R22.13 — Bayesian term names.** `bayes_fixed_summary()` (`utils_bayes.R`) builds both Bayesian models' posterior summaries, with a `Term` column that maps brms's names back to the arm labels.
- **How.** `brms_level_names()` applies brms's default renaming; a test compares it with `brms:::rename()`.
- **Checked on a real fit.** `TreatmentDrugAPDrugB10:Day` became "Treatment: Drug A + Drug B 10 × Day".

**R22.14.** Synergy's Help explains why there is no Combination Index without citing a version. A test checks the Help has no "v0." version references.

**R22.15.** `tumor_doubling_time()` unnames the slope and resets the row names.

**R22.16 — one dose arm.**
- **The package.** `apply_exclusions(arms = )` removes arms as `label_arms()` writes them.
- **The Subset Filter.** "Exclude Treatments" lists each dose of a treatment given at several ("Drug A, dose 10"), stored as `animal_key(treatment, dose)`; `subset_filter_args()` passes those as `arms`.
- **The R script.** It writes `arms = ` only when some are excluded.

**R22.17 — CRAN blockers outside the dashboard:**
- the 30 tests that fit Stan models call `skip_on_cran()`. They were found by tracing `brms::brm()` to skip over the whole suite, so the list is exact, not guessed. In CRAN mode the Bayesian files now run only their non-fitting tests, in seconds;
- `htmltools` is in Suggests;
- DESCRIPTION has `URL` (the repository and mouseexperiment.com) and `BugReports` (the Issues).

**R22.18 — hygiene:**
- **`.Rbuildignore`** loses seven entries for files that no longer exist. A test checks that each entry names a file that exists or is made locally (`.gitignore`).
- **Final newlines.** Every R file ends with one now; the earlier rewrites fixed them.
- **`umami-events.js`.**
  - **Still loaded when analytics are off.** The server calls its helpers whether or not analytics are on, so dropping the script would turn each call into a JavaScript error. Here this differs from the finding's suggested fix.
  - **What changed.** It no longer polls for Umami or logs each event. A test checks that the helpers the server calls are exactly the ones defined.

**Tests** (`test-round22-minors.R`):
- R22.8, three cases;
- R22.10: the key and the help pointer;
- R22.11/R22.18: the analytics helpers;
- R22.13: term names and brms's renaming;
- R22.14: no versions in the Help;
- R22.15: row names;
- R22.16: arm exclusion end to end;
- R22.18: `.Rbuildignore`.

Rewritten: `test-param_sensitivity.R`, `test-code_review_round3.R` (R3.9, B7.1), `test-code_review_rounds12.R` (J.20) and `test-helpers_format.R`.


**Caught by the browser tests.** The first version of `treatment_filter_choices()` stopped the dashboard's session on the All Features demo. There no treatment has several doses, and `paste0()` of zero-length parts returns one string, so the choices' names did not fit. The unit test had only a treatment with several doses. The fix guards the empty case, and the unit test now covers it.

**Verification (executed):**
- The full suite, Bayesian fits skipped: 738 tests, 0 failed.
- CRAN mode on the Bayesian files: their Stan tests skip and the rest pass.
- `R CMD check --no-manual --no-tests`: Status OK, including the vignette's new preparation chunk.

## R22-E Implementation log — v0.43.0: %T/C, mRECIST responses, growth delay (F1–F3, 2026-10-23)

The maintainer approved every proposal except F7 (Prism export). These three come first because reports and reviewers ask for them.

**F3 — %T/C.**
- **Where.** `me_add_tc()` (`utils_endpoint.R`) adds `TC`, `TC_Lower` and `TC_Upper` after `TGI_Upper`, in the therapeutic window's `window_table` and dose-response's `tgi_table`. The Toxicity tab's window table shows "T/C (%)" and its interval.
- **What.** T/C is 100 − TGI with the interval mirrored: the same model, day and draws.
- **Not added to synergy.** Synergy works in fractional effects, where T/C would add a second scale for one quantity.

**F1 — mRECIST.**
- **The function.** `response_categories()` follows Gao et al. (2015):
  - best response and best average response from the % change from each animal's first measurement, over days at least `min_day` (10) after it;
  - their thresholds for mCR, mPR, mSD and mPD;
  - "Not evaluable" for an animal never measured `min_day` after baseline, or with no positive baseline;
  - per arm, counts and the response rate (mCR + mPR among evaluable animals).
- **Keys.** Animals are keyed by arm, ID and cage.
- **The plot.** `plot_response_waterfall()` sorts the animals by best response and marks the thresholds. Bars above a cap (200 %) are drawn at the cap, and a caption says how many: per-bar labels overlapped.

**F2 — growth delay.**
- **The function.** `growth_delay()` gives T − C in the Kaplan-Meier median time to a volume.
  - **Each animal's time** is interpolated on the log scale; an animal that never reached the volume is censored at its last measurement.
  - **An arm in which fewer than half reached it** has a median of `Inf`, shown as "not reached".
  - **The interval** is a percentile bootstrap over animals within arms, seeded through `me_with_seed()`.
  - **The delay** is also given as a percentage of C.
- **The median convention.** survfit's: where the curve sits at exactly 0.5, the midpoint to the next event.

**The dashboard.** Tumor Growth has a "Response & Delay" results tab (`mod_tumor_growth_endpoints.R`).
- **Its data.** Both endpoints come from the data and columns the displayed run recorded (`call_record`), so they follow every run.
- **Its settings.** The day responses count from, the delay volume (in the declared units) and the resamples. Changing them recomputes without refitting.
- **Download Results** offers the response summary, the per-animal responses, the delay table and the waterfall.
- **The R script** adds the two calls after the model's, on the same analysed data (`tg_endpoint_steps()`, `tg_script_bundle(extra = )`).
- **Help** has an entry for the tab.

**Tests** (`test-endpoints.R`):
- **F3:** T/C = 100 − TGI with mirrored intervals, in both tables and on screen.
- **F1:**
  - each category, from constructed trajectories;
  - a late drop that stays mPD because the average is high;
  - the best day and the running mean;
  - the response rate;
  - reused tags kept apart;
  - the waterfall's caption.
- **F2:**
  - exact interpolated times for log-linear growth;
  - the medians by survfit's convention;
  - T − C and its percentage, the interval holding the estimate, and reproducibility from the seed;
  - an arm that never reaches the volume;
  - the display table.
- **The dashboard:** a Tumor Growth run, then a ZIP with the new tables, the waterfall and the script; the script reproduces both tables.

**Checked in a browser.** The demo study's tab renders. The combination arm is 6 mPR and 2 mSD (response rate 75 %). Delays run from 5.7 days (Drug_A Low) to "not reached" (the combination and Drug_A High).


**Verification (executed):** the full suite, Bayesian fits skipped: 745 tests, 0 failed. `R CMD check --no-manual --no-tests`: Status OK, including the new examples.

## R22-F Implementation log — v0.44.0: survival power and Dunnett (F6, 2026-10-23)

**Dunnett in `apriori_power_analysis()`.**
- **Where it was missing.** The Power tab offered Bonferroni or nothing, while Tumor Growth analyses with Dunnett by default.
- **The helper.** `me_dunnett_alpha(alpha, m, df)` (`utils_power.R`) gives the per-comparison alpha: the two-sided critical value of `m` comparisons with a shared control (correlation 0.5) from `mvtnorm::qmvt` (seeded), converted to `2 P(T > c)`.
- **Speed.** An exact value takes about 40 ms, and a power curve needs one per point. So values are computed exactly at the df of the classic tables (2–10, 12, 15, 20, 24, 30, 40, 60, 120, ∞), cached, and interpolated linearly in 1/df, as the printed tables are read. At df = 21 the interpolated value is within 0.0001 of the exact one.
- **The checks.** The critical values match the published tables to 0.005: 2.21 for m = 2 and df = ∞; 2.54 for 3 and 20; 2.51 for 5 and ∞; 2.58 for 4 and 30.
- **In the function.** The alpha depends on n through the pooled error df k(n − 1), so `alpha_at(i, n)` gives it at each n.
  - **`find_n`** searches between the unadjusted and the Bonferroni answers, which bracket it.
  - **`find_power`,** the curve and the SD sensitivity use it at their n.
  - **`Alpha_Per_Comparison`** reports the value used.

**`apriori_survival_power()` (exported).** Schoenfeld's formula for the log-rank test with equal arms.
- **Inputs.** The hazard ratio and the controls' event share by the end; the treated share follows under proportional hazards.
- **Multiplicity.** Bonferroni, Dunnett (df = ∞, since log-rank statistics are normal) or none.
- **Attrition** is treated as early censoring, so `Enroll_N` allows for it.
- **The result.** It returns the same shapes as `apriori_power_analysis()` (scenario table, curve data, method note), so the Power tab and its R script handle it with small changes.
- **The note.** It says the approximation is asymptotic and the N a minimum when there are few events.

**The Power tab.**
- **The new choice.** The analytic mode's effect choices gain "Hazard ratio (survival, log-rank)", with the ratios and the controls' event percentage. It runs one call per hazard ratio, recorded for the R script.
- **The correction.** It offers Dunnett, now the default, and the summary names the correction used.
- **The power curves** are coloured by hazard ratio for a survival plan.
- **Help** gains an entry, and the Scenario Table's notes explain the new columns.

**Tests** (`test-power-survival-dunnett.R`, 4):
- the Dunnett table values;
- the Dunnett N lies between the others and reaches the target, while one fewer does not;
- Schoenfeld's 66 events for HR 0.5;
- proportional-hazards event shares, attrition and the find-power boundary;
- a Power tab run whose R script reproduces the survival table.


**Verification (executed):** the full suite, Bayesian fits skipped: 749 tests, 0 failed. `R CMD check --no-manual --no-tests`: Status OK, including `apriori_survival_power()`'s example.

## R22-G Implementation log — v0.45.0: the data check (F5, 2026-10-23)

**`check_study_data()`** (exported, `check_study_data.R`). It works on prepared data (days and volumes), keyed by arm, ID and cage, and changes nothing. It returns `summary` (one row per check that found something: severity, animals, rows, what it means) and `flagged` (one row per flag, with the row's line when `row_column` gives it).
- **Problems:** rows with no ID, arm or day; duplicate measurements (the same volume, counted twice, or conflicting volumes); negative volumes; non-positive weights.
- **To check:**
  - **Rows:** a row without a volume; rows after an animal's event.
  - **Jumps:** a volume change of more than `jump_fold` (4) between consecutive measurements, both volumes at least the study's 10th percentile, since small tumours are noisy.
  - **Calipers:** width above length. They must be given as measured, because `calculate_volume()` swaps them in place.
  - **Missed days:** an animal measured before and after a day has no row on it, while at least three quarters of its arm on study was measured. This flag has no row.
  - **Weight:** a drop of more than `weight_drop` (15 %) between weighings.
  - **Single measurements:** an animal measured once.
- **Notes:** staggered starts, arms under 3, IDs reused across arms, cage labels reused across arms (from `reused_cage_labels()`).

**The Data tab.**
- **What is checked.** The panel follows the Dataset Summary. The check runs on the whole file as uploaded, before the Subset Filter, prepared with the mapped columns through `prepare_upload()`.
- **Line numbers.** A `.File_Line` column carries each row's line in the file.
- **Calipers.** Copies of the caliper columns as measured are checked, since preparation swaps them.
- **What it shows:**
  - a headline (no problems, things to look at, or possible errors with what to do);
  - a table of the checks with their severity and meaning;
  - the flagged rows in a filterable table, under a disclosure;
  - a CSV download of them.

**Calibrated on the fixtures.**
- **The messy study.** It gives its two rows without a volume and the design notes. An earlier version also flagged one of those as a missed day; a row without a volume is now only "No volume".
- **The thresholds.** Two thresholds changed when a planted error went unflagged. The jump floor is now inclusive, because every day-0 volume sat exactly at the 10th percentile. The missed-day rule is now three quarters of the arm, because 80 % excluded 3 of 4.

**Tests** (`test-data-check.R`, 3):
- **A clean study** passes.
- **Seven planted errors are found on their lines:** a sign error, a row entered twice, a decimal slip, a 30 % weight drop, a missing ID, a row after the event and a deleted day. The row that lost its ID also shows as that animal's missed day, which is correct.
- **The notes:** reused tags and cage labels, a reversed caliper pair, and a row without a volume that is not also a missed day.
- **The Data tab** shows the check and downloads the flagged rows with their lines.

**Checked in a browser** on the Combo demo. It reports two large jumps (tumours growing from near zero) and the ear tags reused across arms.


**Verification (executed):** the full suite, Bayesian fits skipped: 752 tests, 0 failed. `R CMD check --no-manual --no-tests`: Status OK, including `check_study_data()`'s example.

## R22-H Implementation log — v0.46.0: reports for every tab and the study; package versions (F4, F10, 2026-10-23)

**F4 — reports.**
- **Built from Download Results.** Each tab's Download Results item list already says what the run produced. So the report is built from those items, with no per-tab code:
  - the README header (versions and the run's settings);
  - the "tables" items as HTML tables;
  - the "plots" items drawn to PNG and embedded as base64, with the tab's plot size, so they look as on screen;
  - the "diagnostics" items.
- **Where it is added.** `add_download_results()` appends the "HTML report" item (`report_dl_item()`) to every tab with a result.
- **The builder.** `helpers_report.R` is rewritten:
  - `report_table()`, which keeps R20.D15's one header cell per column;
  - `report_item()`, `report_section()` and `report_document()`;
  - the old Tumor-Growth-only `build_html_report()` is gone.
- **Tumor Growth's Summary button** gives the same report as its Download Results.
- **The study report.** `add_download_results()` registers each tab (title, items, header, size) in `session$userData$dl_registry`, which belongs to the session. The Data tab's "Study report" gathers the data check's summary and every registered tab that has a result (`study_report_sections()`), one section per tab, each starting a new printed page.

**F10 — package versions.**
- **The lockfile.** `package_lock()` lists mouseExperiment, its recursive Depends, Imports and LinkingTo, and every other loaded namespace, without base packages. Each has its installed version and source: CRAN or another repository, GitHub with its remote fields, or "Unknown" for a local build, which renv skips.
- **Where it goes.** `write_script_bundle()` writes it as `packages.lock` (renv's lockfile format) beside `analysis.R`.
- **The script.** Its header says how to use the lockfile.

**Tests** (`test-reports.R`, 4):
- **A section's contents:** the settings, a table with one header cell per column, and an embedded plot, but not the data.
- **Survival,** which had no report: it now offers one, with its Kaplan-Meier plot and tables, and registers for the study report.
- **The study report:** the data check, a registered tab with a result, and no section for one without.
- **The lockfile:** brms, mouseExperiment and R at their running versions, no base packages, and a Power run's ZIP holding it.

R20.D15's test now checks `report_table()`.

**Checked by rendering** a Tumor Growth report in headless Chrome.
- **Its contents.** The page holds every table (including the new response and delay tables), every plot and the diagnostics.
- **Its size.** About 1 MB with the plots embedded.

**Updated tests.** Two ZIP listings now include `packages.lock`. R20.D46's test now finds the run's settings in the report's opening block: still the run's settings, not the sidebar's.

**Verification (executed):** the full suite, Bayesian fits skipped: 756 tests; the 3 failures were those three expectations, which pass after the update. `R CMD check --no-manual --no-tests`: Status OK.

## R22-I Implementation log — v0.47.0: result classes (F8, 2026-10-23)

**The classes.** `me_result(x, class)` (`result_classes.R`) gives a result the class `c(<class>, "me_result")`; it stays a list.
- **Which functions.** The 17 exported analysis functions wrap their results in it, at each top-level return point. The points were found with R's parse data, which skips `return()` calls inside inner closures. Tumour growth has two (the AUC and LME4 paths); dose-response, synergy over time and survival have one each; the others return their last expression.
- **What a subset is.** `[` drops the class, so the scripts' `print(perm[c(...)])` still prints a plain list.

**The methods.** One spec table, `.me_result_spec`, gives each class a title, the tables that carry its answer (by field) and an optional line about the run (reference, method, endpoint day, a note such as `cox_skipped`).
- **`print()`** shows those tables' first `n` rows (10). It keeps row names when they carry information, such as an ANOVA's terms, and points to `names(x)` and `summary(x)`.
- **`summary()`** returns the tables, with a print method of its own.

**Tests** (`test-result-classes.R`, 2):
- **Every function's result,** two Bayesian shapes aside: its class, still a list, a print headed by its title in under 200 lines, and a summary of data frames.
- **The details:** the ANOVA prints its terms; subsets and `unclass()` give plain lists; an unknown class is refused.

**Verification (executed):** the full suite, Bayesian fits skipped: 758 tests, 0 failed. Nothing in the dashboard relied on results being unclassed lists. `R CMD check --no-manual --no-tests`: Status OK.

## R22-J Implementation log — v0.48.0: plot code in the R script (F9, 2026-10-23)

**`style_plot()`** (exported, `style_plot.R`) is the dashboard's plot options as one function. Each argument left NULL leaves that part alone, so calls compose: the dashboard applies colours and shapes in the data layer, then labels and legend in the debounced cosmetic layer.
- **The title's alignment** is applied only when given. An earlier draft always set it, and the dashboard's legend call would have re-centred a left-aligned title.
- **The internal helpers delegate to it.** `apply_plot_labels()` and `apply_legend_pos()` now call it.
- **Legends inside the plot** use `legend.position = "inside"`; the numeric form is deprecated since ggplot2 3.5.0, now the minimum.

**The plots the script redraws.** Each is the plotting call with the dashboard's arguments, then `style_plot()` with the options it used: options at their defaults are not written, and empty labels are dropped. `plot_script_step()` writes the pair.
- **Tumor Growth's growth curves.**
  - **Their data.** `plot_tumor_growth()` gets the plot's own data, `rv$tg_plot_data` with the group order the user set, as `data/plot_data`.
  - **Their options.** A new `tg_growth_style()` reactive holds the cosmetic options, so the dashboard draws from the same values the script records.
- **The best-response waterfall,** on the script's `responses` from the Response & Delay steps.
- **Drug Synergy's Bliss plot,** recorded when it is drawn. A first version cleared the record when a new run arrived; that observer could run after the drawing and wipe it, so the record is now simply the last drawn.

**Not redrawn.** Plots built by internal code (forest plots, Kaplan-Meier curves through survminer, dose-response, toxicity) stay as PNGs in the ZIP, as the header says. Saving them as ggplot objects for the script would also save their environments, which can hold the session's data.

**Tests** (`test-plot-code.R`, 3):
- **`style_plot()`:** each option; a later call keeps an earlier alignment; an unknown theme is refused.
- **Tumor Growth:** colours, shapes, title, text size, legend and log scale set on the dashboard reappear on the script's growth curves, and the waterfall keeps its cap.
- **Drug Synergy:** the title, text size and the Observed/Expected colours reappear on the script's Bliss plot.

The ZIP listing in `test-reproduce-script.R` now includes `data/plot_data`.

**Verification (executed):** the full suite, Bayesian fits skipped: 761 tests, 0 failed. `R CMD check --no-manual --no-tests`: Status OK, including `style_plot()`'s example.

## R22-K Implementation log — v0.49.0: splitting ui_modules.R, one provenance helper (F11, 2026-10-23)

**The split.** `ui_modules.R` (1,907 lines) was split by function with R's parse data, each function moving with the comment block above it:
- `ui_data.R` (456 lines): `dataUploadUI()`, the column mapping, Study Design, the cage-label question, the removal reasons, the data check and the preview;
- `ui_tumor_growth.R` (1,039 lines): `tumorGrowthUI()`;
- `ui_help.R` (348 lines): `helpUI()` and `citationUI()`;
- `ui_modules.R` (65 lines): the shared helpers, `tab_info()`, `help_tip()`, `plot_help()` and `ctrl_section()`.

The other tabs' UIs were already with their modules.

**Tests that read the UI's source** now read every UI file through `read_ui()`, or `ui_data.R` for the demo-dataset choices. The demo-dataset test skips when its text is not found, so a wrong file would have skipped it silently rather than failed it. The 52 tests in those files all run: none skip, none fail.

**`with_provenance(result, call_record, prep_steps, source_file, field)`** (`reproduce_script.R`) replaces the three assignments every run handler made for its R script:
- Tumor Growth, Survival, Synergy, Dose Response and Toxicity;
- the two Bayesian resume finalizers;
- Toxicity's background run.

It leaves a result with an error as it is, as the guarded handlers did; the two finalizers and the background run were unguarded, and an error result has no script either way.

**Docs.** ARCHITECTURE's tree and the dashboard README's file table list the new files.

**Verification (executed):** the full suite, Bayesian fits skipped: 761 tests, 0 failed. `R CMD check --no-manual --no-tests`: Status OK.

## R22-L Post-release fix — v0.49.1: animal keys shown as row names (user report, 2026-10-25)

**The report.** On production (0.49.0), the Growth Rates table's first, unlabelled column showed the internal animal key, e.g. "aPD1|||L|||3".

**The cause.** `tgs_compute_growth_rates()` fits each animal from `split()` by the composite key, then `do.call(rbind, ...)`. The rows take the list's names, the keys. The dashboard's `DT::datatable()` calls showed row names by default. This is the pattern R22.15 fixed in `tumor_doubling_time()`; it was not looked for elsewhere then.

**The scan.** Every data frame in every analysis result (136 tables, from 15 analyses on `master_synthetic_data`) was checked for row names. Keys appeared in three places:
- `growth_rates`, on the LME4 and AUC paths;
- `diagnostics$random_effects$intercepts`, whose rows were identified by the key alone;
- `cage_analysis$effects`, with names like "C07.Drug_A High".

`treatment_effects` had reordered row numbers (6, 1, 2, ...). The others hold the ANOVA's terms, which are meant to show, or the row numbers of a data subset.

**The fix:**
- **Growth rates** and **cage effects** reset their row names; the growth rate and its interval are unnamed.
- **Random effects** go through `me_key_columns()` (`utils_auc.R`), which turns key row names into Treatment, ID and Cage columns. The slopes are now unnamed and in the same row order.
- **Treatment effects** reset their row names after the reference is moved first.
- **The display rule.** `me_named_rows()`, the rule `print()` already uses, now counts row names as informative only when they are neither plain numbers nor keys.
- **`dt_table()`** (`helpers_format.R`) applies that rule. The 46 dashboard table calls that did not set row names use it, so they show none, except the ANOVA's terms.

**Tests** (`test-animal-keys-display.R`, 3):
- no LME4 or AUC result names a row by its key; growth rates have plain rows; the random effects have the animal as columns;
- the display rule: terms yes; numbers in any order, keys, and an empty table no;
- the Growth Rates table's first column is Treatment, with no key, while the ANOVA keeps its row-name column.

The header test fails on 0.49.0.

**Checked in a browser** on the Combo demo, as in the report: the table starts with Treatment, ID and Cage. The drill-down selects by position, so it is unaffected.

**Also in 0.49.1:**
- **The therapeutic window's `weight_loss_data`** drops its `MouseKey` column; Treatment, ID and Cage are its first columns.
- **A Bayesian fit killed while compiling** (second user report, 2026-10-25) now reads as running out of memory. The dashboard had shown the compiler's output, ending "g++: fatal error: Killed signal terminated program cc1plus".
  - **The change.** `translate_error()` recognises that output first. Tumor Growth's Bayesian failure path now translates its message, as Survival's did.
  - **The cause, on the server.** The kernel OOM-killed `cc1plus` twice in shiny-prod (14:58 and 14:59 UTC, at 2.9 GB of anonymous memory each), within its 3,840 MB limit. The main app process held 630 MB and the idle worker 500 MB. Throwaway containers from the staging image (0.49.0), compiling `bayesian_tumor_growth()`:

    | Flags | Limit | Result | Peak | Time |
    |---|---|---|---|---|
    | R's defaults (`-g -O2`) | 3,800 MB | killed | 3,800 MB | 271 s |
    | no `-g`, `-O2` | 3,800 MB | fitted | 3,312 MB | 169 s |
    | no `-g`, `-O2` | 3,200 MB | killed | 3,200 MB | 228 s |
    | no `-g`, `-O1` | 3,200 MB | fitted | 3,008 MB | 145 s |

    3,200 MB is production's budget for the worker and the compiler. The fix is in the server image and limits (sciOmicsVPS), not in this package.


**Verification (executed):** the full suite, Bayesian fits skipped: 765 tests, 0 failed. `R CMD check --no-manual --no-tests`: Status OK.

---

## Round 23 — the maintainer's manual review of the dashboard (2026-10-26)

**Source.** `docs/MANUAL_REVIEW_NOTES.md` (2026-10-26): 27 notes from using the dashboard, bugs and proposals, discussed with the maintainer on 2026-10-29. Each note is an item here, in the notes' order, with the decision taken. Three performance items came out of the discussion (R23.28–R23.30).

| Item | Note | Decision |
|---|---|---|
| R23.1 | mRECIST response analysis | Remove it entirely, the best-response waterfall included |
| R23.2 | Growth delay: statistics and a per-animal table | Add both: a log-rank test of time to the volume against the reference (Holm-adjusted), the specific growth delay, and each animal's time |
| R23.3 | A menu for the Stan backend | Remove it from the dashboard, which fits with rstan; the package keeps `backend =`. The image then needs no CmdStan |
| R23.4 | ANOVA tab after a Bayesian fit | Hide it |
| R23.5 | Posterior check tab | Move it into Diagnostics, in Tumor Growth and Survival |
| R23.6 | Pareto-k, treedepth, E-BFMI, Bayes R², PPC coverage, PSIS-LOO | Explain each where it is shown, and in Help |
| R23.7 | R-hat, Estimate, ESS in the posterior summary | As R23.6 |
| R23.8 | Per-mouse drill-down | Select several mice |
| R23.9 | "Extrapolation Points (plots only)" | Move it to the plot controls, beside "Show extrapolated curves/points" |
| R23.10 | "The first fit of a model compiles it ..." | Remove it from the sidebars and the progress messages; Help keeps it |
| R23.11 | AFT analysis | Add accelerated failure time models (Weibull, log-normal, log-logistic), reported as time ratios |
| R23.12 | No prior vs posterior plot in Bayesian Tumor Growth | A Posterior plot type, with an optional prior and an HDI band at a chosen level |
| R23.13 | Tab order differs between modules | One order: Info, Summary, results, Plots, Diagnostics, Download Results |
| R23.14 | Do downloaded plots keep the user's adjustments? | Check every module; fix any that do not |
| R23.15 | Download several analyses at once | Keep every run of the session; one export of any of them; a rerun with the same inputs reuses the stored result |
| R23.16 | Synergy estimand tooltip quotes simulation numbers | Remove the numbers |
| R23.17 | Synergy plot legend lacks the shading | Add it |
| R23.18 | Toxicity: Tumor Volume covariate ticked while tumour mass is subtracted | Unticked by default, and unavailable while the subtraction is on |
| R23.19 | Toxicity: ML estimation | Remove the choice from the dashboard (REML); the package keeps it |
| R23.20 | "Fit once" wording in progress messages | As R23.10 |
| R23.21 | Fixed vs random effects | Explain them in the Info tabs |
| R23.22 | p-values for the rate of weight change | Compare each arm's rate with the reference arm's (intervals, adjusted p-values), not each rate with zero |
| R23.23 | lower.CL / upper.CL without their level | Label every interval with its level |
| R23.24 | No arm crosses 20 % weight loss in the Weight demo | Make the combination arm severely toxic (3 of 5 animals past 20 %, removed there), the single agents mild |
| R23.25 | Synergy of toxicity | Deferred |
| R23.26 | Dose response: only linear and LOESS lines | Draw the fitted dose-response curve; choose among a fixed set of models (linear in log dose, Emax, 3- and 4-parameter log-logistic) by AIC, preferring the simplest within 2; no 4-parameter model with fewer than 5 doses |
| R23.27 | Retire staging.mouseexperiment.com; develop locally | Retired. The image is built and tested in CI (R23-A); `staging` becomes `development` |
| R23.28 | (discussion) CPUs for fits | Production's container gets 5 CPUs: the 4 chains keep 4 and the app process its own (sciOmicsVPS) |
| R23.29 | (discussion) Compiles after every restart | Proposed: keep compiled models on disk across restarts; to be tested first |
| R23.30 | (discussion) `-O1` slows sampling | Return to `-O2` (without `-g`) once production has 5.5 GB, if the CI fit gate passes |

**Measured for R23.24** (gross weight, each animal's lowest change from its first weighing, `weight_synthetic_data`): DMSO −1.9 % median, Drug A −2.4 %, Drug B −12.6 %, Drug A + B −18.8 % (worst −19.7 %). No animal reaches −20 %.

**Found for R23.14:** Tumor Growth's Download Results draws its plots from the same reactives as the Plots tab, styling included, so they carry the user's adjustments. The other modules are to be checked.

## R23-A Implementation log — v0.49.2: the server image is built and tested in CI (R23.27, 2026-10-29)

**Why.** The staging environment (staging.mouseexperiment.com) did three things: it ran the test suite against the exact image production would run, its "Staging deployed" status cleared a release PR for merging, and it let the maintainer click through a release on the server. Only the maintainer could sign in to it. It cost the server a 3.5 GB memory limit that, beside production's 4.5 GB, exceeded the host's 7.9 GB, and a 17-minute build and test on the server's cores for every push. It did not catch the out-of-memory failure of 2026-10-25: its gate compiled a one-line model, and its test suite skipped Bayesian fits.

**The change:**
- **`docker/Dockerfile`**, from sciOmicsVPS `docker/Dockerfile.shiny`. It installs the package from the build context instead of `install_github()`, and writes the `Remote*` fields that `install_github()` added: the R scripts' install line and `package_lock()` read them. The staging/production `BRANCH` argument is gone.
- **`.dockerignore`** keeps docs, review logs and the docker files out of the context, so that editing them does not rebuild the package layer.
- **The gate scripts** move too: `docker/shiny-gate.R` and `docker/shiny-gate-tests.R`.
- **`docker/shiny-gate-fit.R`** is new: a Bayesian tumour-growth fit at the dashboard's defaults (4 chains, 1,000 warmup, 500 draws, rstan), the call the dashboard's worker makes.
- **`.github/workflows/image.yaml`** builds the image for every pull request and every push to `development`, with the layers above the package cached, and runs four gates without a network:
  1. dependencies load, both Stan backends compile and sample, the UI builds;
  2. the fit, in a container limited to 4,608 MB with no swap: production's new 5,632 MB limit less the app's main process;
  3. the test suite inside the image, in 3 shards side by side, Bayesian fits skipped (R CMD check runs those);
  4. the page is served.
- **Branches.** `R-CMD-check.yaml` runs on pushes to `development` and `production`. CONTRIBUTING describes `development`, local runs and the release PR. The security link points at `production`.

**Executed:** `docker/shiny-gate-fit.R` on the working tree (a Mac, `load_all()`): fitted in 41 s, peak resident memory 2.66 GB.

**Still to do (the maintainer):** rename `staging` to `development` on GitHub, and require the `image` check on pull requests into `production`. **(sciOmicsVPS):** build from this Dockerfile, and remove staging.

## R23-B Implementation log — v0.50.0: the small items (R23.3–R23.10, R23.13, R23.16–R23.20, R23.23, 2026-10-29)

**R23.13, tab order.** Info, Summary, results, Plots, Diagnostics, Download Results, in every analysis tab:
- **Survival:** Risk Table moved before Plots, and Diagnostics after them.
- **Dose Response:** Model Results moved before Plots.
- **Power:** Info moved before Summary.
- **Tests:** the tabs of all six UIs are read from their HTML.

**R23.4, R23.5, R23.7, the Bayesian tabs:**
- **Tumor Growth.** A fixed "Posterior Summary" tab follows ANOVA. The server hides ANOVA and shows it when the selected or the fitted model is Bayesian (`hideTab()`/`showTab()`), and the reverse otherwise.
  - The tab explains every column with `posterior_summary_help()` (`helpers_bayes.R`): Estimate (the posterior mean; the old text said median), Est.Error, the 95 % credible interval, Rhat, Bulk_ESS and Tail_ESS, with their thresholds.
  - The ANOVA message pointed at the old tab; it now names Posterior Summary and Diagnostics.
- **The posterior predictive check** is part of the Bayesian Diagnostics panel in Tumor Growth and Survival. It used to be an appended tab, placed after Download Results.
- **Survival's Prior vs Posterior** is a fixed tab after Plots, shown only for the Bayesian model. It too was appended after Download Results.
- **No `appendTab()` remains** in either module.

**R23.3, R23.10, R23.20, the backend and the compile notes:**
- **The backend menus** (`tg_bayes_backend`, `surv_bayes_backend`) are removed, and the servers pass `backend = "rstan"`.
- **The image:** `docker/Dockerfile` drops cmdstanr and CmdStan, which took most of a cold build. `shiny-gate.R` compiles with rstan only.
- **The compile notes** under the MCMC settings, and the compile sentence in both progress windows, are removed.
- **Help and the Tumor Growth Info tab keep the explanation.** Their "about 20 s" is now "about two minutes on mouseexperiment.com, less on a fast computer": the server compiled in 118–142 s (sciOmicsVPS V3-T).

**R23.9, the extrapolation control.** `tg_extrapolation_points` and its note moved into the Plots tab, under "Show extrapolated curves/points", inside a `conditionalPanel` on that box. The input keeps its id, so the plots and the Bayesian parameters read it as before.

**R23.8, the drill-down.** The Growth Rates table allows multiple selection, and `drilldown_plot()` (`helpers_data.R`) draws the selected animals:
- **The drawing.** Each animal has its own colour, labelled with its growth rate, over its arm's mean (grey, dashed). There is one facet per arm when several arms are selected.
- **A cap.** At most 12 animals are drawn; the subtitle says how many more were left out.
- **One animal.** The old subtitle (rate and daily fold change) remains, and there is no legend.
- **Cage-mates that share an ear tag** stay apart, through `drilldown_rows()` (R20.D57).
- **The plot's height** grows with the selection.

**R23.16, R23.17, Synergy:**
- **The estimand tooltip** no longer quotes the simulation's 23- and 5-point errors.
- **The over-time plot's two ribbons** map `fill` to "Synergy (combination above Bliss)" and "Antagonism (combination below Bliss)", with a manual scale ordered after the lines. They had constant fills, so the legend listed only the lines.

**R23.18, R23.19, Toxicity:**
- **No covariate is ticked by default.** While "Subtract estimated tumor weight" is on, the server removes Tumor Volume from the choices and the note says why.
  - **Before,** Tumor Volume was ticked by default, and the backend silently dropped it (R20.D58).
  - **The observer** now reads the current selection with `isolate()`. Before, a cleared selection fell back to "volume".
- **The estimation-method radio buttons are removed.** The server passes REML, and the Info tab says so. `toxicity_analysis(estimation_method =)` is unchanged.

**R23.23, interval labels:**
- **`dt_table()`** relabels interval columns through `interval_col_labels()`, e.g. `lower.CL` → "Lower 95% CI", `CI_Adjusted_Lower` → "Lower 95% CI (adjusted)", `Lower_CrI` → "Lower 95% CrI". It uses DT's `c(new = "old")` form, so a row-name column does not shift the labels.
  - **The level** comes from the table's `conf_level` attribute, and is 95 % otherwise.
  - **Unchanged:** columns that already state a level, and tables given their own `colnames`.
- **The 31 direct `DT::datatable()` calls** in the modules now go through `dt_table()`. Those that did not set `rownames` now follow its row-name rule (R22-L).
- **The help text** names the columns as shown.

**Tests** (`test-r23-ui.R`, 8 tests, 85 expectations):
- tab order in six UIs;
- the Bayesian tabs, and the posterior summary's help;
- no backend menu or compile notes;
- the extrapolation control's place, and that it still drives its note;
- the drill-down with one, three, two-arm and 30 selected animals;
- the synergy plot's fill legend, from a test session;
- Toxicity's default covariates, note and estimation;
- interval labels with and without row names, at another level, and with explicit `colnames`;
- that every table goes through `dt_table()`.

## R23-C Implementation log — v0.51.0: explanations (R23.6, R23.21, 2026-10-29)

**R23.6, the Bayesian diagnostics.**
- **`bayes_diagnostics_help()`** (`helpers_bayes.R`) is a collapsible "What these diagnostics mean" block under the diagnostics panel, in Tumor Growth and Survival. For each term it says what it measures, its threshold, and what to do:
  - divergent transitions;
  - max-treedepth hits, an efficiency warning, not a validity one;
  - E-BFMI;
  - Bayes R², which counts the random effects as explained variation and is not a test;
  - PPC coverage;
  - PSIS-LOO, whose elpd_loo is meaningful only in comparison;
  - Pareto-k.
- **R-hat and ESS** were already explained above the MCMC table, and the posterior summary's columns in R23-B.

**R23.6, the influential observations.** The table told users to "investigate these mice individually" but listed only `Obs_Index`, a row number in the model's data.
- **`bayes_loo()`** takes `observations` and keeps them as a list-column, when their rows match the Pareto-k vector.
- **`bayesian_tumor_growth()`** builds them from the fitted model's data: the animal key split into Treatment, ID and Cage (Cage is left out without a cage column), the day, and the volume back-transformed.
- **`bayesian_survival()`** uses the complete rows of its analysis data (one per animal): Treatment, ID, Cage, Time and Event.
- **`bayes_influential_obs()`** puts these columns before `Obs_Index` and `Pareto_k`. A result from before 0.51.0, or one whose rows do not match, gives the index only, as before.
- **The caption** now says what the rows are and points to the explanation.

**R23.21, fixed and random effects.** `effects_help()` (`ui_modules.R`) is in the Info tabs of Tumor Growth (per animal) and Toxicity (per mouse). It covers fixed effects as the reported results, and random effects as each animal's (or cage's) departure from its arm, estimated as an SD. It also says why repeated measurements need random effects: without them p-values are too small, and without slopes, differences appear that are not there (R20.5).

**Also:** the Info tab showed both the LME4 and the Bayesian model as `... + (1 | ID)`. The default is random slopes per animal, `(Day | Animal)`.

**Tests** (`test-r23-explain.R`, 5 tests, 29 expectations):
- the help terms, and their place in both Diagnostics tabs;
- the influential table with observations, without them, and with mismatched rows;
- **a real Bayesian fit** (2 chains): `observations` has one row per Pareto-k, and every row's volume equals the data's at that animal and day;
- the Info tabs' effects help and formulas.

## R23-D Implementation log — v0.52.0: growth delay's statistics; mRECIST removed (R23.1, R23.2, 2026-10-29)

**R23.1, mRECIST removed (the maintainer's decision).**
- **Deleted:** `R/response_categories.R` and `R/plot_response_waterfall.R`, their exports and help pages, the `me_responses` result class, Tumor Growth's response tables, waterfall and controls, their three Download Results items, their R-script steps (`tg_endpoint_steps()` and `tg_plot_steps()` lose their arguments), and the README, Help and `docs/METHODS.md` text.
- **Renamed:** the tab "Response & Delay" is now "Growth Delay".
- **Kept:** the growth-rate waterfall on the Plots tab, which does not use the mRECIST categories.

**R23.2, growth delay's statistics.**
- **`growth_delay()`** adds to `delay_table`:
  - `P_Value`, from `survival::survdiff()` of each arm's times against the reference's (one degree of freedom), and `P_Adjusted`, corrected over the arms by `p_adjust_method` (holm, bonferroni, fdr or none; Holm by default);
  - `SGD`, T − C divided by the reference arm's doubling time, with `SGD_Lower` and `SGD_Upper`. The doubling time is the median of the reference animals' doubling times from `tumor_doubling_time()`, keyed by cage when there is one.
  - **It also returns** `doubling_time_reference` and `p_adjust_method`. `print()` reports both.
- **Its documentation** says the test treats animals as independent. The dashboard says so too, when the study design records cage randomisation.
- **A check on the master demo** (volume 1,000 mm³): four arms have the same log-rank p-value, 3.85 × 10⁻⁵. Every Vehicle tumour reached the volume (days 9.8–14.3) before any tumour in those arms, and the test uses ranks only. Drug_B overlaps (from day 12.8) and has its own.
- **The Growth Delay tab:**
  - **Settings:** the volume, the number of resamples, and the correction.
  - **The arms' table** adds the specific growth delay, its interval, and the raw and adjusted p.
  - **"Each animal"** lists each animal's day reached or last measured, and whether it reached the volume or was censored.
  - **The note** gives the reference's doubling time, and warns when whole cages were randomised.
- **Download Results** adds "Growth delay by animal". The R script prints `delay$per_animal` and passes the correction.

**Tests** (`test-endpoints.R`):
- the export and the tab are gone;
- **the log-rank p-values** equal `survdiff()`'s, with a separated arm significant and an overlapping one not;
- the Holm and "none" corrections;
- `doubling_time_reference` equals the median of `log(2) / rate`, and the SGD and its interval follow;
- **the tab:** headers, both downloads, and the R script reproducing the medians, intervals, adjusted p-values, SGD and per-animal times;
- **the display tables:** "not reached", dashes, p formatting, and the per-animal outcome.

`test-plot-code.R` and `test-result-classes.R` drop the waterfall and the mRECIST class.

## R23-E Implementation log — v0.53.0: the Weight demo's toxicity; the rates table (R23.22, R23.24, 2026-10-29)

**R23.24, the Weight demo.** `data-raw/weight_demo_toxicity.R` sets the drug arms' weights from each animal's first weight and a planned percentage change per date. It rounds to 0.1 g and writes the other values exactly as they were.
- **Drug A + B.**
  - **Past −20 %:** N and R cross on 11 March (−21 %, −22 %) and their 15 March rows are dropped, as for animals removed at a humane endpoint. L crosses on 15 March (−22 %).
  - **Short of it:** LR reaches −13 % and LL −16 %.
- **Drug B** loses 7.0–8.1 %, and **Drug A** 2.7–3.4 %.
- **DMSO** and the tumour volumes are unchanged.
- **The data:** 98 rows. `data/weight_synthetic_data.rda` is rebuilt by `data-raw/create_datasets.R`; the other two demo files are byte-identical. `inst/sample_data/` has the same CSV.
- **Measured** (gross weight, each animal's lowest change from its first weighing):

  | Arm | Worst | Median | Past −20 % |
  |---|---|---|---|
  | DMSO | −2.1 % | −1.9 % | 0 |
  | Drug A | −3.4 % | −3.1 % | 0 |
  | Drug B | −8.1 % | −7.7 % | 0 |
  | Drug A + B | −21.9 % | −21.0 % | 3 |

- **The docs:** `?weight_synthetic_data` describes the change. Its "Ear Tag" read "animal number 1 to 5"; the tags are the ear-punch codes N, L, R, LR and LL.

**R23.22, p-values for the rate of weight change.**
- **Already in place:** Model Results has compared each arm's rate with the reference's, with corrected p-values, since 0.30.0 (R20.44). This was the comparison recommended in the discussion.
- **The rates table** keeps no p-values. A rate against zero asks only whether an arm's weight changed, which growing mice do. It now says that the next table is the test (`rate_table_note()`).

**Tests:**
- **`test-r23-weight-demo.R`** checks the arms' worst losses, the two early exits and the 98 rows, and that the package data match the demo CSV. `weight_loss_threshold()` finds three events, all in the combination. It also checks the note.
- **`test-round21-study-design.R`** expected no animal past 20 %. It now expects the three, all in the combination.

## R23-F Implementation log — v0.54.0: accelerated failure time models (R23.11, 2026-10-29)

**Why.** Time ratios read more directly than hazard ratios ("the treatment lengthens the time to the endpoint 1.8-fold"), and the AFT model does not assume proportional hazards. When `cox.zph()` rejects them, the dashboard had no frequentist alternative. The Bayesian survival model is already an AFT model (Weibull or log-normal, brms).

**`aft_survival()`** (`R/aft_survival.R`, exported), one row per animal:
- **The model:** `survreg(Surv(Time, Event) ~ Treatment)`, with the reference first. `distribution = "auto"` fits the Weibull, log-normal and log-logistic and uses the lowest AIC. `distribution_comparison` lists each one's log-likelihood and AIC, and which was used.
- **`time_ratios`:** `exp(coefficient)`, with Wald limits at `conf_level`, the p-value, and `P_Adjusted` (`p_adjust_method`, Holm by default). It also gives each arm's N and events, and `Median_Predicted`, from `predict(type = "quantile", p = 0.5)`.
- **Arms with no events** are left out of the fit; their row has no ratio and a note. An infinite coefficient would otherwise be reported as a huge, meaningless number. A reference arm without events stops the fit.
- **`fitted_curves`:** each arm's `1 - psurvreg()` over 100 points to the last time.
- **Checks, as in the other survival functions:**
  - one row per animal (`validate_one_row_per_subject()`), and 0/1 events;
  - positive times, because the AFT model is fitted on log time;
  - `dose_column` (`me_arms_with_dose()`);
  - `randomisation_unit = "cage"` warns. The AFT model has no cage-level test; Cox has the permutation log-rank (R20.6).
- **The result class** is `me_aft`: `print()` shows the time ratios and the distributions.
- **`aft_fit_plot()`** (internal) draws each arm's Kaplan-Meier steps with the fitted curve, dashed.

**On the master demo** (events at 1,000 mm³): the log-normal has the lowest AIC (153.6, against 155.9 for the Weibull and 155.1 for the log-logistic). Two arms have no events. The fitted medians (Drug_A Low 19.2, Drug_A Mid 25.5, Drug_B 18.0 days) are close to Kaplan-Meier's (18, 25, 20), and the dashed curves follow the steps.

**The Survival tab:**
- **The sidebar:** "Accelerated Failure Time (AFT)" between Cox and Bayesian, with Distribution ("Best by AIC" by default) and the correction.
- **The run path:** it calls `aft_survival()` through `getExportedValue()`, with the same columns, dose and reference as Cox. The record is for the R script. `model_type_used = "aft"`.
- **Kept:** the Kaplan-Meier plot, the risk table and the summary's settings.
- **Model Results:** its own explanation, the model line, and the time ratios.
- **Diagnostics:** an AFT panel with the AIC table and the fit plot. The Cox panel now shows only for Cox (it showed for every non-Bayesian model).
- **The Cox proportional-hazards banner** suggests the AFT model when the global `cox.zph()` p is below 0.05.
- **Elsewhere:**
  - `surv_effects()` maps the time ratios to the forest plot (adjusted p) and the "Time ratios" download;
  - Download Results adds the AIC table and the fit plot;
  - `surv_script_bundle()` titles the script "Survival (AFT)" and prints both tables.

**Docs:** README, `docs/METHODS.md` (a new section) and Help.

**Tests** (`test-r23-aft.R`, 5 tests, 43 expectations):
- **On simulated Weibull data with a true time ratio of 2:**
  - the ratios, limits and p-values equal `survreg()`'s, and Holm's correction is applied;
  - the truth falls inside the interval, and an arm with ratio 1 is not significant;
  - the reference's predicted median is close to the true one;
  - the fitted curves fall, and the result prints.
- **On log-normal data,** "auto" picks the lowest AIC.
- **Edge cases:** an arm without events; a reference without events; two doses; cage randomisation; a repeated animal; a zero time.
- **The tab,** end to end: the table, the summary, the AIC table, the downloads, and an R script that reproduces the ratios and adjusted p.
- **The banner,** for p = 0.028 and p = 0.4.

## R23-G Implementation log — v0.55.0: posterior distributions with an HDI (R23.12, 2026-10-29)

**The note.** Bayesian Tumor Growth had no prior-vs-posterior plot. Its result built one, but the dashboard never showed it. Survival showed its own, fixed, in a separate tab. The maintainer asked for posterior plots among the plot types, with the prior optional and an HDI of the user's width.

**The package:**
- **`bayesian_tumor_growth()` and `bayesian_survival()`** keep `prior_posterior_data`, the treatment coefficients' prior and posterior draws (`bayes_prior_posterior_data()`), also with `plots = FALSE`. A drawn plot cannot change its interval or drop the prior; the draws can.
- **Readable labels.** The coefficients are labelled by arm through `bayes_term_labels()` (R22.13): "Drug_A Mid + Drug_B × Day" instead of brms's "Drug_AMidPDrug_B:Day". The existing `prior_posterior_plot` gains the same labels.
- **`posterior_hdi()`** (exported) gives each coefficient's HDI, the narrowest interval holding the probability (`me_hdi()`: sorted draws, the shortest window of ⌈p·n⌉ draws).
- **`plot_posterior()`** (exported), one panel per coefficient:
  - the posterior's density, with the HDI shaded and its limits in the panel title;
  - a dashed line at 0;
  - optionally, the prior's density over the posterior's range, ±25 % of it. A weakly informative prior spans many times that range, and drawn over its own range it flattened the posterior to a spike. Over this window it shows as the near-flat line it is.

**The dashboard:**
- **Tumor Growth's Plots** gains "Posterior Distributions (Bayesian)", with "Show the prior" (off) and "Highest-density interval (%)" (95). The plot carries the usual title and label overrides. Before a Bayesian fit, it says one is needed.
  - It has a plot download, a Download Results item, and a step in the R script: `p_posterior <- plot_posterior(result, show_prior = ..., hdi = ...)`.
- **Survival's Plots** gains the same plot type. Its "Prior vs Posterior" tab, its fixed plot's download, and the tab's show/hide observer from R23-B are removed. The Download Results item moves from diagnostics to plots, drawn as displayed.
- **Tab order:** after Plots come only Diagnostics and Download Results, in every module. `test-r23-ui.R` now requires exactly that.

**Docs:** `docs/BAYESIAN.md` and `docs/DIAGNOSTICS.md` say where each plot is now.

**Tests** (`test-r23-posterior.R`, 5 tests):
- **The HDI:** a normal gives ±1.96 at 95 %. An exponential's 90 % HDI starts at 0, is narrower than the equal-tailed interval, and holds 90 % of the draws. Out-of-range levels, unknown parameters and results from before 0.55.0 are errors.
- **The plot:** shading only inside the HDI, its limits in the titles, the prior layer on request and only over the posterior's range, and parameter selection.
- **A real fit:** its draws, readable labels, and the plot.
- **The UIs:** both plot selectors, no Prior vs Posterior tab, and the R-script step.
- **The Tumor Growth server:** the plot and its recorded call follow the HDI and prior inputs.

## R23-H Implementation log — v0.56.0: every plot in Download Results, styled (R23.14, 2026-10-29)

**The check (R23.14).** How each tab's Download Results draws its plots:

| Tab | Before | Settings kept | A plot never opened |
|---|---|---|---|
| Tumor Growth | reactives built from the inputs | yes | included |
| Survival | `km_plot_r()`, `surv_forest_plot_styled()`, and the posterior since R23-G | yes | included |
| Toxicity | `plots$traj()`, `plots$km()`, `tox_window_plot()` | yes | included |
| Drug Synergy | `current_syn_*_plot`, reactiveVals set when a plot renders | as last drawn | **missing** |
| Dose Response | `current_dr_scatter`, `current_dr_tgi`, the same | as last drawn | **missing** |
| Power | `current_ap_plot`, the same | as last drawn | **missing** |

Help told users to "open a plot once before downloading it". The README listed a plot never drawn as not available.

**The fix:**
- **The six renderers** (Synergy main, trend and TGI; Dose Response scatter and TGI; Power curves) are now reactives (`syn_main_plot_r()`, ...). A thin `renderPlot()` draws each one. Download Results and the per-plot download buttons call the same reactive, so every plot is built from the current settings when it is needed, whether or not it was shown.
- **The R script's Bliss-plot record** is still set as the main plot is built. Its script item now builds the plot first.
- **Two base-graphics fallbacks** (Dose Response's "TGI needs a control", Power's "curves not available") would have drawn into whatever device was open, including a download's PNG. They are now `message_plot()`, a ggplot flagged `plot_error`, which `shown_plot()` drops from the ZIP.
- **Drug Synergy's "TGI by arm" plot** exists only for the analysis over every evaluable day. It was offered for a single day too, and came out "not available". It is now offered only over time.
- **The items' descriptions and Help** describe the new behaviour.

**Tests** (`test-r23-plot-downloads.R`): Synergy (one day, then every day), Dose Response and Power each put their plots in the ZIP without any plot output being read first. The plots carry the set title; a single day offers no TGI plot; a message plot is not exported; Help has no "last shown" advice.

## R23-I Implementation log — v0.57.0: every run kept; several downloaded together; no refit (R23.15, 2026-10-29)

**The note.** Download Results offered only the tab's latest run, because a new run replaced the last. The maintainer asked to keep every run (decided 2026-10-29), and whether a rerun could use the stored result instead of computing again: yes.

**`R/run_history.R`:**
- **`history_modules()`.** For each of the six analysis tabs: its title, its navbar tab, the shared field with its result, and the other shared fields its run handler sets and its tabs read. These are Tumor Growth's plot data, columns, groups and reference; the groups of Survival and Toxicity; and Synergy's mode and plot inputs. Run-state fields (running flags, job ids) are not kept.
- **`history_save()`** runs from an observer on each tab's result.
  - **What it writes:** an RDS of the result and those fields, in a folder of the session's own (`tempfile()`, deleted when the session ends).
  - **Not saved:** failed runs, and runs that were themselves opened from the history (marked `me_history_id`).
  - **Two kinds of repeat:**
    - A run with the tab's latest fingerprint and a new call time is an identical rerun: it replaces the latest entry.
    - The same call time is the same run seen again. That happens when a download of several runs puts it back, or when the randomisation test completes it. Only its file is updated. Before this distinction, the browser check found that putting a run back redrew the table, and that cleared the user's selection.
- **`history_fingerprint()`** is `rlang::hash()` of the call record without its time: the function, the arguments and the data. Toxicity's two records are hashed together.
- **`history_restore()`** writes a run's fields back, then its result.
- **`history_export_zip()`** collects each selected run with the tab's own Download Results registration (`session$userData$dl_registry`, F4). It shows the run in its tab for the moment that takes, writes the items into a folder through `write_results_dir()`, and then gives the tab back what it showed. `write_results_dir()` is `write_results_zip()`'s body, split out. A top-level README lists the runs.
- **The Results tab** (`runHistoryUI()`, `run_history_server()`) is a table (run, analysis, model, time, reference, data rows) with Open in its tab, Download selected and Remove selected. It is always enabled, like Power Analysis.
- **The model labels** tell runs apart: the transform for LME4, the distribution for AFT, and Cox vs Cox (Firth) vs log-rank.

**No refit for the same Bayesian fit.**
- **The check.** `launch_tg_bayes_job()` and `launch_surv_bayes_job()` build the call record before the progress window, and look it up with `history_find()`. The fingerprint of the call they are about to launch equals the saved result's, because the saved `call_record` is that same record.
- **A hit** restores the saved run, clears the running flag, and notes that the fit was not refitted. The package's seed is fixed (42), so a refit would give the same draws.
- **Frequentist runs** take seconds and are refitted. An identical one replaces the latest entry.

**Help:** a Results section.

**Tests** (`test-r23-run-history.R`, 4 tests, 37 expectations):
- **The fingerprint** ignores the time, and changes with an argument or a data row.
- **Saving:** runs are saved, an identical run replaces the latest, and failures are skipped. The table lists the runs.
- **Opening** brings back the result and its plot data, and adds no entry. Lookup by fingerprint works.
- **Downloading two runs** gives two folders, each with its own table. The tab gets its run back, and the list, its times and the change counter are untouched.
- **Removing** deletes the run's file.
- **The source:** both Bayesian launches look in the history before launching a job.

**Checked in a browser** (shinytest2, the All Features demo):
- Two Tumor Growth runs (log, sqrt) and a Cox run are listed as "LME4 mixed model, log", "LME4 mixed model, sqrt" and "Cox (Firth)", with reference "Vehicle 0" and the data rows.
- Downloading the two Tumor Growth runs gave two complete folders, with tables, plots, diagnostics, data and `analysis.R`.
- Opening run 1 switched to Tumor Growth, showing "Transformation: log".

## R23-J Implementation log — v0.58.0: which dose-response curve (R23.26, 2026-10-29)

**The note.** The analysis fitted a linear trend and a 4-parameter log-logistic (a 5-parameter one with 6 or more doses), but the plot offered only linear and LOESS lines, and nothing said which curve described the data best. The recommendation the maintainer accepted: draw the fitted curve, compare a small fixed set of curves by AIC, prefer the simplest close to the best, and leave out the 4-parameter curve with fewer than 5 doses.

**A finding: the AIC comparison was valid all along.** `try_nonlinear_models()` and the Info tab said that AIC from `stats::lm` and `drc::drm` "are not on the same scale" ("drc omits the log(2π) constant and estimates a separate variance parameter"). Checked on simulated data:
- both `logLik()` values equal the full Gaussian log-likelihood, −n/2 · (log(2π·RSS/n) + 1), computed from each model's residuals;
- both count the variance in `df` (5 for LL.4, 3 for a straight line).

Their AIC are comparable on the same data, which is what `drc::mselect(linreg = TRUE)` assumes. The comment, the note in the result (`aic_comparison_note`) and the Info text are corrected.

**`dr_model_selection()`** (`dose_response_statistics.R`), called from `try_nonlinear_models()` on the data the log-logistic curves are fitted to (dose 0 replaced as before):
- **The candidates:**
  - **Linear:** `lm`.
  - **Emax:** `LL.4(fixed = c(1, NA, NA, NA))`, with the lower limit ≥ 0.
  - **3PL:** `LL.3()`, which falls to 0.
  - **4PL:** `LL.4()` with the lower limit ≥ 0, only with at least 5 dose levels.
  - **5PL:** when it was fitted (at least 6 levels, as before).
- **The table** gives Model, Parameters (the curve's, without the variance), LogLik, AIC, Delta_AIC, ED50 (`drc::ED`; NA for the line) and Selected.
- **The rule:** the fewest parameters among the curves within 2 AIC of the lowest, then the lower AIC.
- **The selected curve's fitted values** at 200 doses form `selected_curve`.
- **The existing outputs** (the 4PL's EC50 with its interval, Hill slope, limits, `dr_model`) are unchanged.

**On the master demo** (Drug_A at three doses plus Vehicle: 4 dose levels), the 4PL is left out. Emax and 3PL tie on parameters, and the 3PL has the lower AIC (by 0.03), so it is selected. The line is 47.8 AIC worse.

**The Dose Response tab:**
- **Model Results** has a "Which dose-response curve" table with its explanation. Summary lists the candidates and marks the selected one.
- **The scatter's trend line** defaults to "Selected dose-response curve", drawn from `selected_curve`. Linear and LOESS remain; without a selected curve it falls back to the line.
- **Download Results** adds the comparison as `tables/dose_response_models.csv`, and the R script prints it.
- **The Info tab's "AIC / BIC note"** is now "Which curve".

**Docs:** `docs/METHODS.md` describes the selection.

**Tests** (`test-r23-dose-models.R`, 4 tests, 29 expectations):
- **The log-likelihoods** equal the Gaussian formula, with their df.
- **The candidates on six doses:** all four are fitted, and the 4PL's ED50 is within a factor of 2 of the true 10. The rule picks the simplest within 2. A sigmoid truth puts the line more than 10 AIC behind. Four doses give no 4PL, and a straight-line truth selects the line.
- **The result** on the demo.
- **The tab:** its table, its summary, the selected curve as the default trend line (and a smooth when Linear is chosen), the CSV and the script's print.

## Round 23 status (2026-10-29)

| Item | Status | Where |
|---|---|---|
| R23.1 mRECIST removed | ✅ 0.52.0 | R23-D, PR #39 |
| R23.2 Growth delay statistics, per-animal table | ✅ 0.52.0 | R23-D, PR #39 |
| R23.3 No Stan backend menu; no CmdStan in the image | ✅ 0.50.0 | R23-B, PR #37 |
| R23.4 No ANOVA tab after a Bayesian fit | ✅ 0.50.0 | R23-B, PR #37 |
| R23.5 Posterior check in Diagnostics | ✅ 0.50.0 | R23-B, PR #37 |
| R23.6 The Bayesian diagnostics explained; influential observations named | ✅ 0.51.0 | R23-C, PR #38 |
| R23.7 The posterior summary's columns explained | ✅ 0.50.0 | R23-B, PR #37 |
| R23.8 Several mice in the drill-down | ✅ 0.50.0 | R23-B, PR #37 |
| R23.9 Extrapolation points in the plot controls | ✅ 0.50.0 | R23-B, PR #37 |
| R23.10 No compile note in the sidebars | ✅ 0.50.0 | R23-B, PR #37 |
| R23.11 AFT models | ✅ 0.54.0 | R23-F, PR #41 |
| R23.12 Posterior plots with the prior and an HDI | ✅ 0.55.0 | R23-G, PR #42 |
| R23.13 One tab order | ✅ 0.50.0 (0.55.0 for Survival's Prior vs Posterior) | R23-B, R23-G |
| R23.14 Downloaded plots keep their settings | ✅ 0.56.0 (Synergy, Dose Response, Power) | R23-H, PR #43 |
| R23.15 Every run kept; several downloaded; no refit | ✅ 0.57.0 | R23-I, PR #44 |
| R23.16 No simulation figures in the Synergy tooltip | ✅ 0.50.0 | R23-B, PR #37 |
| R23.17 The Synergy shading in the legend | ✅ 0.50.0 | R23-B, PR #37 |
| R23.18 No Tumor Volume covariate while tumour mass is subtracted | ✅ 0.50.0 | R23-B, PR #37 |
| R23.19 No ML in Toxicity | ✅ 0.50.0 | R23-B, PR #37 |
| R23.20 No "fit once" wording in the progress window | ✅ 0.50.0 | R23-B, PR #37 |
| R23.21 Fixed and random effects explained | ✅ 0.51.0 | R23-C, PR #38 |
| R23.22 p-values for the rate of weight change | ✅ 0.53.0 (the comparison existed since 0.30.0; the table now points to it) | R23-E, PR #40 |
| R23.23 Intervals labelled with their level | ✅ 0.50.0 | R23-B, PR #37 |
| R23.24 The Weight demo shows toxicity | ✅ 0.53.0 | R23-E, PR #40 |
| R23.25 Synergy of toxicity | Deferred (the maintainer's decision) | — |
| R23.26 Which dose-response curve | ✅ 0.58.0 | R23-J |
| R23.27 Staging retired; the image tested in CI | ✅ 0.49.2 (this repository); the server's side is sciOmicsVPS #24, rolled out after `release/0.49.2` | R23-A, PR #36 |
| R23.28 5 CPUs for production | In sciOmicsVPS #24 | — |
| R23.29 Compiled models kept across restarts | ✅ 0.59.0 (approved 2026-10-29; the reload check passed first) | R23-K |
| R23.30 `-O2` once production has 5.5 GB | ✅ 0.59.1 (approved 2026-10-30, on the measurements in R23-L) | R23-L |

**Open for the maintainer:**
- Merge the stack in order, starting with #36. After #36, rename `staging` to `development`, and require the `image` check on pull requests into `production`.
- Release `release/0.49.2` to production; then sciOmicsVPS #24 can be rolled out (each server command with approval).
- Whether to prototype R23.29.

## R23-K Implementation log — v0.59.0: compiled models kept on disk (R23.29, 2026-10-30)

**Why.** The compiled-model cache (R20.78) lives in the R process: on the server, the dashboard's background worker. It was lost whenever a fit was cancelled (the worker restarts), the container restarted, or a release was deployed (the container is recreated). The next fit of each structure then compiled again: about two minutes, and a 3 GB memory peak (sciOmicsVPS V3-T).

**The check first** (approved by the maintainer as a prototype, 2026-10-29):
- **Process A** fitted `bayesian_tumor_growth()` (2 chains) and saved its cache entry with `saveRDS()`: the brmsfit without draws, holding the compiled rstan model. The entry was 3.5 MB.
- **Process B** was a fresh R process. It loaded the entry into `.me_model_cache`, emptied `PATH` so that no compiler could run, and fitted again.
- **The result:** "reused from an earlier fit" in 9 s against 36 s, with an identical posterior summary.

**The change** (`utils_bayes.R`):
- **`me_model_cache_dir()`.** It reads `options(mouseExperiment.model_cache_dir)` or the environment variable `MOUSEEXPERIMENT_MODEL_CACHE`. It is off by default: CRAN does not allow writing to a user's directories unasked, and the docs point users to `tools::R_user_dir()`. The directory must be writable.
- **The cache key.** It adds `me_model_build_env()`: R's version and platform, the versions of brms, rstan, StanHeaders, Rcpp, RcppEigen, RcppParallel and BH, and the compiler flags (`R_MAKEVARS_USER` and `~/.R/Makevars`).
  - A compiled model is native code. Loaded under other library versions it could crash the process rather than fail, so it must never be reused there.
  - A change of flags (such as R23.30's `-O2`) also gives fresh compiles.
- **`me_brm()`, on a miss in the session's cache:**
  - it looks on disk, rstan only (a cmdstanr model points to an executable in a temporary folder that the process takes with it);
  - an entry that cannot be read, or whose `update()` fails, is deleted, and the model is compiled again;
  - a new compile is written with an atomic rename, so another process reads a whole file or none;
  - the cache keeps the 40 most recently used (`mouseExperiment.model_cache_disk_size`).
- **`clear_compiled_model_cache(disk = TRUE)`** also empties the disk cache. Its help documents the disk cache, including that the directory should be writable only by its user, since cached models are R objects.

**The image** (`docker/Dockerfile`): `ENV MOUSEEXPERIMENT_MODEL_CACHE=/var/cache/mouseexperiment/models`, a directory owned by shiny. On the server a named volume is mounted there (sciOmicsVPS), so the models survive deploys. A first mount copies in the image's empty, shiny-owned directory.

**CI** (`image.yaml`): Gate 2 now writes its model to a volume. Gate 2b runs the same fit in a new container on that volume, with `REQUIRE_REUSE=true`; `shiny-gate-fit.R` stops if the model was not reused. This proves on Linux, in the server image, what the check showed on the Mac.

**Help and the Info tab** say that on mouseexperiment.com models are compiled once per structure, and point local users to `?clear_compiled_model_cache`.

**Tests** (`test-r23-model-cache.R`):
- the cache is off by default, and the option takes precedence over the environment variable;
- the key changes with the compiler flags;
- write, read, an unreadable file deleted, and pruning to size;
- `clear_compiled_model_cache(disk = TRUE)`;
- **a real fit compiles and writes, the session's cache is emptied, and the next fit reuses the model from disk with an identical posterior summary;**
- the image and CI wiring.

## R23-L Implementation log — v0.59.1: Stan models compiled at `-O2` (R23.30, 2026-10-30)

**Why.** `-O1` was chosen on 2026-10-25 (sciOmicsVPS V3-T), when a compile had 3,200 MB beside the app and `-O2` was killed there. Two things have changed. Production has 5,632 MB (V3-U), and the fit gate's budget is 4,608 MB. And a model now compiles once (R23.29), while the cost of slower sampling comes with every fit.

**The measurement.** A throwaway workflow (branch `experiment/r23-30-flags`, commit 02fa869, Actions run 41057238052; the branch is deleted) ran the fit gate's fit in the server image, within 4,608 MB. Two runners each fitted each level in two rounds, the second in reverse order: a compile on a fresh volume, then two fits reusing the model. All 36 fits finished. The levels are compared on one runner at a time, because GitHub's runners differ: the same reusing fit has taken from 36 to 80 s.

| Flags (no `-g`) | Reusing fit, runner A (Xeon 6973P) | Reusing fit, runner B (EPYC 9V45) | Compile alone (compiling fit less reusing fit) | Compile peak |
|---|---|---|---|---|
| `-O1` | 41.2 s (40.9–41.4) | 38.8 s (37.8–39.5) | 27 s | 3,008 MB |
| `-O2` | 37.6 s (37.0–38.0), −8.7 % | 37.1 s (36.7–37.4), −4.4 % | 34 s, 38 s | 3,218 MB |
| `-O3` | 39.7 s (39.2–40.3), −3.6 % | 37.8 s (37.4–38.3), −2.5 % | 37 s, 40 s | 3,314 MB |

- **`-O2` against `-O1`:** the ranges do not overlap on either runner. The extra compile is paid back after 2 to 6 fits of the same model.
- **`-O3`:** slower than `-O2` on both runners, with a longer compile and a higher peak.
- **The server:** not measured here. V3-T's single fits there gave 62 s of sampling at `-O2` and 71 s at `-O1`. A reusing fit's time also holds what is not sampling, so a longer fit should gain more than these percentages.

**A first run measured nothing** (Actions run 41053623853). `R CMD config` reads `R_MAKEVARS_USER`, which the image sets to its own file, so it reported `-O1` as R's flags and the workflow's rewrite of `-O2` matched nothing: all 36 fits compiled at `-O1`. The identical peaks gave it away, and the printed flags confirmed it. The second run read R's flags with `env -u R_MAKEVARS_USER`, and stopped a fit unless its level was in use. The Dockerfile is not affected: it reads `R CMD config` before it sets `R_MAKEVARS_USER`.

**The change** (`docker/Dockerfile`): `Makevars.runtime` keeps R's flags without `-g`, so it no longer rewrites the level. The image's fit gate, within 4,608 MB, stays the check on memory.

**After the deploy:** the cache's key includes the flags, so each model compiles once more; the volume was created on 2026-10-30, so little is lost. sciOmicsVPS's "3.0 GB" figures are updated separately.

**Tests** (`test-r23-model-cache.R`): the image's flags are no longer rewritten to another level.

## Round 24 — the maintainer's second manual review, and the first GitHub issues (2026-12-02)

**Source.** Six notes dated 2026-10-30 in `docs/MANUAL_REVIEW_NOTES.md`, from using the dashboard on the Weight demo, and the two open GitHub issues, #51 and #52. Discussed with the maintainer on 2026-12-02; each is an item here, in that order, with the decision taken.

| Item | Note | Decision |
|---|---|---|
| R24.1 | The randomisation test's "asymptotic p-value is more than 100× smaller" warning | Keep the warning; say in plain words what the two p-values are and why they differ |
| R24.2 | What the randomisation test is for; what about group differences? | It tests one thing, whether the arms' trajectories differ at all (treatment × time). Add each arm against the reference: only those two arms' animals permuted, Holm-adjusted, in a table under the overall test, in the R script and the downloads |
| R24.3 | Two warnings on the Weight demo: volumes near the zero floor; every arm's cage labels from one set | The cage warning was a bug: without a cage column the analysis fills a placeholder cage "1", then warned that every arm shares it. Fixed, and the placeholder's "1" no longer shows as a Cage column. The zero-floor warning was right: the demo's tumours started at 0.6 mm³. Its volumes now start near 100 mm³ |
| R24.4 | The reference group not showing in Growth Rates | Not reproduced: after an LME4 run on the Weight, Combo, Dose Levels and All Features demos the reference arm is in both the Growth Rates table and its plot. The maintainer rechecks it later |
| R24.5 | Growth Delay recomputes whenever a setting changes; better as an analysis type | An analysis type, "Growth delay (time to volume)", in Tumor Growth's Statistical Model menu, run with Run Analysis: its settings in the sidebar, its own tabs (with a Kaplan-Meier plot of time to the volume), Download Results, the R script and run history |
| R24.6 | Body Weight Trajectory needs a y-axis range | Every dashboard plot with a continuous y-axis gets "Y-axis from / to" in its Scaling section, through `style_plot(y_limits =)`, so the R script reproduces it; data outside the range are kept (zoom, not filter) |
| R24.7 | Issue #51: a downloadable data template, and best practices for data collection | A "Download data template" button on Data Upload: one CSV with every column the dashboard reads, required first, a few example animals; `data_template()` in the package; a Help section on collecting and recording data, linked from Data Upload |
| R24.8 | Issue #52: a "Beta" label on the splash | A "Beta" badge beside the name in the navigation bar, and in the start-up Disclaimer's title, with one sentence: features and results may still change |

**The plan.** One pull request each, stacked as in Round 23, in this order: R24-A (0.60.0: R24.1, R24.3, R24.8), R24-B (0.61.0: R24.2), R24-C (0.62.0: R24.6), R24-D (0.63.0: R24.5), R24-E (0.64.0: R24.7).

### R24-0 Corrections to earlier rounds

| Earlier entry | Correction |
|---|---|
| Round 23 status, "Open for the maintainer" | **All done.** The stack (#36–#45) was merged on 2026-10-29 and `staging` renamed `development`; the `image` and `R-CMD-check` checks are required on `production`; 0.58.0 was released and sciOmicsVPS #24 rolled out that night; R23.29 was prototyped and shipped in 0.59.0 (R23-K). |
| Round 23 status, R23.28 "In sciOmicsVPS #24" | **Done:** production has had 5 CPUs since #24's rollout (sciOmicsVPS V3-U, 2026-10-29). |
| R23-K "the entry is 3.5 MB" | On the Mac. On the server, the first model written to the volume was 1.8 MB (2026-10-30). |

## R24-A Implementation log — v0.60.0: the Weight demo's warnings, the randomisation test's words, "Beta" (R24.1, R24.3, R24.8, 2026-12-02)

**R24.3, the cage warning (a bug since 0.41.0).**
- **Why.** Without a cage column, `tumor_growth_statistics()` gives every animal the placeholder cage `"1"`, so that the animal key and the cage code need no special case. R22.3's check for reused cage labels (0.41.0) then ran on the placeholder: every arm's labels were the one label `"1"`, so every study without cages was told its cage labels "come from one set". The Weight demo has no cage column.
- **The fix.** `tumor_growth_statistics()` checks the labels only when the data have a cage column. The placeholder's `"1"` also no longer appears as a `Cage` column in `growth_rates` (the Growth Rates table showed it) or in the AUC path's per-animal table; `bayesian_tumor_growth()`'s fallback growth rates likewise. The other analyses already skipped the check without cages (`bayesian_tumor_growth()` and `bayesian_survival()` check only a real cage column; `survival_statistics()`, `analyze_body_weight()` and the randomisation test get no placeholder).

**R24.3, the Weight demo's volumes.**
- **Why.** The warning that the median volume (5.42) is close to the zero floor (2 mm³) was right. The demo's tumours started at 0.6 mm³ (the day-0 median) and grew 780-fold in two weeks, to 486 mm³ in DMSO. No study enrols tumours that small, and half of all the volumes were below 5.4 mm³, within a few units of the floor.
- **The change** (`data-raw/weight_demo_volumes.R`). Each volume becomes 100 × (volume / 0.625)^0.35, to 0.1 mm³. The day-0 median is 100 mm³; DMSO's day-14 median is 1,177 mm³, a doubling time of about 4 days. A power of the old volume keeps each animal's curve, the arms' order and the scatter between animals; every growth rate on the log scale is multiplied by 0.35. The weights are unchanged.
- **Measured** (day-14 medians, mm³): DMSO 1,177, Drug A 1,216, Drug B 690, Drug A + B 203. LME4 on the demo now gives no warning.
- **Toxicity, with tumour mass removed** (the dashboard's default, 1 mg/mm³), each animal's worst net change, median by arm: DMSO −7.3 % (was −5.5 %), Drug A −8.4 % (−7.1 %), Drug B −10.6 % (−8.6 %), Drug A + B −21.5 % (−21.0 %). The larger tumours weigh more; the same three combination animals, and only they, cross 20 % (R23.24 holds).

**R24.1, the randomisation test's warning.** The status line reads "Randomisation p = … The model's p-value for the same question (likelihood-ratio test) = …", and when the two differ by more than 100-fold: "The model's p-value rests on an approximation that holds only with many animals per arm; with groups this small it comes out too small. The randomisation p-value makes no such approximation: report it." The test itself is unchanged.

**R24.8, "Beta" (issue #52).** `beta_badge()`, a small amber "Beta" pill, beside "mouseExperiment" in the navigation bar and in the Disclaimer's title. The Disclaimer opens with "mouseExperiment is in beta. Its features, defaults and results may still change between releases, so note the version you used: it is under About and in every download." The browser tab's title stays "mouseExperiment" (`windowTitle`), which `navbarPage()` would otherwise build from the brand's text, "Beta" included.

**Tests** (`test-r24-fixes.R`): no cage warning and no `Cage` column without cages, in the LME4 and AUC paths, while reused real labels still warn; the demo's volumes (day-0 and day-14 medians, the arms' order, no zero-floor warning, the CSV and the dataset identical); the new warning rendered from a result; the badge in the navigation bar and the Disclaimer. `test-round21-background.R` now expects the status line's new wording. Full suite: 3,112 passed, 0 failed, 1 skipped (brms is installed, so its missing-package path cannot run).

## R24-B Implementation log — v0.61.0: each arm against the reference in the randomisation test (R24.2, 2026-12-02)

**What the test answers.** The randomisation test (H.3) relabels the animals' (or cages') treatments and refits the model each time, so it asks one question: does any arm grow differently from the others (the treatment × time interaction)? A small p-value says at least one does; it does not say which. The dashboard now says so above the result.

**Each arm against the reference.** `trajectory_permutation_test(reference_group =)`, with more than two arms, repeats the test for each other arm on only that arm's and the reference's units (`me_perm_by_arm()`). Relabelling those two arms' units is valid under the null that the two grow alike, whatever the other arms do; the statistic is the same likelihood ratio, now for a single slope difference. The rows are returned as `$by_arm`: the units in each arm, the statistic, the p-value, the Holm-adjusted p-value over the arms, the model's (chi-square) p-value for the same question, the smallest attainable p-value, whether the assignments were enumerated, and a note. Holm holds whatever the dependence between the tests, which share the reference's animals. `tumor_growth_statistics()` passes its reference, so the dashboard's run and the R script get the rows with no new argument. With two arms there is no table: the overall test is that arm's test.
- **Resolution.** Each arm's test is a small design: five animals against five have 252 assignments, so p ≥ 2/252 = 0.008; two cages against two have 6, so p ≥ 1/3. The per-arm runs' own resolution warnings become the rows' `Min_Attainable_P` and a note ("p < 0.05 cannot be reached with these cages"), with one warning naming the arms instead of one per arm. An arm that cannot be tested (two units in all) gets a row without a p-value, a note, and a warning; the other arms are still tested.
- **The seed.** Each arm's test uses the run's `perm_spec()` seed, so the result repeats exactly, and the R script reproduces it (the round-trip test compares `$by_arm`).

**On the dashboard.** Under the overall result, "Each arm against <reference>": a table of the arm, the randomisation p, the Holm-adjusted p (bold below 0.05), the model's p, the smallest attainable p and the units (arm + reference), with a Note column when a row has one. Download Results has a "Randomisation test" table, the overall test then each arm (`me_perm_table()`), in the ZIP and the report; the overall test was not in the downloads before. The R script prints `perm$by_arm` after the overall result. The sidebar's help tip and Help → Tumor Growth say what each test answers.

**Cost.** Each arm's test refits the models as often as the overall test, on a third to a half of the animals; small arms are enumerated, which is cheaper. Measured on the Mac at the dashboard's 999 permutations: the Weight demo (4 arms of 5, each arm's test enumerated: 126 relabellings) 11 s → 16 s; the All Features demo (6 arms of 8, each arm's test sampled) 14 s → 71 s. The test runs on the background worker (R20.D6), so nothing waits on it but its own table. If six-arm studies find it too slow, a sidebar checkbox can turn the per-arm tests off.

**Seen on the Weight demo.** Drug A against DMSO gives randomisation p = 0.040 (Holm 0.040) while the model's p is 0.60. That is the demo's data, not the test: within each arm its animals grow at the same rate to within 2 % (DMSO and Drug A: 0.166–0.169 per day on the log scale), and Drug A's are slightly faster, so its labelling ranks fifth of the 126 relabellings. The model's p-value instead weighs the slope difference (0.0014 per day) against the scatter about each animal's straight line (SD 0.046 on the log scale), which here is not measurement noise but the same bend in every animal's curve, so it hides the difference. Real animals vary far more between each other. R24.3 did not cause it: a power of the volumes multiplies every rate by the same factor. Open for the maintainer: give the Weight demo realistic between-animal variation in growth rate.

**Tests** (`test-r24-perm-arms.R`, and the round trip in `test-reproduce-script.R`): each arm's row equals the test run on those two arms alone; Holm over the rows; exact enumeration and its floor (2/70 for four against four); the overall test unchanged by the reference; the rows in the treatment's level order; a reference that is not an arm; no table with two arms; the cage level's floor noted per row and warned once; an arm that cannot be tested; `tumor_growth_statistics()`'s rows, `print()` and `summary()`; the download table; the dashboard's table and wording, and their absence for a result without rows; the R script's lines, and the script's `$by_arm` equal to the dashboard's. Full suite: 3,170 passed, 0 failed, 1 skipped (brms installed).

## R24-C Implementation log — v0.62.0: a y-axis range on the dashboard's plots (R24.6, 2026-12-02)

**`style_plot(y_limits =)`.** Two numbers, the y range shown, through `coord_cartesian()`: a zoom, so the data outside are kept and every geom still sees them (a line leaving the range is drawn to the edge, not broken). Either end may be `NA`, which leaves it to the data; `x_limits` now allows that too (it was ignored unless both ends were finite). Both ranges go into one coordinate system, since a second `coord_cartesian()` replaces the first, and an axis not given keeps the range the plot already had: survminer zooms the x axis of its Kaplan-Meier curves the same way, and a y range must not undo the dashboard's "X-axis start". With `y_scale = "log10"` the range is on the data's scale, so a bound of 0 or below is dropped with a warning (the log has no 0). A malformed range (one number, text, `Inf`, the ends reversed) is an error.

**On the dashboard.** "Y-axis range" with "from" and "to" boxes (`y_range_inputs()`), under one label so the boxes line up in the narrow options panel, with a help tip saying nothing is removed. Each plot has its own pair, shown with that plot, because their units differ (mm³, log-volume per day, % per day, g, proportion, % TGI). A blank end is open; while the ends are the wrong way round, as when a number is being typed, the plot keeps its own range; the values are debounced (0.6 s) so a number being typed does not redraw at every digit; on Tumor Growth's log10 growth curves a "from" of 0 or below means the bottom of the data. Where the plots are:
- **Tumor Growth** (Scaling): growth curves, growth rates, AUC (a range replaces the automatic one), waterfall.
- **Survival** (Scaling): the Kaplan-Meier curves.
- **Toxicity** (Scaling): the body-weight trajectory (the note that started R24.6), the weight-loss Kaplan-Meier curves, the therapeutic window.
- **Dose Response** and **Drug Synergy** have no Scaling section; the boxes are in Options: volume and TGI against dose; the Bliss plot, the synergy-over-time plot and the TGI plot.
- **Not given a range:** the forest plots (their y axis is the arms), the posterior plots (densities, each panel on its own scale), the Growth Rates tab's drill-down (one panel per arm), the diagnostics, and Power Analysis (power, fixed at 0–100 %, with no options panel).

The ranges reach every copy of a plot: the plot itself, its download, Download Results and the report. In the R script, which redraws two plots (F9), the growth curves' and the single-day Bliss plot's `style_plot()` calls carry `y_limits`.

**Fixed on the way.** Drug Synergy's synergy-over-time plot set `ylim(0, 100)`, a scale limit, which dropped TGIs below 0 or above 100 % and broke the lines and the shading at those days (R20.D29 had fixed the same in the over-time Bliss plot, but zoomed to an upper bound of 100). Both now zoom to 0–100 % widened to the data (`syn_tgi_view()`), and a range typed in replaces it.

**Tests** (`test-r24-y-axis.R`): the zoom keeps every point and adds the usual margin; an open end follows the data; nothing set leaves the plot as it was; x and y in one coordinate system, and a range not given kept (as survminer's); a later range replaces an earlier one; the log10 bound dropped with a warning; the errors; the inputs' values (blank, open, reversed, log); every plot's inputs present in its tab, and none for the forest or posterior plots; Tumor Growth's four plots zoomed through the module, and the downloaded script's growth curves with the same `y_limits` and the dashboard's x range; the body-weight trajectory and its Kaplan-Meier curves zoomed, with every point kept; the synergy view's default range. Seen on the dashboard (shinytest2, the Weight demo): the body-weight trajectory at 15–25 g, with the two boxes side by side. Full suite: 3,237 passed, 0 failed, 2 skipped: brms is installed, so its missing-package path cannot run; and this file's synergy check, which reads a source file and skipped because the Tumor Growth test before it had changed the working directory inside `testServer()`, where its `on.exit()` did not restore it. It now uses `withr::with_dir()`, and the file runs all 68 expectations.

## R24-D Implementation log — v0.63.0: growth delay as an analysis type (R24.5, 2026-12-02)

**Why.** The Growth Delay tab computed the delay from the data of whichever model run was on screen, so it needed a model run first. It also recomputed at every change of its three settings, which were on the tab. The maintainer's note asked for a button to run it, or better, an analysis type.

**The analysis type.** "Growth delay (time to volume)" is the fourth choice under Statistical Model.
- **The sidebar.** It has the three settings, moved from the tab: Time to volume, Interval resamples, and the correction of the log-rank p-values.
  - Hidden for it: the models' post-hoc comparisons, the randomisation test, the correction, and the necrotic handling. The delay uses no model and no necrotic flag.
  - The transform, cage and random-effects settings were already shown only for their models.
- **Run Analysis.** It prepares the data as for a model: the subset filter, study days, volume and dose labels. Then `tg_run_delay()` calls `growth_delay()` with:
  - the run's columns and the study's control group;
  - the resamples, capped at 10,000;
  - seed 20260730 and the chosen correction.

  The call runs through `safe_analysis()`, whose warnings reach the status line, and `with_provenance()`, which records the call, the preparation and the uploaded file. The result becomes `rv$tg_results`, with `model_type_used = "delay"`.
- **Tabs.** The run on screen decides which tabs show; with no run, the selected type does.
  - A delay run shows Info, Summary, Growth Delay, Plots and Download Results.
  - It hides ANOVA, Posterior Summary, Comparisons, Treatment Effects, Growth Rates, Data Summary and Diagnostics. Model runs hide Growth Delay.
  - Selecting the delay while a model run is on screen keeps that run's tabs until the delay is run.
- **Summary.** The method, the counts, and the result's `print()`.
- **Growth Delay tab.** The note, the delay table and each animal's time, as before, now from the run. The settings row is gone.

**The Kaplan-Meier curves.**
- **`plot_growth_delay()`** (exported) draws each arm's Kaplan-Meier estimate of the share of animals not yet at the volume, from `per_animal`.
  - The arms are in the delay table's order.
  - A dashed line at one half marks where the median is read.
  - "+" marks a censored animal.
  - It sets no scale limits, so `style_plot()` can restyle and zoom it.
- **On the dashboard** it is a plot type on the Plots tab, "Time to Volume (Kaplan-Meier)". A delay run selects it.
  - For a delay run, the Plots tab offers only it and the growth curves; the other plots need a model.
  - The tab's options apply: colours, title and labels, legend, text size, size and export.
  - It has two options of its own (the median line, the "+" marks) and its own y range (R24.6).
- **Why the Plots tab.** The decision suggested a tab of its own for the curves. On the Plots tab they get those options and the plot download without a second copy of them.

**Downloads, script, history, report.**
- **Download Results:**
  - tables: "Growth delay" and "Growth delay by animal";
  - plots: "Time to volume (Kaplan-Meier)" and the growth curves;
  - the analysed data and the R script.
- **R script** ("Tumor Growth (growth delay)"):
  - `result <- growth_delay(...)`, with both tables printed;
  - the growth curves;
  - `p_delay <- plot_growth_delay(result, ...)`, with the dashboard's `style_plot()` options.

  `tg_endpoint_steps()` is gone: the delay is now the run's own call.
- **Results tab:** "Growth delay to 1000".
- **Report and README header:** the volume, the reference, the interval and the correction.

**Seen on the dashboard** (shinytest2, All Features demo, 1,000 mm³, 1,000 resamples).
- **Medians:** Vehicle 11.7 days.
- **Delays:**
  - Drug_A Low +5.7 days [3.8, 10.0];
  - Drug_A Mid +12.8 [10.5, not reached];
  - Drug_B +6.8 [2.0, 8.5];
  - Drug_A High and the combination never reach the volume.
- **Runtime:** 2.6 s on the Mac, 0.05 s without resamples.
- **Tabs and plot:** the tabs listed above; the Plots tab opens on the curves.

On the Weight demo at 1,000 mm³ (R24.3's volumes), with Holm-adjusted p-values:
- DMSO's median is 12.9 days.
- Drug A is −0.2 days (p 0.84).
- Drug B and Drug A + B do not reach the volume (p 0.006 and 0.027).

**Tests** (`test-r24-growth-delay.R`). Full suite: 3,331 passed, 0 failed, 1 skipped (brms is installed, so its missing-package path cannot run). The first run failed one check: `test-r23-ui.R` read the tab observer's source for its Bayesian rule, and the observer now calls `tg_tab_visibility()`, so the check tests the rule through it.
- **`plot_growth_delay()`:**
  - the steps against hand-computed Kaplan-Meier estimates, including a censored animal before an event;
  - the arms' order and the "+" marks;
  - the medians where the curves cross one half;
  - the options, the error, and the zoom.
- **The menu and sidebar:** the menu entry; the sidebar panels shown and hidden for it; the tab without its settings; the plot type and its y range.
- **The tabs:** which show for a delay run, for the delay selected with no run, and for a model run on screen while the delay is selected (`tg_tab_visibility()`, which the observer now calls; `test-r23-ui.R` checks the Bayesian rule through it instead of the source text).
- **A run through the module:**
  - nothing computed until Run Analysis;
  - the package's result;
  - a changed setting does not recompute;
  - the Summary, note and table;
  - the curves styled and zoomed;
  - the growth curves still drawn;
  - Download Results' files;
  - the R script's calls, and its `result` and `p_delay` equal to the dashboard's;
  - the report's settings and the Results label;
  - a model run afterwards.
- **No volume:** a run without one says so and leaves the run on screen.
- **The script:** its title and printed tables.

Other test files:
- `test-endpoints.R`'s dashboard test now runs the delay as its own type and reads the script's `result`.
- `test-docs-current.R` counts the models apart from the delay.
- Both tests that source the R script use `withr::with_dir()` (see R24-C).

## R24-E Implementation log — v0.64.0: a data template, and how to collect and record data (R24.7, issue #51, 2026-12-02)

**Why.** Issue #51 asked for a template to download and for guidance on collecting data. The columns were listed in Help's Data Format table and in `docs/dashboard/DATA_FORMAT.md`, but there was no file to start from, and nothing said how to keep records the dashboard can read.

**`data_template()`** (exported) returns the template as a data frame; with `file`, it also writes it as a CSV file.
- **Columns.** The four required first (`ID`, `Treatment`, `Day`, `Volume`), then `Date`, `Length`, `Width`, `Cage`, `Dose`, `Weight`, `Sex`, `Necrotic`, `Survival_Censor` and `Removal_Reason`. Each name is one that Data Upload detects, so the template maps itself.
- **Animals.** Eight: Vehicle (cages C1 and C2) and Drug A at dose 10 (C3 and C4), with one cage of females and one of males in each arm. They are measured on days 0, 3, 7, 10 and 14, from 2025-03-03.
- **The values agree with each other:**
  - `Length` and `Width` are the calipers of an ellipsoid with L = 1.5 W, and `Volume` is `calculate_volume()`'s ellipsoid volume of them;
  - `Day` counts from the first `Date`;
  - one vehicle animal (M02) passed 2,000 mm³ on day 10: its rows stop there, its last row has `Survival_Censor` 1 and `Removal_Reason` "Tumour volume limit", and the others end with "End of study";
  - `Necrotic` is 1 from 1,800 mm³;
  - Drug A's animals lose a little weight.
- **The CSV file** is UTF-8, without row names, with missing values as empty cells (a removal reason only on an animal's last row), as a spreadsheet shows them.
- **Its help page** has a table of what each column holds. Its example runs `growth_delay()` on the template as it is.

**On the dashboard.** Two links under the file upload on the Data tab:
- **"Download data template (CSV)"**: the same file, `mouseExperiment_data_template.csv`, counted as a download like the others.
- **"How to collect and record data"**: opens Help at the new section. Help sits in the navbar's right-hand list, where `navbar.js` moves it, so `updateNavbarPage()` cannot select it. The first version used it: the message was sent and nothing changed. The link now clicks the Help tab as a user would, then scrolls the section to just below the fixed navbar.

**Help, "Collecting and recording data"**, between Data Format and Key Concepts, in five parts:
- **The layout:** one row per animal per measurement day under one header row; one column per kind of value, not a column per day; numbers only in number columns; no meaning in colour or bold.
- **Animals, arms and cages:** an ID per animal for the whole study (ear-punch codes made unique with the cage); each arm spelled the same way on every row; the cage recorded, and whether animals or cages were assigned to the arms.
- **Measurements:** dates as YYYY-MM-DD; the caliper length and width rather than only a computed volume; 0 is not blank; weights on the measurement days; measuring blind to the arm.
- **When an animal leaves the study:** why, on its last row, and whether it reached the endpoint; its rows kept.
- **Keeping the records:** the raw file unchanged, with corrections in a copy and a log; CSV in UTF-8; a data dictionary and backups; the Data check before analysing.

**Docs.** README lists the function and gives an example. `docs/dashboard/DATA_FORMAT.md` has "The data template".

**Found, not fixed** (for a later round):
- **A Sex column of only "F" is read as `FALSE`.** `read.csv()`, and `read_study_csv()`, which reads the dashboard's uploads, read a column whose only values are "F" or "T" as a logical. An all-female study, the usual xenograft design, shows `FALSE` in its Sex column. The template has both sexes, so its own column reads as text; a test checks that. A possible fix: `read_study_csv()` keeps a column of only "T" and "F" as text.
- **A Sex covariate with one level stops the body-weight model.** When every animal is one sex, Toxicity's Sex covariate fails with "Mixed model failed to converge: contrasts can be applied only to factors with 2 or more levels", and the message blames convergence. The covariate could be dropped with a note, or not offered, when there is one sex.

**Seen on the dashboard** (shinytest2):
- the two links under the upload;
- the downloaded file, read back, equals `data_template()`;
- the Help link opens Help with the section's heading just below the navbar, and works again after going back to Data.

**Tests** (`test-r24-data-template.R`):
- the columns, required first, each detected by Data Upload;
- eight animals in two arms, one row per animal per day, one cage per animal and one sex per cage, both sexes;
- `Volume` equal to `calculate_volume()` of the calipers, and `Day` to `calculate_dates()` of the dates;
- the removed animal's last row, and a removal reason on every animal's last row only;
- `growth_delay()` runs on it;
- the CSV file: written invisibly, its header, empty cells for missing values, and read back equal by `read.csv()` and by `read_study_csv()`;
- the links on the Data tab, and the Help section's id and text;
- the dashboard's download, read back as an upload is.

The README's new example, `data_template("my_study.csv")`, wrote that file into `tests/testthat/` when `test-readme.R` ran it. That test now runs each README example in an empty temporary folder.

Full suite: 3,362 passed, 0 failed, 1 skipped (brms is installed, so its missing-package path cannot run).

### Found while implementing Round 24 (R24.9 to R24.14)

Six problems found on the way, reported to the maintainer on 2026-12-02 with the R24-E pull request. The maintainer's decision: "Address the issues you found." One more pull request, R24-F (0.65.0), stacked on R24-E.

| Item | Found | Decision |
|---|---|---|
| R24.9 | Toxicity's plot Download button fails for the body-weight trajectory and the weight-loss Kaplan-Meier curves | Draw the plot from the module's plot reactives, as Download Results does |
| R24.10 | The navbar's tabs wrap to a second line below about 1,600 px ("Results", then "Power Analysis"), over the top of the page | Keep them on one line: centred where they fit, after the name where they do not, closer together on narrow screens |
| R24.11 | A Sex column of only "F", as in an all-female study, is read as `FALSE` | `read_study_csv()` reads the sex column as text |
| R24.12 | Sex as a covariate with one sex stops the body-weight model, with a message that blames convergence | Leave it out with a warning; offer it on the dashboard only with both sexes; say "could not be fitted" when the model cannot be |
| R24.13 | The Weight demo's tumours grow at the same rate within each arm (to 1 %), so the randomisation test of Drug A gave p = 0.04 where the model gave 0.60 | Give each animal its own growth rate |
| R24.14 | The per-arm randomisation tests (R24.2) add most of the test's run time | Make them optional: `perm_spec(by_arm =)` and a checkbox, on by default |

## R24-F Implementation log — v0.65.0: what implementing Round 24 found (R24.9 to R24.14, 2026-12-02)

**R24.9, Toxicity's plot download.** The handler read the trajectory and the Kaplan-Meier curves back from their outputs (`output$tox_km_plot()`, `output[["tox_trajectory_plot"]]()`). `testServer()` allows that; a browser session does not, so in the dashboard both downloads failed ("Download ... failed" in shinytest2, with the Plot Size / Export section open). The therapeutic window was already built directly (R20.D50). The handler now draws from `plots$traj()` and `plots$km()`, the reactives that Download Results uses, so the PNG is the plot shown, styled and zoomed. Seen failing on 0.64.0 and working now, in the browser.

**R24.10, the navbar.**
- **The cause.** The analysis tabs are centred by absolute placement at `left: 50%`. An absolutely placed box can be at most half its container wide, so the list wrapped at half the window's width: "Results" went to a second line below about 1,600 px, and "Power Analysis" too below about 1,450 px. The second line fell over the top of the page.
- **The fix**, in `custom.css`:
  - the centred list is as wide as its tabs (`width: max-content`);
  - below 1,380 px, where centred tabs would run into the name or into Help and About, they follow the name;
  - below 1,200 px the tabs close up (smaller padding and text), and again below 1,100 px;
  - below 1,000 px, where the bar takes two lines, the page starts lower (120 px).
- **Measured** in the browser at 1,000, 1,024, 1,100, 1,200, 1,280, 1,380, 1,500 and 1,920 px: one line, with no overlap of the name or of Help and About.

**R24.11, a Sex column of only "F".** `read.csv()` reads a column whose only values are "F" or "T" as a logical, so an all-female study's Sex column became `FALSE`. `read_study_csv()`, which reads the dashboard's uploads, now reads the sex column (as Data Upload detects it, a name containing "sex" or "gender") again as text when it came out logical. Only that column: a 0/1 or T/F flag column, such as Necrotic or an event column, is still read as before.

**R24.12, one sex as a covariate.**
- **`analyze_body_weight()`** leaves sex out of the covariates, with a warning ("Every animal's sex is "F", so sex was left out of the model's covariates."), when the rows it fits have fewer than two sexes. It stopped with "Mixed model failed to converge: contrasts can be applied only to factors with 2 or more levels".
- **The failure message** said "failed to converge" for any model it could not fit; it now says "The mixed model could not be fitted:" and gives lme4's reason.
- **On the dashboard**, Toxicity offers Sex among the covariates only when the mapped sex column has both sexes (`tox_covariate_choices()`); the Info tab says so.

**R24.13, the Weight demo's growth rates.**
- **What was wrong.** Within each arm the animals' log-scale growth rates differed by 0.5 % (coefficient of variation) in DMSO and Drug A, and by 3 % in the combination. Real tumours differ by tens of percent. Drug A grew 1 % faster than DMSO, and with rates that alike every Drug A animal grew faster than every DMSO animal: the randomisation test of Drug A against DMSO gave p = 0.04 while the model gave p = 0.60.
- **The change** (`data-raw/weight_demo_growth.R`, run once, after `weight_demo_volumes.R`):
  - each animal's growth from its first measurement is multiplied, on the log scale, by one of 0.85, 0.93, 1.00, 1.07 and 1.15, in a different order in each arm: a coefficient of variation of about 12 %;
  - day-0 volumes and each arm's middle animal are unchanged, so R24.3's volumes (about 100 mm³ at the start, DMSO's median 1,177 mm³ on 15 March) and the arms' order are kept;
  - the body weights are not changed.
- **The analyses now** (LME4, DMSO the reference, 999 permutations):
  - Drug A against DMSO: randomisation p = 0.83, model 0.83;
  - Drug B: randomisation p = 0.056 (Holm 0.11); the model's comparison at the mean day p = 0.022 (Bonferroni); the randomisation test's own random-intercept LRT p = 3 × 10⁻⁵. That gap is what R24.1's warning explains: with animals growing at different rates, the asymptotic p-value of the random-intercept LRT is too small;
  - Drug A + B: p = 0.008 (Holm 0.024), the smallest the 5 + 5 design allows.

**R24.14, the per-arm tests made optional.**
- **`perm_spec(by_arm = TRUE)`**, a new argument; `FALSE` runs the overall test only. A `perm_spec` made before 0.65.0 has no `by_arm` and runs the per-arm tests, as before. `print()` shows it.
- **On the dashboard**, under the randomisation test: "Also test each arm against the reference", ticked by default, with a help tip on what each test answers and what the per-arm tests cost. The R script's `perm_spec()` call has `by_arm = FALSE` only when it is unticked (`tg_perm_call()`), so the default call is unchanged. Help's Randomisation test entry mentions it.
- **The cost**, on the All Features demo (six arms of eight, mouse level, 199 permutations): 3.0 s for the overall test alone, 14.7 s with the five per-arm tests.

**Tests** (`test-r24-followups.R`, and two browser tests in `test-shiny_app.R`):
- **R24.9:** the handler's code reads no output back; each body-weight plot downloads as a PNG through the module; in the browser, both downloads give a PNG (they failed on 0.64.0).
- **R24.10:** the CSS rules; in the browser, at six widths from 1,000 to 1,920 px, the tabs on one line with no overlap.
- **R24.11:** a Sex column of only "F", and a Gender column with a missing value in a semicolon file, read as text; a T/F Necrotic column still logical; both sexes unchanged.
- **R24.12:** one sex left out with the warning and the fixed formula without it; both sexes kept as a covariate; the covariate choices for each case.
- **R24.13:** every arm's coefficient of variation between 8 and 20 %; the arms' order; Drug A's randomisation and model p-values both above 0.3; the combination below 0.05.
- **R24.14:** `by_arm` stored, printed and checked; the overall test identical with and without the per-arm tests; an old spec runs them; the call with and without `by_arm = FALSE`; the checkbox in the sidebar.

`test-r23-ui.R` now checks R23.18's Tumor Volume rule through `tox_covariate_choices()`: the first full run failed its check of the observer's source text, which moved into that function. Full suite: 3,434 passed, 0 failed, 1 skipped (brms is installed, so its missing-package path cannot run).

## Round 25 — the overnight review for the public beta and CRAN (2026-12-03)

**Source.** An independent review of `development` at `4038c8b` (0.65.0), run overnight on 2026-12-03 by Claude Fable 5.2 to prepare the public beta and the CRAN submission. Its report is `docs/reviews/2026-12-03-beta-cran-review.md` (PR #59); each item below names the report's section, where the evidence is (file:line, the command, its output). A follow-up run the same day finished the three checks the usage limit had cut short; its results are `docs/reviews/2026-12-03-followup-calibration.md` (summary below, "Follow-up checks"). The scripts, logs and screenshots are in `/private/tmp/overnight-review-20261203-work/` on the Mac and are not kept.

**Reproduced a second time**, in a fresh R session against the installed 0.65.0 (2026-12-03):
- **R25.1:** `master_synthetic_data` with `Day[10] <- NA`: Drug_A High − Vehicle goes from −2.398 (p 6.2e-12) to 0.090 (p 1); every contrast reads p = 1.
- **R25.2:** 9 controls with events on days 11-18, 9 treated with events on days 21-28 and one censored at 35: `survival_statistics()` gives `method_used = "cox"`, HR 4.6e-10, CI 0 to Inf, p 0.998; log-rank p 1.6e-5.
- **R25.3:** `study_reference()` with control "Vehicle" and labels "Vehicle 0", "Vehicle + RT 0", "Drug 10" returns "Vehicle + RT 0".
- **R25.5:** `detect_columns(c("Mouse", "Group", "Date", "Length_mm", "Width_mm"))$id` is "Width_mm".
- **R25.8:** `dose_response_statistics()` on doses 0, 0.5, 1, 10, 100, 1000 stops with "subscript out of bounds" in `dr_[, ctrl]`.
- **R25.14:** `study_days()` on a tibble returns Day NA, NA.
- **Read in the code:** R25.4 (`R/ui_data.R:136`, `value = "2025-03-24"`) and R25.7 (`me_model_cache_put()`, `R/utils_bayes.R:947-953`, drops only the draws; the cached fit keeps `$data`).

**What held up.** The lme4 path, Cox, Firth, Kaplan-Meier, AFT, growth delay, the permutation tests (exact enumeration against brute force), the analytic and simulated power, the Bliss arithmetic and the dose-response EC50 all match reference implementations (`lme4`/`emmeans`, `survival`, `coxphf`, `coin`, `drc`, `clinfun`). Every tab's downloaded R script, run in a fresh R process, reproduced the dashboard's tables to about 1e-15. The same seed gives the same draws in the session, on the worker and from the model cache. The follow-up checks add: the trajectory randomisation test holds 5 % when the permuted unit is the randomised unit, with only 3-7 points less power than the lme4 test; the EC50 interval's formula is sound where the fit succeeds; and at 5 and 8 animals per arm, without cage effects, the Bayesian and lme4 intervals for the growth-rate difference both cover 93-97 %. `R CMD check --as-cran` with ggplot2 4.0.4 passed the code, the documentation, the examples, the vignette and the tests (its one ERROR and one WARNING are this Mac's missing LaTeX); the full suite passed under ggplot2 4.0.4 apart from one failure that comes from running on a copy without `.git`.

### R25-0 Corrections to earlier rounds

| Earlier entry | Correction |
|---|---|
| R20.80 "✅ Fixed: plots no longer hold the fitted model" | The dashboard's Bayesian tumour-growth result serialises to 30.5 MB again, 12.4 MB of it the posterior plot drawn from 0.16 MB of draws (report §2.7.4). What R20.80's test checks (no plot reaches a `brmsfit`) may still hold; the size came back another way, probably with the posterior plot (R23.12). To confirm in R25.33. |
| R23.23 "Label every interval with its level" | Done on screen (`dt_table()`), not in the CSVs or the HTML report, which still say `lower.CL`/`upper.CL` (report §6.6). |
| R23.29 "keep compiled models on disk" | Not recorded: the cached fit keeps the study's data, so users' uploads stay on the server's volume across deploys (R25.7). |
| R20.21 "the Firth fallback" | Fixed only the case of an arm with no events. Separation in which every event of one arm comes after every event of the other still gets plain Cox and p ≈ 1 (R25.2). |
| `docs/dashboard/DATA_FORMAT.md` §5 | Describes validation that does not exist (negative volumes, event values, an ID in two arms rejected; duplicates averaged; a cage change resolved with a warning). R25.12, R25.40. |
| Report §11, items 4 and 12 | Two of the review's proposals were already decided: the best-response waterfall was removed with mRECIST in R23.1, and a Prism export was declined in Round 22 (F7). They are left out of the proposals below. |

### Blockers for the beta

| Item | Finding (report §) | Proposed fix |
|---|---|---|
| R25.1 | **One row with a blank day makes every tumour-growth comparison wrong, silently** (§1.1). `R/tumor_growth_statistics.R:1059, 1076, 1266` take `mean(day)` without `na.rm`, so emmeans is evaluated at Day = NA: p = 1 for every arm. Excel's trailing empty rows are enough. Same pattern in `R/bayesian_tumor_growth.R:506, 697` (read, not run). | Take the mean day from the model frame; drop rows with no day before fitting and say how many; `read_study_csv()` drops rows and columns that are entirely empty. Test with a trailing empty row. |
| R25.2 | **Cox gives p ≈ 1 when one arm's events all come after the other's** (§2.1). `check_separation()` (`R/survival_statistics.R:654-667`) only looks for arms with no events. Same in `weight_loss_threshold()` (`:296-325`). Simulated: 49 % of 8-per-arm volume-limit studies at a time ratio of 2. | Treat coxph's "Loglik converged before variable" warning, a coefficient beyond ±10 or an infinite interval as separation, and use Firth, in both functions. The fixture above as a test. |
| R25.3 | **The dashboard's reference arm is matched by prefix** (§1.2). With a dose column mapped, "Vehicle" finds "Vehicle + RT 0" first (`R/helpers_ui.R:258`), and `reference_note()` confirms the wrong arm. | Build the control's label as the analysis does and match it exactly. Test with "Vehicle" / "Vehicle + X". |
| R25.4 | **Reference Date is pre-filled with the demo's 2025-03-24** (§6.1, `R/ui_data.R:136`). A 2026 file starts at day 343, with no warning, and the first model fails with "singular fit … increase sample size". | Default to the earliest date in the mapped column and say so beside the box; warn when the first day is large. Centre Day inside the models (R25.6) so an offset cannot make a fit fail. |
| R25.5 | **The ID column is auto-mapped to `Width`** (§6.2, `R/helpers_data.R:895-897, 948-951`): the "contains" fallback finds "id" in "Width", with a green tick. "Mouse", "Animal", "Arm" and "Study Day" are not recognised. | Match whole tokens; add mouse, animal, subject, arm, study day; never give one column two roles; mark a fuzzy match "please check". |
| R25.6 | **The default Bayesian tumour-growth result depends on where the day axis starts** (§2.7.1). The treatment main effects are arm differences at Day 0 with a `normal(0, sd)` prior (`R/utils_bayes.R:747`), so counting days from implantation moves the effect from −2.41 to −3.68 (first day 7) or −5.16 (day 14), with clean diagnostics; lmer gives −2.398 throughout. | Fit on centred time (day minus the first study day) and report at the same day as now. Test that `Day + k` leaves the contrasts unchanged. `clean = FALSE` when treedepth saturates. |
| R25.7 | **The model cache keeps users' study data on the server** (§10.1, §10.4). The cached fit keeps `$data` and the animal keys in `ranef`; the server's cache volume survives deploys and keeps 40 models, evicted by count. The upload log line names the file; error messages are logged verbatim; About says data stays in the session and that there are no cookies. | Strip `data`, `ranef` levels and `stanvars` before caching (a reviewer tested that `update(newdata =)` then gives identical draws); clear the server's volume once; a test that no input string is in a cached file. Log a hash of the file name, and error classes. A short privacy statement at the upload control and in the start-up modal; recommend `run_dashboard()` for confidential data. |
| R25.8 | **Dose response stops with "subscript out of bounds" when R writes the doses in scientific notation** (follow-up, check 2): doses 0, 0.5, 1, 10, 100, 1000, an ordinary log series. `R/dose_response_statistics.R:136-137` labels the doses with `format()`, which gives "0e+00", "5e-01", …, and the control is then looked up as the literal "0" (`:152`, `:311`). | Labels without scientific notation (`format(..., scientific = FALSE)`), and `ctrl_dose` from the same call. A test with doses 0, 0.5, 1, 10, 100, 1000. |

### Important

**Data in.**

| Item | Finding (report §) | Proposed fix |
|---|---|---|
| R25.9 | A Volume, Weight, Day or Dose column with one text cell (`1.611,3`, `n/a`, `<50`, `dead`) becomes text, and several functions analyse whichever values parse, silently (§1.3): `growth_delay()` used 4 of 8 animals per arm. | One shared numeric coercion that stops or warns with the count, the column and the first bad values; common spreadsheet tokens in `na.strings`; `read_study_csv()` warns when a mostly numeric column was read as text. |
| R25.10 | `read_study_csv()` reads `1,234` as 1.234 in tab or semicolon files, because any `digit,digit` sets a decimal comma for the whole file (§1.4, `R/prepare_study.R:57`). | Decide the decimal mark per column after reading as text; strip thousands separators only when unambiguous; report what was done. |
| R25.11 | `survival_events()` censors at an animal's last row, even when it is blank, not at its last measurement (§1.5, `R/helpers_data.R:286-291`): full-grid sheets credit lost animals with time to the end. | Time from the last row with a measured volume or an event. |
| R25.12 | An animal that changes cage, or has one blank cage or ID cell, becomes two animals, without a warning (§1.6). | Data-check Problems "same ID and arm in more than one cage" and "ID changes arm"; one rule (first cage) with a warning in the analyses. |
| R25.13 | The growth plot is all grey with legend "NA" when the treatment column is named `Group` and a dose is mapped (§1.7, `R/plot_tumor_growth.R:85`). | Internal column names that cannot collide (`.me_group`); check the other plot helpers. |
| R25.14 | Tibbles give all-NA days in `study_days()` and `calculate_dates()` (§1.8), which then triggers R25.1. | `df[[col]]`, as R20.30 did for `calculate_volume()`. |
| R25.15 | `aft_survival()` fails with "contrasts can be applied only to factors with 2 or more levels" when the only treated arm has no events (§1.9). | Return the table with the existing "no events" note. |
| R25.16 | The data check misses arm names that differ only by case or a trailing space ("vehicle", "Vehicle "), which become separate arms; also ÷10 slips, cm³/kg units, event values other than 0/1, a cage shared by two arms, negative days (§5). | A Problem for near-duplicate arm names first; the rest as Notes. |

**Statistics.**

| Item | Finding (report §) | Proposed fix |
|---|---|---|
| R25.17 | **Cage-level differences in growth rate are not modelled** (§2.2). Under a strong cage effect on slopes (SD 0.02/day, 2 cages × 4 mice per arm), Treatment × Day rejects a true null 22 % of the time, AUC 23 %, growth delay 21 %; under a cage intercept SD of 0.3, AUC 19 %. The endpoint model behind AUC, TGI, synergy and dose response has no cage term (`R/utils_endpoint.R:232-236`). The follow-up adds: the randomisation test with unit = "mouse" rejects 12-19 % of the time under cage-level rate effects, while unit = "cage" holds 2.5-4.6 % (but has 16-29 % power for a 25 % rate difference with 4-5 cages per arm); the lme4 Treatment × Day test stays at 9.5-14.7 % even with 4-5 cages per arm; and the Bayesian and lme4 intervals for the rate difference cover only 79 % and 78 % at 8 per arm (90 % and 86 % at 5). The SDs are assumptions. | Question 1. |
| R25.18 | **AFT p-values reject a true null about twice too often at 5-12 per arm** (§2.3): 0.149 at n = 5, 0.100 at n = 8 (Cox 0.03-0.05). | A t reference with df = events − arms and the SE inflated by √(events / (events − arms)) gave 0.056 and 0.053; use it for p and interval. Question 4. |
| R25.19 | **The lme4 path's pairwise table answers a weaker question than its headline test** (§2.4): it compares log volume at the mean day, so with a true slope difference the F test rejects in 78 % of studies and the pairwise row in 41 % (an `emtrends` slope contrast: 78 %). One dataset: F p = 0.002, no pairwise p below 0.13. | Question 2. |
| R25.20 | The body-weight model's fallback drops the animal slope (§2.5, `R/analyze_body_weight.R:232-233, 254-272`): with a cage column, 11.7 % false positives across arms (5.8 % without). | Drop the cage term first and keep `(1 + Day \| Animal)`; never test Treatment × Day without an animal slope silently. |
| R25.21 | Synergy over time: one uncorrected verdict per day, 10-14 % of exactly additive studies flag a day; the summary headlines a "peak synergy" whose interval is [−67, 312]; the plot shades "Antagonism" on "Additive" days (§2.6, `R/mod_synergy.R:720`). | Headline only days whose interval excludes 0; caveat the per-day column; shading from the verdict. |
| R25.22 | Tolerability flag: the percentile bootstrap covers 80-88 %; with a true mean loss at the threshold, "Tolerated" in 11-14 % of studies; the master demo's combination reads "Tolerated" with 2 of 8 animals over 20 % (§2.6). | A t or BCa interval; "Unclear" when any animal is over the threshold. |
| R25.23 | The "cannot reach p < 0.05" warnings ignore the multiplicity correction. Cage-randomised survival: 3 arms × 4 cages, minimum 0.029, reported 0.057 after Bonferroni, no warning (§2.6). The randomisation test's per-arm Holm tests with 4 cages per arm can never reject (0 of 300 studies; smallest adjusted p 0.057), and `R/permutation_trajectory.R:583` warns only on the unadjusted floor (follow-up, check 1). | Compare the adjusted minimum with 0.05, in both. Help: per-arm comparisons by cage need 5 or more cages per arm. |
| R25.24 | AUC and TGI intervals use normal draws: coverage 0.90 at n = 5 (§2.6). | t reference with animals − arms df (0.94-0.96). |
| R25.25 | Power: "Recommended N per group (smallest scenario): 9" is the N for the largest effect offered (§2.6, `R/mod_power.R:913`). | Drop "Recommended"; name the effect size. |
| R25.26 | Bayesian survival: arms with no events get prior-driven time ratios and medians (32 to 144 days in a 26-day study) and no note (§2.7.2). | A note on those rows, blank median and HR; stop when no arm has events. |
| R25.27 | Bayesian defaults: the All Features demo gives 2-28 divergences; the README's example gives 56 and `Converged = FALSE`; no argument reaches brms's `control`, though `docs/BAYESIAN.md:70` says to pass it (§2.7.3). In the follow-up's simulations, 77-80 % of default fits at 5 animals per arm had divergent transitions (14 % at 8), and every fit with a cage term did (median 13-18); a few reached Rhat 1.2-1.6. | `adapt_delta = 0.95` by default, or one automatic refit at a higher value when divergences appear; expose `control`; centred time (R25.6); a README example that converges. |
| R25.28 | **The randomisation test's table shows a chi-square p (`Model_P`, `lrt_p_asymptotic`) that rejects a true null 41-48 % of the time** when animals differ in growth rate, and 58-64 % for "any arm" after Holm with three arms (follow-up, check 1). The randomisation p beside it holds 5 %; last night's "exact p 0.26 against chi-square 0.0017" was the chi-square p being wrong. R24.1's warning explains the difference, but the column invites the reader to use it. | Drop `Model_P` from the table and `$by_arm`, or replace it with the p of a random-slope model. |
| R25.29 | **Dose response returns no EC50 in 10-17 % of studies with the EC50 mid-range and 36-42 % near the top dose, and an interval spanning more than four orders of magnitude in 22-42 % near the top** (follow-up, check 2; e.g. 54.5 [0.0013, 2,270,000]), still flagged `ec50_in_range = TRUE` in 84-91 % of those. The cause of the failures is the bound `lowerl = c(-Inf, 0, -Inf, -Inf)` (`R/dose_response_statistics.R:598, 678`), which switches drc to L-BFGS-B; drc's unbounded `LL2.4` converged in all 825 failed runs checked. Where an interval is reported, it covers 95-99 % mid-range. The EC50 comes from the 4PL while the AIC table selects Linear in 84-96 % of runs near the edge (§2.6). | Retry without the bound (or with `LL2.4`) when the bounded fit fails, keeping it if the lower limit is ≥ 0; flag an interval whose upper/lower ratio exceeds about 1,000, or that reaches far outside the doses, as "the data do not determine the EC50", and set `ec50_in_range` from the interval; say that the EC50 comes from the 4PL whichever model is selected, or report it from the selected one. |

**The hosted app.**

| Item | Finding (report §) | Proposed fix |
|---|---|---|
| R25.30 | Limits on bootstrap, permutation, MCMC and simulation counts exist only in the browser (§10.2); a job can hold the single worker for up to 4 hours; the one-job limit is per browser, with no global queue cap. | One server-side clamp for every count, validation in the package functions, a global queue cap, a wall-clock limit per job. |
| R25.31 | Cancelling a Bayesian fit leaves its chain processes running (1.6 GB); a worker killed mid-fit leaves its job "running" and the queue stalled (§10.3, `R/job_registry.R:181-187, 263-268`). | Kill the worker's process group; detect a dead worker by PID and fail its job with a message. |
| R25.32 | The LME4 fit runs in the Shiny process with per-animal influence refits (`include_diagnostics = TRUE`): 46 s at 300 animals, 11 min at 1,200; a second user's page took 12 s during a demo fit (§4.1). | Influence on opening the Diagnostics tab, or skipped above about 60 animals with a note; the fit on the worker, as body weight is. |
| R25.33 | Each page request costs 0.5 s of CPU (every tab's UI rendered); a large upload plus one AUC run grew the heap by 325 MB and the run history wrote a 53 MB `.rds` for 20 s; no row, animal or arm cap; the preview sends every row; growth delay's bootstrap is 97 % `survfit()` (§4.2). | Health checks on a static asset; UI rendered once; caps at upload; a paged preview; history without plot environments (and R20.80, R25-0); a closed-form KM median in the bootstrap. |

**The dashboard.**

| Item | Finding (report §) | Proposed fix |
|---|---|---|
| R25.34 | With more than six arms, points and legend keys are silently dropped (the shape palette), labels overprint, the KM plot collapses (§6.3). | A full manual shape scale; wrapped labels; the KM legend below. |
| R25.35 | After a settings change, the old run stays on screen under "Analysis completed successfully!" while the sidebar names the new reference (§6.4). | A banner "Settings changed since this run", or clear the result. |
| R25.36 | Plots are a fixed 800 px and overflow their card; below about 1,000 px the sidebar shrinks to 135 px and clips "Run Analysis" (§6.5). | `max-width: 100%` on plot images; the sidebar stacked below about 992 px. |
| R25.37 | Accessibility (§7): the default `hue_pal()` is not colour-blind safe and arms change colour between tabs; contrast below 4.5:1 for valid labels, help text, badges and links; dark mode at 1.3:1 and out of keyboard reach; `lang` empty, `alt="Plot object"`, no landmarks or skip link. | Okabe-Ito by default up to 8 arms, linetypes on line plots, one arm-to-colour mapping; the contrast fixes; dark mode fixed or hidden (question 5); `lang`, alt text, landmarks. |
| R25.38 | SVG export where R has no Cairo produces no plots while the README lists them, and leaves `Rplots.pdf` (§3.1, `R/download_results.R:253-255`). | Check the file exists; offer SVG only with Cairo or `svglite`. |
| R25.39 | The README and HTML report record little of the run: no thresholds, bootstrap counts, chains or priors, no file name or checksum, exclusions or seed (§3.2). | Build the block from the recorded call; add the file's name, size and MD5, the exclusions, the seed and the run time. |

**Documentation and tests.**

| Item | Finding (report §) | Proposed fix |
|---|---|---|
| R25.40 | `docs/METHODS.md`'s result tables name fields the functions do not return; `DATA_FORMAT.md` describes validation that does not exist; `BAYESIAN.md` field names are wrong; the README says Firth is the default; METHODS/BAYESIAN claim Bayesian intervals are "more honest" at small N (§9, §2.7.4). | Correct each against the code; the suggested wording for small N in §2.7.4. |
| R25.41 | 12 of 44 one-line mutations survive the suite: a halved Cox or randomisation p, narrower synergy, EC50, therapeutic-window and growth-delay intervals, four ignored arguments, `>=` → `>` at the volume limit (§12.1). | Reference-value tests (Firth HR against `coxphf`, Cox p against `summary(coxph)`, a tiny enumerated permutation design, interval quantiles); "changing X changes the output" for the four arguments; a volume exactly at the limit; and tests for each blocker above. |

### Blockers for CRAN

| Item | Finding (report §) | Proposed fix |
|---|---|---|
| R25.42 | The suite takes 10-13 min under `R CMD check` (§8.1); CRAN expects about 10 for the whole check. | `skip_on_cran()` on the module, script-replay, simulation and review-round files, keeping a fast core of reference-value tests; a CI job with `NOT_CRAN=false` and a time budget. |
| R25.43 | `trajectory_permutation_test`'s example takes 9 s; `--run-donttest` takes 134 s, mostly Stan (§8.2). | A smaller example; Stan examples in `if (interactive())`, or `plot_posterior` on a small fit. |
| R25.44 | Before submission (§8.3): a `NEWS.md`; `@noRd` for the 247 internal pages (no `\value`); `Author:`/`Maintainer:` removed from DESCRIPTION, software names quoted, a method reference; README links to build-ignored files as full URLs; review IDs out of the help pages; one cmdstanr repository URL; `loadedNamespaces()` instead of `installed.packages()`; `shiny.maxRequestSize` restored on stop; a CI matrix (Windows, macOS, R-devel, old-release, R 4.1); `geom_errorbarh()` replaced; one spelling and a WORDLIST. | As listed; question 6 for the parts that are choices. |

### Minor

R25.45 groups the minor items, for one cleanup release: report §1.10 (doubling time counting NA volumes; one animal per arm; a single arm; the AUC path fitting the lme4 model first; `calculate_dates()` with Excel serials and date-times; two-digit years; encoding validated on the first 256 kB only, and Windows-1252 read as Latin-1; `.xlsx` renamed `.csv`; leading zeros in IDs; the L/W swap; duplicate rows; negative volumes; Yes/No event columns; `threshold = 15`), §2.6 (the dose-response fallback and its absurd EC50 interval; multiplicity defaults that differ by tab; optimistic power-simulation defaults; "PH assumption OK"; "exact p-value" in Help), §2.7.4 (PPC coverage and R² for censored fits; "Converged" covering fixed effects only; `tg_priors(sd =)` ignored; the HR without an interval; mixed HPD and quantile intervals), §3.3-3.4 (`.Random.seed` left behind by three seeded paths; seed defaults; the script's messages and missing tables; run-history labels), §5 (internal error messages), §6.6 (wording, review IDs in the UI, code identifiers, arm labels with the dose, the risk table's alignment, extrapolated curves by default), §10.5 (hardening: manual-prior fields, the file name in the script's comment, the CSP in the docs, CSV formula cells, `rel="noopener"`, the image pinned by digest), §12.2 (coverage gaps, `coverage.R`, tests that cannot fail); and from the follow-up: the lme4 path prints no interval for the growth-rate difference (a t interval with the Satterthwaite df covered 93-97 %); `me_brm()` fixes `cores = chains` (`R/utils_bayes.R:923, 937`); the randomisation test's statistic weights animals by follow-up, so removed fast growers count less (an equal-weight statistic gains about 5 points of power with dropout and is faster); the dose-response fit on the raw volume rather than its log.

### Before the beta starts

R25.46 (report §13): a feedback route that needs no GitHub account, in About and the start-up modal, with a request for made-up or demo data in reports; recommend the local app for confidential studies until R25.7 is released; health checks on a static asset; a bound on study size; and release to production first, since production runs 0.59.1.

### Proposals (report §11, ranked by the reviewer)

| Item | Proposal |
|---|---|
| F25.1 | Read `.xlsx` directly (one sheet), or recognise one and say how to save it as CSV |
| F25.2 | Wide input: one row per animal, a column per day |
| F25.3 | Per-arm growth-rate comparisons as the primary pairwise table (with R25.19) |
| F25.4 | Spider plots per arm (the waterfall was removed in R23.1) |
| F25.5 | Tumour-free and complete-regression counts per arm |
| F25.6 | A methods paragraph for the paper, generated from the run |
| F25.7 | A seed input, and the seed in the report |
| F25.8 | Restricted mean survival time |
| F25.9 | Randomisation of animals to arms at enrolment, balanced on starting volume and cage |
| F25.10 | Highest-single-agent as a second reference model for combinations; a dose-matrix layout |
| F25.11 | Several tumours per animal (bilateral flank) |

### Follow-up checks (2026-12-03)

The overnight review's usage limit stopped three calibration checks. A second Fable 5.2 run finished them the same day (`docs/reviews/2026-12-03-followup-calibration.md`, with every table; Monte-Carlo SE about 0.01 at 5 %).

- **The trajectory randomisation test is calibrated** when the permuted unit is the randomised one: 3.3-6.8 % at 5, 8 and 12 animals per arm, with and without differences in growth rate between animals; the per-arm Holm family-wise rate 4.5-6.0 %; unit = "cage" under cage effects 2.5-4.6 %. **Power** is 3-7 points below the lme4 test and a permutation of per-animal slopes (0.53 against 0.59 and 0.58 at 8 per arm), and equal without dropout. The cause is the statistic (`R/permutation_trajectory.R:386-396`): a random-intercept LRT weights animals by their follow-up, so fast growers removed early count less (R25.45). The chi-square p shown beside it is badly wrong (R25.28). Unit = "mouse" under cage-level rate effects: 12-19 % (R25.17). Per-arm tests with 4 cages per arm cannot reject, without a warning (R25.23).
- **The EC50 interval** covers 95-99 % mid-range where it is reported, 93 % at the low edge and 67 % when the true EC50 is above the top dose; it beats drc's direct interval in every in-range scenario, so the `qt()` at line 758 is not the problem. The fit fails or gives a useless interval far too often (R25.29), and a dose series written in scientific notation stops the function (R25.8).
- **Small samples alone do not break the growth-rate intervals.** At 5 and 8 animals per arm without cage effects, the default Bayesian 95 % interval covers 95.0-97.4 % and the lme4 t interval 93.4-97.2 %, with widths within 4 % of each other; the skeptical prior barely shrinks. With cage-level rate effects both fall to 79 % and 78 % at 8 per arm (R25.17). The Bayesian sampler at 5 per arm usually reports divergences (R25.27).
- **Not run:** `bayesian_survival()` against Cox at small N; one cage layout and two arms in the Bayesian check; one dose-response curve shape.

### Status

| Item | Severity | Status |
|---|---|---|
| R25.1, R25.3, R25.4, R25.5 | Blocker for beta | ✅ Fixed v0.66.0 (R25-A) |
| R25.2, R25.6, R25.8 | Blocker for beta | ✅ Fixed v0.68.0 (R25-C) |
| R25.7 | Blocker for beta | Open (R25-D) |
| R25.9–R25.16 | Important | ✅ Fixed v0.66.0 (R25-A) |
| R25.17 | Important | Open (R25-G) |
| R25.18–R25.29 | Important | ✅ Fixed v0.68.0 (R25-C) |
| R25.30–R25.41 | Important | Open; question 5 answered (2026-12-03) |
| R25.42–R25.44 | Blocker for CRAN | Open |
| R25.45 | Minor | Open |
| R25.46 | Before the beta | Open |
| F25.1, F25.2 | Proposals | ✅ Done v0.67.0 (R25-B) |
| F25.4, F25.7 | Proposals | Accepted, before the beta (2026-12-03) |
| F25.6, F25.8–F25.11 | Proposals | Accepted, after CRAN (2026-12-03) |
| F25.5 | Proposal | To confirm against R23.1 |

### Open questions for the maintainer

1. **Cage-level growth rates (R25.17).** Add a cage term where the design supports it: `(1 | cage)` in the endpoint model behind AUC, TGI, synergy and dose response when cages are nested and replicated, and try `(0 + Day | cage)` in the lme4 path, keeping it only if simulation shows it restores 5 % without a large loss of power. Where the design cannot support it (one cage per arm, or two), state in each result that the test assumes no cage-level differences in growth rate, and point to the cage-level randomisation test. The same statement belongs in the randomisation test's result when unit = "mouse" and cages are nested in arms, and in the Bayesian result, which shares the cause (follow-up). My recommendation is both: the term where it fits, the caveat where it does not.
   - **Answer (2026-12-03):** as recommended.
2. **The lme4 pairwise table (R25.19).** Make each arm's growth-rate difference from the reference (`emtrends`, as body weight has since R20.44) the primary table, with the log-volume comparison at the mean day kept beside it as "ratio of geometric means at day X"? This refines R20.31, which made the growth-rate row lead the ANOVA. My recommendation is yes.
   - **Answer (2026-12-03):** yes, as recommended; F25.3 is done with it.
3. **Real data on the hosted beta (R25.7).** Fix R25.7 before the beta; until it is released, the start-up modal asks testers to use the demos or made-up data. My recommendation is both.
   - **Answer (2026-12-03):** both, as recommended.
4. **AFT at small N (R25.18).** Switch to the t reference with the df correction (calibrated at 0.053-0.056 in the review's simulation), or keep Wald z with a small-sample caveat? My recommendation is the t reference.
   - **Answer (2026-12-03):** the t reference, as recommended.
5. **Dark mode (R25.37).** Fix it, or hide it for the beta? My recommendation is to hide it for the beta.
   - **Answer (2026-12-03):** fix it: contrast of 4.5:1 or more in dark mode too, and the toggle reachable by keyboard.
6. **CRAN choices (R25.44).** The version to submit (0.9.0 or 1.0.0); en-US or en-GB spelling; whether `anytime`, `car`, `clinfun`, `coin` and `mvtnorm`, each used for one thing, move to Suggests.
   - **Answer (2026-12-03):** version 1.0.0; American spelling in everything a user reads (`Language: en-US`, an `inst/WORDLIST`). Dependencies, after the detail below: remove `anytime`; keep `car`, `mvtnorm`, `clinfun`, `coin`, and the Stan stack in Imports (R3-L/R4).
   - **The detail (2026-12-03).** Imports names 18 non-base packages (CRAN notes more than 20); installing brings 131 non-base packages in all. Removing each of the five would save: `anytime` 1 (compiled; used only by `calculate_dates()`, whose parsing has the bugs in R25.45 while `study_days()` parses without it); `car` 0 (`drc` imports it; used only for a Type III fallback); `mvtnorm` 0 (emmeans, brms, coin and clinfun import it); `clinfun` 1 (the Jonckheere-Terpstra test, checked against it); `coin` 3 (the exact pairwise log-rank). The Stan stack (brms, rstan, bayesplot, posterior) is 31 of the 131, and the only change that would make installing noticeably lighter; it stays in Imports for the reason R3-L and R4 record.
7. **Proposals.** Which of F25.1–F25.11, and when? My suggestion is F25.1 and F25.2 before the beta grows beyond friends (they remove the commonest reason a first upload fails), F25.3 with R25.19, the rest after CRAN.
   - **Answer (2026-12-03), after the detail:** as suggested. F25.1 and F25.2 as one pull request after R25-A; F25.4 and F25.7 in the dashboard pull request; after CRAN, F25.9 first, then F25.6, F25.8, F25.11 and F25.10. F25.5 waits for the maintainer to confirm that it does not reopen R23.1 (response categories were removed there).

**The plan** (2026-12-03, with the answers above). One pull request each, stacked as in Round 24:
- **R25-A, data in:** R25.1, R25.3, R25.4, R25.5, R25.9–R25.16; `anytime` removed, `calculate_dates()` on `study_days()`'s parser.
- **R25-B, Excel and wide files:** F25.1, F25.2.
- **R25-C, statistics:** R25.2, R25.6, R25.8, R25.18–R25.29.
- **R25-D, the hosted app:** R25.7, R25.30–R25.33.
- **R25-E, the dashboard:** R25.34–R25.39 (dark mode fixed), R25.46, F25.4, F25.7.
- **R25-F, documentation and tests:** R25.40, R25.41, R25.45.
- **Release to production, and start the beta.**
- **R25-G, cage-level rates:** R25.17, with its own simulations.
- **R25-H, CRAN:** R25.42–R25.44 (1.0.0, American spelling), once the beta has run for a while.
- **After CRAN:** F25.9, F25.6, F25.8, F25.11, F25.10.

## R25-A Implementation log — v0.66.0: data in (R25.1, R25.3–R25.5, R25.9–R25.16, 2026-12-03)

**Reading a file (R25.9, R25.10; the encoding and workbook items of §1.10).** `read_study_csv()` reads every cell as text, then converts each column itself (`R/utils_numeric.R`):
- **The decimal mark is decided per column**, from values that can be read only one way ("101,5" or "1.234,5" for a comma; "0.25" or "1,234.5" for a point). A column whose values are all ambiguous ("1,234": a thousand, or 1.234) follows the rest of the file, and, in a file with no evidence either way, a comma in a semicolon file and a point otherwise. What was decided for an ambiguous column is listed ("Column 'Volume': '1,234' was read as 1234, taking ',' as a thousands separator."). The old rule set a decimal comma for the whole file when any value in the first 50 lines looked like "digit,digit"; a decimal comma after line 50 was missed.
- **Missing values** are empty cells and `NA`, `N/A`, `n/a`, `#N/A`, `na`, `NaN`, `-`, `NULL`, `null`.
- **A column that is mostly numbers with some text** (at least 3 values, at least half numbers) stays text and is listed with examples.
- **Kept as text:** whole numbers with leading zeros (`007`, labels), and the sex column (R24.11).
- **Dropped:** rows with nothing in them (counted), and unnamed columns with nothing in them (Excel's trailing separators).
- **Encoding:** the whole file is checked for UTF-8 (only the first 256 kB was); otherwise it is read as `CP1252`, so Excel's en dash stays an en dash.
- **An `.xlsx` named `.csv`** (it starts `PK`) stops with "This file is an Excel workbook, not a CSV file. In Excel, use File > Save As and choose "CSV UTF-8"."
- **Data Upload** shows the list under the upload message (`validate_uploaded_file()$notes`).

**The analyses' numbers (R25.9).** `me_numeric_columns()` at the start of `tumor_growth_statistics()`, `bayesian_tumor_growth()`, `growth_delay()`, `survival_events()`, `survival_statistics()`, `aft_survival()`, `dose_response_statistics()`, `analyze_body_weight()`, `weight_loss_threshold()`, `therapeutic_window_metric()`, `analyze_drug_synergy()`, `analyze_drug_synergy_over_time()`, `trajectory_permutation_test()` and `tumor_doubling_time()`. A value that is not a number warns ("growth_delay(): 1 of 160 values in 'Volume' are not numbers (for example '<50'); they are treated as missing."); when most are not, it stops and points to `read_study_csv()` (usually a decimal comma).

**R25.1, a row with no day.** `me_drop_dayless()` leaves out rows without a finite day before the model, with a count when they carried a measurement (empty rows go quietly), in `tumor_growth_statistics()` and `bayesian_tumor_growth()`. The mean day used for the comparisons (`centre_day`, `mean_day`, the cage ICC's `at =`, the treatment-effects note) is now that of the rows the model used (`me_model_mean_day()`: the model frame, then a brms fit's `$data`). On `master_synthetic_data` with one day set to NA: every adjusted p-value was 1 on 0.65.0; now they are within 0.2 of the clean data's, with the warning.

**R25.3, the reference arm.** `control_labels()` (`R/helpers_ui.R`) gives the control's labels: its exact name; else the "Treatment Dose" labels of the control's own rows, built with `arm_labels()` as the analysis builds them; else, without the data, a label that is the control's name followed by a dose. `study_reference()` and `reference_note()` use it. With "Vehicle" and "Vehicle + RT" and a dose column, the reference is "Vehicle 0" (it was "Vehicle + RT 0").

**R25.4, the reference date.**
- **The box starts at the earliest date** in the mapped date column (`earliest_study_date()`), or a demo's own date where it has one; it was the fixed "2025-03-24". It is empty for dates without a year, or with a day/month order not yet decided.
- **Choosing another date column** moves it, unless the user typed a date.
- **A help tip** says it is the study's Day 0, to change to the day of implantation or randomization.
- **`study_days_info()` adds a note** when the first measurement is more than 100 days after the reference date ("The first measurement is 343 days after the reference date 2025-03-24. Check that the reference date is the study's Day 0."). Data Upload shows it under the box; `study_days()` warns with it.
- **Not done here:** centring Day inside the models, so an offset cannot make a fit singular. That is R25.6 (R25-C).

**R25.5, column auto-detection.**
- **Names are read as words** (`name_words()`): lower case, split at punctuation and at camelCase. A trailing unit is ignored for an exact match (`mm`, `cm`, `mm3`, `cm3`, `mm^3`, `g`, `kg`, `mg`, `ml`).
- **Exact names first**, for every role. Then a role still open takes a column containing one of its names as whole words, in sequence. "id" in "Width" was a substring match.
- **A column takes one role.**
- **Added names:** mouse, animal, subject id; days, study day; tumour volume; arm, treatment group, treatment arm.
- **Roles found from a word** are returned in the attribute `fuzzy`. Data Upload lists them ("Please check these suggestions, made from a word in the column name: …"), and their boxes show "Suggested from the column name: please check" in place of the tick until another column is chosen.
- **Unchanged:** `data_template()`'s names and the demos' columns are detected as before, none as fuzzy.
- `DATA_FORMAT.md` §4 rewritten.

**R25.11, survival with a row for every animal on every day.** `survival_observed_rows()` keeps an animal's observed rows before its time is taken:
- **With a volume column**, a row is observed when it has a volume or a flagged event; without one, when it has an event value.
- **A row with a removal reason** is also observed.
- **An animal with no observed row** keeps all its rows.

The Survival tab passes the volume column always. A first version dropped every row when a volume column came without an event column (`NULL %in% 1` is `logical(0)`); the test of the full-grid case found it.

**R25.12, an animal in two cages.** `me_resolve_cages()` (`R/utils_cage.R`), in the twelve analyses that take longitudinal data with a cage:
- **Two cages one after the other.** The same arm and ID in two cages, every day in the first cage before every day in the next, is one animal moved. It keeps its first cage, with a warning.
- **Two cages on the same days, or on alternating days**, is two animals sharing an ear tag (the Combo demo has these), and is left alone.
- **A blank cage cell** takes the cage of the animal's other rows when they have one, with a warning.
- **In `check_study_data()`:**
  - Problem "Animal changes cage" on the rows after the move.
  - Check "No cage", saying which cage the analyses use.
  - Problem "Animal changes arm": an ID, in one cage when cages are given, in one arm and then another while the later arm was already on study. A later cohort with reused IDs is not flagged.
- `DATA_FORMAT.md` §5 rewritten: it described upload checks that do not exist (an arm change rejected, the most frequent cage, duplicates averaged).

**R25.13, a treatment column named `Group`.** `plot_tumor_growth()` builds its own columns as `.me_group`, `.me_mouse` and `.me_extrapolated`. It wrote `Group` and `Mouse_ID`, overwriting a user's `Group` treatment column (every point NA) or `Mouse_ID` ID column. The other plot helpers read package result tables, not the user's data.

**R25.14, dates without `anytime`.** `calculate_dates()` without `date_format` reads as `study_days()` does (`detect_date_format()`, month-first where the column cannot say, the year appended to a year-less reference). With `date_format` it uses `strptime()` and calendar days. Both take `df[[col]]`, so a tibble works.
- **Excel serial numbers** stop with a message (they were all Day 0).
- **Date-times** give calendar days (17:00 on day 3 and 23:00 on day 4 gave 4 and 5).
- `anytime` is removed from Imports and from the Docker image.

**R25.15, AFT with events in the reference arm only.** The model is fitted to the reference arm alone (`Surv ~ 1`), with a warning. Every other arm is in the table with "no events", the fitted curve and the KM plot still work. Before, the fit stopped with "contrasts can be applied only to factors with 2 or more levels"; `data_template()`'s own example did.

**R25.16, the data check.** Added to `check_study_data()`:
- **Problems:**
  - "Arm names differing only in case or spaces";
  - "Not a number": its `num()` dropped text in silence; the event column is checked separately.
- **To check:**
  - "Event value not 0 or 1";
  - one volume below a quarter of the one before with the next back above half: a slipped decimal point. It is added to "Large jump"; the 10th-percentile floor hid it.
- **Notes:**
  - "Day before 0";
  - "Units": the 90th percentile of volumes below 20 (`detect_volume_units()`), or a median body weight below 1;
  - "Cage holding several arms", other than the reused-label pattern, which keeps its own note.
- **Empty rows** are no longer "Missing ID, arm or day".
- **`master_synthetic_data`** still gives no finding.

**Tests** (`test-r25-data-in.R`, 104 expectations):
- **R25.1:** dropping and counting; the p-values with one NA day; the mean day from the model frame.
- **R25.3:** "Vehicle" / "Vehicle + RT" with and without the data.
- **R25.4:** the earliest date for ISO, day-first, the Combo demo, year-less, undecided and missing columns; the box's value; the 343-day note.
- **R25.5:** Width not the ID; Mouse/Animal/Arm/Study Day/camelCase/units; one role per column; the fuzzy list and its notice.
- **R25.9, R25.10:**
  - reading: thousands in a tab file, decimal commas with a thousands point, a decimal comma after line 50, text in a numeric column, `001`, empty rows, a workbook, Windows-1252;
  - the template and the demos unchanged;
  - `me_as_number()` and `growth_delay()`'s warning.
- **R25.11:** the full-grid case.
- **R25.12:** a moved animal and a blank cell; tags reused across cages (same days, alternating days, the Combo demo) untouched; the data check's three findings.
- **R25.13:** `Group` with a dose: no NA colour.
- **R25.14:** tibbles, date-times, serial numbers, the Combo demo's range, an explicit format; no `anytime` in DESCRIPTION.
- **R25.15:** the template's events.
- **R25.16:** each new finding, and the empty row.

**Suite** (`NOT_CRAN=true devtools::test()`, ggplot2 3.5.2). Two failures, both from this change, both fixed:
- **`test-code_review_round20_minors.R` (R20.61)** read the growth plot's mean-line layer by its `Group` column, now `.me_group` (R25.13). The test now reads `.me_group`.
- **`test-round21-minors.R` (R20.D23)** compares a demo read by `read_study_csv()` with `read.csv()`. The `notes` attribute was there, empty. It is now set only when there is something to say, so an ordinary file reads exactly as `read.csv()` reads it.

Those two files, `test-r25-data-in.R` and the reading, detection and demo tests rerun clean. `test-r25-data-in.R` also passes under ggplot2 4.0.4. A `testServer()` smoke of Data Upload:
- an upload's Reference Date box shows its earliest date;
- choosing another date column moves the default, and a typed date is kept;
- the Weight and Combo demos keep their own dates.

## R25-B Implementation log — v0.67.0: Excel workbooks and sheets with a column per day (F25.1, F25.2, 2026-12-03)

**F25.1, Excel workbooks.** `read_study_excel(path, sheet = 1)` and `excel_sheet_names(path)` (`R/read_study_excel.R`), with readxl in Suggests. readxl adds no package beyond what the Imports already install: cellranger and tibble come with them. It is installed in the image.
- **Cell by cell.** Every cell is read as Excel stores it (`col_types = "list"`), from the sheet's first row (`cellranger::cell_limits()`, so row numbers are the sheet's; readxl otherwise skips leading empty rows without saying how many).
- **The columns.**
  - A column of number cells is numeric, and integer when every value is whole, as `read.csv()` reads it.
  - A column of date cells becomes YYYY-MM-DD text, with the time when one is not midnight, which `study_days()` reads.
  - Logical cells stay logical.
  - Anything mixed becomes text and goes through `me_convert_columns()` (R25.9). So numbers typed as text are numbers, and a column with a "<50" in it is listed.
  - Date columns and the sex column stay text.
- **The header** is the first row, among the first 30, at least half as full as the fullest (and with two cells or more). Rows above it (a title, a blank line) are skipped and counted. A date cell as a header becomes YYYY-MM-DD.
- **Dropped:** empty rows (interior ones counted), and unnamed columns with nothing in them.
- **Names** are made syntactic, as `read_study_csv()` makes them. The names as written are kept in the attribute `header`, and the sheet's row numbers in `file_lines`.
- **Notes.** A workbook with several sheets names the one read.
- **Upload.** `validate_uploaded_file()` reads `.xlsx`, `.xls` and `.xlsm`, and any file that starts like a workbook (a ZIP or OLE2 header), whatever its name. `.tsv` and `.txt` go to `read_study_csv()`.

**F25.2, a column per day.** `wide_to_long(df, day_columns = NULL, value_name = "Volume")` (`R/wide_to_long.R`).
- **Day columns.** A name gives a day:
  - a number, alone or after "Day" or "D", with a "-" just before the number read as a minus sign (`D-1`);
  - or a date: ISO, d/m/y or m/d/y, `24-Mar`, `Mar 24`, or a bare integer between 20,000 and 80,000, which is Excel's serial number for a date cell saved to CSV.

  The rest of the name is the measure (`L`/`Length`, `W`/`Width`, `H`, `Vol`/`TV`, `BW`/`Weight`); units are ignored. A name with nothing else holds `value_name`.
- **The names as written.** read.csv's mangling (`X0`, `Day.0`, `X24.Mar`) would lose the separators. The `header` attribute of either reader gives the names as written, and `wide_header()` uses it when it still matches the data's names.
- **Detection** (`wide_day_columns()`): three or more columns of one kind (days or dates), with at least two distinct days, whose values are numbers (at least half of the filled cells). No demo, `data_template()` or `master_synthetic_data` column qualifies.
- **The result.** The other columns are repeated on each animal's rows, then `Day` (numeric) or `Date` (text, for `study_days()`), then one column per measure. Empty cells give no row.
- **Stops on:**
  - two columns for the same day and measure;
  - a name the result would also have (a `Volume` column beside day columns of volumes);
  - mixing day numbers and dates.
- **Text in a day cell** ("dead") is left out, with a warning and a note.
- **`file_lines`** gives each row its animal's line in the file.

**Data Upload.**
- **The file** is kept for the session, so the options below reload it without a new upload (`load_upload()`).
- **The options** (`upload_options_ui`):
  - a sheet selector when the workbook has more than one sheet;
  - for a sheet with a column per day, "One row per animal with a column per day: make each day a row" (ticked), and "The day columns hold" (tumor volume, body weight, length, width).

  Changing the sheet starts that sheet reshaped with tumor volume. A demo clears the options.
- **The message** gives the rows before and after the reshape and the sheet read. The notes list what reading and reshaping decided.
- **The data check** numbers rows by `file_lines` when reading recorded them. R25-A's dropped empty rows had shifted the numbers after them, as blank lines always did (§1.10).

**`read_study_csv()`** keeps the attributes `header` (when `make.names()` changed a name) and `file_lines` (when rows are not simply the lines after the header: blank lines, dropped rows, and not when a quoted value runs over lines). Neither is set for an ordinary file, which still reads exactly as `read.csv()` reads it (R20.D23's test).

**The R script.**
- **`source_file_record()`** records the sheet and the reshape (day columns and `value_name`).
- **`script_prep_lines()`** writes `read_study_excel("data/original_upload.xlsx", sheet = "...")` and `wide_to_long(prepared, day_columns = c(...), value_name = "...")` before the recorded steps.
- **The package lock** lists readxl when it was loaded.

**Documentation.**
- **`DATA_FORMAT.md`:** §1 rewritten (formats, workbooks, wide format: it said wide files and Excel were not accepted); the §5 reading table.
- **Help:** Data Format, the layout advice, keeping records, troubleshooting.
- **README:** the function table.
- **The Data tab's** upload label and hint.

**Tests** (`test-r25-excel-wide.R`, with the workbook `tests/testthat/fixtures/study_workbook.xlsx`, made by `data-raw/excel_fixtures.R` with openxlsx):
- **The workbook:**
  - a title above the header;
  - date cells as headers and as values;
  - `007` IDs and an all-"F" sex column;
  - a "<50" among the volumes and an empty row;
  - sheet errors, and a workbook named `.csv`.
- **Names:** the parsing of eighteen names (days, dates, measures, units, Excel serials, non-day names).
- **Wide CSV files:** by day number, by bare number, by year-less date with decimal commas, and length and width pairs to a volume.
- **Left alone, and stops:** the demos, the template and the master data are not wide; the three stops and the text-cell warning.
- **The upload:**
  - reshaped and kept;
  - another sheet, with body weights;
  - line numbers in the workbook, in a CSV file with blank lines, and none for an ordinary file.
- **Data Upload in `testServer()`:** the options, keeping the sheet, another sheet, body weights, the reference date from the reshaped dates, the demo clearing the options.
- **Tumor Growth's R script** on the reshaped workbook: it reads the sheet, reshapes, matches the analysed data and runs.
- **In the browser** (`test-shiny_app.R`):
  - the workbook uploads and reshapes to 29 rows, and unticking gives 8;
  - the Weights sheet starts reshaped, with the box ticked again by the redrawn options, and "Body weight" names the column;
  - the Long sheet shows no layout option.

**Suite** (`NOT_CRAN=true devtools::test()`, ggplot2 3.5.2, readxl 1.6.0 on the library path): no failures. `test-r25-excel-wide.R` and `test-reproduce-upload.R` also pass under ggplot2 4.0.4. Without readxl, the workbook tests skip.

## R25-C Implementation log — v0.68.0: statistics (R25.2, R25.6, R25.8, R25.18–R25.29, 2026-12-03)

**R25.2, Cox under a monotone likelihood.** `cox_monotone()` reads a coxph fit as separated when it warns "Loglik converged before variable" or "Ran out of iterations", when a coefficient exceeds ±10, or when an interval reaches 0 or infinity.
- **`survival_statistics()`** keeps coxph's warnings (other warnings are passed on). On separation it takes the Firth path, as for an arm with no events.
- **Firth's reason** is in `firth_reason`, shown on the Survival tab.
- **The flag** reaches the result through both of `fit_survival_model()`'s returns. The Firth branch returns from inside a `tryCatch()`, so the flag had to be added there too; the first version missed it.
- **`weight_loss_threshold()`** does the same.
- **The review's fixture** now gives HR 0.022 [0.0002, 0.18], p = 2e-05. coxph gave 4.9e-10, p = 0.998.
- **Help** (Survival tab and Help) says when Firth is used.

**R25.6, the Bayesian day origin.** `bayesian_tumor_growth()` fits on Day − first study day (`day_offset` in the result). The treatment main effects, and their normal(0, sd) prior, then refer to the first study day, when the randomised arms are alike.
- **Reported on study days:** the mean day of the comparisons, the residual plot and the influential-observation table add the offset back.
- **The returned model** is on the shifted days; its documentation says so.
- **Checked on `master_synthetic_data`** with cage, at Day + 0, 7 and 14:
  - Drug_A High − Vehicle is −2.42 for all three, with 0 divergences;
  - the review had −2.41, −3.68 and −5.16;
  - lmer gives −2.40.
- **`clean`** is FALSE when more than 10 % of iterations hit the maximum treedepth (`make_nuts_diagnostics()`).

**R25.8, dose labels.** `me_dose_label()` formats each dose on its own, never in scientific notation. The control's label is `me_dose_label(0)`. Doses 0, 0.5, 1, 10, 100, 1000 now run.

**R25.18, AFT at small N.** A t reference with df = events − arms, the standard error × √(events / (events − arms)), for the p-value and the interval; `df` is in the result.
- **With no df left** (events = arms) there are no p-values, with a warning.
- **Simulated here**, 400 null studies each with Weibull times and censoring at day 30: rejection 0.055 (n = 5), 0.060 (8), 0.068 (12). The Wald z gave 0.149, 0.100 and 0.086 in the review.
- **Docs:** METHODS.md and the Survival tab's column help.

**R25.19, growth-rate differences** (question 2, with F25.3). In the lme4 path, `pairwise_comparisons` is now the `emtrends` contrast of the Treatment × Day slopes, with the family and correction requested.
- **Against the reference** it adds `Growth_Inhibition_Pct` = 100 × (1 − arm rate / reference rate), with an unadjusted 95 % delta-method interval (`tgs_rate_inhibition()`; NA when the reference does not grow).
- **`growth_rate_estimates`** gives each arm's rate.
- **`level_comparisons`** is the former table (volume at the mean day), with `Ratio` = exp(estimate) under the log transform and `Day`.
- **`posthoc$method` and `posthoc$level_method`** describe each.
- **On the dashboard:**
  - the Comparisons tab's info describes growth-rate differences;
  - the table shows the inhibition columns, and no Fold_Change for them;
  - "Volume at the mean study day (day X)" sits below it;
  - the forest plot shows the rate differences without back-transforming, its axis fitted to values below 1 (`ceiling()` had squeezed them);
  - the downloads gain "Growth rate by arm" and "Volume at the mean day";
  - the report and the R script name the new tables.
- **Docs:** METHODS.md, Help and the README.

**R25.20, the body-weight fallback.** When the full model (`(1 + Day | Animal) + (1 | Cage)`) is singular or fails, `(1 + Day | Animal)` is tried next.
- **Only after that** does the animal slope go (`(1 | Animal) + (1 | Cage)`), with a warning that, if animals differ in rate, the p-values are too small. `model_info$random_effects` records the structure used.
- **On `master_synthetic_data`** the animal slope is genuinely absent (SD 0.0005), so the intercept-only model and the warning remain there.

**R25.21, synergy over time.**
- **`peak_bliss_synergy`** is taken among days whose interval for the Bliss difference lies above zero; a 0-row frame when none does.
- **`per_day_note`** says that each day's verdict is uncorrected.
- **The summary** names the peak with its interval, or says no day shows synergy beyond chance.
- **The plot's shading** follows each day's verdict (the interval above or below zero), not the sign of the difference.

**R25.22, the tolerability flag.** `twm_wl_interval()`, a t interval of the arm's mean worst loss, replaces the percentile bootstrap. "Tolerated" also needs no animal at or over the threshold; otherwise "Unclear". The rule text, the Toxicity tab and METHODS.md say so.

**R25.23, floors after the correction.**
- **The randomisation test's `by_arm`** gains `Min_Attainable_P_Adjusted` (Holm over the arms, every arm at its floor). When an arm can reach 0.05 only before the correction, its Note says so and the function warns, with the advice of 5 or more cages per arm at the cage level.
- **`survival_statistics()` under cage randomisation** does the same for `cage_permutation`, with the selected correction. The Survival tab shows the column.
- **Help's randomisation-test entry** says the p-value is exact only when every relabelling is enumerated (999 sampled by default), and gives the floor and the five-cage advice.

**R25.24, t reference for the endpoint model.**
- **`me_endpoint_model()`** records df = animals − arms.
- **`me_beta_draws()`** draws a multivariate t with that df, so every draw-based interval (TGI, AUC, synergy, therapeutic window, dose-response TGI) is a t interval.
- **The AUC pairwise tests** use the t distribution, with the draws' SD rescaled to the standard error by √((df − 2) / df).
- **The AUC omnibus test** is an F test (`Den_Df`).
- **The synergy model tests** are t tests, and so are the endpoint group means' intervals.

**R25.25, power wording.** "N per group needed" gives the range across the scenarios, each end with its effect size (or hazard ratio), and says that the N depends mostly on the effect size assumed.

**R25.26, Bayesian survival without events.**
- **An arm with no events** has its time ratio, interval, hazard ratio and median blanked, with a note.
- **A reference arm with no events** keeps its ratios of 1 and loses only its median, with a warning that every ratio against it leans on the prior.
- **With no event at all** the function stops before fitting.

**R25.27, Bayesian defaults.**
- **`control`** (default `list(adapt_delta = 0.95)`) is passed by `me_brm()` to both `brm()` and the cached-model `update()`. It is exposed in `bayesian_tumor_growth()` and `bayesian_survival()`, so BAYESIAN.md's advice now works.
- **The README example** is now the whole master data with cage and the default prior: 0 divergences, clean. The two-arm subset with the weakly informative prior still gave 26 divergences at 0.95 and 1 at 0.99, with 269 treedepth hits.
- **Not done:** an automatic refit at a higher `adapt_delta`. The fixed 0.95 removed the divergences on the demos tried.

**R25.28, the chi-square p.** `Model_P` is gone from `$by_arm` and `me_perm_table()`. The Tumor Growth tab shows the randomisation p alone, without R24.1's comparison warning. `lrt_p_asymptotic` stays in the result for diagnostics, documented as invalid when growth rates vary.

**R25.29, the EC50.**
- **`dr_fit_ll4()`:** the bounded 4PL first; when it fails, the unbounded fit, kept if its lower asymptote is ≥ 0. It is used for the main curve and for the 4PL in the model comparison.
- **`ec50_determined`** is FALSE when the interval spans more than 1,000-fold, or reaches more than 10-fold beyond the tested doses. The tab and the note then say "not determined by the data".
- **`ec50_in_range`** also needs the interval within the doses.
- **The note** says when the EC50 comes from the log-logistic curve while the comparison selected a model with no EC50 (Linear), or one whose EC50 is more than 2-fold away.
- **An EC50 outside the tested doses** keeps its own note, beside "not determined" when both apply.

**Tests** (`test-r25-statistics.R`):
- **R25.2:** the review's fixture through Firth; the detector; ordinary data stay with Cox.
- **R25.8:** the log dose series.
- **R25.18:** the t-based p and interval against a hand calculation.
- **R25.19:** rate differences equal to the difference of `growth_rate_estimates`; the inhibition by hand; the verified −2.398 level contrast now in `level_comparisons`.
- **R25.20:** simulated weights with cage keep `(1 + Day | Animal)`.
- **R25.21:** the peak only on a day with its interval above zero; the caveat.
- **R25.22:** the t interval; no "Tolerated" arm with an animal over the threshold.
- **R25.23:** the warning for cage-randomised survival with 3 arms × 4 cages; Holm on the per-arm floors.
- **R25.24:** df = animals − arms and the AUC F test's denominator.
- **R25.25:** the wording.
- **R25.26:** the stop.
- **R25.29:** the determined and in-range rules, the note, the fallback fit.
- **R25.6 and R25.27:** two Bayesian fits, Day and Day + 7, with identical contrasts, offsets 7 apart, and adapt_delta 0.95 in the fit.

**Updated tests:**
- R24.1's warning test, the per-arm table tests (no `Model_P`), and the Weight demo test (R24.13);
- R16.1's documentation check, for saturation now counting;
- the Bayesian survival median test, where the reference arm has no events and its median is now NA;
- three fixtures that were themselves monotone likelihoods and so now go to Firth. R3.27's "all events" arm had every event after the others', and R2-A.1's two arms did not overlap. Their times now overlap, so they still test what they were written for (Cox on an all-events arm; the PH check and C-index on the Cox path);
- R23.11's AFT test (t reference);
- R20.D60's power summary wording;
- R22.3's cage-reuse comparison, which reads `level_comparisons` now.

**`mod_synergy.R`:** with no evaluable day, the summary still says "No Bliss peak: no timepoint was evaluable" (R20.8). Only with evaluable days does it say that no interval lies above zero.

**Suite** (`NOT_CRAN=true devtools::test()`, ggplot2 3.5.2, readxl on the library path): no failures, after the test updates above. The first two runs stopped at testthat's default of 10 reported failures, so the last ran with `testthat.summary.max_reports` raised. The new tests, and the plot, per-arm and y-axis tests, also pass under ggplot2 4.0.4. A `testServer()` smoke of Tumor Growth (LME4, Dunnett, log) confirmed the dashboard side:
- the Comparisons tab's info;
- the inhibition columns, and no Fold_Change;
- the table of volume at the mean day;
- the forest plot's axis.
