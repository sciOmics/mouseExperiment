# Overnight review for the public beta and CRAN (2026-12-03)

Reviewed: `development` at `4038c8b` (version 0.65.0, Round 24 merged). Nothing in the package was changed; this file is the only addition.

## Summary

The statistical core holds up well against reference implementations: the lme4 path, Cox, Firth, Kaplan-Meier, AFT, growth delay, the permutation tests, the analytic and simulated power, the Bliss arithmetic and the dose-response EC50 all match hand calculations with `lme4`/`emmeans`, `survival`, `coxphf`, `coin`, `drc`, `clinfun` and brute-force enumeration, and every downloaded R script reproduced the dashboard's tables to about 1e-15. The problems that would hurt a beta tester are at the edges, where a real spreadsheet meets the package: one row with a blank day silently turns every tumour-growth comparison into p = 1; a drug that delays every event past the last control event gets a Cox p of 0.998; a dashboard upload with dates starts at day 343 and fails; the animal ID is auto-mapped to "Width"; and with "Vehicle" and "Vehicle + X" arms plus a dose column, the wrong arm is the reference. The default Bayesian tumour-growth model gives a different answer when days are counted from implantation rather than from 0. Seven items are listed as blockers for the beta. For the hosted app, the on-disk compiled-model cache keeps users' study data across deploys, limits on resampling counts exist only in the browser, and the privacy text does not say what is logged or kept. For CRAN, the package checks cleanly apart from local tooling, but the test suite takes 10-13 minutes on the CRAN path (it runs about 800 tests there), one example takes 9 s, and there is no NEWS file. Cage-level differences in growth rate are the main open statistical weakness: the endpoint model behind AUC, TGI, synergy and dose-response has no cage term, and several headline tests reject a true null 14-24 % of the time under a strong cage effect.

How this was done: eight reviewers worked in parallel on separate areas (growth statistics, survival/toxicity/dose/synergy, Bayesian, data ingestion, dashboard usability and accessibility, reproducibility, performance and security, tests and documentation), each running code against the installed 0.65.0 build; I ran the build, `R CMD check --as-cran` and the full suite, and I re-ran the reproductions for findings 1, 2, 3 and 5 of the table below myself. Five of the reviewers were interrupted by a usage limit part-way; their sections contain only what they had verified, and the last section lists what was not reached. Scripts, logs and screenshots are in `/private/tmp/overnight-review-20261203-work/agent-*/` on the Mac (not committed; `/private/tmp` is cleared on reboot, so copy anything worth keeping).

## Top 10 findings

| # | Finding | Severity | Section |
|---|---|---|---|
| 1 | One row with a missing Day (e.g. Excel's trailing empty rows) makes every tumour-growth comparison wrong (p = 1) with no warning | blocker for beta | 1.1 |
| 2 | Cox reports HR ≈ 0, CI [0, Inf], p ≈ 1 when every treated event is later than every control event (monotone likelihood); same in the weight-loss Cox | blocker for beta | 2.1 |
| 3 | Dashboard picks the wrong reference arm when another arm's name starts with the control's ("Vehicle", "Vehicle + RT") and a dose column is mapped | blocker for beta | 1.2 |
| 4 | Reference Date is pre-filled with the demo's 2025-03-24 for every upload: a 2026 study starts at day 343 and the first model fails with "singular fit" | blocker for beta | 6.1 |
| 5 | Animal-ID column auto-mapped to `Width`/`Width_mm` (substring "id"), with a green tick; "Mouse"/"Animal" not recognised | blocker for beta | 6.2 |
| 6 | The default Bayesian tumour-growth result depends on where the day axis starts: with first measurement on day 7 the effect is -3.68 instead of -2.41, with clean diagnostics | blocker for beta | 2.7 |
| 7 | The on-disk compiled-model cache stores each fit's study data and survives deploys; logs record file names; the privacy text is incomplete | blocker for beta if real data is uploaded | 10.1, 10.4 |
| 8 | Cage-level growth-rate differences are not modelled: AUC, TGI intervals, growth delay, Treatment × Day and synergy reject 14-24 % under a strong cage effect; the body-weight model's fallback drops the animal slope | important | 2.2, 2.5 |
| 9 | CRAN: tests run 10-13 min on the CRAN path; a 9 s example; no NEWS; 247 internal help pages; CI is Linux-only | blocker for CRAN | 8 |
| 10 | No server-side cap on bootstrap, permutation or MCMC counts; the LME4 fit with per-animal influence refits blocks the single R process (46 s at 300 animals, 11 min at 1,200); a cancelled or killed Bayesian worker leaks processes or stalls the queue | important | 4.1, 10.2, 10.3 |

Close behind: a text Volume column (decimal comma with a thousands separator, "<50", "n/a") is analysed on whichever values parse (1.3); `survival_events()` censors at blank trailing rows (1.5); AFT p-values reject a true null about twice too often at 5-12 animals per arm (2.3); the pairwise table of the lme4 path answers a weaker question than the headline test (2.4); stale results stay on screen after settings change (6.4).

---

## 1. Bugs and correctness

### 1.1 A missing Day silently breaks every tumour-growth comparison
**Severity:** blocker for beta.

**Evidence (executed, by two reviewers and by me).** `R/tumor_growth_statistics.R:1059`, `:1076`, `:1266` use `mean(analysis_df[[time_column]])` without `na.rm` (line 337 has it); `R/bayesian_tumor_growth.R:506`, `:697` have the same pattern (read, not run). The mean day is NA and emmeans is evaluated at `Day = NA`.

```r
m <- master_synthetic_data; m$Day[10] <- NA
tumor_growth_statistics(m, reference_group = "Vehicle", plots = FALSE)$pairwise_comparisons
```

| Contrast vs Vehicle | Clean data: estimate, p | One NA day: estimate, p |
|---|---|---|
| Drug_A High | -2.398, 6.2e-12 | 0.090, 1 |
| Drug_A Mid + Drug_B | -3.141, 2.4e-14 | 0.117, 1 |
| (all five arms) | all < 0.001 | all 1 |

- The model itself is unchanged; only the comparisons are wrong. `treatment_effects` is all NA and the ANOVA row reads "Treatment (at day NA)".
- A wholly empty row gives no warning at all. A CSV with two trailing `,,,,,,,,` rows, read with `read_study_csv()`, gives the wrong table; Excel leaves such rows routinely, and `study_days()` creates NA days by design for dates it cannot read.
- Related: rows with a blank volume (a full animal × day grid) shift the "mean study day" and so the estimand (estimate -0.806 to -0.866, p 0.022 to 0.016 in one fixture).
- The dashboard path was read, not run in a browser: `prepare_upload()` does not drop these rows.

**Why it matters.** A real, highly significant effect is reported as p = 1 because of an invisible blank row.

**Fix.** Take the mean day from the model frame (`model.frame(model)[[time_column]]`), in both functions. Drop rows with a non-finite day before fitting and report the count. Make `read_study_csv()` drop rows and columns that are entirely empty. Add a test with a trailing empty row.

### 1.2 The dashboard's reference arm is chosen by prefix match
**Severity:** blocker for beta.

**Evidence (executed, browser and directly).** `R/helpers_ui.R:258-259`, `study_reference()`: with a dose column mapped, labels are "Treatment Dose", and the control is found with `startsWith(labels, paste0(ctrl, " "))` then `sort(...)[1]`.

```r
mouseExperiment:::study_reference(list(settings = list(control_group = "Vehicle")),
                                  c("Vehicle 0", "Vehicle + RT 0", "Drug 10"))
#> "Vehicle + RT 0"
```

In the browser, with control = `Vehicle`, the Tumor Growth sidebar read "Reference group: Vehicle + anti-PD-1 (clone RMP1-14) 200 ug i.p. BIW 0" and all contrasts, and Survival, used that arm. `reference_note()` (`R/helpers_ui.R:281`) uses the same match, so it confirms the wrong arm.

**Why it matters.** "Vehicle" beside "Vehicle + RT" or "Vehicle + isotype" is an ordinary design; every p-value, hazard ratio and TGI is then against the wrong arm while the UI says otherwise.

**Fix.** Build the label as the analysis does (`label_arms()` on the control's own rows) and match exactly. Add a test with "Vehicle" / "Vehicle + X".

### 1.3 A text Volume column is analysed on whichever values parse
**Severity:** important.

**Evidence (executed).** `R/growth_delay.R:72-73` (`suppressWarnings(as.numeric(...))`), the volume path of `survival_events()`, `R/check_study_data.R:74`. A semicolon, decimal-comma file with one cell written `1.611,3` comes back from `read_study_csv()` with Volume as text; 24 of 302 values (the whole numbers) parse.

| Call | Truth | From that file | Warning |
|---|---|---|---|
| `growth_delay()` N per arm | 8, 8, 8, 8 | 4, 4, 4, 5 | none |
| `growth_delay()` Drug A p | 0.0028 | 0.17 | none |
| `survival_events(volume_limit = 1000)` events | 16 | 4 | none |
| `tumor_growth_statistics()` | | stops: "no positive volumes, so the log scale cannot be used" | misleading |

The same happens with `n/a`, `-`, `#N/A`, `<50` or `dead` in a numeric column: only `NA` and empty are read as missing, and the whole column becomes text. `Day` as text makes `growth_delay()` return a specific growth delay 13× too large (doubling time 0.42 against 5.48) without a warning.

**Fix.** One shared numeric coercion for volume, weight, day and dose that stops, or warns with the count, the column and the first bad values ("278 of 302 values in 'Volume' are not numbers, e.g. '101,5'"). Add the common spreadsheet tokens to `na.strings`. Warn in `read_study_csv()` when a mostly numeric column was read as text.

### 1.4 `read_study_csv()` reads English thousands separators as decimals in tab or semicolon files
**Severity:** important.

**Evidence (executed).** `R/prepare_study.R:57`: any `digit,digit` in the first 50 lines sets `dec = ","` for the whole file. A tab file with `901 / 1,234 / 999 / 1,120` is read as `901, 1.234, 999, 1.120` (1000× wrong, numeric, no message); Google Sheets' TSV download and pasting from Excel produce this. The same rule turns every decimal column into text when an arm is named `Drug 2,5 mg` in a decimal-point file, and misses a decimal comma that first appears after line 50.

**Fix.** Read as text, then decide the decimal mark per column; strip thousands separators only when the pattern is unambiguous; report what was done.

### 1.5 `survival_events()` censors at a blank trailing row, not at the last measurement
**Severity:** important.

**Evidence (executed).** `R/helpers_data.R:286-291` takes `max(day)` over all of an animal's rows. With a full-grid sheet (rows to day 28, volumes empty after removal), an animal last measured on day 16 and "Found dead" on its day-20 row gets Time = 28, Event = 1; without `death_reasons` it is censored at day 28. The roxygen says "censored at its last measurement". The dashboard passes the frame unchanged (`R/mod_survival.R:793-804`, read).

**Why it matters.** Animals lost early are credited with event-free time to the end of the study, which favours the arm with toxic deaths.

**Fix.** Take the time from the last row with a measured volume or a non-missing event flag.

### 1.6 An animal that changes cage, or has one blank cage or ID cell, becomes two animals
**Severity:** important.

**Evidence (executed).** The animal key is arm + ID + cage (`R/helpers_data.R:31`). Re-caging one animal at day 12 gives 33 animals in a 32-animal model, a phantom censored animal in `survival_events()` and N = 9 in `growth_delay()`, with no warning. One blank Cage cell gives a phantom animal with Time 0, after which `aft_survival()` stops with "2 animal(s) have a time of 0 or less". `check_study_data()` only notes "IDs reused across arms". `docs/dashboard/DATA_FORMAT.md` §5 says a cage change uses "the most-frequent cage and emits a warning" and an arm change "rejects the upload with the row numbers"; neither exists in the code.

**Fix.** Add data-check Problems "same ID and arm in more than one cage" and "ID changes arm"; warn in the analyses and decide a rule (first cage). Correct DATA_FORMAT.md.

### 1.7 The growth-curve plot is all grey with legend "NA" when the treatment column is named `Group` and a dose column is mapped
**Severity:** important.

**Evidence (executed, browser and directly; also under ggplot2 4.0.4).** `R/plot_tumor_growth.R:85` writes the composite label into `plot_df$Group`, overwriting the user's column: 300 of 300 rows become NA; renaming the column to "Arm" fixes it. "Group" is one of the auto-detected treatment names. Screenshot: `agent-ux/shots/05_tg_lme_Plots.png`.

**Fix.** Use internal column names that cannot collide (`.me_group`); check `Mouse_ID`, `TreatmentGroup`, `Day`, `Volume` the same way.

### 1.8 Tibbles give all-NA days in `study_days()` and `calculate_dates()`
**Severity:** important.

**Evidence (executed).** `R/calculate_dates.R` uses `df[, date_column]`. `study_days(dplyr::tibble(Date = c("2025-03-24", "2025-03-27")), "Date", "2025-03-24")` returns Day NA, NA with no warning, which then triggers 1.1. Everyone using `readr::read_csv()` has tibbles.

**Fix.** `df[[date_column]]`, as R20.30 did for `calculate_volume()`.

### 1.9 `aft_survival()` fails with an internal error when the only treated arm has no events
**Severity:** important.

**Evidence (executed).** `R/aft_survival.R:105-115` removes arms without events before the fit; with two arms one level remains: "The AFT model could not be fitted: contrasts can be applied only to factors with 2 or more levels". `data_template()`'s own example triggers it.

**Fix.** Return the table with the existing "no events" note when fewer than two arms have events.

### 1.10 Smaller correctness items
**Severity:** minor each (all executed unless marked).

- **`tumor_doubling_time()`** counts NA volumes toward its 3-point minimum (`R/tumor_doubling_time.R:57`): an animal with 2 measured and 2 NA volumes got a doubling time of 314.7 days with r² = 1. This feeds the specific growth delay. Fix: `is.finite(v) & v > 0`.
- **One animal per arm, lme4:** returns DenDF 6e-09, p = 1, contrast df 50,567,389 instead of stopping. In the dashboard an arm of one is compared with only "number of columns of result is not a multiple of vector length (arg 25)" as a warning.
- **A single arm:** "contrasts can be applied only to factors with 2 or more levels" (tumour growth, body weight, AFT); "There is only 1 group" (survival).
- **AUC path** fits the unused lme4 model first (`R/tumor_growth_statistics.R:937`), so it shows that model's fallback warning and fails if that model fails; `necrotic_handling = "covariate"` has no effect on it (ratio 0.62444 for both); with staggered arms the window starts at the global first day (`R/tgs_path_auc.R:75`), so a late-starting arm is integrated by extrapolation.
- **`calculate_dates()`:** Excel serials give Day 0, 0; date-times round elapsed time (17:00 and 23:00 on days 3 and 4 give 4 and 5). `study_days()` is right; the README still leads with `calculate_dates()`.
- **`study_days()`:** two-digit years (`24-Mar-25`, as Excel displays a typed date) are rejected; a wrong reference year gives Day 365+ with no warning.
- **Encoding (`R/prepare_study.R:32-42`):** only the first 262,144 bytes are validated; if the cut falls inside a multibyte character a UTF-8 file is read as Latin-1 (`Véhicule` became `VÃ©hicule` in a 420 kB file). Windows-1252 is read as `latin1`, so Excel's en dash becomes an invisible control character in an arm name. Fix: validate the whole file; use `CP1252`.
- **`read_study_csv()`:** an `.xlsx` renamed `.csv` "loads" 1 row and 1 column (check the `PK` bytes and say "this is an Excel workbook"); title lines above the header and Excel's `sep=;` line give a misleading "unquoted ','" error; IDs `001` become 1, cage `1E2` becomes 100; reported line numbers are off by one for each blank line above (`R/mod_data_upload.R:790`).
- **`calculate_volume()`:** the L/W swap is silent in the package; a negative dimension gives a positive volume; "sphere" uses the smaller of L and W although the help says "uses only the width".
- **Duplicate rows:** only `tumor_growth_statistics()` warns; with a file pasted twice `analyze_body_weight()`'s SE falls from 0.0054 to 0.0037 silently.
- **Negative volumes** are floored silently (only `$zero_floor$n_floored` records it).
- **Event column "Yes"/"No" or TRUE/FALSE:** `survival_events()` and `aft_survival()` silently produce NA events, then "no animal has an event" or "no control arm recognised".
- **`weight_loss_threshold(threshold = 15)`** (percent instead of fraction) is accepted and returns no events; `therapeutic_window_metric()` rejects the equivalent mistake. A missing first weight silently makes the next weighing the baseline.

### Verified correct
- Unchanged results for shuffled rows; ID as integer, character or factor; IDs reused across arms and cages; factor treatment with unused levels; tibble, grouped tibble and data.table inputs to the analyses; column names with spaces; arm names with `+ - ( ) % ,`, prefixes of each other and pure numbers (84 cases × 13 entry points).
- Reading: comma, semicolon, tab; decimal comma; UTF-8 with and without BOM; Latin-1; UTF-16 LE/BE with BOM; CRLF and CR-only; quoted separators and newlines; a ragged row gives a line-numbered error. A 48 MB, 500,000-row file reads in about 1.6 s.
- `data_template()` writes nothing by default, round-trips through `read_study_csv()`, has all 14 columns auto-detected, gives 0 data-check flags, and runs through tumour growth, growth delay, survival, body weight, weight-loss threshold and therapeutic window (not AFT, see 1.9; dose-response needs 3 doses, synergy 4 arms).
- `calculate_volume()`: all six formulas match hand calculation.
- `study_days()`: ISO, DD/MM vs MM/DD decided by the whole column, ambiguous columns stop clearly, invalid dates warn.

## 2. Statistical logic

### 2.1 Cox gives p ≈ 1 under monotone likelihood
**Severity:** blocker for beta.

**Evidence (executed; I re-ran it).** `R/survival_statistics.R:654-667`: `check_separation()` only looks for arms with zero events. Eight controls with events on days 11-18; eight treated with events on days 21-31 and two censored at 35:

| Source | HR | 95 % CI | p |
|---|---|---|---|
| `survival_statistics()` (`method_used = "cox"`) | 4.9e-10 | [0, Inf] | 0.998 |
| `coxphf` by hand | 0.028 | [0.0002, 0.23] | 0.00012 |
| log-rank | | | 3.9e-05 |

- The only signal is coxph's warning "Loglik converged before variable 1".
- With 8 per arm and tightly spaced endpoint times this configuration occurred in 48.6 % of simulated studies at a time ratio of 2, and 7.8 % at 1.5.
- `R/weight_loss_threshold.R:296-325` has the same gap: a toxic arm with 6/6 early events against 2/6 late gives HR 4.9e9, p = 0.999 with a log-rank p of 0.0009. R20.21 fixed only the zero-event case.

**Why it matters.** The most effective drugs in a volume-limit survival study are the ones reported as "p = 1".

**Fix.** Treat that warning, or |coef| > 10, or a non-finite interval, as separation and use Firth, in both functions; add this fixture as a test.

### 2.2 Cage-level differences in growth rate are not modelled
**Severity:** important.

**Evidence (executed; 400 null studies per cell, two arms, Monte-Carlo SE 0.01-0.02).** The lme4 path adds `(1 | cage)` only (`R/tumor_growth_statistics.R:325`); the endpoint model behind AUC, TGI, synergy, therapeutic window and dose-response has no cage term (`R/utils_endpoint.R:232-236`).

| Scenario (cages × mice per arm) | lme4 Treatment:Day | lme4 pairwise | AUC | growth-delay log-rank |
|---|---|---|---|---|
| No cage effect, 2×4 | 0.040 | 0.020 | 0.072 | 0.070 |
| Cage intercept SD 0.3, 2×4 | 0.037 | 0.033 | **0.193** | **0.147** |
| Cage slope SD 0.01/day, 2×4 | **0.100** | 0.030 | 0.080 | 0.102 |
| Cage slope SD 0.02/day, 2×4 | **0.223** | 0.077 | **0.225** | **0.205** |
| Slope 0.01 + intercept 0.15, 3×4 | **0.113** | 0.062 | **0.140** | **0.135** |

- Coverage of the 95 % TGI and AUC-ratio intervals falls to 0.74-0.88 under these cage effects.
- Synergy: exactly Bliss-additive combinations got a verdict of Synergy or Antagonism in 17 % of studies with a cage slope SD of 0.01/day (5 % without).
- The cage SDs are the reviewer's assumptions; a slope SD of 0.02 is a strong effect.
- Not recorded in CODE_REVIEW.md (searched for cage slope, `Day | cage`, endpoint model + cage). The survival functions already carry a cage caveat; these do not.

**Why it matters.** Housing by arm is the standard design, and the help for `handle_cage_effects` reads as if the cage term protects the analysis.

**Fix.** Add `(1 | cage)` to `me_endpoint_model()` when cages are nested and replicated; try `(0 + Day | cage)` in the lme4 path; otherwise state in the result that the growth-rate test assumes no cage-level rate differences, and point to the cage-level randomisation test. Add the cage caveat to synergy, AUC and growth delay.

### 2.3 AFT p-values reject a true null about twice too often at 5-12 animals per arm
**Severity:** important.

**Evidence (executed, 2,000 null studies each).** `R/aft_survival.R:137-143` uses Wald z from `survreg`.

| n per arm | AFT "auto" | Cox/Firth, same data |
|---|---|---|
| 5 | 0.149 | 0.029 |
| 8 | 0.100 | 0.046 |
| 12 | 0.086 | 0.040 |

Fixed Weibull at n = 8 gives 0.094, so it is not only the AIC selection. R23.11 records no calibration.

**Why it matters.** The dashboard recommends AFT when `cox.zph` rejects proportional hazards.

**Fix.** A t reference with df = events − arms and the SE inflated by sqrt(events/(events − arms)) gave 0.056 (n = 8) and 0.053 (n = 12) in 3,000 simulations; use it for the interval too, or add a small-sample caveat.

### 2.4 The pairwise table of the lme4 path answers a weaker question than the headline test
**Severity:** important.

**Evidence (executed, 300 studies per row, n = 8, 2 cages per arm).** `pairwise_comparisons` is the difference in log volume at the mean study day (`R/tumor_growth_statistics.R:1076-1087`); the headline ANOVA row is the growth-rate (Treatment × Day) test. With a true slope difference of 0.04/day the F test rejects in 78 % of studies and the pairwise row in 41 % (median df 5.6, because level contrasts get about cages − arms df once `(1 | cage)` is in); an `emtrends` slope contrast on the same model rejects in 78 %. One dataset: F p = 0.002, no pairwise p below 0.13. The estimate is a log ratio shown without back-transform. `apriori_power_simulation()` with 3+ arms powers a per-arm slope test that `tumor_growth_statistics()` never reports.

**Why it matters.** A biologist sees "growth rates differ, p = 0.002" above a table in which no arm differs from vehicle.

**Fix.** Report `emtrends` slope differences as the primary pairwise table (as body weight has since R20.44) and keep the level contrasts as secondary, labelled "ratio of geometric means at day X". R20.31 decided the ANOVA row only.

### 2.5 The body-weight model's fallback drops the animal slope
**Severity:** important.

**Evidence (executed, 400 null studies each; 3 arms × 8, 2 cages per arm).** `R/analyze_body_weight.R:232-233, 254-272`. With a cage column, any-arm false positives are 11.7 % (5.8 % without the cage column): adding `(1 | Cage)` makes the random-slope fit singular, the fallback (28 % of fits) removes the animal slope, and the slope contrast is tested on residual df (df = 565, t = −33 on the master demo).

**Fix.** When simplifying, drop the cage term first and keep `(1 + Day | Animal)`; never test Treatment × Day without an animal slope without saying so prominently.

### 2.6 Smaller statistical items
- **AUC and TGI intervals use normal draws** (`R/tgs_path_auc.R:140-160`, `R/utils_endpoint.R:371`): coverage 0.90 at n = 5, 0.93 at n = 8, 0.95 at n = 12; null rejection 0.075 at n = 5. A t reference with animals − arms df gave 0.94-0.96. Minor to important.
- **Cage-randomised survival:** the "cannot reach p < 0.05" warning ignores the multiplicity correction (`R/survival_statistics.R:367-391`). With 3 arms and 4 cages per arm the smallest attainable p is 0.029, reported after Bonferroni as 0.057, and no warning fires. Important; compare the adjusted minimum with 0.05.
- **Synergy over time:** one verdict per day, uncorrected (`R/analyze_drug_synergy_over_time.R:86-131`): 10-14 % of exactly additive studies have some day flagged. The dashboard summary then headlines "Peak Bliss synergy at timepoint 2 (14.9 %)" for a day whose interval is [-67, 312] (`R/mod_synergy.R:720`), and the plot shades "Antagonism" on days whose verdict is "Additive". Important; headline only days whose interval excludes 0 and caveat the per-day column.
- **Tolerability flag:** the percentile bootstrap covers 0.80 (n = 5) to 0.88 (n = 12) for skewed losses; with a true mean loss at the 20 % threshold "Tolerated" was declared in 14 % (n = 5) and 11 % (n = 8) of studies (`R/therapeutic_window_metric.R:299-313`). On the master demo the combination reads "Tolerated" with 2 of 8 animals over 20 %. Important; use a t or BCa interval and consider "Unclear" when any animal is over the threshold.
- **Dose-response:** when the 4PL fails nothing non-linear is returned, because model selection runs only after it (`R/dose_response_statistics.R:486-640`); an EC50 with Hill slope 14.6 and `ec50_in_range = TRUE` is shown beside a selected Linear model; the dashboard prints "EC50: 13.6 (95% interval 1.858e-314 to Inf)". Minor.
- **Multiplicity defaults differ by tab:** Cox Bonferroni (no selector), AFT Holm, Tumor Growth Dunnett, AUC and growth delay Holm, Toxicity Bonferroni. The raw `summary(coxph)` print with unadjusted stars sits above the adjusted table. Minor; one default, one selector.
- **Power-simulation defaults are optimistic:** effect 0.10/day on 0.15 (a 75 % TGI at day 14, slope d = 2) gives 0.80 power at n = 5; realistic settings gave 0.33 (n = 5) and 0.54 (n = 8). No cage structure is simulated. Minor.
- **Power summary:** "Recommended N per group (smallest scenario): 9" headlines the N for the largest effect size offered (d = 1.5); d = 0.8 needs 26 (`R/mod_power.R:913`). Important for wording: drop "Recommended".
- **"PH assumption OK / met"** from a non-significant `cox.zph` with 18 events (`R/mod_survival.R:1312`, `:455`): say "no evidence against proportional hazards; the test has little power with few events".
- **Help says the randomisation test gives "an exact p-value"** while the default is 999 sampled permutations.

### Verified correct (so it is not re-audited)
- **lme4 path:** ANOVA F (193.84, 1224.44), emmeans and contrasts (-2.398, SE 0.169, df 22.3) identical to a hand refit; Holm, Bonferroni, FDR, none and Dunnett (= emmeans `mvt`) match. Type I of Treatment × Day without cage effects 0.03-0.06, including Gompertz growth and 4 arms.
- **AUC:** 8,225.6 against hand integration; the evaluable-day rule matches a hand calculation.
- **Growth delay:** per-animal times, KM medians, log-rank and Holm identical to `survfit`/`survdiff`; doubling time by hand; ties, nobody reaching the volume, an animal starting above it.
- **Randomisation test:** exact enumeration equals brute force (p 0.6 over 20; 0.1143 over 210); Monte-Carlo p is (1+b)/(1+B); per-arm Holm matches by hand.
- **Power:** N equals `power.t.test`; Dunnett critical values within 0.009 of `qmvt`; Schoenfeld events by hand (66; 19 per arm); the simulation agrees with an independent one (0.33/0.54 against 0.34/0.55) and has null size 0.05.
- **Survival:** Cox HR, CI, p, `cox.zph`, C-index and medians equal hand `coxph`/`survfit`; the Firth path equals `coxphf`; pairwise exact log-rank equals `coin`; cage permutation equals brute force (0.1 of 20; 0.0286 of 70).
- **AFT:** time ratios, intervals, Holm and AIC choice equal hand `survreg`.
- **Weight loss:** the Firth fallback runs and equals `coxphf`; cumulative incidence equals a multi-state `survfit`.
- **Dose-response:** EC50 2.40 [1.16, 4.98] equals the back-transformed `confint`; `lm` and `drm` AIC are comparable; Jonckheere-Terpstra equals `clinfun`.
- **Bliss:** arithmetic equals the hand calculation; the single-day verdict is calibrated (4.8-6.0 % in five scenarios without cage effects). Power at n = 8: 0.61 when the combination is 49 % of the Bliss-expected volume.

### 2.7 Bayesian models

**2.7.1 The default Bayesian tumour-growth result depends on the day origin. Severity: blocker for beta.**

**Evidence (executed).** `R/bayesian_tumor_growth.R:414` models raw `Day`, and `R/utils_bayes.R:747` puts `normal(0, sd)` on the treatment main effects, which are the arm differences at Day 0. `master_synthetic_data` with `cage_column = "Cage"`, defaults, changing only `Day <- Day + k` (lmer gives -2.398 for every k):

| First measurement day | Drug_A High − Vehicle (log scale) | Diagnostics shown |
|---|---|---|
| 0 | -2.41 [-2.79, -2.09] | 2 divergences |
| 7 | **-3.68 [-4.31, -3.09]** | 0 divergences, all Rhat ≤ 1.01, `clean = TRUE` |
| 14 | **-5.16 [-5.86, -4.49]** | Converged TRUE, 1,210 treedepth hits |
| 100 | -22 [-24, 0.7] | Rhat 1.57, ESS 7, 1,998/2,000 treedepth hits, yet `clean = TRUE` |

The prior forces the arms equal at Day 0; the offset goes into the cage random intercept (its SD rises from 0.066 to 0.59 to 1.20), which the contrast leaves out. `informative` with cage (-2.98) and `intercept_only` without cage (-3.18) are also wrong at day 7; `weakly_informative` with cage and the default without cage are right.

**Why it matters.** Days counted from implantation, with the first measurement on day 7-14, are routine. The effect is exaggerated about 1.5-fold on the log scale (3.6-fold as a ratio) under a green diagnostics banner. Together with 6.1 (day 343), a dated upload cannot give a sensible Bayesian fit.

**Fix.** Model time centred (Day minus the first or mean study day) and report at the same day as now; add a test that `Day + k` leaves the contrasts unchanged. Make `clean` FALSE when treedepth saturates.

**2.7.2 Arms with no events get prior-driven survival numbers and no note. Severity: important.** `R/bayesian_survival.R:640-665`. On the demo, Drug_A High (0/8 events) has a time ratio of 1.76 [1.44, 2.35] under the skeptical prior and 8.57 [2.0, 230] under the diffuse one, with a median survival of 32 to 144 days in a 26-day study. With no events in any arm it still returns a table. `aft_survival()` leaves such arms out with a note and `survival_statistics()` stops. Fix: a note on those rows, blank the median and HR, stop when there are no events at all.

**2.7.3 The demo with default settings shows sampler warnings, and the advice does not help. Severity: important.** The All Features demo with cage gives 2-28 divergences depending on prior; the README's Bayesian example run verbatim gave 56 divergences, Rhat 1.012 and `Converged = FALSE`, in 75 s against the stated "about 30 s". The dashboard's advice (more warmup) still left 8; `adapt_delta = 0.95` through brms directly gave 2, but no argument of `bayesian_tumor_growth()` reaches `control`, although `docs/BAYESIAN.md:70` says to pass it. Estimates did not move (-0.2045 against lmer -0.2047). Fix: default `adapt_delta = 0.95`, expose `control`, centre time, and make the README example one that converges.

**2.7.4 Smaller items (minor).**
- **PPC coverage and Bayes R² mislead for censored survival** (`R/utils_bayes.R:251-256`): for a correctly specified Weibull with 27 % events, coverage reads 18/66/91 at the 50/80/95 levels, and R² rises with censoring. Drop both for censored fits.
- **"Converged" covers fixed effects only** (`R/utils_bayes.R:1079`); the lowest ESS was on `sd_Cage`. The worker drops brms warnings (`R/job_registry.R:270`). `R/mod_survival.R:494` says ESS "> 400 per chain"; the flag is 400 in total.
- **`tg_priors(strength = "weakly_informative", sd = 1)`**, the roxygen example, silently ignores `sd`.
- **The HR has no interval** although per-draw values are available; the roxygen says it uses the "posterior-median shape" while the code (correctly) works per draw.
- **Interval types are mixed:** HPD for tumour-growth means and contrasts, quantiles elsewhere; `R/mod_tumor_growth.R:1185` calls HPD limits "2.5 % and 97.5 % bounds".
- **Result size:** the dashboard's tumour-growth result serialises to 30.5 MB, of which the posterior plot is 12.4 MB from 0.16 MB of draws; R20.80 is recorded as fixed, but the size is unchanged. Send `plots = FALSE` and draw from the stored draws.
- **Wording to change** in `docs/METHODS.md` ("Choosing between frequentist and Bayesian") and `docs/BAYESIAN.md`: "Frequentist CIs at small N are notoriously narrow / over-confident; the Bayesian path is more honest" (on the demo the HPD and Kenward-Roger widths are both 0.70); "N < 5 per group → Bayesian"; "the Bayesian prior makes uncertainty honest"; "the Bayesian result tells you what you actually believe"; "PH violated → switch to Bayesian AFT" (the default Weibull is itself a proportional-hazards model); "held-out data" for an in-sample check; "sampling takes a few seconds" (29-41 s here). Suggested: "At small N every method depends on its assumptions; a Bayesian fit states them as priors, and its result should be shown under at least two priors."

**Verified correct.** Formula, family and priors match BAYESIAN.md; strength, manual priors, cage, reference, chains, warmup, seed, family and random-effects structure all reach the model; `iter` is post-warmup and the dashboard label agrees. `cens()` is the right way round (76 % censored: time ratio 2.05 against survreg 1.90; flipped coding gives 1.13). Weibull median and HR are computed per draw. Weak-prior fits agree with lmer and survreg (-0.2038 against -0.2047; 1.573 against 1.575). The same seed gives identical draws fresh, cached, from the disk cache and on the dashboard worker.

## 3. Reproducibility

Every downloaded R script ran in a fresh R process and reproduced the dashboard's own tables: tumour growth (LME4 with three exclusions and Holm, Dunnett, AUC, growth delay, randomisation test on the worker, a small Bayesian fit), survival (Cox/Firth from a volume limit, cage permutation, AFT), toxicity (body weight, threshold, therapeutic window), dose response, synergy (single day and over time) and power (analytic, survival, simulation). The largest relative difference was 4.8e-15. Scripts use exported functions only, are deterministic text, replay the exclusions and preparation from the uploaded file, and warn on a package-version mismatch. The Bayesian survival script was not run.

### 3.1 SVG export silently produces no plots where R has no Cairo
**Severity:** important.

**Evidence (executed, browser).** `R/download_results.R:253-255`: `grDevices::svg()` only warns, `print()` opens the default pdf device, and the file name is returned without checking the file exists. On a Mac without XQuartz the ZIP had no `plots/` folder while its `README.txt` listed nine SVG files, and `Rplots.pdf` appeared in the working directory.

**Fix.** Return NULL unless the file exists with non-zero size; offer SVG only when `capabilities("cairo")` or `svglite` is available.

### 3.2 The README and report record little of the run
**Severity:** important.

**Evidence (executed).** The "Settings of the run" block reads only `analysis: therapeutic window` for a run that used a 10 % tolerability threshold, 300 bootstraps and a seed; `mode: apriori_lmm` for a power simulation; no chains, iterations or prior for a Bayesian fit. No README or report names the uploaded file, a checksum, the exclusions (150 of 425 rows excluded shows only `n_rows: 275`) or the seed, and the time is the download time.

**Why it matters.** The HTML report is what a biologist files with the study.

**Fix.** Build the block from the recorded call, and add the file name, size and MD5, the exclusions, the seed and the run time.

### 3.3 Seeds
- **Three seeded paths leave a fixed `.Random.seed` behind in a session that had none** (`R/permutation_trajectory.R:408-415`, `R/survival_statistics.R:549-554`, `R/utils_synergy.R:59-66`): the next `runif(1)` is the same in every session, and `man/perm_spec.Rd` says the state is restored. `me_with_seed()` does it correctly; route these through it. Minor.
- **Defaults are inconsistent:** `growth_delay`, `therapeutic_window_metric`, `analyze_drug_synergy`, `apriori_power_simulation` and `perm_spec` default to `seed = NULL` (two identical calls differ: synergy CI lower 49.5 against 52.4), while AUC draws, dose-response TGI and the cage permutation use fixed seeds. The dashboard always passes 20260730, so pressing Run twice gives identical numbers, but no tab shows or lets the user change it, and the Bayesian script relies on the default 42 without writing it. Minor.
- **Verified:** the same seed gives identical results for all 13 stochastic paths, under other RNG kinds, and in a `future` worker against the main session.

### 3.4 Smaller items
- The script's error for a missing data file is base R's `cannot open file`; say "run this from the unzipped folder".
- `Rscript analysis.R` writes `Rplots.pdf`.
- The script does not rebuild `growth_rates.csv`, `risk_table.csv`, `randomisation_test.csv` or the dose-response statistics table.
- Run history: three power runs all read "apriori_analytic"; two LME4 runs with different corrections read the same; the several-runs ZIP has no "Include my original file".

## 4. Performance

Timings were taken while the other reviewers were running (load average 45-165), so wall-clock figures are about 1.5-2× a quiet machine; ratios and profile shares are reliable.

### 4.1 The LME4 fit freezes the server on larger studies
**Severity:** important (a blocker if a tester uploads more than about 150 animals).

**Evidence (executed).** The dashboard always passes `include_diagnostics = TRUE` (`R/mod_tumor_growth.R:311`) and fits in the Shiny process; the per-animal influence refits (`R/utils_diagnostics.R:241`, from `R/tumor_growth_statistics.R:1259`) are 52 % of the time on the 48-animal demo.

| Study | As the dashboard calls it | Diagnostics off |
|---|---|---|
| All Features demo (48 animals) | 2.6 s | |
| 6 arms × 10, 20 days | 7.0 s | 2.0 s |
| 6 arms × 50 | 46 s | 3.0 s |
| 6 arms × 200 | 648 s | 7.1 s |
| 100 arms × 8 | 952 s | 86 s |

A second client's page load took 12.4 s during one fit on the demo (0.8 s idle). R20.76 moved influence from per-row to per-animal; the cost is still one refit per animal.

**Fix.** Compute influence when the Diagnostics tab is opened, or skip it above about 60 animals with a note; run the fit on the background worker as the body-weight model does.

### 4.2 Other hot spots
- **Growth delay:** 97 % of the time is `survfit()` inside the bootstrap (`R/growth_delay.R:95-98`, `:246-247`); 2.5-5 s at the default 1,000 resamples, in the Shiny process. A closed-form KM median was 27× faster in a trial (the tie convention at S = 0.5 needs matching). Important.
- **Every page request costs 0.53 s of CPU** in the one R process and returns 580 KB of HTML, because every tab's UI is rendered per request. Point health checks at a static asset; render once at start-up. Important.
- **Memory per session:** a 6.9 MB CSV (90,600 rows) with one AUC run grew the heap by 325 MB; `history_save()` (`R/run_history.R:103`) then spent 19.8 s writing a 52.9 MB `.rds` in the Shiny process, because results carry ggplots with their environments. Runs per session are uncapped, there is no row or arm cap, and the preview table sends every row to the browser (`paging = FALSE`, `R/mod_data_upload.R:625`). `check_study_data()` on 494k rows takes 13.6 s and 694 MB and reruns on every mapping change. Important; cap rows and animals at upload, page the preview, store history without plot environments.
- **Randomisation test:** two `lmer` fits per permutation and the per-arm tests are 72 % of it; 999 permutations take 16-156 s on the demos and hold the single worker, with no progress or cancel shown in the session a reviewer ran without the worker. Minor.
- **Power simulation:** 133 s at defaults, 81 % in `lmerTest::lmer` (R20.D6 decided).
- **Fast:** synergy, therapeutic window, dose response, Cox and AFT are all under 1 s on the demos; start-up to first page is about 4.7 s; brms and rstan are not loaded at start.
- **Reactivity verified:** nine style and model input changes after a run caused no refit; text inputs are debounced.

## 5. Robustness

Covered mostly in section 1. In addition:

- **Good messages exist for:** a reference group that is not present; fewer than 3 per arm; 1/2 event coding; weights in kg; cm³ volumes; reused cage labels; one cage per arm; a non-evaluable day.
- **Internal errors a biologist cannot act on (executed):** NA in treatment in `survival_statistics()` ("NAs are not allowed in subscripted assignments"); zero rows (`reference_group "Vehicle" is not one of the treatment arms: ""`); a text Volume in `dose_response_statistics()` (a multi-line rlang trace); doses written "30 mg/kg" ("No rows with dose 0"); a matrix input ("subscript out of bounds"); column names with spaces leak "variable '`Treatment Group`' is not a factor". Minor each.
- **Noise on clean data:** `weight_loss_threshold()` and `dose_response_statistics()` warn "NaNs produced", and drc's "Error in optim" prints to the console; the Dose Levels demo with defaults shows "consider transform = "sqrt"" (R syntax). Minor.
- **The data check** found negative volumes, duplicates, a ×10 slip, missing cells, weight drops and rows after an event on the right rows (40 seeded errors). It missed a ÷10 slip (below the 10th-percentile floor), unit mistakes (cm³, kg), event values other than 0/1, a cage shared by two arms, negative days, and arm names differing only by case or spaces ("vehicle", "Vehicle "), which become separate arms. Excel's trailing empty rows are reported as "Missing ID, arm or day". Important for the arm-name case: add a Problem for it.
- **Optional packages:** `run_dashboard()` without DT, shinyjs or future says which packages are required; `backend = "cmdstanr"` gives install instructions; the analysis functions run with every dashboard-only package hidden.

## 6. Usability of the dashboard

Driven in a real browser (shinytest2) with a lab-style variant of `data_template()`: 3 arms × 12 animals, 3 cages per arm, dates, length and width, body weight, two deaths. Screenshots are in `agent-ux/shots/`.

### 6.1 Reference Date defaults to the demo's date
**Severity:** blocker for beta.

**Evidence (executed, seen by two reviewers).** `R/ui_data.R:135-137` hard-codes `value = "2025-03-24"`. A file with dates from 2026-03-02 shows "Day Range Min: 343 — Max: 371" with no warning (`02_uploaded.png`), and Run Analysis then fails with "Model fitting failed (singular fit). Try increasing sample size or simplifying the random effects structure" (`04_tg_lme_after_run.png`); `tumor_growth_statistics()` on the same data fails with a day offset of 343 and succeeds with 0 or 100.

**Why it matters.** Any tester with a Date column gets an error on the first click that blames their sample size.

**Fix.** Default to the earliest date in the mapped column and say so beside the box; warn when the minimum day is large. Separately, centre Day inside the model so an offset cannot make it singular.

### 6.2 The ID column is auto-mapped to Width
**Severity:** blocker for beta.

**Evidence (executed; I re-ran it).** `R/helpers_data.R:895-897`, `:948-951`: the "contains" fallback matches "id" inside "W**id**th".

```r
mouseExperiment:::detect_columns(c("Mouse", "Group", "Date", "Length_mm", "Width_mm"))$id
#> "Width_mm"
```

In the browser the ID shows a green tick on `Width_mm`, cages show "Mice 28", and the data check reports 197 single-measurement animals. "Animal", "Arm" and "Study Day" are not recognised at all.

**Fix.** Match whole tokens; add `mouse`, `animal`, `subject`, `arm`; never choose a column already used for another role; show "please check" for a fuzzy match.

### 6.3 More than six arms: points silently dropped
**Severity:** important.

**Evidence (executed).** With 12 arms only six have points and legend keys until the "Groups" panel is opened ("The shape palette can deal with a maximum of 6 discrete values"; `45_12arms_rates.png`, `46_12arms_rates_groups_open.png`). Axis labels overprint and the KM plot with long names collapses to zero width.

**Fix.** Always pass a full manual shape scale; wrap or rotate labels; put the KM legend below.

### 6.4 Results stay on screen, unlabelled, after settings change
**Severity:** important.

**Evidence (executed, two reviewers).** After changing the control group, an exclusion or the volume mapping without re-running, the tables still show the old run under "Analysis completed successfully!" while the sidebar names the new reference (`35_stale_tg.png`). Switching demo dataset keeps the previous dataset's warnings in the status box. Exports are consistent with the run shown.

**Fix.** A banner "Settings changed since this run: press Run Analysis", or clear the result.

### 6.5 Layout
**Severity:** important.

Plots are a fixed 800 px and overflow their card (page scroll width 1,453 at a 1,400 px viewport); at 800 px the sidebar shrinks to 135 px, "Run Analysis" is clipped and warnings wrap one word per line (`44_w800_syn_plot.png`). Fix: `max-width: 100%` on plot images; stack the sidebar below about 992 px.

### 6.6 Friction and wording (minor each)
- The Comparisons table has 19 columns, with `p.value` beside `P_Value_Raw` and `P_Value_Adjusted`, and "Lower 95% CI" identical to "Lower 95% CI (adjusted)"; in the CSV and the HTML report the columns are still `lower.CL`/`upper.CL` with no level, so R23.23 is not applied there.
- Review IDs appear in user-visible text: "R14.3: this tab does not report..." (`R/ui_tumor_growth.R:287`), "R14.7:" (`:479`).
- Code identifiers in summaries: "Detected design: nested_replicated", "Family: vs_reference", "Statistical Method: cox", `Status_CR`, `($delay_table)`, raw `Inf` for "not reached".
- Arm labels append the dose: "Vehicle 0", "Compound X 10 mg/kg 10"; KM legends read "Treatment=...".
- The KM risk table is not aligned with the curve's axis.
- Growth curves draw dashed extrapolated volumes "after mouse death" by default (to 8,800 mm³ here; the animals were removed at a limit).
- Toxicity subtracts tumour mass by default; the body-weight model has no cage term while Tumor Growth adds one.
- All Features demo, Synergy defaults: Drug A = "Drug_A High 30", Drug B = "Drug_A Low 5", two doses of one drug.
- Mapping body weight as Volume runs "successfully"; a plausibility note would help.
- The Tumor Growth Info tab is 6,800 px of text, Help 5,750 px without a table of contents; the preview shows Volume to 13 decimals; downloads default to 800 × 550 px at 100 dpi.
- Feedback is by GitHub Issues only; testers without an account have no route.
- **Verified good:** semicolon/decimal-comma and tab files load; a missing treatment column and an `.xlsx` give clear messages; pressing Run twice ran one analysis; no console errors; all internal links resolve; every ZIP has a README, script, lock file, tables, plots and report.

## 7. Accessibility

- **Palette (important).** The default is `scales::hue_pal()` (`R/helpers_plot.R:127`). Minimum pairwise colour distance (CIEDE2000) under simulated deuteranopia is 5.9 with 3 or 6 arms and 0.9 with 8; Okabe-Ito, which is offered but not the default, gives 11.5 with 6. Lines (KM, growth, weight) vary by colour only. Arms change colour between tabs: Vehicle is red on Tumor Growth and blue on Survival and Toxicity. Fix: Okabe-Ito by default up to 8 arms, linetypes on line plots, one arm-to-colour mapping everywhere.
- **Contrast below 4.5:1 in light mode (minor to important):** green "valid" labels 1.88; "Save Preset" 2.09; Info-tab badges 1.95-3.96; `.text-muted` help text on grey panels 3.55 (11+ per page); links on grey panels 3.45.
- **Dark mode (important if kept):** Info panels are 1.32:1 on 137 paragraphs, table headers 1.3-1.4:1, and the toggle is the navbar image with `tabindex=-1`, so the keyboard cannot reach it. Fix it or hide it for the beta.
- **Keyboard and screen readers (minor to important):** `<html lang>` is empty in the app and the reports; all 22 plots have `alt="Plot object"`; no `<h1>`, `main` landmark or skip link; heading levels jump; some navbar tabs get `tabindex=-1` and are skipped by Tab; the navbar focus ring is invisible; no alert has `role="status"`/`"alert"`; per-group colour and shape inputs have no label; group reordering is drag-only; disabled tabs do not say why.
- **Good:** other inputs are labelled, help tips are focusable, collapsible sections work with Enter and Space, the start-up modal traps focus.
- Not used: axe-core (no local copy) or a real screen reader.

## 8. CRAN readiness

`R CMD build` and `R CMD check --as-cran` were run on the tarball (1.6 MB; installed size 3.4 MB) with ggplot2 4.0.4 first on the library path: **1 ERROR, 1 WARNING, 4 NOTEs**, of which the ERROR and WARNING are local only (`pdflatex is not available` for the PDF manual). The NOTEs: new submission with `cmdstanr` from `Additional_repositories`; README/NEWS not checkable without pandoc on PATH; HTML Tidy too old; the manual `.tex` left by the failed PDF step. Code, documentation, examples, vignette and tests all passed. The check with the Mac's ggplot2 3.5.2 was not run for lack of time; the full suite was run with 4.0.4 only.

### 8.1 The test suite takes 10-13 minutes on the CRAN path
**Severity:** blocker for CRAN.

**Evidence (executed).** Under `R CMD check` (no `NOT_CRAN`): `Running 'testthat.R' [10m/13m]`, `[ FAIL 0 | WARN 20 | SKIP 116 | PASS 3064 ]`. A separate run with `NOT_CRAN=false` ran 834 test blocks and skipped only the 36 Stan and multisession ones. Slowest non-Stan files: `code_review_round20_majors` (86 s), `code_review_round3` (48 s), `round21-labels` (44 s), `apriori_power_simulation` (43 s), `reproduce-script` (39 s), `round21-background` (38 s).

**Why it matters.** CRAN expects a check to finish in about 10 minutes in total; a suite this long is routinely sent back.

**Fix.** `skip_on_cran()` on the module, script-replay, simulation and review-round regression files, keeping a fast core of reference-value tests; add a CI job with `NOT_CRAN=false` and a time budget.

### 8.2 Examples
**Severity:** blocker for CRAN (the 9 s example); minor otherwise.

`trajectory_permutation_test` took 9.1 s under check (4.0 s for its non-`\donttest` part in a separate timing; the limit is 5 s). `apriori_power_simulation` 2.5-4.4 s, `tumor_growth_statistics` 1.7-3.2 s. `--run-donttest` (which CRAN also runs on submission) takes 134 s: `plot_posterior` 51-88 s, `bayesian_tumor_growth` 26-52 s, `bayesian_survival` 20-43 s. Fix: shrink the permutation example; wrap the Stan examples in `if (interactive())` or make `plot_posterior`'s reuse a small fit.

### 8.3 What else must change before submission
- **NEWS.** There is no `NEWS.md`; `CHANGELOG.md` is in `.Rbuildignore`. Add a short `NEWS.md` (important).
- **Version.** 0.65.0 with 3,500 lines of changelog is fine, but decide the CRAN version (0.9.0 or 1.0.0) and trim review IDs from user-facing text.
- **Help pages.** 247 of 297 Rd files are `\keyword{internal}` pages for unexported dashboard functions; they have no `\value` and CRAN reviewers ask for one on every page. Use `@noRd` (important). All 45 exports have `\value` and examples, and their documented arguments match `formals()`.
- **Review IDs in help.** All exported help pages cite `CODE_REVIEW.md` or IDs such as R20.6 (90 mentions in `man/`), a file CRAN users cannot see (minor).
- **README links** to `docs/dashboard/*.md` and `CODE_REVIEW.md` are relative links to build-ignored files; use full GitHub URLs (CRAN's URL check flags relative links that do not resolve).
- **DESCRIPTION.** `Author:` and `Maintainer:` duplicate `Authors@R`; remove them. Put software names in single quotes and add a method reference in the Description (`<doi:...>`, e.g. for Bliss, Schoenfeld) as CRAN asks. Title "Analysis of Mouse Tumor Growth Experiments" is fine. Consider `inst/CITATION` (the README asks for `citation("mouseExperiment")`). `LICENSE` is the correct two-line form.
- **`Additional_repositories` for cmdstanr** is accepted practice, with a NOTE to explain in `cran-comments.md`. The README and `R/utils_bayes.R:196` give `mc-stan.org/r-packages` while DESCRIPTION gives r-universe; use one.
- **Hard dependencies.** 19 non-base Imports including `brms` and `rstan` (the README records why). Under CRAN's limit of 20, but every one is a way to be archived; `anytime`, `car`, `clinfun`, `coin` and `mvtnorm` are each used for one thing and could be Suggests with a guard, if the maintainer's decision on brms (README, R3-L/R4) is kept for the Stan stack only.
- **Writing outside tempdir.** Nothing found in examples, tests or the vignette (a tree diff after test runs is empty; `data_template()` writes nothing by default). Two things to fix: SVG export without Cairo leaves `Rplots.pdf` in the working directory (3.1), and three seeded paths leave `.Random.seed` set (3.3). `options(shiny.maxRequestSize)` in `R/app.R:31` is set when the app starts and not restored; set it through `shinyApp(options=)` or restore on stop.
- **`utils::installed.packages()`** (`R/reproduce_script.R:308`) is discouraged by CRAN as slow; use `loadedNamespaces()` with `packageVersion()`.
- **Cores.** Bayesian examples use 2 chains; the dashboard sets `cores = chains` (fine interactively).
- **CI.** One job: ubuntu-latest, R release. CRAN checks Windows, macOS, R-devel and old-release, and DESCRIPTION claims R ≥ 4.1 untested. Add the matrix, and run `devtools::check_win_devel()` and `rhub` before submitting (important).
- **ggplot2 4.** The suite passes under 4.0.4 with deprecation warnings: `geom_errorbarh()` (use `geom_errorbar(orientation = "y")`).
- **Spelling.** "tumor"/"tumour" and "analyze"/"analyse" are mixed; add `Language: en-GB` or `en-US` and an `inst/WORDLIST`.

### 8.4 Suite result
Full suite, ggplot2 4.0.4, `NOT_CRAN=true`, on a `git archive` copy: 3,455 expectations, 1 failure, 1 skip, 20 warnings. The failure (R22.18, `.Rbuildignore` names `.git`) is an artefact of the copy having no `.git`. The skip is the cmdstanr-absent test. One reviewer killed headless Chrome processes machine-wide at about 01:25; the browser tests in this run were not affected (no failures).

## 9. Documentation accuracy

- **`docs/METHODS.md` result tables are stale (important; executed).** Tumour growth lists `all_pairwise_comparisons`, `reference_comparisons_dunnett`, `tumor_growth_plot`: none is returned by the function (the dashboard adds the first two). Survival lists `km_fit`, `cox_model`, `log_rank_test`, `ph_test_table`, `concordance`: the real fields are `model`, `ph_test`, `c_index`, `results`. Body weight says "random intercept per animal"; it is `(1 + Day | Animal)`. "`time_column` Numeric or Date, auto-converts" is wrong: a Date column errors. `n_sim` should be `n_simulations`. Line 316 ends mid-sentence ("The EC50 "). "Dashboard `docs/ARCHITECTURE.md`" should be `docs/dashboard/ARCHITECTURE.md`.
- **`docs/dashboard/DATA_FORMAT.md` describes validation that does not exist (important; executed).** §5 says negative volumes, event values other than 0/1 and an ID in two treatments are rejected and duplicates averaged; `validate_uploaded_file()` accepted all of them. §1's table says comma-only and no TSV above a paragraph saying otherwise; "four formulas" is six; `R/helpers.R` does not exist; old `v26.09.x` version numbers remain, also in Help (`R/ui_help.R:282`, `R/mod_toxicity.R:245`).
- **README (minor).** `surv$method_used # "coxphf" (Firth) by default`: the default is Cox; Firth runs only when an arm has no events. "Analytic (t-test / ANOVA)" is stale since 0.24. "tg_mcmc ... bundles the four MCMC arguments" lists five. Compile time is "20 s", "30 s" and "two minutes" in different places. The Bayesian example does not converge as written (2.7.3).
- **`docs/BAYESIAN.md` (minor).** `ESS_Bulk/ESS_Tail` are `Bulk_ESS/Tail_ESS`; `nuts_diagnostics` is one row (`n_divergent, n_max_treedepth, ebfmi_min, clean`), not one per chain; `P_Direction` is `P_direction` and is max(P>0, P<0), not "P(effect > 0)".
- **Help pages (minor).** `survival_statistics` `\value` omits `c_index`, `cage_permutation`, `cage_caveat`, `randomisation_unit`, and says the reference defaults to "first alphabetically" (it errors when no control is recognised); `tumor_growth_statistics` omits `permutation_test`. Stale text: `R/tumor_growth_statistics.R:551` (GAMM), `R/utils_contrasts.R:90` ("independent Welch t-tests" on the AUC path), `R/apriori_survival_power.R:50` ("halving of the hazard" with HR = 0.3).
- **Vignette (minor).** Printing `tg$pairwise_comparisons` shows `P_Value_Raw 0.000000e+00` for 1.2e-12; "cages 1 to 4" (the data has 1 to 8); "`coxph` says so in its warning" with no warning shown. It knits in 11 s without Stan.
- **Verified:** Help's auto-detect table (all 50 listed names detected in the right role), the 30 MB limit, the 4-fold jump rule, the evaluable rule and the 66 Schoenfeld events match the code; all non-Bayesian README blocks run; dataset docs match the columns.

## 10. Security and privacy of the public dashboard (design level)

### 10.1 The compiled-model cache on disk contains users' study data
**Severity:** blocker for beta if testers upload real data.

**Evidence (executed, two reviewers independently).** `me_model_cache_put()` (`R/utils_bayes.R:947-953`) drops only the draws; the cached fit keeps `$data`. A fit of the weight demo with one arm renamed to a marker left a 1.95 MB file holding all 98 rows and the marker; the tumour-growth template holds every row (log volume, arm, day, animal key, cage) and the animal keys again in `ranef`. On the server the directory is a volume that survives deploys and keeps the 40 most recent models, evicted by count, never by age. About says "Uploaded data stays in your session on this server" (`R/ui_help.R:424`). Not recorded under R23.29.

**Fix (tested by a reviewer).** A template whose data is two dummy rows, with `stanvars` removed, gives identical draws through `update(newdata =)`. Strip `data`, `ranef` levels and `stanvars` before caching, clear the existing volume once, and add a test that no input string is in the file.

### 10.2 Limits on resampling and MCMC counts exist only in the browser
**Severity:** important.

**Evidence (executed locally).** The `numericInput` `max` values are not enforced on the server. Synergy accepted a bootstrap count ten times its UI maximum and ran 94 s in the Shiny process (`R/mod_synergy.R:566,594`; `R/mod_toxicity.R:874` is the same pattern); a queued Bayesian fit carried chain and iteration counts far above the UI limits (`R/mod_tumor_growth.R:233-235`, `R/mod_survival.R:844-846`); permutations and power simulations are unbounded (`R/mod_tumor_growth.R:267`, `R/mod_power.R:798,837`). Only growth delay clamps (`R/mod_tumor_growth_endpoints.R:158`). A job outlives its session and can hold the single worker for up to 4 hours. The one-job limit is per browser identity, with no global queue cap; there is no idle timeout or rate limit in this repo.

**Fix.** One clamp helper applied to every count on the server before the call (and validation in the package functions), a global queue cap, and a wall-clock limit per job.

### 10.3 Cancel and worker death
**Severity:** important.

**Evidence (executed on macOS).** `R/job_registry.R:181-187`, `:263-268`. Cancelling a 4-chain fit killed the worker but left its four chain processes running, then idle holding 1.6 GB in total, still there after 4 minutes. After the worker was killed outright mid-fit (as an out-of-memory kill would do), the job still read "running" 401 s later and the next job was still queued at 601 s.

**Fix.** Kill the worker's process group on cancel and eviction; detect a dead worker by PID and fail the job with a message.

### 10.4 What is logged and kept, and what users are told
**Severity:** important for the beta.

- **Logs.** The upload log line includes the uploaded file's name (`R/logging.R:47`, from `R/mod_data_upload.R:179`), and `safe_analysis` logs warnings and errors verbatim (`R/helpers_ui.R:197,204`), which quote arm and column names.
- **Retention.** `docs/dashboard/SECURITY.md` says data is in memory only. It is also in run-history files in tempdir (deleted at session end, left after a crash), in the job registry for 30 minutes after completion, in the worker, and in the model cache (10.1).
- **Privacy text.** The only statement is on About; nothing at the upload control or in the start-up disclaimer. It says "no cookies" although the app sets a 24-hour session cookie. There is nothing a data-protection officer would need: operator, server location, retention, logs, deletion, contact.

**Fix.** Log a hash or nothing for the file name and error classes rather than messages; add a short privacy section stating the above next to the upload control; recommend the local app (`run_dashboard()`) for confidential studies.

### 10.5 Smaller items
- **Manual-prior fields** are formatted into the prior string without a numeric check (`R/mod_tumor_growth.R:201-208`); a non-numeric value sent for a numeric input was queued verbatim and would reach the model code, forcing a fresh compile and cache entry each time. Coerce with `as.numeric()`, require finite values in range. Important (hardening).
- **The uploaded file name** is written into a comment of the generated R script without removing line breaks (`R/reproduce_script.R:97`), so a crafted name could put text outside the comment. Strip control characters or `deparse` it. Every argument value already goes through `deparse`. Minor.
- **The Content-Security-Policy recommended** in SECURITY.md and DEPLOYMENT.md:301 would break the app (`shinyjs::runjs` and htmlwidgets need `'unsafe-eval'`; the analytics host is missing). Minor (docs).
- **Exported CSVs** do not neutralise cells beginning with `=`, `+`, `-` or `@` (`R/download_results.R:206`); arm names such as "+aPD1" will also be misread by Excel. Document or offer an Excel-safe option. Minor.
- `target="_blank"` links lack `rel="noopener"`; the base image is pinned by tag, not digest. Minor.
- **Verified:** no `eval`/`parse` of user strings; markup in arm, cage, reason values and the file name created no elements on the tabs visited; no `escape = FALSE`; uploads are read as text only; presets are JSON with whitelisted fields; job identities come from a 256-bit random cookie; all front-end assets are bundled; the container runs as non-root; analytics events carry no study strings; ZIPs are built in a per-download temp directory.

## 11. Missing functionality, ranked by value to preclinical scientists

This ranking is my judgement from what comparable tools offer and what the reviewers ran into; none of it was requested by a user.

1. **Excel input.** Read `.xlsx` directly (one sheet), or at least detect it and say how to save as CSV. Most labs keep caliper data in Excel, and most ingestion problems in section 1 come from the CSV export step.
2. **Wide-format input.** One row per animal with a column per day is the commonest layout for caliper sheets; a "my days are in columns" option would remove the largest reshaping barrier.
3. **Per-arm growth-rate comparisons** (slope contrasts with a TGI-style effect on the natural scale), as the primary pairwise table (2.4).
4. **Individual-animal ("spider") plots per arm and a waterfall of best response or change at the endpoint.** Individual curves exist in the growth plot; a faceted per-arm view and a waterfall are what reviewers and journals ask for. (mRECIST categories were removed in R23.1 for stated reasons; a plain waterfall of percent change needs no categories.)
5. **Tumour-free / complete-regression counts per arm** and time to regression, common in immunotherapy studies.
6. **A methods paragraph for the paper**, generated from the recorded run (model, correction, software versions), beside the R script.
7. **A seed input and the seed shown in the report** (3.3).
8. **Restricted mean survival time** as the alternative when proportional hazards fail and events are few; it needs no distributional assumption, unlike AFT (2.3).
9. **Randomisation of animals to arms** at enrolment (balanced on starting volume and cage): the step before the analysis, and what makes the randomisation tests valid.
10. **Combination designs beyond one dose pair:** highest-single-agent as a second reference model, and a dose-matrix layout.
11. **Multiple tumours per animal** (bilateral flank), with animal as a random effect above tumour.
12. **GraphPad Prism export** (`.pzfx` or a Prism-ready table), since many users will finish figures there.

## 12. Test suite quality

### 12.1 Twelve of 44 one-line mutations survive
**Severity:** important.

**Evidence (executed).** Each mutation was made in a fresh copy and every test file matching the feature's keywords was run (without the Stan and browser files).

| Survived (tests stay green) | Mutation |
|---|---|
| Firth HR `exp(coef)` → `exp(0.5 * coef)` | `R/survival_statistics.R:869` |
| Cox p-value halved | `R/survival_statistics.R:1022` |
| Randomisation-test p-value halved | `R/permutation_trajectory.R:471` |
| Synergy interval 95 % → 80 % (the verdict rests on it) | `R/analyze_drug_synergy.R:470` |
| Therapeutic-window TGI interval 95 % → 90 % | `R/therapeutic_window_metric.R:315` |
| EC50 interval `qt(0.975)` → `qt(0.9)` | `R/dose_response_statistics.R:758` |
| Growth-delay bootstrap interval 95 % → 80 % | `R/growth_delay.R:112` |
| `aft_survival(conf_level =)` ignored | `R/aft_survival.R:127` |
| `tumor_density` ignored | `R/utils_volume.R:50` |
| `weight_loss_threshold(baseline_day =)` ignored | `R/weight_loss_threshold.R:129` |
| `additivity_margin` ignored | `R/analyze_drug_synergy.R:328` |
| Volume-limit event `>=` → `>` | `R/helpers_data.R:289` (re-run against 68 files) |

The 32 killed include: p-adjustment ignored (lme4, AUC, survival, growth delay), HR flipped, cage term dropped, event indicator swapped, seed ignored, the evaluable-day rule, exclusions, decimal comma, Bliss made additive, Dunnett swapped for Bonferroni, the Schoenfeld formula, and the R script omitting `p_adjust_method`. Several are caught by one test only.

**Why it matters.** A regression that narrows an interval, halves a p-value or drops an argument would ship unnoticed; this is failure mode 1 of earlier rounds (an argument that never reaches the model) without a guard.

**Fix.** Reference-value tests: Firth HR against `coxphf` and Cox p against `summary(coxph)`; `tumor_growth_statistics` against a direct `emmeans` call; the permutation p on a tiny enumerated design; interval quantile checks for synergy, EC50, therapeutic window and growth delay; "changing argument X changes the output" for the four ignored-argument cases; a volume exactly at the limit. And tests for the blockers in this report: a trailing empty row (1.1), the monotone fixture (2.1), "Vehicle"/"Vehicle + X" (1.2), a `Width` column (6.2), `Day + k` invariance (2.7.1).

### 12.2 Other points
- **Coverage** is 84.9 % of lines without Stan fits. Uncovered branches that matter: the `coin` fallback and the sampled cage-permutation p (`R/survival_statistics.R:807-817`, `:549-569`), `random_effects_specification = "none"` (`R/tumor_growth_statistics.R:278-307`), the `car::Anova` fallback (`:1047-1055`), every dose-series validation error (`R/dose_response_statistics.R:231-290`), "no evaluable day" (`R/utils_evaluable.R:181-210`), the weight-loss Firth refit (`R/weight_loss_threshold.R:325`).
- **`coverage.R` aborts** at the first failing test and does not instrument the roughly 55 files that reach internals through `asNamespace()`; use `covr::package_coverage(type = "none", code = ...)`. Minor.
- **Tests that cannot fail (minor):** `test-survival_statistics.R:114-137` and `:217-229`, `test-dose_response_statistics.R:119-128` assert only on their own reference computation; `skip_if(is.na(col))` guards turn a renamed field into a skip; `test-plot_functions.R` checks class only; at least 67 test blocks assert on source text; `test-readme.R` checks "no error" with warnings suppressed and never runs the Bayesian blocks (which do not converge, 2.7.3).
- **Good:** only 2 of 847 blocks have all expectations inside a conditional; no test leaves files behind; browser tests skip on CRAN; the suite passes under ggplot2 4.0.4.

## 13. Anything else before a public beta

- **Tell testers what to test and where to report.** A feedback route that does not need a GitHub account (an email address or form in About and in the start-up modal), and a line asking for made-up or demo data in reports.
- **Recommend the local app for confidential data** in the start-up modal until 10.1 and 10.4 are fixed.
- **Production runs 0.59.1** while this review is of 0.65.0: the beta should start from a release that includes Round 24 and the blockers here, since testers' reports will otherwise be about a version six releases old.
- **A bound on study size** (rows, animals, arms) with a clear message is the cheapest protection for a shared single-process server (4.1, 4.2).
- **Health checks** should hit a static asset, not `/` (4.2).
- **Hide dark mode** or fix it (section 7).

## What I could not check, and why

- **Five of the eight parallel reviewers were stopped by a usage limit** and reported only what they had already verified. Not reached as a result: calibration (type I, power) of the trajectory randomisation test for mouse and cage units, where one dataset showed an exact per-arm p of 0.26 against a chi-square LRT p of 0.0017 and may indicate low power when slopes vary between animals; coverage of the EC50 interval; small-N coverage of Bayesian against frequentist intervals; body-weight models with loss followed by recovery.
- **`R CMD check` with ggplot2 3.5.2**, and the full suite with it: only the ggplot2 4.0.4 runs were done.
- **The PDF manual** (no `pdflatex` on this Mac), HTML validation (old Tidy), and README/NEWS rendering inside the check (pandoc not on PATH): these parts of `--as-cran` did not run.
- **Windows, R-devel and old-release** behaviour; `urlchecker` and `spelling` were not run.
- **The hosted site and the server:** nothing was fetched from mouseexperiment.com, no ssh, the VPS repo was not read. Container memory under concurrent sessions, proxy headers, rate limits, whether the Linux image has Cairo for SVG, and the cmdstanr backend are unverified.
- **In a browser:** Bayesian survival, the resume banner, a second user's experience during a long run, and the dashboard path for findings 1.1, 1.3, 1.5 and 2.1 (verified at package level; the dashboard code that passes the data through was read, not driven).
- **Accessibility** was checked by DOM queries and computed styles in headless Chrome, not with axe-core or a screen reader.
- **Timings** were taken on a heavily loaded machine (eight reviewers, the suite and the check at once); treat absolute numbers as upper bounds.
- **Cage-effect sizes** in the calibration simulations are the reviewers' assumptions, not estimates from real studies; the direction of the findings does not depend on them, the size does.
- **Reproductions by a second pair of eyes:** I re-ran findings 1.1, 1.2, 2.1 and 6.2 myself and read the cited lines for 6.1; the rest rest on one reviewer's executed scripts, kept under `/private/tmp/overnight-review-20261203-work/`.

## Addendum (2026-12-03, later the same day): the checks the usage limit cut short

A second run finished the three calibration checks listed in the first bullet above; the results are in `2026-12-03-followup-calibration.md`, beside this file.

- **Trajectory randomisation test:** calibrated when the permuted unit is the randomised unit (3.3-6.8 % at 5-12 animals per arm; per-arm Holm family-wise 4.5-6.0 %), with 3-7 points less power than the lme4 test. The "exact p 0.26 against chi-square p 0.0017" above was the chi-square p being wrong: the `Model_P` column rejects a true null 41-48 % of the time when growth rates differ between animals. With unit = "mouse" and cage-level rate effects, 12-19 %. Per-arm tests with 4 cages per arm can never reject, and no warning says so.
- **EC50 interval:** covers 95-99 % mid-range where it is reported; the fit returns no EC50 in 10-17 % of studies mid-range and 36-42 % near the top dose, because of the lower bound passed to drc, and gives intervals spanning more than four orders of magnitude in 22-42 % near the top. **New blocker:** a dose series that R writes in scientific notation (0, 0.5, 1, 10, 100, 1000) stops `dose_response_statistics()` with "subscript out of bounds".
- **Small-sample coverage:** without cage effects the default Bayesian interval for the growth-rate difference covers 95-97 % and the lme4 t interval 93-97 % at 5 and 8 animals per arm; with cage-level rate effects both fall to 78-79 % at 8 per arm. 77-80 % of default Bayesian fits at 5 per arm report divergent transitions.
- **Still not run:** Bayesian survival against Cox at small N, and body-weight models with loss followed by recovery.
