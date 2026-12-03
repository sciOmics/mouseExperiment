# Follow-up statistical checks, mouseExperiment 0.65.0 (commit 4038c8b)

The three checks that the usage limit cut short in the overnight review (`2026-12-03-beta-cran-review.md`, "What I could not check"), run the same day by a second Claude Fable 5.2 session against the installed 0.65.0. No package code was changed. The scripts (`c1_perm.R`, `c1b_mech.R`, `c2_ec50.R`, `c3_bayes.R`, `c3_common.R`, analysis `an12.R`, `an3.R`), the per-scenario results and the logs are in `/private/tmp/overnight-review-20261203-work/followup/` on the review Mac and are not committed. The items they led to are in `CODE_REVIEW.md`, Round 25 (R25.8, R25.17, R25.23, R25.27-R25.29, R25.45).

Monte-Carlo SE of a rate p over n replicates is sqrt(p(1-p)/n): at p = 0.05 it is 0.007 (n = 800), 0.010 (n = 500),
0.011 (n = 400), 0.013 (n = 300); at p = 0.5 it is 0.025 (n = 400); for coverage 0.95 it is 0.005 (n = 2000), 0.010 (n = 500).

Simulator for checks 1 and 3: `agent-growth/fixture.R::gen_study` (exponential growth, rate 0.12/day, 13 measurement days to day 28,
intercept SD 0.3, residual SD 0.18 on log volume, animals removed after first volume >= 1500 mm3 unless "no dropout").
"Slope variation" = between-animal slope SD 0.025; "cage effects" = cage intercept SD 0.3 and cage slope SD 0.02 (assumed sizes).

---

## 1. Trajectory randomisation test (`trajectory_permutation_test()`)

**Design.** 34 scenarios, 300-800 replicates each, 199 permutations (exhaustive enumeration where the package chooses it), rejection at p <= 0.05.
Compared per replicate: the randomisation p; the test's own chi-square LRT p (`lrt_p_asymptotic`, shown as `Model_P`);
the lme4 path's Treatment x Day F test (`tumor_growth_statistics()$anova`); a reference permutation test on per-animal OLS slopes of log volume
(Welch t; cage means of slopes when unit = "cage").

### Type I error (two arms; true rate 0.05)

| Scenario | n/arm | n rep | Randomisation | Chi-square LRT (`Model_P`) | lme4 F | Slope permutation |
|---|---|---|---|---|---|---|
| mouse, no slope variation | 5 / 8 / 12 | 300 each | 0.033 / 0.033 / 0.050 | 0.030 / 0.030 / 0.043 | 0.017 / 0.013 / 0.030 | 0.033 / 0.023 / 0.067 |
| mouse, slope variation | 5 / 8 / 12 | 500 each | 0.068 / 0.054 / 0.054 | **0.484 / 0.454 / 0.410** | 0.068 / 0.040 / 0.062 | 0.060 / 0.040 / 0.058 |
| mouse, slope variation, no dropout | 8 | 300 | 0.050 | **0.473** | 0.053 | 0.057 |
| **unit = mouse, cage effects present** (2, 2, 3 cages/arm) | 5 / 8 / 12 | 800 each | **0.117 / 0.190 / 0.177** | 0.604 / 0.637 / 0.610 | 0.124 / 0.205 / 0.181 | 0.117 / 0.200 / 0.179 |
| unit = cage, cage effects, 4 cages x 2 / 4 x 3 / 5 x 2 | 8 / 12 / 10 | 800 each | 0.035 / 0.025 / 0.046 | 0.554 / 0.616 / 0.566 | **0.100 / 0.147 / 0.095** | 0.040 / 0.039 / 0.050 |
| unit = cage, no cage effects, 4 x 2 | 8 | 400 | 0.033 | 0.460 | 0.050 | 0.040 |

### Power (two arms)

| Scenario | n/arm | n rep | Randomisation | Chi-square LRT | lme4 F | Slope permutation |
|---|---|---|---|---|---|---|
| mouse, no slope variation, rate difference 0.01 | 5 / 8 / 12 | 300 each | 0.527 / 0.733 / 0.913 | 0.670 / 0.833 / 0.947 | 0.520 / 0.723 / 0.927 | 0.470 / 0.750 / 0.907 |
| mouse, slope variation, rate difference 0.03 (25 %) | 5 / 8 / 12 | 400 each | 0.355 / 0.525 / 0.662 | (0.853 / 0.930 / 0.963) | 0.407 / 0.585 / 0.728 | 0.378 / 0.578 / 0.730 |
| same, no dropout | 8 | 400 | 0.578 | (0.973) | 0.588 | 0.580 |
| mouse unit, 4 cages x 3, no cage effects, 0.03 | 12 | 400 | 0.698 | (0.970) | 0.757 | 0.760 |
| **cage unit**, 4 x 3, no cage effects, 0.03 | 12 | 400 | 0.448 | (0.960) | 0.770 | 0.502 |
| cage unit, cage effects, 4 x 2 / 4 x 3 / 5 x 2, 0.03 | 8 / 12 / 10 | 400 each | 0.163 / 0.170 / 0.287 | (0.818 / 0.873 / 0.840) | (0.398 / 0.627 / 0.510) | 0.190 / 0.220 / 0.323 |

Figures in brackets come from tests that do not hold 5 % in that setting, so they are not power.

### Three arms: overall test and per-arm Holm-adjusted tests (`$by_arm`, arm A has the effect, arm B none)

| Scenario | n rep | Overall | Holm: A | Holm: B | Any arm (null: FWER) | Chi-square + Holm, any arm | Slope perm + Holm, A / any |
|---|---|---|---|---|---|---|---|
| mouse null, n = 5 | 400 | 0.048 | 0.020 | 0.028 | 0.045 | **0.585** | 0.007 / 0.025 |
| mouse null, n = 8 | 400 | 0.043 | 0.030 | 0.033 | 0.058 | **0.625** | 0.030 / 0.055 |
| mouse null, n = 12 | 400 | 0.062 | 0.037 | 0.035 | 0.060 | **0.637** | 0.028 / 0.045 |
| mouse, A differs by 0.03, n = 8 | 300 | 0.560 | 0.393 | 0.040 | 0.410 | 0.967 | 0.413 / 0.423 |
| mouse, A differs by 0.03, n = 12 | 300 | 0.730 | 0.563 | 0.040 | 0.573 | 0.990 | 0.600 / 0.603 |
| cage null, 5 cages x 2, cage effects | 400 | 0.048 | 0.028 | 0.030 | 0.058 | 0.698 | 0.028 / 0.045 |
| cage, A differs, 5 x 2, cage effects | 300 | 0.333 | 0.197 | 0.020 | 0.203 | 0.940 | 0.207 / 0.213 |
| cage null, 4 cages x 3, cage effects | 300 | 0.037 | **0.000** | **0.000** | **0.000** | 0.783 | 0.003 / 0.007 |

### Verdicts

1. **Calibrated when the permuted unit is the randomised unit.** Mouse unit without cage effects: 0.033-0.068 across n = 5, 8, 12 with and without slope variation (pooled over the six slope-variation/no-variation cells 0.050); the per-arm Holm family-wise rate is 0.045-0.060. Cage unit with cage effects: 0.025-0.046 (slightly conservative with 4 cages per arm, because the exact p moves in steps of 1/35).
2. **The R24.1 warning is right, and the size of the problem is large.** The chi-square LRT printed beside the randomisation p (`Model_P`, `lrt_p_asymptotic`) rejects a true null **41-48 %** of the time when animals differ in slope (SD 0.025 on a rate of 0.12), and 58-64 % for "any arm" after Holm with three arms. It is only correct (0.03-0.04) when there is no slope variation at all.
3. **Anti-conservative with unit = "mouse" when cages have their own growth-rate effect: 0.12-0.19** (the lme4 F test and the slope permutation are at the same level, 0.12-0.21). With unit = "cage" the randomisation test holds (0.025-0.046) while **the lme4 path's Treatment x Day F test is at 0.095-0.147** even with 4-5 cages per arm (its `(1 | Cage)` intercept does not absorb cage-level rate differences; this is the review's finding at report line 199, now with numbers for 4-5 cages).
4. **Power: no large loss.** With slope variation the randomisation test has 0.355 / 0.525 / 0.662 at n = 5 / 8 / 12, against 0.378 / 0.578 / 0.730 for the slope permutation and 0.407 / 0.585 / 0.728 for the lme4 F test: **3 to 7 points lower**, and equal (0.578 vs 0.580 vs 0.588) when there is no dropout. Last night's "exact p 0.26 against chi-square p 0.0017" is the chi-square p being wrong (verdict 2), not the randomisation test being weak.
5. **Cage-level tests are underpowered by design**, not by the statistic: 0.16-0.29 for a 25 % rate difference with 4-5 cages per arm (the cage-level slope permutation gets 0.19-0.32). Analysing by cage when cages do not matter costs 0.698 -> 0.448 at 12 animals in 4 cages per arm.
6. **Per-arm Holm tests with unit = "cage" and 4 cages per arm can never reject** (0 of 300; smallest adjusted p 0.057): the smallest two-arm p is 2/70 = 0.0286, and Holm over two comparisons doubles it. The package warns only when the unadjusted floor exceeds 0.05, so no warning is given. With 2 or 3 cages per arm the two-arm floor is 0.333 or 0.10 (warned).

### Cause of the small power loss (file:line)

`R/permutation_trajectory.R:386-396`: the permuted statistic is the ML likelihood ratio of two **random-intercept** models (`.y ~ .trt * .t + (1 | .mouse)`). Such a model estimates each arm's slope as the mean of the animals' slopes weighted by each animal's spread of measurement days (Sxx). Animals that reach the volume limit early have short follow-up and little weight; they are the fast growers (correlation between slope and Sxx: -0.81), so the control arm's slope is pulled towards its slow animals.
Measured on the same datasets (`c1b_mech.R`, n = 8, rate difference 0.03, 400 replicates):

| Permuted statistic | Power | Mean estimated difference (true -0.030) |
|---|---|---|
| Package (random-intercept LRT) | 0.525 | |
| Sxx-weighted mean slope difference (closed form of the above) | 0.528 | -0.0264 |
| Unweighted mean slope difference | 0.575 | -0.0306 |
| Welch t on per-animal slopes | 0.578 | |
| LRT of random-slope models `(Day | mouse)`, permuted (200 replicates) | 0.580 (null 0.035) | |

Sxx varies about 4.3-fold between animals within a study; the effective number of animals is 88 % of the actual. Without dropout all weights are equal and the loss disappears.

### Suggested fixes

| Fix | Severity |
|---|---|
| Do not show the chi-square `Model_P` next to the randomisation p as if it were a comparable p-value (it is wrong 41-48 % of the time under the null with realistic slope variation). Drop the column from `me_perm_table()` / `$by_arm`, or replace it with the random-slope model's p. | **important** (the test itself is correct; the column beside it misleads) |
| When unit = "mouse" and cages are nested in arms, say in the result that the test assumes no cage-level growth-rate effect (type I 0.12-0.19 otherwise) and point to unit = "cage". Same statement for the lme4 F test (0.10-0.15 even with 4-5 cages). | **important** (already finding 1.x of the review; this adds the randomisation test to it) |
| `R/permutation_trajectory.R:583`: base the "cannot reach p < 0.05" warning and `Note` on the Holm-adjusted floor (`Min_Attainable_P * number of comparisons`), not the raw floor. | **important** (same defect as the survival one at review line 236) |
| Permute a statistic that weights animals equally (random-slope LRT, or a t statistic on per-animal slopes): +5 points of power with dropout, also about 5x faster for the slope version. | minor |
| Help text: state that cage-level tests need >= 5 cages per arm for per-arm comparisons and have low power (0.2-0.3 for a 25 % rate difference at 5 cages). | minor |

---

## 2. EC50 interval coverage (`dose_response_statistics()`)

**What is analysed.** Raw endpoint-day volume (not log) against dose, `drc::LL.4` with the lower limit bounded at 0 (`R/dose_response_statistics.R:675-679`), dose 0 replaced by min(lowest dose / 10, 0.01); interval = EC50 x exp(+-qt(0.975, df) x SE / EC50) (`:755-761`).

**Design.** True curve: 4PL from 1200 mm3 (control) to 200 mm3, Hill slope 1.5. Control group plus 5 doses (1-100), 6 doses (1-300) or 8 doses (1-3000), half-log spacing; 3, 5 or 8 animals per dose; lognormal noise with SD 0.35 on log volume (also 0.15, and additive normal SD 150). 21 scenarios x 2000 replicates. Comparators on the same data: drc `ED(..., interval = "delta")` on the same bounded LL.4 ("direct"); drc `LL2.4` with `interval = "fls"` ("log scale", unbounded fit); the same with `bcVal = 0` (log transform of both sides).
"Absurd" = reported upper/lower ratio above 10,000 or non-finite.

| True EC50 | Doses, n/dose | No EC50 at all | Absurd interval (of all runs) | Coverage when an interval is reported (SE) | Median upper/lower ratio | Runs with a covering interval | drc direct | drc log scale | Model the package "selects" |
|---|---|---|---|---|---|---|---|---|---|
| middle (10) | 5, n = 3 / 5 / 8 | 0.124 / 0.127 / 0.154 | 0.104 / 0.028 / 0.004 | 0.983 / 0.987 / 0.989 (0.003) | 27 / 9.7 / 5.2 | 0.858 / 0.859 / 0.835 | 0.926 / 0.956 / 0.966 | 0.974 / 0.980 / 0.978 | Emax or 3PL (4PL 5-8 %) |
| middle (55) | 8, n = 3 / 5 / 8 | 0.104 / 0.106 / 0.131 | 0.069 / 0.033 / 0.005 | 0.950 / 0.964 / 0.969 (0.005) | 10.5 / 5.4 / 3.6 | 0.849 / 0.859 / 0.841 | 0.885 / 0.915 / 0.946 | 0.925 / 0.948 / 0.959 | Emax 70 % |
| middle (17) | 6, n = 5 | 0.117 | 0.021 | 0.978 (0.003) | 6.8 | 0.858 | 0.929 | 0.953 | Emax 55 % |
| low edge (1.5) | 5, n = 3 / 5 / 8 | 0.084 / 0.141 / 0.174 | 0.071 / 0.021 / 0.004 | 0.953 / **0.926 / 0.931** (0.006) | 5.5 / 3.4 / 2.6 | 0.869 / 0.794 / 0.766 | 0.905 / 0.880 / 0.883 | 0.940 / 0.921 / 0.924 | Emax 72-75 % |
| high edge (60, top dose 100) | 5, n = 3 / 5 / 8 | **0.359 / 0.412 / 0.415** | **0.417 / 0.343 / 0.275** | 0.966 / 0.956 / 0.963 (0.006) | 1.4e7 / 1.6e5 / 1.4e4 | 0.554 / 0.507 / 0.509 | 0.810 / 0.866 / 0.918 | 0.899 / 0.855 / 0.849 | **Linear 90 %** |
| high edge (1800, top dose 3000) | 8, n = 3 / 5 / 8 | **0.383 / 0.390 / 0.389** | **0.376 / 0.326 / 0.215** | 0.946 / 0.954 / 0.954 (0.007) | 2.4e6 / 5.6e4 / 4.2e3 | 0.503 / 0.511 / 0.493 | 0.781 / 0.829 / 0.881 | 0.890 / 0.884 / 0.854 | Linear 94-95 % |
| beyond range (500, top dose 300) | 6, n = 5 | **0.602** | 0.225 | **0.671** (0.019) | 3.6e11 | 0.212 | 0.411 | 0.795 | Linear 96 % |
| middle, low noise (SD 0.15) | 5, n = 5 | 0.009 | 0.000 | 0.987 (0.003) | 2.3 | 0.978 | 0.980 | 0.984 | |
| high edge, low noise | 5, n = 5 | 0.073 | 0.129 | 0.939 (0.006) | 163 | 0.846 | 0.907 | 0.838 | Linear 88 % |
| middle, additive noise | 5, n = 5 | 0.065 | 0.001 | 0.962 (0.004) | 2.6 | 0.899 | 0.948 | 0.962 | |
| high edge, additive noise | 5, n = 5 | 0.077 | 0.140 | **0.923** (0.006) | 135 | 0.843 | 0.889 | 0.830 | Linear 84 % |

### Verdicts

1. **The interval formula is sound; coverage where an interval is reported is nominal to conservative with the EC50 well inside the dose range (0.95-0.99), slightly low at the low edge (0.926-0.931 at n = 5-8) and with additive noise at the high edge (0.923), and 0.67 when the true EC50 is above the top dose.** The log-scale interval is better than drc's direct one in every in-range scenario (direct: 0.78-0.97, and its lower limit is often negative). The line-758 quantile is not the problem.
2. **The fit fails far too often: important.** With realistic noise the function returns **no EC50, no curve and no interval in 10-17 % of runs with the EC50 mid-range, and 36-42 % near the top of the range** (message "Non-linear regression failed: Convergence failed", linear analysis only). In those same runs drc's unbounded `LL2.4` fit converged every time (checked on the high-edge n = 5 scenario: 825 of 825). The cause is the box constraint: `lowerl = c(-Inf, 0, -Inf, -Inf)` at `R/dose_response_statistics.R:678` (and `:598`) switches drc to L-BFGS-B, which stops with non-finite function values or "Convergence failed". With low noise the failure rate is 0.9 %.
3. **Absurd intervals are common near the edge: important.** Near the top of the range 22-42 % of all runs (that is, 40-70 % of the runs that report an interval) show a 95 % interval spanning more than four orders of magnitude (examples: 54.5 [0.0013, 2,270,000]; 3.48 [2.8e-33, 4.3e33]), mid-range 0.4-10 % depending on n. They are "correct" (they cover) but useless, and they are what inflates the conditional coverage; the "1.858e-314 to Inf" seen last night is the extreme of this. In these runs the estimate is still flagged `ec50_in_range = TRUE` in 84-91 % of cases and no note is added.
4. **EC50 shown beside a different selected model.** Near the edge the AIC table selects Linear in 84-96 % of runs, and mid-range it selects Emax or 3PL in most runs, while the EC50 and its interval always come from the 4PL (or 5PL): the review's point at report line 239, with frequencies.
5. **New bug found while setting up the simulation: blocker for dose-response.** `dose_response_statistics()` stops with "subscript out of bounds" for any dose series that R formats in scientific notation, for example **0, 0.5, 1, 10, 100, 1000** or 0, 0.3, 1, ..., 1000 (every one of 40 simulated datasets; minimal reproduction in `dbg4.R`). Cause: `R/dose_response_statistics.R:136-137` builds arm labels with `format(dose_num, trim = TRUE, drop0trailing = TRUE)`, which gives "0e+00", "5e-01", ..., and line 152 then looks up the control as `"0"` in `dr_tgi_table()` (`:311`, `dr_[, ctrl]`). One-significant-digit doses spanning below 1 to 1000 or more are ordinary (ng/mL, nM, ug/kg).

### Suggested fixes

| Fix | Severity |
|---|---|
| Line 136-137: build the dose label without scientific notation (`format(..., scientific = FALSE)` or `formatC(..., format = "fg")`), and derive `ctrl_dose` from the same call instead of the literal "0". Add a test with doses 0, 0.5, 1, 10, 100, 1000. | **blocker for beta** (hard error on ordinary input) |
| When the bounded LL.4 fit fails, retry without the bound (or with `LL2.4`, which parameterises log EC50) and keep the result if its lower limit is >= 0; or fit the selected Emax/3PL. Target: failure below 2 % in the mid-range scenarios above. | **important** |
| Suppress or flag the interval when upper/lower exceeds about 1000 or a limit is outside the tested doses by more than a dose step ("the data do not determine the EC50"); set `ec50_note` accordingly. Do not report `ec50_in_range = TRUE` without looking at the interval. | **important** |
| Report the EC50 from the selected model, or say that it comes from the 4PL whatever is selected. | important (already in the review) |
| Consider fitting on the log response (multiplicative noise is the rule for tumour volumes): failures fall from 13 % to 1 % when the noise is small relative to the curve, and the low-edge coverage improves (0.933-0.944 with transform-both-sides against 0.926-0.931). | minor |

---

## 3. Small-sample coverage: `bayesian_tumor_growth()` (defaults) against the lme4 path

**Design.** Two arms, 5 or 8 animals per arm, true growth-rate difference 0.03/day or 0, slope variation and dropout as above; 500 replicates per scenario without cage effects (no cage column given to either method), 300-400 with cage effects (2 cages per arm, `cage_column = "Cage"` given to both). Bayesian: package defaults (skeptical priors, 4 chains x (1000 warm-up + 500 draws), random slopes), interval = `posterior_summary` row Treatment x Day. Frequentist: the Treatment x Day coefficient of `tumor_growth_statistics()$model` +- qt(0.975, Satterthwaite df from `$anova`) x SE (the package prints the F test but no interval for the rate difference; this is the interval that matches its test). For the simulation only, `me_brm()` was run with `cores = 1` instead of the hard-coded `cores = chains` (`R/utils_bayes.R:923, 937`); compiled models were reused from the package's disk cache.

| Scenario | n rep | Coverage, Bayesian 95 % CrI (SE) | Coverage, lme4 t interval (SE) | lme4 Wald z | Mean width, Bayes / lme4 | Interval excludes 0, Bayes / lme4 | Fits with divergent transitions (median count) | Worst Rhat |
|---|---|---|---|---|---|---|---|---|
| n = 5, difference 0.03 | 500 | 0.970 (0.008) | 0.958 (0.009) | 0.934 | 0.0760 / 0.0729 | 0.286 / 0.354 | 77 % (2) | 1.21 |
| n = 8, difference 0.03 | 500 | 0.974 (0.007) | 0.972 (0.007) | 0.962 | 0.0563 / 0.0547 | 0.472 / 0.526 | 14 % (0) | 1.02 |
| n = 5, no difference | 500 | 0.956 (0.009) | 0.946 (0.010) | 0.918 | 0.0776 / 0.0744 | 0.044 / 0.054 | 80 % (2) | **1.60** |
| n = 8, no difference | 500 | 0.950 (0.010) | 0.934 (0.011) | 0.914 | 0.0574 / 0.0558 | 0.050 / 0.066 | 14 % (0) | 1.07 |
| **n = 5, 0.03, cage effects** | 300 | **0.897** (0.018) | **0.863** (0.020) | 0.790 | 0.0912 / 0.0861 | 0.257 / 0.343 | 100 % (13) | 1.20 |
| **n = 8, 0.03, cage effects** | 400 | **0.790** (0.020) | **0.775** (0.021) | 0.755 | 0.0655 / 0.0634 | 0.422 / 0.460 | 100 % (18) | 1.32 |

Secondary (difference between arms at the mean study day, the contrast both functions print): without cage effects coverage 0.962-0.972 (Bayes) and 0.950-0.958 (lme4); with cage effects 0.967 / 0.892 (Bayes, n = 5 / 8) and 0.930 / 0.902 (lme4), where the lme4 interval is twice as wide (2.3-2.5 against 1.1-1.4 log units; Kenward-Roger df about 4).

### Verdicts

1. **Calibrated without cage effects, at both sample sizes.** Bayesian 0.950-0.974, lme4 0.934-0.972; the two differ by 0.2-1.6 points and their widths by 3-4 % (Bayesian slightly wider). The skeptical prior on the rate difference (normal(0, 0.145) per day here) barely shrinks: bias +0.002 on -0.030, and the Bayesian interval excludes zero a little less often (0.47 against 0.53 at n = 8). Small samples alone do not break either interval.
2. **Both are anti-conservative when cages differ in growth rate: 0.79 (Bayes) and 0.78 (lme4) at n = 8, 0.90 and 0.86 at n = 5**, with a cage column supplied. Both models have a cage intercept only (`(Day | Animal) + (1 | Cage)`), so a cage-level rate difference is read as a treatment effect. Same cause as verdict 3 of check 1 and the review's line 199; the Bayesian path shares it and gains nothing over lme4 here.
3. **Sampler diagnostics at small N.** With the defaults, 77-80 % of fits at 5 animals per arm have at least one divergent transition (14 % at 8 per arm), and every fit with a cage term has them (median 13-18 of 2000 draws); isolated fits reach Rhat 1.2-1.6. Coverage is nevertheless nominal without cage effects, so this is a robustness and messaging matter: a user at n = 5 will usually see the result flagged as not clean.

### Suggested fixes

| Fix | Severity |
|---|---|
| State in both results (Bayesian and lme4) that the growth-rate interval assumes no cage-level rate differences; with replicated cages try a cage slope term `(0 + Day | Cage)` (Bayesian: with its prior it is cheap to add) and report it. | **important** (same root finding as the review's 1.x; not new) |
| Raise `adapt_delta` (0.95-0.99) by default, or automatically refit once when divergences appear, for models with a cage term or fewer than about 8 animals per arm. | important |
| Print a confidence interval for the growth-rate difference in the lme4 path (t with the Satterthwaite df already used for the F test: coverage 0.93-0.97 here; a plain Wald z interval would give 0.91-0.96). | minor |
| `me_brm()`: let `cores` be set (option or argument) instead of `cores = chains`, for servers and for simulation. | minor |

---

## Not done

- **`bayesian_survival()` against Cox** at 5-8 animals per arm: not run (time).
- Check 3 has one cage layout (2 cages per arm) and one effect size; no three-arm scenario.
- Check 1 did not run a cage-unit scenario with fewer than 4 cages per arm (the attainable-p floor already rules out rejection: 0.333 with 2, 0.10 with 3) and did not test the `sqrt`/`none` transforms or Gompertz growth.
- Check 2 used one curve shape (Hill 1.5, 6-fold range) and a single endpoint day; the 5PL path was selected in at most 6 % of runs, so its interval was not assessed separately.
- The cage-effect sizes are assumptions, as in the review; the direction of the cage findings does not depend on them, the size does.
- The mechanism run with a random-slope LRT statistic has 200 replicates (SE 0.035 on its power, 0.013 on its type I error).
