# Changelog

All notable changes to the mouseExperiment package will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.77.1] - 2026-12-07

### Fixed
- **Growth inhibition in the all-pairs growth-rate comparisons** (Tukey, or
  any correction with all pairs). `Growth_Inhibition_Pct` and its interval were
  given only on rows written "arm - reference". emmeans writes an all-pairs
  contrast in the order of the arms' names, so when the reference's name sorts
  before an arm's ("Control" before "HDACi"), the row is "Control - HDACi"
  and the inhibition was blank. With a reference that sorts first, no row had
  it. The inhibition is now given on every row with the reference on either
  side; it describes the arm, as before. Rows that compare two other arms
  stay blank, since the inhibition is against the reference; the table's help
  says so. An arm whose name has " - " in it is matched too: its rows were
  blank under every comparison family. Found in testing on the hosted app.
- **The comparisons table's p-values sit beside `t.ratio` again.** Since the
  table drops `p.value` as a copy of `P_Value_Adjusted` (0.70.0), the
  adjusted and raw p-values were placed after the inhibition columns, off the
  right edge of the screen. The table's help names them as shown
  (`P_Value_Adjusted`, `P_Value_Raw`) instead of `p.value`.

## [0.77.0] - 2026-12-06

CRAN preparation, part 3: American spelling in what users read, as decided on
2026-12-03.

### Changed
- **American spelling** in the help pages, the dashboard's text and messages,
  README, the vignette and `docs/`: tumor, randomization, analyzed, modeled,
  labeled, standardized, recognized, color, gray and the rest. Code comments,
  the internal documentation and `docs/dashboard/CHANGELOG.md` keep their
  spelling. Data are read as before: a column named "Tumour volume" is still
  recognized, and so are removal reasons spelled either way.
- **`randomization_unit`** replaces `randomisation_unit` in `survival_statistics()`
  and `aft_survival()`, and in their results. The old argument name still
  works, with a warning that it will be removed.
- **Renamed for the same reason:** `bayesian_tumor_growth()`'s
  `summary$model_specification$cage_effect_modeled` (was
  `cage_effect_modelled`) and the Tumor
  Growth download `randomization_test.csv` (was `randomisation_test.csv`).
  The data template's removal reason reads "Tumor volume limit".
- **`Language: en-US`** in DESCRIPTION, and `inst/WORDLIST` for the technical
  terms and names, so `spelling::spell_check_package()` finds nothing.

## [0.76.0] - 2026-12-06

CRAN preparation, part 2: the help pages, DESCRIPTION and the files CRAN reads
(R25.44).

### Changed
- **Help pages only for what the package exports.** The 288 pages for
  unexported functions are no longer built (`@noRd`); their documentation stays
  in the source. CRAN asks every help page for a `\value` section, and these
  had none. 54 pages remain: the 48 exports, the 4 datasets, the print methods
  and a new package page (`?mouseExperiment`), which says where to start.
- **Help pages no longer cite review items** ("CODE_REVIEW.md R20.6" and the
  like): that log is not part of the package. Code comments and test names keep
  them.
- **DESCRIPTION:** the Description names the methods with references (lme4,
  lmerTest, Firth's Cox regression, drc, Bliss independence, brms) and quotes
  software names. `Author:` and `Maintainer:` are gone: R builds them from
  `Authors@R`.
- **`NEWS.md`** says in brief what the package does; `CHANGELOG.md` keeps the
  full history. README's links to files outside the package are full GitHub
  URLs.
- **cmdstanr** is installed from one place everywhere,
  https://stan-dev.r-universe.dev (`Additional_repositories`), not also from
  mc-stan.org.
- **`run_dashboard()` puts `shiny.maxRequestSize` back** when the app stops.
- **The R script's package lockfile** reads the installed DESCRIPTION files
  instead of `utils::installed.packages()`, which scans every library (CRAN
  asks packages not to call it). It lists the same packages.
- **`geom_errorbarh()`**, deprecated in ggplot2 4.0, is replaced with
  `geom_errorbar(orientation = "y")` in the hazard-ratio, caterpillar and
  contrast plots.
- **A download note** no longer cites a review item.

### Added
- **`cran-comments.md`** (not in the package): the notes for the submission, to
  complete with the final check results.

## [0.75.0] - 2026-12-06

CRAN preparation, part 1: a check that fits CRAN's time (R25.42, R25.43). As
CRAN runs it, `R CMD check --as-cran` now takes about 3 minutes on a Mac; the
tests took 10 to 13 minutes before.

### Changed
- **Under R CMD check without `NOT_CRAN=true`, as on CRAN, only the core tests
  run:** the analysis functions, their reference values and reading data, 80 s
  on a Mac. `tests/testthat.R` lists them. The dashboard, the downloadable R
  scripts, the review-round regression files and the Stan fits run when
  `NOT_CRAN` is `"true"`, as in this package's CI and under `devtools::test()`.
  A new test file runs on CRAN only once it is added to that list.
- **Examples that fit a Stan model run only in an interactive session**
  (`bayesian_tumor_growth()`, `bayesian_survival()`, `plot_posterior()`). CRAN
  runs `\donttest` examples at submission. There each would compile a model,
  about 2 minutes in all, and on Linux the compile fails with RcppEigen 0.5.
  `run_dashboard()`'s example runs in an interactive session too (it was
  `\dontrun`).
- **`read_study_excel()` has an example that runs,** on
  `inst/extdata/study_workbook.xlsx`: the tests' workbook, moved from
  `tests/testthat/fixtures/`.
- **Smaller examples** for `tumor_growth_statistics()`, `plot_growth_rate()`,
  `plot_caterpillar()` and `analyze_body_weight()` (three arms, and no
  per-animal influence refits) and `apriori_power_simulation()` (20
  simulations). On GitHub's macOS and Windows machines they took 6 to 9 s;
  CRAN notes any example over 5 s. Each now takes under 1.1 s on a Mac.
- **`tibble` is in Suggests:** a test passes a tibble to `calculate_dates()`.

### CI
- **A second workflow, `CRAN-check`,** runs `R CMD check --as-cran` as CRAN does,
  on Linux (R release and R-devel), macOS and Windows. It fails when the tests
  take more than 5 minutes (8 on Windows) or an example more than 5 s.
  Older versions of R are not in it: two of the Imports (car, drc) need Deriv,
  whose current release requires R 4.5.

## [0.74.0] - 2026-12-04

The rest of R25.17, and the EC50 near the top dose, as decided on 2026-12-04.

### Changed
- **The endpoint model has a cage intercept when each cage holds one arm and arms have two or
  more cages.** This is the model behind AUC, TGI, synergy, dose response and the therapeutic
  window.
  - **The term:** `(1 | cage)`.
  - **Its df:** comparisons are referred to t with Satterthwaite degrees of freedom, the smallest
    over the pairs of arms at the evaluation day, instead of animals − arms. Without cages nothing
    changes.
  - **Why:** in simulation with 2 to 4 cages per arm, cages that differed in tumor size made the
    endpoint and AUC comparisons reject a true null in 12 to 24 % of studies. With the term and
    these df the rate was 4.5 to 6.7 %, at 0 to 7 points of power when cages do not differ. The
    term with animals − arms df only halved the excess.
  - **Reported:** `endpoint_model$cage_term` and `endpoint_model$df_method` on every result. The
    AUC's method text names the df.
- **The EC50's 95 % interval takes its upper end from the profile likelihood too.**
  - **The new upper end:** the larger of the delta-method bound and the 4PL's profile-likelihood
    bound. `ec50_interval_method` says which was used.
  - **Why:** near the top dose, intervals marked determined held the true EC50 in only 69 to
    72 % of simulated studies (22 % when it lay beyond the top dose). They now hold it in 98 to
    100 %, and elsewhere coverage is 92 to 100 %.
  - **The 5-parameter curve:** its EC50 counts as determined only if the 4-parameter curve's
    does, with the profile bound.
  - **Cost:** the profile refits add about 0.2 s to a fit.
- **No "Error in optim" lines in the console from dose response.** drc reports a failed bounded
  fit through `try()`, which printed "L-BFGS-B needs finite values of 'fn'" although the fit then
  falls back to the unbounded one. Those lines are now captured.

## [0.73.0] - 2026-12-04

R25-G: cages that differ in growth rate (CODE_REVIEW.md R25.17), as decided on 2026-12-03 and
2026-12-04.

### Added
- **`tumor_growth_statistics(cage_growth_rates = TRUE)`** gives each cage its own growth rate,
  `(0 + Day | cage)`, beside its random intercept.
  - **Where:** the lme4 path, when each cage holds one arm and arms have two or more cages.
    Elsewhere it is ignored with a warning.
  - **In the dashboard:** a "Cages may differ in growth rate" box under Cage Effect Handling.
  - **Why it is not the default:** in simulations with 2 to 4 cages per arm, it held the
    false-positive rate at 5 % when cages differed, where the default model reached 9 to 28 %.
    But it cost 11 to 27 points of power when they did not, which is the usual case.
- **The caveat.** When each cage holds one arm, the result says that the growth-rate comparison
  assumes cages do not differ in growth rate, and what to do if they may.
  - `cage_rate_caveat` on the lme4 result (also in `summary$notes`), and on the Bayesian result.
  - `cage_caveat` on `trajectory_permutation_test()` with animals as the unit.
  - In the dashboard, the caveat shows on the Comparisons tab, in the summary and in the
    randomization test's panel.
- `docs/METHODS.md` describes the assumption, the option and the numbers.

## [0.72.0] - 2026-12-04

Three of the Round 25 decisions (2026-12-04): one rule for multiple comparisons, a randomization
statistic that counts every animal equally, and feedback through GitHub Issues only.

### Changed
- **One rule for the default multiple-comparison correction.**
  - Before, the defaults differed by function and tab: Dunnett for Tumor Growth in the dashboard,
    but Bonferroni in `tumor_growth_statistics()`; Bonferroni for Cox, with no choice in the
    dashboard; Bonferroni for body weight; Holm for growth delay and AFT.
  - **The rule:**
    - Comparisons from one fitted model use the correction that allows for their correlation:
      Dunnett for each arm against the reference, Tukey for all pairs.
    - Every other analysis uses Holm.
    - Bonferroni is still offered but is never the default: Holm rejects everything it rejects.
  - **The changes:**
    - `tumor_growth_statistics()` and `analyze_body_weight()` take `p_adjust_method = "auto"` by
      default. It gives Dunnett, Tukey, or Holm on the AUC path and for custom contrasts.
    - `survival_statistics()` defaults to Holm.
    - `apriori_power_analysis()` defaults to Dunnett, which matches the analysis it powers.
    - The Survival tab offers the correction for Cox, with Holm selected.
    - Help and `docs/METHODS.md` state the rule.
  - Adjusted p-values change only where the default changed. Cox and body weight never get larger
    p-values than before. Under Dunnett, the lme4 path's p-values are at most Bonferroni's.
- **The randomization test counts every animal equally.**
  - **The new statistic:** each animal's growth rate is the least-squares slope of its
    (transformed) volume on day. The statistic is the one-way F of those rates between the arms.
  - **Why:** the old statistic was the likelihood ratio of two random-intercept models. It
    weighted each animal by the spread of its measurement days, so animals removed early at the
    volume limit, usually the fast growers, counted less. In the review's simulations (8 per arm,
    a 25 % rate difference, with removals), power was 0.525 for the old statistic and 0.575 to
    0.58 for ones that count animals equally. Without removals they were equal.
  - **Still exact:** the test holds its level as before, because the permutation, not the
    statistic, gives the reference distribution.
  - **Faster:** a permutation refits no model. 999 permutations of the demo study take 0.05 s,
    where they took about 22 s.
  - **An animal measured on fewer than two days** has no rate. It is left out of the statistic,
    with a warning, and `n_animals_without_rate` counts such animals.
  - **`lrt_p_asymptotic` is gone.** It was the old statistic's chi-square p-value, not a valid
    p-value (R25.28), and was shown nowhere.
- **Feedback goes to GitHub Issues only, as in 0.40.0.** The email address that 0.70.0 added to
  About and the start-up window is withdrawn. Both places link to Issues and ask for a demo
  dataset or a few made-up rows, not unpublished data.

## [0.71.1] - 2026-12-04

### Fixed
- **A Bayesian fit that cannot compile because of RcppEigen 0.5 says what to do.** RcppEigen
  0.5.0.1-1 (CRAN, December 3, 2026) brings Eigen 5. On Linux (x86_64), StanHeaders 2.39.1.1
  does not compile against it, so no rstan model compiles; with an older StanHeaders, no system
  compiles. The fit stopped with "invalid connection" or a page of compiler output.
  - It now stops with a message (class `mouseExperiment_stan_eigen_clash`). The message says
    the data are not the cause, and gives the fix: install RcppEigen 0.3.4.0.2 from a repository
    snapshot of December 2, 2026, and restart R. It also names `backend = "cmdstanr"`, which is
    not affected.
  - The dashboard gives the same fix without the backend, which it does not offer.
  - The check runs only after a failed rstan compile, with RcppEigen 0.5 or later and StanHeaders
    2.39.1.1 or earlier. A StanHeaders release turns it off.
  - The README and `docs/BAYESIAN.md` carry the known issue.
  - The hosted dashboard is not affected: its image installs packages from an earlier snapshot.

## [0.71.0] - 2026-12-04

Documentation and tests, and the minor items of the review (R25.40, R25.41, R25.45).

### Documentation and tests (R25.40, R25.41)
- **The documentation is corrected against the code.**
  - `docs/METHODS.md` gives the fields the functions return (tumor growth, survival, body weight, dose response). A Date time column is an error, not converted. `aft_survival()` (not a Bayesian AFT) is the alternative when hazards are not proportional. The simulation argument is `n_simulations`.
  - `docs/BAYESIAN.md` has the field names as returned (`Bulk_ESS`, `P_direction`, the one-row `nuts_diagnostics`) and measured timings.
  - `docs/dashboard/DATA_FORMAT.md` describes the checks that exist, the six volume formulas and the file types.
  - The README: Firth's method only where an arm has no events; the analytic power methods as they are; the Bayesian example converges as written.
  - Where they said Bayesian intervals are "more honest" at small samples, they now say what the review measured.
- **Reference-value tests** (`test-r25-reference-values.R`):
  - Firth's estimate against `coxphf`, and Cox against `summary(coxph)`;
  - an enumerated randomization design;
  - the interval quantiles of synergy, the therapeutic window, the EC50 and growth delay;
  - the four arguments that were being ignored;
  - a volume exactly at the limit.

  Each of the 12 one-line mutations that survived the suite in the review now fails it.

### Changed: reading and checking data
- **`read_study_csv()`** skips Excel's `sep=;` line and title lines above the header, with a note
  naming them. An ID or cage written like a number in exponent form ("1E2") stays a label (it
  became 100). A line with the wrong number of fields is named by its line in the file; with
  blank lines above it, the number was too small.
- **`study_days()`** reads dates written 24-Mar-25, as Excel displays a typed date (the year is
  20yy).
- **`calculate_volume()`** says in how many rows it swapped a width larger than the length. A
  negative length, width or height gives a missing volume with a warning; it gave a positive
  volume. The help says that the sphere formula takes the shorter of the two as the diameter.
- **Event columns of Yes/No or TRUE/FALSE** are read as 1 and 0 by `survival_events()`,
  `aft_survival()` and `check_study_data()`. They became missing, and then "no animal has an
  event" or "no arms".
- **One arm, or one animal in an arm,** stops `tumor_growth_statistics()`,
  `analyze_body_weight()` and `aft_survival()` with a message that says so. One arm stopped inside
  the contrasts; an arm of one animal got a p of 1 from a test with no degrees of freedom.
- **`tumor_growth_statistics()`:**
  - Negative volumes are analysed as 0, with a warning. They were floored silently on the log
    scale, gave NaN on the square-root scale, and entered the AUC as negative.
  - With `model_type = "auc"`, the mixed model is no longer fitted first. It was not used, but
    its warnings showed and its failure stopped the AUC.
  - `necrotic_handling = "covariate"` warns that it applies to the mixed model only.
- **The AUC window starts on the first day on which every arm has been measured.** It started
  on the study's first day, so an arm that started later was integrated over days its fitted
  curve was extrapolated to. The result's note says when this happens. This changes the AUC
  only for studies whose arms start on different days.
- **`analyze_body_weight()`** warns about an animal weighed twice on one day. A file pasted
  twice made the standard errors smaller without a word.
- **`weight_loss_threshold()`**
  - It refuses a threshold that is not between 0 and 1. A threshold of 15 (a percent, not a
    fraction) was accepted and found no events.
  - It warns when an animal has no weight on its first day (or on `baseline_day`), so that its
    baseline is a later weighing.

### Changed: statistics and reproducibility
- **The power simulation's defaults are a moderate effect, measured twice a week.**
  - New defaults for `apriori_power_simulation()` and the Power tab:
    - control growth 0.12/day;
    - effect 0.04/day, so treated tumors are about 40% smaller than the control's at day 14;
    - animal slope SD 0.03 and residual SD 0.15;
    - measurements every 3 days, from day 0 to day 21.
  - Power is about 0.43, 0.65, 0.80 and 0.85 at 5, 8, 10 and 12 animals per arm.
  - The old defaults (a 75% smaller tumor, measured daily with little noise) gave 80% power at 5 animals per arm.
  - The tab now says that no cage structure is simulated.
- **Bayesian convergence covers every parameter.** `mcmc_diagnostics` (and its `Converged` and `ESS_Adequate` flags) now includes the group-level SDs (the cage and animal SDs) and the family's sigma or shape. Before, it covered the fixed effects only, and a fit's lowest ESS was often the cage SD.
- **`bayesian_survival()`'s hazard ratio has a credible interval** (`HR_Lower`, `HR_Upper`), from the same draws as the time ratio. The help now says the HR is computed per draw; it had said "the posterior-median shape". The intervals are named as what they are: equal-tailed on Survival, and HPD (from emmeans) on Tumor Growth.
- **With censored times, `bayesian_survival()` leaves out the posterior predictive coverage and Bayes R-squared, with a note** (`fit_checks_note`). Neither measures the fit then: coverage of the uncensored times read 18/66/91% at the 50/80/95% levels for a correctly specified Weibull, and R-squared rises with censoring.
- **`tg_priors()` warns when it would ignore a prior.** For example, `tg_priors(strength = "weakly_informative", sd = 1)` was its own help example, and the `sd` did nothing: the `b`, `intercept`, `sd` and `sigma` priors apply only with `strength = "manual"`. The examples are corrected.
- **A server can cap how many processes a Bayesian fit uses.** Set the option `mouseExperiment.cores`, the environment variable `MOUSEEXPERIMENT_CORES`, or `mc.cores`. The default is still one process per chain.
- **Survival wording:**
  - A non-significant `cox.zph` reads "No evidence against proportional hazards", with the number of events and a caveat about power. It used to read "PH assumption OK".
  - R's printout of the Cox model above the table is labeled as unadjusted, without significance stars; the table below it is corrected.
  - The MCMC help gives the ESS threshold as 400 over all chains, not "per chain".
- **The Results tab:**
  - Each run says what it was: Tumor Growth runs name their correction, and power runs name the method, the endpoint, what was solved for and the effect. Every power run used to read "apriori_analytic".
  - Downloading several runs can include the original file, so each R script starts from it.
- **The R script:**
  - With its data file missing, it says to run it from the unzipped folder, instead of R's "cannot open file".
  - It no longer writes `Rplots.pdf` when run with `Rscript`.
  - It rebuilds each animal's growth rates and the survival risk table.
  - For a Bayesian fit, it says the seed is in the call.

### Changed: the dashboard
- **Wording.** Review IDs ("R14.3:") and old version numbers are gone from the text a user reads. The Tumor Growth summary gives the cage design and the comparison family in words ("each cage holds one arm, and each arm has two or more cages"; "each arm against Vehicle"), not as codes. The growth-delay summary shows its table as the Delay tab does ("not reached", not `Inf`).
- **Comparisons table.** The repeated columns are gone from the screen: `p.value` (the same as the adjusted or raw p), the adjusted interval when it equals the interval shown, and four columns with one value each, now a note under the title. Downloads keep every column. In the CSV files and the HTML report, interval columns carry their level ("Lower 95% CI"), as on screen since 0.50.0.
- **Extrapolated growth curves are off by default.** Volumes projected after an animal left the study reached 8,800 mm³ for animals removed at a volume limit. They remain an option.
- **Synergy's first guess** takes the single agents named in the combination's name ("Drug_A Mid + Drug_B" gives Drug_A Mid and Drug_B), instead of the first two other arms, which on the All Features demo were two doses of one drug.
- **Help** has a table of contents.
- **Errors a biologist can act on.** An empty treatment cell, a single arm left after exclusions, a column name with spaces, doses written "30 mg/kg", and data with no rows now each say what to do, instead of R's message. The dashboard says "the Square Root data transformation" where the package says `transform = "sqrt"`.

### Fixed
- **`tumor_doubling_time()` counted missing volumes toward its three-point minimum.** An animal
  with two measured volumes got a doubling time with r^2 = 1. This also feeds the specific
  growth delay.
- The help for `tumor_growth_statistics()` describes the `permutation_test` it returns.
- **Three seeded paths no longer leave a fixed random-number state behind** in a session that had none: the randomization test, the cage-level permutation log-rank and the synergy bootstrap. In such a session, the next `runif(1)` used to give the same value in every session. The caller's state is now restored, as `perm_spec()`'s help said it was.
- `survival_statistics()`'s help:
  - It lists every field the function returns.
  - It no longer says the reference defaults to the first arm alphabetically. It is the arm named as a control, or an error.
- **The AUC plot moved its points up and down.** `plot_auc()` jittered the AUC values vertically as well as sideways, so each point was drawn up to 40 % of the axis's resolution away from its value. Only the sideways jitter remains.
- **A deprecated `legend.position`** in `plot_tumor_growth()` warned on every plot under ggplot2 3.5 and later.
- **Exported tables** write a text cell that begins with `=`, `+`, `-` or `@` with a leading `'`, so that Excel shows it as text (an arm named "+aPD1" was read as a formula). The README in the ZIP says so; the data files the R script reads are unchanged.
- Links that open a new tab carry `rel="noopener"`.
- The AUC path's error for Tukey or Dunnett no longer says it uses Welch t-tests, and the `apriori_survival_power()` example no longer calls a hazard ratio of 0.3 a halving.
- `survival_statistics()` with a single arm stops with a message that says so, instead of "There is only 1 group".
- The dose-response box plot (`dose_response_statistics()`) jittered volumes vertically; the Kaplan-Meier legend "in the plot" used the deprecated numeric `legend.position`.
- The Tumor Growth tab no longer calls the randomization test exact (it is exact only when every relabeling is enumerated), and describes the Bayesian comparison intervals as highest-posterior-density intervals, not 2.5% and 97.5% bounds.

### Tests and tooling (R25.45)
- `coverage.R` runs the tests through `covr::package_coverage(type = "none")`. It no longer stops at the first failing test, and it measures the test files that reach internals through the namespace. `--filter=` runs part of the suite.
- Tests that checked only their own reference computation now check the package: the Kaplan-Meier medians, the log-rank label, and the Jonckheere-Terpstra p-value against clinfun on the analysed data. A renamed result field fails instead of skipping. The plot tests check what is drawn, which found the AUC jitter above. The README examples must run without warnings, and the Bayesian examples run (outside CRAN) and converge as written.
- The vignette names the data's cages correctly, shows `firth_reason`, and prints a compact comparisons table.

## [0.70.0] - 2026-12-04

The dashboard: many arms, stale results, layout, accessibility, the record of a run, feedback,
spider plots and a seed (review items R25.34 to R25.39, R25.46, proposals F25.4 and F25.7).

### Added
- **Spider plots (F25.4).** "One panel per arm (spider plot)" on Tumor Growth's growth curves:
  each arm in its own panel with each animal's curve, on shared axes.
  `plot_tumor_growth(facet_by_arm = TRUE)` draws it in R.
- **A random seed (F25.7)** on Data Upload, under Study Design. Bootstrap intervals,
  randomization tests, power simulations and Bayesian fits use it; the same seed gives the same
  results. It is saved in presets and written in the R script, the README and the report. The
  Bayesian fits now pass their seed explicitly, so the script writes it.
- **A record of the run (R25.39).** The README and the HTML report give the time of the run, the
  uploaded file's name, size and MD5, what was excluded (animals, arms, cages and the rows left
  out), the seed, and each call exactly as it was made, with every argument (thresholds,
  bootstrap and permutation counts, chains, draws, priors).
- **Feedback without a GitHub account (R25.46).** About and the start-up window give an email
  address, and ask for a demo dataset or a few made-up rows rather than study data.

### Changed
- **Colors (R25.37).** Okabe-Ito, which stays distinct under the common color-vision
  deficiencies, is the default up to eight arms (the smallest difference between two of eight
  arms under simulated deuteranopia went from 0.9 to 11.5, CIEDE2000). An arm has one color on
  every tab and in every plot, the control group first, also where a tab shows only some arms;
  Vehicle was red on Tumor Growth and blue on Survival. Lines (Kaplan-Meier curves, mean growth
  and body-weight lines) differ by line type as well. The package's own plots use the same
  colors. A palette preset with fewer colors than arms no longer repeats colors.
- **More than six arms (R25.34).** Every arm keeps its points and legend key (ggplot2's shape
  palette has six shapes, and the seventh arm on lost its points); long arm names wrap on the
  axis; the Kaplan-Meier legend is below the plot and reads "Vehicle", not "Treatment=Vehicle".
  The Kaplan-Meier colors follow the curves' order (without a chosen order, arms could take each
  other's colors).
- **Settings changed since this run (R25.35).** When the options, the control group, the column
  mapping, the exclusions or the data change after a run, a banner says that the results shown
  are from the earlier settings.
- **Layout (R25.36).** Plots shrink to fit their card; below 992 px the options panel stacks above
  the results instead of shrinking to 135 px.
- **Accessibility (R25.37).** Text has a contrast of 4.5:1 or more in light and dark mode (help
  text, links and badges on the grey panels; in dark mode the Info panels, table headers and
  download buttons were light on light, at 1.2-1.8:1). The dark-mode switch is a button the
  keyboard reaches and that says whether dark mode is on. The page has a language, one heading,
  a main landmark and a skip link; plots have text alternatives; alerts are announced; the
  focus ring shows on the navigation bar; the color and shape pickers are labeled, and groups
  move up and down with buttons as well as by dragging. A disabled tab says why it is disabled.
- **SVG (R25.38)** is offered only where R can write it (Cairo, or the svglite package, now
  suggested). A plot whose file was not written is left out of the ZIP, instead of being listed
  in its README while R wrote `Rplots.pdf`.

### Fixed
- The Sphere volume formula on Data Upload is the one `calculate_volume()` uses, V = (pi/6) W^3.

## [0.69.0] - 2026-12-04

The hosted app: privacy, limits and resilience (review items R25.7, R25.30 to R25.33).

### Changed
- **Compiled models are cached without the study they were fitted to.** A cached Bayesian model
  kept the data (every row, with arm, day, animal and cage), the animal and cage names, and the
  arm names in its priors; on a server the cache outlives deploys. It now keeps the compiled
  model and the model's structure only; a later fit with the same structure reuses it with the
  same draws. A server that kept models before this version should empty its cache once.
- **The dashboard's logs** record a fingerprint of an uploaded file's name, and the type and a
  fingerprint of each error or warning, not the name or the message (which quote arm and column
  names).
- **Privacy.** About has a Privacy section (what is kept, where, for how long; the session
  cookie; the logs; usage counts), and the start-up window and the upload control say that the
  file stays in the session and recommend `run_dashboard()` on your own computer for
  confidential studies.
- **Limits on the server.** Every count the dashboard takes from an input (bootstrap draws,
  permutations, chains, warmup and draws, simulations) is kept within that input's limits on
  the server, not only in the browser; manual prior values must be numbers. The background
  queue takes at most 8 analyses at once (`mE.job_queue_cap`), and one analysis runs at most an
  hour (`mE.job_max_secs`).
- **Cancelling a Bayesian fit stops its chains,** which kept running (1.6 GB) after the worker
  was stopped. A worker that dies mid-fit (out of memory) fails its job with a message, instead of
  leaving it "running" and the queue stalled. A process that has exited counts as stopped even
  when nothing has reaped it, as in a container started without an init process.
- **Tumor Growth on the dashboard skips per-animal influence above 60 animals,** with a note: it
  refits the model once per animal (46 s at 300 animals, 11 minutes at 1,200).
  `tumor_growth_statistics()` has `influence_max_animals` (default `Inf`).
- **Uploads above 100,000 rows or 200 columns are refused** (`mouseExperiment.max_rows`,
  `mouseExperiment.max_cols`). The data preview is paged; growth delay's bootstrap computes the
  Kaplan-Meier median in closed form (about 10 times faster, the same medians); run history is
  written uncompressed and keeps the latest 20 runs per session.

### Fixed
- **A crafted file name could put text outside its comment in the R script.**

## [0.68.1] - 2026-12-03

The public repository and the package no longer carry details of the hosted service's servers or
internal working notes.

### Changed
- **The analytics tracker comes from the server's settings.** The package no longer holds an
  analytics address or website id. The dashboard adds the Umami tracker only when
  `MOUSEEXPERIMENT_ANALYTICS_SRC` and `MOUSEEXPERIMENT_ANALYTICS_ID` are set, limited to
  `MOUSEEXPERIMENT_ANALYTICS_DOMAINS` when that is set too. `MOUSEEXPERIMENT_ANALYTICS=true` and
  `options(mouseExperiment.analytics = TRUE)` no longer do anything: a server must set the new
  variables before it deploys this version.
- **Link-preview tags** (Open Graph and Twitter) come from the server: the dashboard adds them only
  when `MOUSEEXPERIMENT_PUBLIC_URL` gives its public address. The package no longer names the
  hosted site in them.
- **Help and the Tumor Growth tab** describe the hosted dashboard without naming it, and the usage
  note says that a dashboard run on your own computer records nothing.
- **The startup reminder** about the reverse proxy's timeouts no longer names a server script.

### Removed
- **Internal documents moved to a private repository:** the review rounds (`CODE_REVIEW.md`,
  `docs/dashboard/CODE_REVIEW.md`), the deployment guide, the full security model, the old
  dashboard contributing guide, the review reports in `docs/reviews/` and the manual review notes.
  `.github/SECURITY.md` is the security policy: how to report a problem, and how sessions are kept
  apart.
- **`dev/demos/`**, old Quarto demos.

## [0.68.0] - 2026-12-03

Statistics (`CODE_REVIEW.md` Round 25, R25-C: R25.2, R25.6, R25.8, R25.18 to R25.29).

### Changed
- **Tumor Growth (LME4) compares the arms' growth rates.** `pairwise_comparisons` holds each
  arm's growth rate (the Treatment x Day slope) against the reference's, the question the
  Treatment x Day test answers, with `Growth_Inhibition_Pct`: how much slower the arm grows,
  100 x (1 - arm rate / reference rate). The comparison of volume at the mean study day, which
  this table held, is `level_comparisons`, with the ratio of geometric means; with a true
  difference in growth rate it found it in 41 % of simulated studies where the growth-rate test
  found it in 78 %. Each arm's growth rate is in `growth_rate_estimates`. The Comparisons tab
  shows both tables, and the forest plot the growth-rate differences.
- **The Bayesian tumor-growth model counts days from the first study day.** Its treatment
  effects, and their prior, referred to Day 0, so counting days from implantation changed the
  result (an arm difference of -2.41 became -3.68 with the first measurement on day 7, and -5.16
  on day 14, with clean diagnostics). The contrasts no longer depend on where days start. The
  result's `day_offset` is the shift.
- **Bayesian fits sample with `adapt_delta = 0.95`** (brms's default is 0.8), and
  `bayesian_tumor_growth()` and `bayesian_survival()` take `control`, passed to Stan. `clean` is
  FALSE when more than 10 % of iterations hit the maximum treedepth.
- **AFT p-values and intervals use a t reference** with events - arms degrees of freedom and a
  small-sample correction of the standard error. The Wald z test rejected a true null 10-15 % of
  the time at 5-8 animals per arm; this gives about 5 %.
- **AUC, TGI, synergy and therapeutic-window intervals use a t reference** with animals - arms
  degrees of freedom (normal draws covered 90 % at 5 animals per arm); the AUC omnibus test is an
  F test.
- **The tolerability flag** uses a t interval of the mean worst weight loss (the bootstrap
  covered 80-88 %), and is not "Tolerated" while any animal reached the threshold.
- **Synergy over time** headlines a peak only on a day whose interval for the Bliss difference
  lies above zero, says that each day's verdict is uncorrected over the days, and shades the plot
  by each day's verdict.
- **The randomisation test no longer shows the chi-square p-value** beside its own: it rejected a
  true null 41-48 % of the time when animals grow at different rates.
- **The power summary** gives the N per group needed across the scenarios, each end with its
  effect size, instead of a "recommended N" that was the N for the largest effect offered.

### Fixed
- **Cox gave p near 1 when one arm's events all came before the other's** (HR 4.9e-10, interval
  [0, Inf], p = 0.998 against a log-rank p of 4e-05). That case now uses Firth's correction, in
  `survival_statistics()` and `weight_loss_threshold()`, and the Survival tab says why.
- **Dose response stopped with "subscript out of bounds"** when the doses were a log series
  (0, 0.5, 1, 10, 100, 1000), which R writes in scientific notation.
- **The EC50.** When the bounded 4-parameter fit fails, the unbounded one is used if its lower
  asymptote is 0 or more (the bounded fit failed in 10-42 % of simulated studies). An EC50 whose
  interval spans more than a 1,000-fold range of doses is reported as not determined by the
  data; `ec50_in_range` needs the interval within the doses; the note says when the EC50 comes
  from the log-logistic curve while the model comparison prefers another model.
- **The body-weight model's fallback** drops the cage term before the animals' own rates of weight
  change; dropping the rates gave 11.7 % false positives. When the rates must go, it warns.
- **Bayesian survival** blanks the time ratio, hazard ratio and median of an arm with no events
  (they came from the prior: a median of 32 to 144 days in a 26-day study), with a note, and stops
  when no animal has an event.
- **"p < 0.05 cannot be reached"** is checked after the multiplicity correction, for the
  randomisation test's per-arm tests (Holm) and cage-randomised survival: with 4 cages per arm the
  per-arm tests could never reject, without a warning.

## [0.67.0] - 2026-12-03

Excel workbooks and sheets with a column per day (`CODE_REVIEW.md` Round 25, R25-B: F25.1, F25.2).

### Added
- **Excel workbooks on Data Upload** (`.xlsx`, `.xls`), and **`read_study_excel()`** and
  **`excel_sheet_names()`** in the package. One sheet is read, chosen on Data Upload when the
  workbook has several. Cells are read as Excel stores them: numbers as numbers, date cells as
  YYYY-MM-DD, so there is no decimal mark or date format to guess. Rows above the header (a
  title) are skipped, and empty rows dropped. A workbook saved with a `.csv` name is read as a
  workbook. Needs the readxl package (in Suggests; installed in the hosted app).
- **Sheets with one row per animal and a column per day**, and **`wide_to_long()`**. Data
  Upload turns such a sheet into one row per measurement, says so, and can keep the sheet as it
  is. A day column's name gives its day ("Day 0", "D7", "21", "D-1") or date ("2025-03-24",
  "24-Mar", an Excel date cell); what else it says is the measure ("Day 0 L" and "Day 0 W" are a
  length and a width). Columns that say nothing else hold tumor volume, or what "The day columns
  hold" is set to (body weight, length, width). Empty cells give no row.
- **The R script** reads the workbook's sheet with `read_study_excel()` and reshapes with
  `wide_to_long()`, as the dashboard did.

### Changed
- **The data check names each row's line in the file**: blank lines in a CSV file, rows above
  a workbook's header and dropped empty rows no longer shift the numbers, and a reshaped row
  names its animal's row. `read_study_csv()` keeps the lines (attribute `file_lines`) and the
  column names as written (`header`) when they differ from the defaults.
- **`.tsv` and `.txt` files** are accepted on Data Upload, read as `read_study_csv()` reads them.

## [0.66.0] - 2026-12-03

Data in: reading files, columns, dates and animals (`CODE_REVIEW.md` Round 25, R25-A: R25.1,
R25.3 to R25.5, R25.9 to R25.16).

### Changed
- **`read_study_csv()` reads numbers column by column.** Each column decides its decimal mark
  from its own values ("101,5", "0.25"), so a tab or semicolon file's English thousands
  separators ("1,234") are no longer read as decimals; a column whose values could be either
  follows the rest of the file, and the choice is listed. `NA`, `N/A`, `n/a`, `#N/A`, `-`,
  `NULL` and empty cells are missing. A column that is mostly numbers with some text ("<50") is
  listed. IDs such as `001` stay text. Empty rows and unnamed empty columns are dropped. The
  whole file is checked for UTF-8; otherwise it is read as Windows-1252, Excel's encoding. An
  Excel workbook saved with a `.csv` name is refused with a message saying how to save a CSV.
  Data Upload lists what was decided under the upload message.
- **Column auto-detection on Data Upload matches whole words** (`detect_columns()`): "Width" is
  no longer taken for the ID. "Mouse", "Animal", "Arm", "Study Day", camelCase names
  (`MouseID`) and names with a unit (`Length_mm`, `Tumor Volume (mm3)`) are recognized; a column
  takes one role at most; a role found from a word within a longer name is listed as a
  suggestion to check, and its box says "please check".
- **The Reference Date box starts at the earliest date in the Date column** (a demo's own date
  where it has one), not 2025-03-24: a 2026 file started at Day 343 and its first model failed.
  A first measurement more than 100 days after the reference date is reported.
- **`check_study_data()` finds more.** Problems: arm names that differ only in case or spaces
  ("Vehicle", "vehicle "), values in numeric columns that are not numbers, an animal that
  changes cage, an ID that changes arm. To check: rows with no cage, event values other than 0
  and 1, and one volume a tenth of its neighbors. Notes: days before 0, volumes that look like
  cm3 or weights like kilograms, a cage holding several arms. Empty rows are no longer reported
  as "Missing ID, arm or day".
- **`calculate_dates()` reads dates as `study_days()` does** when no `date_format` is given:
  tibbles, date-times (calendar days) and month-first dates where the column cannot say; Excel
  serial numbers are refused with a message, instead of all becoming Day 0.

### Fixed
- **One row without a day made every tumor-growth comparison p = 1** (`tumor_growth_statistics()`
  and `bayesian_tumor_growth()`): the comparisons were made at a mean day of NA. Rows without a
  day are left out, counted in a warning when they carried a volume, and the comparisons are at
  the mean day of the rows the model used.
- **A column of numbers with one text cell was analyzed on the values that happened to parse**,
  without a word (`growth_delay()` used 4 of 8 animals per arm). The analyses now warn with the
  count and examples, and stop when most values are not numbers.
- **The dashboard's reference arm was found by prefix**: with arms "Vehicle" and "Vehicle + RT"
  and a dose column, "Vehicle + RT 0" became the reference. It is now the control's own label.
- **`survival_events()` censored an animal at its last row**, even an empty one, so a sheet with
  a row for every animal on every day gave lost animals event-free time to the end of the study.
  An animal's time is now its last row with a volume, an event or a removal reason.
- **An animal moved to another cage became two animals**, and a blank cage cell a third. The
  analyses now read an animal in one cage and then another as one animal in its first cage, and
  give a blank cage cell the animal's cage, with a warning each. An ear tag used in two cages on
  the same days is still two animals.
- **The growth plot was all grey, with legend "NA",** when the treatment column was named
  `Group` and a dose was mapped.
- **`aft_survival()` failed** ("contrasts can be applied only to factors with 2 or more levels")
  when no arm but the reference had an event; it returns the table, each other arm noted "no
  events".
- **`study_days()` and `calculate_dates()` gave all-NA days for a tibble.**

### Removed
- **The `anytime` dependency.**

## [0.65.0] - 2026-12-02

What implementing Round 24 found (`CODE_REVIEW.md` R24.9 to R24.14, R24-F).

### Added
- **`perm_spec(by_arm =)`**, and on Tumor Growth "Also test each arm against the reference" under
  the randomisation test (on by default). Unticked, only the overall test runs: on the All
  Features demo (six arms of eight) the test took 3 s instead of 15 s at 199 permutations. The R
  script's `perm_spec()` call carries `by_arm = FALSE` when it is off.

### Changed
- **The Weight demo's tumours each grow at their own rate**, the animals of an arm differing by
  about 12 %. Every tumour in an arm grew at the same rate, to within 1 %, so the randomisation
  test found Drug A's 1 % faster growth than DMSO's (p = 0.04) where the model did not (p = 0.60).
  Day-0 volumes, each arm's middle animal and the arms' order are unchanged; the body weights are
  not changed. `data-raw/weight_demo_growth.R` sets the rates.
- **Sex is offered as a body-weight covariate only when the data have both sexes.**
  `analyze_body_weight()` leaves a one-sex covariate out, with a warning.

### Fixed
- **Toxicity's plot Download button** failed for the body-weight trajectory and the weight-loss
  Kaplan-Meier curves: it read the plots back from their outputs, which a browser session does not
  allow. It now saves the plot shown.
- **The navbar's tabs wrapped to a second line** ("Results" below about 1,600 px wide, and "Power Analysis" below
  about 1,450 px), over the top of the page. They now stay on one line from 1,000 px; below 1,380 px they
  follow the name instead of being centred, and below 1,200 px they close up.
- **A Sex column of only "F" was read as `FALSE`** (`read.csv()` reads a column of only "F" or "T"
  as a logical). `read_study_csv()`, which reads uploads, reads the sex column as text.
- **A body-weight model that could not be fitted** said "Mixed model failed to converge" whatever
  the cause; it now says "could not be fitted" and gives lme4's reason. A one-sex covariate was
  one such cause.

## [0.64.0] - 2026-12-02

A data template, and how to collect and record data (`CODE_REVIEW.md` Round 24, R24-E; GitHub
issue #51).

### Added
- **"Download data template (CSV)" on the Data tab**, under the file upload: one CSV with every
  column the dashboard reads, named so each is detected, the four required columns first (`ID`,
  `Treatment`, `Day`, `Volume`), then `Date`, `Length`, `Width`, `Cage`, `Dose`, `Weight`, `Sex`,
  `Necrotic`, `Survival_Censor` and `Removal_Reason`, filled in for eight example animals in two
  arms. A column a study does not record can be deleted.
- **`data_template()`**, the same template as a data frame, or written to a CSV file with
  `data_template("my_study.csv")`. Its help page says what each column holds.
- **Help, "Collecting and recording data"**: the layout (one row per animal per day, numbers only
  in number columns, no meaning in colour), animal IDs, arms and cages, measurements (dates as
  YYYY-MM-DD, calipers rather than a computed volume, 0 is not blank), animals leaving the study,
  and keeping the records. The Data tab links to it ("How to collect and record data").

## [0.63.0] - 2026-12-02

Growth delay as an analysis type (`CODE_REVIEW.md` Round 24, R24-D).

### Added
- **"Growth delay (time to volume)" in Tumor Growth's Statistical Model menu**, run with Run
  Analysis like the models. Its settings (the volume, the interval resamples, the correction of
  the log-rank p-values) are in the sidebar, in place of the models' comparison settings. A run
  shows the Summary, the Growth Delay tab (the delay table and each animal's time) and Plots, and
  hides the models' tabs. Download Results has its tables and plots, the R script repeats it
  (`result <- growth_delay(...)`), and the Results tab keeps it ("Growth delay to 1000").
- **Kaplan-Meier curves of the time to the volume**: Plots, "Time to Volume (Kaplan-Meier)",
  with the Plots tab's colours, labels, legend, y range and size, and a download. A curve crosses
  the dashed line at one half at the arm's median time; "+" marks an animal that never reached
  the volume.
- **`plot_growth_delay()`**, those curves for a `growth_delay()` result.

### Changed
- **The Growth Delay tab shows a growth-delay run's result.** It computed the delay from the data
  of whichever model run was shown, and recomputed at every change of its settings, which were on
  the tab.

## [0.62.0] - 2026-12-02

A y-axis range on the dashboard's plots (`CODE_REVIEW.md` Round 24, R24-C).

### Added
- **"Y-axis range: from / to" on every dashboard plot with a continuous y axis**, in its plot
  options (Scaling, or Options where a tab has no Scaling section): Tumor Growth's growth curves,
  growth rates, AUC and waterfall; Survival's Kaplan-Meier curves; Toxicity's body-weight
  trajectory, weight-loss Kaplan-Meier curves and therapeutic window; Dose Response's two plots;
  Drug Synergy's three. Each plot keeps its own range. Either end may be left blank. It is a zoom:
  the data outside the range are kept, out of view, and the downloads show what is displayed.
  The R script's growth curves and Bliss plot carry the range.
- **`style_plot(y_limits =)`**, the same zoom for any ggplot. `x_limits` and `y_limits` may have
  an open end (`NA`); an axis not given keeps the plot's own range, and on a log10 axis a bound of
  0 or below is dropped with a warning.

### Fixed
- **Drug Synergy's synergy-over-time plot dropped TGIs below 0 or above 100 %** (`ylim(0, 100)`),
  breaking the lines and the shading there; the over-time Bliss plot in Download Results hid those
  above 100 %. Both now show 0–100 %, widened to any TGI outside it, as a zoom.

## [0.61.0] - 2026-12-02

Each arm against the reference in the randomisation test (`CODE_REVIEW.md` Round 24, R24-B).

### Added
- **The randomisation test tests each arm against the reference** when there are more than two
  arms. The overall test asks whether any arm grows differently; it does not say which. Each arm's
  test is the same test with only that arm's and the reference's animals (or cages) relabelled, so
  it asks whether that arm's growth differs from the reference's; the p-values are corrected over
  the arms by Holm's method. `trajectory_permutation_test(reference_group =)` returns them as
  `$by_arm`, with each test's smallest attainable p-value and the model's p-value for the same
  question; `tumor_growth_statistics()` passes its reference, so its `permutation_test` has them.
  On the dashboard they are a table under the overall test, in Download Results ("Randomisation
  test", also in the report; the overall test was not in the downloads before) and in the R script. Each arm's test refits the models as often as the
  overall test does, on fewer animals, so the test takes longer.

## [0.60.0] - 2026-12-02

The Weight demo's warnings, the randomisation test's words, and "Beta" (`CODE_REVIEW.md` Round 24,
R24-A).

### Fixed
- **Studies without a cage column were told that every arm's cage labels "come from one set".**
  Without cages, `tumor_growth_statistics()` gives every animal the placeholder cage "1", and the
  check for reused labels (0.41.0) ran on it. It now runs only on a real cage column, and the
  placeholder no longer shows as a `Cage` column of 1s in `growth_rates` (the Growth Rates table)
  or the AUC path's per-animal table.

### Changed
- **The Weight demo's tumour volumes (`weight_synthetic_data`) start near 100 mm³,** not 0.6, and
  DMSO's reach about 1,200 by 15 March; the analyses rightly warned that they sat at the 2 mm³ zero
  floor. Each animal's curve and the arms' order are kept (`data-raw/weight_demo_volumes.R`); the
  weights are unchanged. With the larger tumours' mass removed, each arm's net weight loss is 1–2
  points larger, and the same three combination animals cross 20 %.
- **The randomisation test's warning** says what its two p-values are, and why the model's comes
  out too small with groups this small: report the randomisation p-value.

### Added
- **"Beta"** beside the name in the dashboard's navigation bar and in the start-up Disclaimer, which
  says that features, defaults and results may still change between releases (issue #52).

## [0.59.1] - 2026-10-30

Stan models on the server compiled at `-O2` (`CODE_REVIEW.md` Round 23, R23-L).

### Changed
- **The server image compiles Stan models at `-O2`, still without debug symbols** (it was `-O1`):
  a fit at the dashboard's defaults takes 4–9 % less time. A compile takes 7–10 s longer and peaks
  at 3.2 GB instead of 3.0 GB, once for each model, now that compiled models are kept (0.59.0).
  `-O3` was slower than `-O2`. Only the image changes; the package's code does not. Models in the
  server's cache compile once more, since the cache's key includes the flags.

## [0.59.0] - 2026-10-30

Compiled Stan models kept on disk (`CODE_REVIEW.md` Round 23, R23-K).

### Added
- **The compiled-model cache can be kept on disk,** so a compiled Bayesian model outlives the R
  session: `options(mouseExperiment.model_cache_dir = <dir>)` or the environment variable
  `MOUSEEXPERIMENT_MODEL_CACHE`. It is off by default. A model is reused only under the same
  versions of brms, rstan, StanHeaders, Rcpp and R, the same platform and the same compiler
  flags; the rstan backend only. `clear_compiled_model_cache(disk = TRUE)` empties it.
- **The server image turns it on** (`/var/cache/mouseexperiment/models`, a volume on the server):
  a fit after a restart, a cancelled fit or an update of mouseexperiment.com no longer compiles
  again, which took about two minutes and 3 GB of memory. On a Mac, a reused model cut a fit from
  36 s to 9 s with identical draws.
- **The CI image check** fits twice in separate containers sharing the cache; the second must
  reuse the first's compiled model.

## [0.58.0] - 2026-10-29

Which dose-response curve (`CODE_REVIEW.md` Round 23, R23-J).

### Added
- **`dose_response_statistics()` compares a fixed set of curves by AIC:** linear in dose, Emax
  (hyperbolic: baseline, maximum effect, ED50), a 3-parameter log-logistic falling to 0, and the
  4-parameter log-logistic, only with at least 5 dose levels (with fewer it has nearly as many
  parameters as doses), plus the 5-parameter curve when it was fitted. The selected curve is the
  simplest within 2 AIC of the best. `statistics$model_selection` holds the comparison (with each
  curve's ED50), `selected_model` the choice and `selected_curve` its fitted values.
- **The Dose Response tab** shows the comparison in Model Results and Summary, draws the selected
  curve as the default trend line ("Selected dose-response curve"; Linear and LOESS remain), and
  adds the comparison to Download Results and the R script.

### Fixed
- **The note that the linear and log-logistic models' AIC "are not on the same scale" was wrong.**
  Both `logLik()`s are the full Gaussian log-likelihood of the same data, and both count the
  residual variance as a parameter, so their AIC can be compared; the Info tab and the result say so.

## [0.57.0] - 2026-10-29

Every run of the session, kept (`CODE_REVIEW.md` Round 23, R23-I).

### Added
- **A Results tab lists every analysis run in the session,** newest first: the analysis, its
  model ("LME4 mixed model, log", "AFT (lognormal)"), the time, the reference and the number of
  data rows. Each tab used to keep only its latest run.
  - **Open in its tab** shows a run again, with its tables, plots and Download Results.
  - **Download selected** writes one ZIP with a folder per run, each holding what that tab's
    Download Results offers (tables, plots drawn with the tab's current settings, diagnostics,
    data and the R script).
  - **Remove selected** deletes runs. Runs are kept, on the server, until the session ends.
- **A Bayesian fit with the same data and settings as one already run is not refitted:** its
  results are shown again, with a note. The seed is fixed, so a refit would give the same draws.
  The same analysis repeated replaces the latest entry rather than adding a duplicate.

## [0.56.0] - 2026-10-29

Every plot in Download Results, with the current settings (`CODE_REVIEW.md` Round 23, R23-H).

### Fixed
- **Drug Synergy, Dose Response and Power exported the plot last drawn on screen,** so a plot type
  that had not been opened was missing from the ZIP ("not available"). Their plots are now built
  from the Plots tab's current settings whenever they are needed, so Download Results includes
  every plot of the run, styled as set, as Tumor Growth, Survival and Toxicity already did. The
  per-plot download buttons use the same plots.
- **Drug Synergy offered a "TGI by arm" plot for a single evaluation day,** where there is none; it
  is offered for the analysis over every evaluable day only.

## [0.55.0] - 2026-10-29

Posterior distributions with a highest-density interval (`CODE_REVIEW.md` Round 23, R23-G).

### Added
- **`plot_posterior()`** draws each treatment coefficient's posterior, shading its
  highest-density interval (HDI) at the level you choose, with the limits in each panel's title,
  and overlays the prior on request (over the posterior's range, so a weak prior does not flatten
  the posterior). **`posterior_hdi()`** gives the limits as a table.
- **`bayesian_tumor_growth()` and `bayesian_survival()` keep the coefficients' prior and posterior
  draws** in `prior_posterior_data`, also with `plots = FALSE`; the coefficients are named by arm
  ("Drug_A Mid + Drug_B × Day"), not by brms's names.
- **The Plots tab offers "Posterior Distributions (Bayesian)"** in Tumor Growth and Survival, with
  "Show the prior" and the HDI's width. It is in the plot download, Download Results and Tumor
  Growth's R script.

### Changed
- **Survival's "Prior vs Posterior" tab is gone:** the same plot, with the HDI, is a plot type in
  Plots, as in Tumor Growth.

## [0.54.0] - 2026-10-29

Accelerated failure time models (`CODE_REVIEW.md` Round 23, R23-F).

### Added
- **`aft_survival()`: accelerated failure time models** (`survival::survreg()`). Each arm's time to
  the endpoint is compared with the reference's as a **time ratio**: 1.8 means its animals take
  1.8 times as long. It does not assume proportional hazards.
  - **The distribution:** Weibull, log-normal or log-logistic; `"auto"` (the default) fits all
    three and uses the lowest AIC, and reports each one's AIC.
  - **Intervals and p-values:** Wald, on the log scale, with the p-values corrected over the arms
    (Holm by default).
  - **An arm with no events** has no finite time ratio and is reported with a note; a reference
    without events is an error.
  - **Each arm's fitted median and survival curve**, to compare with Kaplan-Meier.
  - **`dose_column`** splits a treatment given at several doses into arms. With
    `randomisation_unit = "cage"` it warns that its p-values treat animals as independent.
- **The Survival tab offers "Accelerated Failure Time (AFT)"** with its distribution and
  correction. Model Results shows the time ratios; Diagnostics compares the distributions and
  draws the fit (dashed) over the Kaplan-Meier curves; the forest plot, Download Results and the
  R script follow.
- **When the Cox model's proportional-hazards check fails** (global p < 0.05), Diagnostics
  suggests the AFT model.

## [0.53.0] - 2026-10-29

The Weight demo shows toxicity (`CODE_REVIEW.md` Round 23, R23-E).

### Changed
- **The Weight demo (`weight_synthetic_data`) has a severely toxic combination and mild single
  agents.** No animal used to cross 20 % weight loss (the combination's worst was −19.7 %), and
  Drug B lost a moderate 12.6 %. Now three of the five "Drug A + B" animals pass −20 %; two leave
  the study on 11 March, after crossing, as a humane endpoint requires. Drug B loses about 8 % and
  Drug A about 3 %; DMSO and every tumour volume are unchanged. The data have 98 rows (were 100).
  `data-raw/weight_demo_toxicity.R` sets the weights.
- **Toxicity's rates table** says that the comparison below it is the test. The question of
  p-values for the rate of weight change (R23.22) is answered there: each arm's rate against the
  reference's, with corrected p-values, has been the comparison since 0.30.0. A p-value for a
  rate against zero would only ask whether an arm's weight changed at all.

## [0.52.0] - 2026-10-29

Growth delay, with its statistics; mRECIST removed (`CODE_REVIEW.md` Round 23, R23-D).

### Removed
- **The mRECIST response categories** (`response_categories()`) and **the best-response waterfall**
  (`plot_response_waterfall()`), with Tumor Growth's mRECIST tables and plot, their downloads and
  their steps in the R script. The maintainer's decision (R23.1).

### Added
- **`growth_delay()` tests and normalises the delay.**
  - **A log-rank test** of each arm's times to the volume against the reference arm's, with
    `P_Value` and `P_Adjusted`, corrected over the arms (`p_adjust_method`, Holm by default). It
    treats animals as independent.
  - **The specific growth delay,** `SGD`: T − C in the reference arm's volume doubling times (the
    median of its animals' doubling times), with its interval. It compares delays across tumour
    models that grow at different rates.
- **Tumor Growth's "Growth Delay" tab** (formerly "Response & Delay") shows both, has its own
  multiple-comparison setting, and lists each animal's time to the volume, reached or censored.
  The per-animal table is in Download Results and the R script too. When whole cages were
  randomised, the tab says the log-rank p-values are too small.

## [0.51.0] - 2026-10-29

Explanations (`CODE_REVIEW.md` Round 23, R23-C).

### Added
- **The Bayesian diagnostics say what they mean.** Under the diagnostics panel in Tumor Growth and
  Survival, "What these diagnostics mean" explains divergent transitions, max-treedepth hits
  (efficiency, not validity), E-BFMI, Bayes R², PPC coverage, PSIS-LOO and Pareto-k, and what to do
  when each is off.
- **Fixed and random effects are explained** in the Info tabs of Tumor Growth and Toxicity: what
  each is, and why repeated measurements need both.

### Changed
- **The influential-observations table names each observation's animal and measurement**
  (treatment, ID, cage, and day and volume, or time and event), instead of a row index of the
  model's data. `bayesian_tumor_growth()` and `bayesian_survival()` record them in
  `loo_diagnostics$observations`.

### Fixed
- **Tumor Growth's Info tab** showed the models as `log(Volume) ~ Treatment × Day + (1 | ID)`; the
  default has random slopes for each animal, `(Day | Animal)`.

## [0.50.0] - 2026-10-29

The maintainer's manual review of the dashboard, the smaller items (`CODE_REVIEW.md` Round 23,
R23-B).

### Changed
- **Every analysis tab has the same order:** Info, Summary, the results, Plots, Diagnostics,
  Download Results. Survival's Diagnostics came before Plots and its Risk Table after them;
  Dose Response's Model Results came after Plots; Power started with Summary.
- **Bayesian fits.**
  - **Tumor Growth** hides the ANOVA tab after a Bayesian fit and shows a Posterior Summary tab in
    its place, with each column explained.
  - **The posterior predictive check is in Diagnostics,** in Tumor Growth and Survival. The
    "Posterior Check" tabs were added after Download Results. Survival's Prior vs Posterior is now
    a fixed tab after Plots, shown for the Bayesian model.
  - **No Stan backend menu.** The dashboard fits with rstan; `backend = "cmdstanr"` remains in the
    package. The server image no longer carries CmdStan.
  - **No notes on compiling in the sidebars or the progress window.** Help keeps them, with the
    server's real compile time (about two minutes, not 20 s).
- **"Extrapolation points"** moved from the analysis sidebar to the growth-curve plot controls,
  under "Show extrapolated curves/points": it changes only the plot.
- **The per-mouse drill-down** takes several mice: each is drawn in its own colour over its arm's
  mean, one panel per arm, with its growth rate in the legend.
- **Toxicity.** No covariate is ticked by default, and Tumor Volume is not offered while tumour
  mass is subtracted from body weight (counting tumour burden twice); a note says why. The
  estimation-method choice is gone: the model is fitted by REML, since the dashboard does not
  compare models.
- **Intervals say their level:** "Lower 95% CI" instead of `lower.CL`, `CI_Lower` and the like, in
  every table. All tables now go through the same helper.
- **Drug Synergy.** The over-time plot's legend explains its shading (synergy above Bliss,
  antagonism below), and the estimand's tooltip no longer quotes figures from a simulation.

## [0.49.2] - 2026-10-29

The server's image is built and tested in CI (`CODE_REVIEW.md` R23-A). Nothing changes in the
package or the dashboard.

### Changed
- **The image's Dockerfile and gate scripts are in this repository** (`docker/`), moved from
  sciOmicsVPS, so the image is versioned with the code it runs. It installs the package from
  the checkout and records the commit as `install_github()` did, for the R scripts' install line.
- **A new workflow, `image.yaml`,** builds that image for every pull request and every push to
  `development`. It then checks, without a network, that every dependency loads, that a Bayesian
  fit at the dashboard's defaults compiles and samples within production's memory budget, that
  the test suite passes inside the image, and that the page is served.
- **The `staging` branch becomes `development`.** The staging environment it deployed is retired;
  run the dashboard locally from `development` instead.

## [0.49.1] - 2026-10-25

### Fixed
- **The Growth Rates table no longer starts with an unlabelled column of internal animal keys**
  such as "aPD1|||L|||3". The table's Treatment, ID and Cage columns already identify each
  animal (user report).
  - **The cause.** Per-animal results were built by splitting on that key and binding the
    pieces, so they took the keys as row names, and the dashboard's tables show row names.
  - **The fix in the package.** No result now carries a key as a row name: growth rates and cage
    effects have plain rows. The per-animal random effects, which were identified by the key
    alone, gain Treatment, ID and Cage columns.
  - **The fix in the dashboard.** Its tables show row names only when they carry information,
    such as an ANOVA's terms. Elsewhere they used to show a column of row numbers, in the
    order of the table's last sort (6, 1, 2, ...).
  - **The therapeutic window's per-animal weight-loss table** drops its key column too.
- **A Bayesian fit that the server could not compile for lack of memory now says so.** It
  showed a page of compiler output ending "Killed signal terminated program cc1plus" (user
  report). Tumor Growth's Bayesian failures now go through the same error translation as
  Survival's.

## [0.49.0] - 2026-10-23

Maintainability (`CODE_REVIEW.md` Round 22 proposal F11, R22-K). Nothing changes for users.

### Changed
- **`ui_modules.R` (1,907 lines) is split:**
  - the Data tab's UI into `ui_data.R`;
  - Tumor Growth's into `ui_tumor_growth.R`;
  - Help and About into `ui_help.R`;
  - `ui_modules.R` keeps the shared helpers.
- **One helper, `with_provenance()`,** attaches a run's call, preparation and uploaded file for
  its R script. The same three lines had been repeated in eight places.

## [0.48.0] - 2026-10-23

The R script redraws plots with the dashboard's styling (`CODE_REVIEW.md` Round 22 proposal
F9, R22-J).

### Added
- **`style_plot()`** applies the dashboard's plot options to any ggplot: theme, colours and
  shapes for the groups, title and subtitle (and their alignment), axis and legend labels,
  text size, the legend's place (including inside the plot), a log scale and the x-axis
  range. The dashboard's own plots now go through it.
- **The R script draws the plots that come from the package's plotting functions,** with
  the options you chose on the dashboard:
  - Tumor Growth's growth curves (`plot_tumor_growth()` then `style_plot()`), from the plot's
    own data, which the ZIP holds;
  - the best-response waterfall;
  - Drug Synergy's Bliss plot.

  The script's header says which plots it draws; the other plots in the ZIP are the ones
  the dashboard drew.

### Changed
- **`ggplot2 (>= 3.5.0)`.** A legend placed inside a plot uses the newer `legend.position =
  "inside"`.

## [0.47.0] - 2026-10-23

Results that print what they found (`CODE_REVIEW.md` Round 22 proposal F8, R22-I).

### Added
- **Every analysis result has a class, with `print()` and `summary()` methods.**
  - **`print()`** shows a title, a line or two about the run, and the first rows of the
    result's headline tables. Before, it printed every field: models, plots and all, several
    screens long.
  - **`summary()`** returns those tables whole.
  - **Still lists.** Results remain lists, so `result$anova`, `names(result)` and existing
    code work as before.
  - **Which functions:** the 17 analysis functions, from `tumor_growth_statistics()` to
    `check_study_data()`.

## [0.46.0] - 2026-10-23

A report for every tab and for the study, and every package version in the ZIP
(`CODE_REVIEW.md` Round 22 proposals F4 and F10, R22-H).

### Added
- **Every tab's Download Results offers an HTML report.** It has the run's settings, its
  tables, its plots (embedded, as drawn on screen) and its diagnostics, in one page to print
  or keep. Only Tumor Growth had a report before, and it held five tables. Tumor Growth's
  Summary button now gives the same full report.
- **A study report** on the Data tab: the data check and every analysis run in the session,
  in one HTML file.
- **`packages.lock` beside the R script:** every package version the dashboard ran with
  (mouseExperiment, everything it needs, and the other packages loaded), in renv's lockfile
  format. `renv::restore(lockfile = "packages.lock")` installs the same versions, and the
  script says so.

## [0.45.0] - 2026-10-23

A check of the data on upload (`CODE_REVIEW.md` Round 22 proposal F5, R22-G).

### Added
- **`check_study_data()`** looks through a study's data and reports in three tiers:
  - **probable errors:** rows that cannot be placed, an animal measured twice on one day,
    negative volumes, non-positive weights;
  - **things worth a look:** rows without a volume, more-than-4-fold jumps between
    measurements, caliper width above length, days an animal missed while its arm was
    measured, body-weight drops of more than 15 %, rows after an animal's event, animals
    measured once;
  - **design notes:** staggered starts, small arms, ear tags and cage labels reused across
    arms.

  It lists each flag with the row's line in the file. Nothing is changed.
- **The Data tab shows the check** once the columns are mapped, on the whole file as
  uploaded, with a headline, a table of what was found and what it means, the flagged rows,
  and a CSV of them.

## [0.44.0] - 2026-10-23

Power for survival endpoints, and Dunnett's correction (`CODE_REVIEW.md` Round 22 proposal F6,
R22-F).

### Added
- **`apriori_survival_power()`**, for a survival endpoint. It gives the events and animals per
  arm needed to detect a hazard ratio with the log-rank test, or the power at given numbers,
  by Schoenfeld's approximation. The inputs are the hazard ratio and the share of controls
  expected to have the event by the end; the treated arm's share follows under proportional
  hazards. It handles Bonferroni, Dunnett or no correction over the comparisons with control,
  and attrition.
- **The Power tab plans a survival endpoint:** choose "Hazard ratio (survival, log-rank)" as
  the effect in the analytic mode. Its R script calls `apriori_survival_power()`.
- **Dunnett's correction in `apriori_power_analysis()`** (`p_adjust_method = "dunnett"`).
  - **How.** Each comparison is powered at Dunnett's per-comparison alpha for k − 1
    comparisons with a shared control, on the pooled error degrees of freedom.
  - **The result.** The N lies between the unadjusted and the Bonferroni ones.
  - **The dashboard's default is now Dunnett,** as in Tumor Growth's analysis. It was
    Bonferroni, which overstated the N slightly.

### Changed
- **`mvtnorm` joins Imports.** `emmeans` already brought it, so installs are unchanged.

## [0.43.0] - 2026-10-23

Three endpoints that reports ask for (`CODE_REVIEW.md` Round 22 proposals F1–F3, R22-E).

### Added
- **%T/C beside TGI** (F3). The therapeutic window's and dose-response's TGI tables gain
  `TC`, `TC_Lower` and `TC_Upper`: each arm's mean volume as a percentage of the control's,
  at the same day and from the same model, so 100 − TGI with the interval mirrored. The
  Toxicity tab's window table shows it.
- **mRECIST response categories** (F1), `response_categories()`. Each animal's best response
  and best average response, from its % change in volume from baseline, and its category
  (mCR, mPR, mSD, mPD) by Gao et al. (2015); per arm, the counts and the response rate.
  `plot_response_waterfall()` draws each animal's best response, sorted, with the
  thresholds marked.
- **Tumour growth delay** (F2), `growth_delay()`. T − C: the Kaplan-Meier median time for an
  arm's tumours to reach a volume minus the reference arm's, with a bootstrap interval over
  animals and the delay as a percentage of C. Times are interpolated on the log scale between
  measurements; an animal that never reached the volume is censored, and an arm with fewer
  than half reaching it is "not reached".
- **Tumor Growth's new "Response & Delay" tab** shows both from the data the run analysed,
  with their own settings (the day responses count from, the delay volume, the resamples),
  so changing them needs no refit. Download Results offers the tables and the waterfall, and
  the R script reproduces them.

## [0.42.0] - 2026-10-23

The Round 22 audit's Minor items (`CODE_REVIEW.md` R22.8–R22.18, R22-D).

### Fixed
- **`weight_loss_threshold()` reports no Cox model the data cannot support.** With fewer
  than 3 weight-loss events, or none while a reference animal was still on study, it fitted
  one anyway. On one study a single late event gave an event-free arm a coefficient of
  −2.08 from Firth's penalty alone. Now `cox_model` is `NULL`, and the new `cox_skipped`
  says why. The Kaplan-Meier curves and counts are unchanged.
- **The Bayesian posterior summaries name each arm as you labelled it.** A new `Term`
  column reads "Treatment: Drug A + Drug B 10 × Day" where brms wrote
  `TreatmentDrugAPDrugB10:Day`.
- **`tumor_doubling_time()`'s rows are numbered 1, 2, …**, not "times", "times1", ….
- **The Subset Filter can exclude one dose of a treatment** given at several, e.g. "Drug A,
  dose 10". `apply_exclusions()` gains `arms`.
- **The analytics helper script no longer polls for Umami or logs each event to the browser
  console** when analytics are off.
- **Documentation:**
  - README, CONTRIBUTING, the dashboard's README, ARCHITECTURE, DATA_FORMAT and SECURITY
    (which now says how long the uploaded file is kept), and DIAGNOSTICS were out of date;
  - the vignette and METHODS now cover the preparation functions, the dashboard and its
    R script;
  - roxygen builds without warnings.

### Removed
- **Deprecated arguments, since the package has no users yet:**
  - `tumor_growth_statistics(extrapolation_points)`, ignored since 0.8.0;
  - `analyze_drug_synergy(ci_thresholds)`, ignored since the Combination Index went;
  - `calculate_dates(in_place)` and `calculate_volume(in_place)`, deprecated no-ops.
- **`ggpubr` from Imports.** Nothing called it. A package install needs 6 fewer packages;
  the dashboard still installs it with `survminer`.
- **Dead code:**
  - six unused internal functions, and their tests;
  - three unused analytics helpers;
  - eleven unused local variables.

### Changed
- **`calculate_dates()`'s help points to `study_days()`** for dates whose day/month order is
  not known. Its errors name `reference_date`.
- **The dashboard's animal key is the package's `make_mouse_key()`,** which stops on a
  missing column instead of giving every animal of an arm one key.
- **Synergy's Help no longer cites package versions.**
- **DESCRIPTION gains `URL` and `BugReports`, and `htmltools` in Suggests.** The Bayesian
  tests that fit Stan models skip on CRAN.
- **`.Rbuildignore`** loses seven entries for files that no longer exist.

## [0.41.0] - 2026-10-23

Cages numbered within each arm (`CODE_REVIEW.md` R22.3, R22-C).

### Fixed
- **Cage labels reused across arms were read as cages that hold several arms.** With C1 and
  C2 in every arm, tumour growth entered cage as a fixed effect estimated across arms,
  instead of a random intercept for each cage. Survival, the body-weight model and the Bayesian
  models pooled those cages too, and the cage-level randomisation test stopped. The p-values
  were too small. On `master_synthetic_data` with its cages numbered within each arm,
  Drug_B vs Vehicle had p = 2.3e-5 instead of 5.2e-4.

### Added
- **Study Design asks whether cage labels are unique across the study or numbered within
  each arm.**
  - When every arm's labels come from one set, "within each arm" is chosen for you, and a note
    says so.
  - Choosing "unique" for such labels shows a warning.
  - With "within each arm", cages become "Vehicle C1", "Drug A C1" and so on before any
    analysis, and the Subset Filter lists each arm's cages.
  - Presets save the answer.
- **`label_cages()`** does the same in R. The R script from the original file includes it
  when the dashboard did.
- **`apply_exclusions(cages = )`** also takes a data frame of arm and cage, to remove one
  arm's C1 but not another's.
- **A warning when every arm's cage labels come from one set,** from
  `tumor_growth_statistics()`, `survival_statistics()`, `analyze_body_weight()`,
  `bayesian_tumor_growth()` and `bayesian_survival()`. The cage-level randomisation test
  names the cause when it stops.

## [0.40.0] - 2026-10-23

One name for each argument role across the exported functions (`CODE_REVIEW.md` R22.7,
R22-B). The package has no users yet, so the old names are gone rather than kept as aliases:
a call with an old name stops with "unused argument".

### Changed
- **Renamed arguments:**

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

  The same roles elsewhere already used the new names: `reference_group` (ten functions),
  `time_column` (15), `event_column`, `endpoint_day`, `seed`, and `title` and `colors` (six
  plots).

- **Bug reports and feature requests go to GitHub Issues,** not email. The dashboard's About
  tab and the README link to them, and new issues open with a bug-report or feature-request
  form, which asks for the version and reminds people not to attach unpublished data. Security
  problems are still reported privately (`SECURITY.md`).

### Removed
- **`tumor_growth_statistics()`'s `n_boot` and `auc_permutations`.** They have done nothing
  since 0.26.0, when the model-based AUC replaced the per-animal t-tests they configured,
  and only warned.

### Fixed
- **`tumor_growth_statistics()`'s `seed` help** described that removed bootstrap. It sets the
  draws behind the AUC intervals and p-values; without it a fixed seed is used.

## [0.39.0] - 2026-10-23

The Round 22 audit's fixes that needed no decision (`CODE_REVIEW.md` R22-A).

### Fixed
- **A seeded result is the same wherever it runs.**
  - The dashboard's background worker draws random numbers with a different generator than an R
    session. The randomisation test and the LMM power simulation therefore gave different numbers
    there for the same seed: power 0.833 on the server and 0.933 in R, for example.
  - The R script could not reproduce them.
  - Every seeded analysis now fixes the generator, and leaves the caller's as it was. Server
    results for those two analyses change accordingly.
- **Bayesian survival:**
  - the time-ratio table is offered in Download Results;
  - the CSV button beside it writes a file (it wrote none);
  - the forest plot shows time ratios with credible intervals (it was empty);
  - the R script prints the treatment effects (it printed `NULL`).
- **`weight_loss_threshold()`'s Firth model converges** for arms with no events, as
  `survival_statistics()`'s has since 0.33.1. A p-value could come back `NA`.
- **The README and vignette build per-animal survival data with `survival_events()`.** They
  reduced by ID alone, which merges animals when ear tags are reused across arms.

### Tests
- **CI runs every test that reads the sources.** Help text, README and man pages were checked
  only locally before: about 45 tests skipped in CI.
- **The R-script round trips** run the script under R's default generator, and compare
  randomisation draws and mid-range simulated power, so a different random stream shows.

## [0.38.0] - 2026-10-23

R scripts that start from the uploaded file (`CODE_REVIEW.md` R20-AC).

### Added
- **"Include my original file" in Download Results,** on every tab with data. Ticked:
  - the ZIP holds the file you uploaded, as it was;
  - the R script rebuilds the analysed data from it with the package's preparation
    functions: `read_study_csv()`, `apply_exclusions()`, `study_days()`,
    `calculate_volume()`, `label_arms()` and `survival_events()`;
  - each step is written with the arguments the dashboard used, including which animals
    you excluded;
  - the script stops unless the rebuilt data equal the data the dashboard analysed, then
    runs the analysis on them.

  Unticked, the script starts from the analysed data, as before. The file includes any
  animals you excluded and columns no analysis uses.
- **The dashboard keeps the uploaded file** (or the demo file) for this.

## [0.37.0] - 2026-10-23

The dashboard's data preparation as package functions (`CODE_REVIEW.md` R20-AB), the
first step of R scripts that start from the uploaded file.

### Added
- **Five exported functions** do what the dashboard does to an upload before any
  analysis. The dashboard now calls them itself.
  - `read_study_csv()`: reads comma, semicolon or tab separated files, a decimal comma,
    and UTF-8, Latin-1 or UTF-16.
  - `apply_exclusions()`: the subset filter. Animals are identified by arm, ID and cage;
    arms and cages can be excluded too.
  - `study_days()`: dates to study days, with the whole column deciding day/month order.
  - `label_arms()`: "Treatment Dose" arm labels.
  - `survival_events()`: one row per animal with its time and event. Events come from an
    event column or a volume limit, plus deaths from removal reasons.
  - Before, a package user analysing the same file had to rebuild these steps.

### Changed
- **Toxicity labels arms by treatment and dose when a dose column is mapped,** as Tumor
  Growth, Survival and Drug Synergy do.
  - A treatment given at several doses is now several arms, e.g. "Drug_A 5" and "Drug_A 10".
    It was one arm, its doses pooled.
  - The control is the arm "Vehicle 0".

### Fixed
- **Toxicity and Dose Response no longer change arm labels depending on whether Tumor
  Growth ran first.**
  - With a dose column mapped, Tumor Growth used to replace the shared prepared data with
    its "Treatment Dose" labels.
  - The two tabs then analysed those labels, and their own treatment names otherwise.
  - Tumor Growth now labels its own copy. Dose Response always uses the treatment column, and
    Toxicity always labels by dose (above).

## [0.36.0] - 2026-10-23

The R script on every analysis tab (`CODE_REVIEW.md` R20-AA).

### Added
- **Download Results on Survival, Toxicity, Drug Synergy, Dose Response and Power offers the R
  script too.** Each script repeats the run's own package calls:
  - **Survival:** `survival_statistics()`, or `bayesian_survival()`. Events derived from the
    volume limit or the removal reasons are in its data, and the script says so.
  - **Toxicity:** the body-weight model and the weight-loss threshold (one data file), or the
    therapeutic window.
  - **Drug Synergy:** one day, or every evaluable day.
  - **Dose Response:** the chosen dose series.
  - **Power:** one call per effect size, stacked as the dashboard shows them, or the LMM
    simulation. These scripts need no data.

### Changed
- **The R script is one item, "R script, with the data it reads".** It writes `analysis.R` and
  its data (`.rds`, with a `.csv` beside it), so it can no longer be downloaded without its
  data. The separate "Analysed data (R, exact)" item from 0.35.0 is gone.
- **The LMM power simulation is seeded** (20260730), like the dashboard's other resampling. A
  rerun now gives the same power, and so does its script. Before, every run drew a new stream.

## [0.35.0] - 2026-10-23

The R script download, piloted on Tumor Growth (`CODE_REVIEW.md` R20-Z).

### Added
- **Download Results on Tumor Growth offers an R script** (`analysis.R`) that repeats the run
  with the package.
  - **What it runs:** the exact call the dashboard made, recorded when it was made, with every
    argument it passed.
  - **Its data:** it reads the analysed data that comes with it in the ZIP, ticked or not.
    `data/analysed_data.rds` holds it exactly; the CSV is the same table as text.
  - **What it prints:** the main tables, then `sessionInfo()`.
  - **The randomisation test** is included as the call that ran, with its seed.
  - **Bayesian runs** name the fit the worker made, whose seed is the package default (42).
  - **Not repeated:** plot styling. The plots in the ZIP are the ones the dashboard drew.
- **The analysed data in the ZIP is the frame this run analysed.** Before, it was whatever
  another tab had last prepared.

### Fixed
- **The endpoint model behind the AUC, synergy, dose-response and the therapeutic window no
  longer changes structure on a borderline convergence check.**
  - **The cause:** a failed lme4 gradient check sent the correlated random-slope model
    straight to uncorrelated slopes.
  - **The trigger:** the check flipped on data that differed by about 1e-13, such as
    calculated volumes read back from 17-digit text.
  - **The effect:** the AUC's intervals moved by up to 5%.
  - **The fix:** the endpoint model now restarts from the estimates first, as the main model
    has since 0.30.0 (R20-T). The results then agree to about 1e-6.

## [0.34.0] - 2026-10-22

The dashboard joins the package (`CODE_REVIEW.md` R20-Y).

### Added
- **`run_dashboard()`** starts the interactive dashboard, which until now was the separate,
  private package `mouseExperimentDashboard` (its last version was 26.10.009). It is now
  part of this package and MIT-licensed like the rest of it.
  - It runs on your computer, so your data never leaves it.
  - The About tab shows the package's version, its source and how to run it locally.
  - The dashboard's changelog and review log, with its developer guides, are in
    `docs/dashboard/`, and its commit history is part of this repository's.

### Changed
- **`shiny` is an Import.** The dashboard's other packages (DT, shinyjs, shinyFeedback,
  shinycssloaders, colourpicker, sortable, logger, future, promises, later, survminer,
  scales, jsonlite, htmlwidgets) are Suggests, so installing the package for its analysis
  functions does not pull them in. `run_dashboard()` checks for them and, in an interactive
  session, offers to install the missing ones.
- **Usage analytics are off unless the server asks for them**, with
  `MOUSEEXPERIMENT_ANALYTICS=true` or `options(mouseExperiment.analytics = TRUE)`. A local
  run loads nothing from the analytics server.
- A Download Results README lists one package version, mouseExperiment's.

### Removed
- `mouseExperimentDashboard::runDashboard()`; use `mouseExperiment::run_dashboard()`.
- The tests that checked the dashboard against an installed backend: there is no separate
  backend to fall out of step with.

### Fixed
- Many of the dashboard's internal help pages had the wrong title or description:
  - a file's header comment, written as documentation, was read as part of the next
    function's;
  - some documentation blocks had become separated from their functions.
  One page showed `\%` for `%`.
- R CMD check passes with the dashboard included:
  - non-ASCII characters in the dashboard's strings are written as `\u` escapes, and the
    strings are unchanged;
  - the dashboard's functions from grDevices, graphics and utils are imported;
  - its plot column names are declared.

## [0.33.1] - 2026-10-22

Two warnings the dashboard showed users (`CODE_REVIEW.md` R20-X).

### Fixed
- **Firth's survival model warned "Convergence in estimating profile likelihood CI or p-values
  not attained"** when an arm had no events, which is the case Firth is used for. The
  p-values of those arms came back missing and were replaced by pairwise log-rank p-values.
  - `coxphf()` now gets more, smaller steps (`maxit = 1000`, `maxstep = 0.05`), and the
    p-values converge. On the dashboard's All Features demo the two event-free arms report
    Firth's p-values (about 3e-7 and 2e-7) instead of 0.0005.
  - Estimates and intervals do not change: they agree to within 1e-7 wherever the defaults
    converged.
- **When the log-rank fallback is still needed:**
  - its p-value is kept at full precision (it was rounded to 4 decimals before the
    multiplicity adjustment);
  - the arm's Note says "p: pairwise log-rank (Firth's p-value did not converge)".
- **Every dose-response fit warned "method L-BFGS-B uses 'factr' (and 'pgtol') instead of
  'reltol' and 'abstol'".** The lower-asymptote bound (R20.18) makes drc use L-BFGS-B, but
  drc still passes a tolerance that only the default optimiser uses. That one warning is
  muffled; the fit is unchanged, and other warnings pass through.

### Tests
- The compiled-model cache test no longer depends on the Bayesian fits before it. The VPS
  staging gate now runs this suite with every Bayesian fit skipped (sciOmicsVPS
  `CODE_REVIEW.md` V3-Q).

## [0.33.0] - 2026-10-10

The two Round 20 follow-ups (`CODE_REVIEW.md` R20-W).

### Fixed

- **The endpoint model's zero floor depended on the data.** A regression to
  zero was set to the smallest positive volume anywhere in the study, so one
  small reading in any arm moved every arm's regressions. It now takes the
  fixed floor of tumour growth: 2 mm³, or 0.002 cm³. This affects the AUC
  path, synergy (single day and over time), dose-response and the therapeutic
  window. Measured volumes below the floor are kept as measured.
  `analyze_drug_synergy()`, `analyze_drug_synergy_over_time()` and
  `dose_response_statistics()` gain `volume_units` and `zero_floor`, and
  `therapeutic_window_metric()` gains `zero_floor` (it already had
  `volume_units`).
- **Results depended on where time was counted from.** With correlated
  random slopes, the optimizer could stop short of the optimum when time was
  far from zero. Counting the same data from implantation instead of
  randomisation gave log-likelihood 365.93 against 366.45, and moved the
  Treatment row's F from 92.1 to 112.7. The model is now fitted first on time
  centred at the mean day, and the original model starts from that optimum.
  The model and what is reported from it are unchanged: both origins now give
  366.4457 and F = 92.07.
- **The single-day synergy metrics showed the Bliss difference as a raw
  fraction** ("0.0179841522745299"), where everything else uses percentage
  points (dashboard R20.D60). It is now "Bliss Difference (percentage
  points)", rounded to one decimal.

## [0.32.0] - 2026-10-10

The remaining Round 20 Minors and two efficiency items (`CODE_REVIEW.md`
R20-V). Every Round 20 Minor is now closed.

### Fixed

- **Dunnett p-values changed on every call (R20.59).** The Monte Carlo
  multivariate-t integration now runs under a fixed seed, leaves your random
  number stream alone, and never gives an adjusted p below the raw one, which
  is now reported too.
- **Weight-loss events before the baseline (R20.65).** A low acclimatisation
  weight counted as an event before the study began. The cumulative-incidence
  strata are now ordered like the Kaplan–Meier ones.
- **The cage ICC depended on the time units (R20.68).** With random slopes it
  is now evaluated at the mean study day.
- **Analytic power (R20.71).** The power curve and the find_power table use
  the same n (enrolled), the sensitivity table shows enrolment, and enrolment
  no longer rounds 30 up to 31.
- **Plots (R20.61).** Mean growth lines stop when most of an arm has left
  the study. Pre-treatment days are no longer dropped. `plot_tumor_growth()`
  gains `volume_units`. `plot_auc()` intervals use t, and caterpillar
  intervals use Satterthwaite df.
- **Synergy (R20.67).** `plot_bliss()` labels lines with the arms analysed.
  Per-day p-values gain Holm-adjusted columns across days.
- **Metadata and checks (R20.58, R20.66, R20.69, R20.75).** The random-effects
  description includes cage, and subject counts are the model's. Dropped
  rows, and duplicate animal-day rows, draw a warning. The dose-response `n`
  counts measured volumes, and the attrition message is clearer.

### Performance

- **Exact randomisation tests (R20.82)** refit each partition of the units
  once instead of every relabelling: 15 refits instead of 90 for six cages in
  three arms, with the same p-value.

## [0.31.0] - 2026-10-09

The Round 20 addendum: the findings of the dashboard audit that live in this
package (`CODE_REVIEW.md` R20-U).

### Fixed

- **Q-Q plots always looked non-normal (R20.84).** The residual and
  random-effect Q-Q plots drew a y = x line over raw residuals (SD 0.09 on the
  shipped data), so 4% of points lay near it for a well-specified model. The
  values are now standardised: 81% lie within 0.05 of the line. A random
  effect with no spread (a singular fit) is left out of its plot instead of
  being drawn, which could hang the graphics device.
- **Contrasts had no intervals to match their adjusted p-values (R20.85).**
  Consumers built unadjusted 95% intervals and showed them beside
  multiplicity-adjusted p-values, so an interval could exclude zero next to
  "not significant". `pairwise_comparisons` now has `CI_Adjusted_Lower`,
  `CI_Adjusted_Upper` and `CI_Adjustment`. On the mixed-model path they are
  emmeans' intervals for the same correction: Dunnett, Tukey and Bonferroni
  exactly, and Bonferroni-level for Holm and BH, as `CI_Adjustment` says.
  The AUC path also gives `Ratio_CI_Adjusted_*` on the scale of its test,
  which agree exactly with its Bonferroni p-values.
- **The data summary was on the log scale, labelled as volume (R20.57).**
  `data_summary` showed 8.29 for a mean of 3,991.6 mm³. It is now on the
  volume scale whatever the transform. With `transform = "log"` it adds the
  geometric mean, with zeros at the floor. `n` counts measured volumes rather
  than rows, which had shrunk the SEM. The cage table's means are on the
  volume scale too.

## [0.30.0] - 2026-10-09

The last nine Round 20 Majors, with the maintainer's four decisions
(`CODE_REVIEW.md` R20-T). Several outputs change shape; see **Breaking**.

### Breaking

- **The reference arm is the control, found by name (R20.46).** Tumour
  growth, survival, body weight, both Bayesian functions, the therapeutic
  window and the weight-loss threshold used to take the alphabetically first
  arm, often a treated one ("aPD1" in the combination data). They now
  recognise the control by name (control, vehicle, DMSO, PBS, saline,
  untreated, placebo, isotype, IgG…), also inside longer names such as
  "Vehicle (10% DMSO)", and say which arm they used. If no arm or several
  arms look like a control, they stop and ask for `reference_group`. A
  `reference_group` that is not an arm is an error; it used to be replaced
  silently.
- **Tumour-growth ANOVA table (R20.31).** The "Treatment" row tested the arms'
  difference at day 0, so its p-value depended on where time was counted
  from (0.86 from randomisation, 7e-26 from implantation, same data). The
  table now leads with `Treatment:Day` (do growth rates differ?), then
  "Treatment (at day X)" at the mean study day, then "Day" (the average growth
  rate). A new `Tests` column says what each row tests in plain words.
- **Body weight compares rates of weight change (R20.44).** `emmeans_table`
  holds each arm's `Weight_Change_Per_Day`, and `pairwise_comparisons` the
  slope differences against the reference. The old comparison, weight at the
  mean day, moved with any baseline imbalance and had a power of 0.14 against
  0.84. It is kept as `level_means` and `level_comparisons`.
- **`apriori_power_simulation()` output (R20.33).** It used a likelihood-ratio
  test that rejected 9% of the time under the null at n = 5 and, for three or
  more arms, reported omnibus power. It now fits the default tumour-growth
  model and tests each arm against the control at alpha/(k−1) (Satterthwaite),
  holding its size (0.050 at n = 5). New columns: `Alpha_Per_Comparison`,
  `Power_Lower`/`Power_Upper` (Wilson 95%), `Power_Any`, `Power_All`,
  `Power_Omnibus` and `N_Failed`. New argument `p_adjust_method`.
- **Survival events must be coded 0/1 (R20.63).** Coding 1/2 used to be
  summed into the event counts (an event rate of 1.8), and text codes failed
  obscurely. Rows with a missing time or event are dropped with a warning,
  and data with no events stop.

### Fixed

- **Zero volumes on the log scale take a fixed floor (R20.32).** A zero was
  set to half the smallest positive volume in the data, so one small
  reading in one arm moved another arm's estimate. The floor is now 2 mm³
  (half a just-palpable 2 × 2 mm tumour), or 0.002 cm³. New arguments
  `volume_units` and `zero_floor` in `tumor_growth_statistics()` and
  `bayesian_tumor_growth()`, and `zero_floor` in
  `trajectory_permutation_test()`. The value used is in `$zero_floor`. A
  warning appears when the volumes look like the wrong units, or when more
  than 20% are zero.
- **Arguments that changed nothing (R20.30).** `necrotic_handling = "exclude"`
  now reaches the AUC, growth rates and the permutation test, not only the
  mixed model. `dose_column` analyses a treatment given at several doses as
  one arm per dose ("HDACi 10", "HDACi 50"); before, the doses were pooled.
  `calculate_volume()` replaces an existing `Volume` column (it appended a
  second one) and accepts tibbles. `apriori_power_analysis()` warns when
  `n_comparisons` has no effect.
- **Cage random effect (R20.25).** One arm housed in a single cage, or an
  unused factor level, dropped `(1|Cage)` for the whole study, raising the
  null false-positive rate from about 0.03 to 0.16–0.29. A new structure,
  `nested_partial`, keeps the cage effect and names the single-cage arms.
  Data with more than 3,000 rows no longer crash the default path.
- **Survival (R20.24, R20.64).** Firth intervals are coxphf's profile-likelihood
  limits; they were Wald intervals printed beside profile p-values. A Firth
  failure falls through to the pairwise log-rank tests instead of an empty
  table and a crash. `verbose = FALSE` prints nothing.
- **Body-weight details (R20.44, R20.73).** A missing first weight no longer
  drops the animal from the baseline-adjusted model. The simpler model is used
  only after a failure, a singular fit or non-convergence, and the summary
  gives the real reason instead of blaming sample size.
- **`plot_synergy_trend()` legend (R20.48).** Labels were attached to the wrong
  colours (Drug A was labelled "Drug_B").
- **Power simulation fallback (R20.72).** It is replaced along with the test
  (R20.33).
- **A false convergence warning dropped the random slopes.** lme4's gradient
  check fails spuriously on some data, versions and platforms. It sent the
  shipped data's body-weight model to a random intercept: the Drug_B rate
  difference was −0.0068 g/day instead of −0.0111. The fits had reached the
  optimum (same log-likelihood). Tumour growth and body weight now check such
  a warning before falling back. First they restart from the estimates. Then
  they refit with another optimizer, and use that fit if it converges, or keep
  the first fit when both reach the same optimum. Body weight reports the check in `model_info$convergence_note`.

## [0.29.0] - 2026-10-09

The Round 20 process items (`CODE_REVIEW.md` R20-S): `R CMD check` passes,
with examples and the vignette, and runs in CI.

### Fixed

- **Examples failed in `R CMD check` (R20.50).** The synergy and tumour-growth
  examples called `calculate_volume()` on a dataset without `Length`, and
  most of the rest were wrapped in `\dontrun{}`, so they never ran. Every
  example now uses shipped data (mostly `master_synthetic_data`) and runs. The
  Bayesian ones are in `\donttest{}`, since they compile Stan. Exported functions
  that had no example now have one.
- **The vignette never built (R20.49).** It is rewritten as a complete
  analysis of `master_synthetic_data`. The stale `mouseExperiment_combo_demo.html`
  is deleted. The two personal Quarto demos, which installed packages from
  local paths, move to `dev/demos/` and are no longer shipped.
- **The README examples did not run (R20.51).** Usage is rewritten against
  `master_synthetic_data`, and `tests/testthat/test-readme.R` runs every
  non-Bayesian block.
- **Install warnings (R20.50).** `import(drc)` and `import(stats)` clashed
  with dplyr and each other (five "replacing previous import" warnings, with
  `stats::lag` shadowing `dplyr::lag`). drc is now imported by function, and
  stats without `filter` and `lag`. No code called the shadowed functions.
- **Other check findings (R20.50, R20.54):** non-ASCII characters in code
  (now `\u` escapes); about 30 ggplot column names declared with
  `utils::globalVariables()`; undocumented `necrotic_column`,
  `necrotic_handling` and `point_size`; malformed nested lists in
  `tumor_growth_statistics()`'s help; a LICENSE that was not the DCF stub
  (the full text is now `LICENSE.md`); a stale `Date` field.

### Changed

- **Datasets (R20.52).** Each name is now one dataset. `combo_treatment_synthetic_data`
  and `dose_levels_synthetic_data` are the clean CSV versions the dashboard
  uses: dates, ear-punch IDs, caliper length and width, survival events. They
  replace `.rda` files that had volumes on a 0–7 scale, negative day-0 volumes
  and NaN. They are built by `data-raw/create_datasets.R`. `synthetic_data`
  (random values, crossed cages) and `necrotic_synthetic_data` are removed;
  `master_synthetic_data` covers both, necrosis included.
- **Requires R ≥ 4.1.0** (the code uses `|>`). It declared 3.5.
- **Build hygiene (R20.54).** `.Rbuildignore` now leaves out `.claude/`,
  `.waylog/`, `docs/`, `data-raw/`, `dev/` and the development files. Before,
  a locally built tarball included the AI session transcripts. `build.R`, which
  rewrote `NAMESPACE` with functions that no longer exist, is deleted along with
  `temp/` and the tracked `Rplots.pdf`.

### Added

- **CI (R20.53).** `.github/workflows/R-CMD-check.yaml` runs `R CMD check`
  (vignette and full test suite, Bayesian tests included) on every push and pull
  request and nightly, then the README examples. CONTRIBUTING no longer
  describes a CI that did not exist, or a brms skip that the package forbids.

## [0.28.0] - 2026-09-30

Sixth implementation step of the Round 20 review (`CODE_REVIEW.md` R20-Q):
robustness of the Bayesian tumour-growth and survival models.

### Added

- **Compiled Stan models are reused (R20.78).** The prior values are passed to
  Stan as data, so models with the same structure share their Stan code, and
  a later fit in the same R session reuses the compiled model through
  `update(recompile = FALSE)`. A fit that compiled for about 20 s now starts
  sampling at once: 1.5 s against 22.6 s for a second tumour-growth fit with
  different arm labels. Its draws are identical to a fresh fit's with the
  same seed. Results carry `model_reused`; `clear_compiled_model_cache()`
  empties the cache, and `options(mouseExperiment.cache_compiled_models =
  FALSE)` turns it off.
- **`posterior_draws` (R20.80):** the headline posterior draws (fixed effects,
  SDs and correlations, sigma or shape), so trace and rank plots no longer
  need the fitted model.

### Fixed

- **Every plot held the fitted model (R20.80).** Plots built inside the
  fitting function kept its frame, so a result without `model` still weighed
  31 MB and dropping the model freed nothing. Plots are now built from data
  frames; a tumour-growth result without its model is 7.9 MB, the ggplot
  objects themselves.
- **LOO, Bayes R² and predictive coverage were discarded on any warning
  (R20.35),** and loo warns precisely when an observation is influential, so
  `n_high_k` could only be 0. Warnings are now recorded in
  `loo_diagnostics$warnings`, and the Pareto-k threshold depends on the
  number of draws, min(1 − 1/log10 S, 0.7), as in loo 2.6
  (`k_threshold`).
- **The Weibull shape prior followed the treatment-effect ladder (R20.38).**
  The skeptical exponential(2) shrank the shape and, with it, pulled the
  hazard ratio toward 1: on 8 animals per arm with true shape 6 and HR 0.088,
  shape 3.2 [1.7, 5.5] and HR 0.242. The shape now has `lognormal(1, 1)` and
  the log-normal sigma `exponential(1)` under every preset: shape 5.5
  [3.0, 9.1], HR 0.071 on the same data.
- **`bayesian_survival()` accepted longitudinal data (R20.39).** One row per
  animal is now required, as in `survival_statistics()`.
- **The prior-vs-posterior plot had no prior layer for tumour growth
  (R20.40).** brms names per-coefficient prior draws `prior_b_<coef>`; each
  coefficient now takes its own.
- **On a raw or square-root scale the treatment prior was in log units
  (R20.41).** Its width is multiplied by the response's MAD.
- **Smaller items (R20.74):**
  - A manual prior missing one argument now names it; it used to reach brms
    as an opaque error.
  - A backend from `tg_mcmc()` is checked like the `backend` argument.
  - Survival metadata reports the priors used, including the shape prior
    and the data-scaled intercept.
  - The residuals plot survives a missing volume.
  - Survival predictive coverage and its density overlay use uncensored
    times only.
  - Predictive draws and the survival-curve draw sample come from the fit's
    seed, not the session's random-number stream.
  - The documentation of `priors`, of `tg_mcmc(backend =)` (there is no
    fallback to rstan) and of the preset priors is corrected, in the Rd files
    and in `docs/BAYESIAN.md`.

## [0.27.0] - 2026-09-30

Fifth implementation step of the Round 20 review (`CODE_REVIEW.md` R20-P): the
two-axis therapeutic window, an interval-based synergy verdict, dose-response
for one agent's series, and removal reasons in the weight-loss threshold.

### Changed

- **Breaking: the therapeutic window is two axes, not a ratio (R20-K; closes
  R20.2's TWM half and R20.70).** `therapeutic_window_metric()` returns
  `window_table`: per arm, TGI at the last evaluable day and the mean of each
  animal's worst weight loss, each with a 95 % interval, the number of animals
  over the threshold, and a tolerability flag. The flag is "Tolerated" when
  the weight-loss interval lies below `tolerability_threshold` (percent,
  default 20), "Not tolerated" when it lies at or above it, and "Unclear"
  otherwise. The TWM ratio, its ranking, `noise_floor`, `twm_table` and
  `twm_ci` are removed. A threshold of 1 or less is refused, because it looks
  like a fraction.
- **Breaking: the synergy verdict comes from the interval (R20.19).**
  "Synergy" when the 95 % interval for the Bliss excess lies above 0,
  "Antagonism" when it lies below, otherwise "Additive (no departure from
  Bliss detected)". Without an interval the verdict uses symmetric bands and
  says it has none. `strong_synergy_delta` and the "Strong Synergy" label are
  replaced by `additivity_margin`, used only without an interval, and the
  result carries `verdict_rule`. When a single agent did not inhibit growth
  the label is "Bliss does not apply (...)", not "Not evaluable (...)".
- **Breaking: dose-response analyses one agent's dose series (R20.16).** The
  new `treatments` argument names the agent's arms. Without it, more than one
  arm besides the control is an error, and so is a dose held by two arms.
  `control_group_name` now defaults to `NULL` (the dose-0 rows); a named
  control must exist and have dose 0, and a missing dose is read as 0. The
  result records the `series` analysed.
- **The EC50 is `ED(model, 50)`, with an interval on log dose (R20.18).** The
  lower asymptote is constrained to be at least 0, and the 5-parameter curve
  is considered only with at least 6 dose levels. `ec50_in_range` and
  `ec50_note` flag an EC50 outside the tested doses and a curve with as many
  parameters as dose levels; its lack-of-fit test, which then has no degrees
  of freedom, is not run.
- **The Jonckheere–Terpstra test is two-sided (R20.20).** Its alternative was
  chosen from the data, which doubled the false-positive rate (0.096). The
  observed `direction` is still reported.

### Added

- **Removal reasons in `weight_loss_threshold()` (R20.23).**
  `removal_reason_column`, `weight_loss_reasons` and `planned_end_reasons`: a
  weight-loss removal is an event at the animal's last day, a planned end is
  censoring, and any other removal is a competing risk for `cuminc`. The
  result's `assumption` states how early ends were treated.

### Fixed

- **Weighings without a same-day calliper reading were dropped (R20.22).** For
  the tumour-mass correction, each animal's volume is now interpolated between
  its calliper days in `therapeutic_window_metric()`,
  `weight_loss_threshold()` and `analyze_body_weight()`, and no weight row is
  filtered on volume. With daily weights and twice-weekly callipers, dips
  between calliper days were missed: 0 of 6 animals crossed the threshold, and
  the body-weight model used 84 of 264 rows.
- **An early end was a competing "removal" (R20.23).** Without a reason
  column, an animal whose record ends before the last study day is now
  censored. Before, staggered enrolment or a data cut halved the
  Aalen-Johansen incidence.
- **The Firth fallback never ran (R20.21).** The baseline weights were a named
  vector, which gave the event data row names that `coxphf()` could not
  parse. A zero-event arm now gets Firth's penalised Cox, and standard Cox is
  not attempted first under separation, so its non-convergence warning is
  gone.
- **Dose-response growth rates imputed missing volumes (R20.14).** Missing and
  zero volumes were set to half the animal's smallest, so the rows after a
  death read as shrinkage, and an animal with no positive volume stopped the
  analysis (the package's own dose-levels demo failed). Growth rates now use
  positive measured volumes, an animal needs three such days, and
  `growth_rate_animals_left_out` counts the rest. The growth-rate step can no
  longer stop the whole analysis. Animals are keyed by treatment, dose, ID and
  cage, and only measured volumes enter the endpoint analysis.

## [0.26.0] - 2026-09-30

Fourth implementation step of the Round 20 review (`CODE_REVIEW.md` R20-O): the
evaluable-day rule, one endpoint model behind every TGI, a model-based AUC, and
random slopes by default.

### Added

- **`evaluable_days()` (R20-K).** An arm is evaluable on a day when at least
  50 % of its enrolled animals, and at least 3, are still on study. Synergy
  (single day and over time), the therapeutic window, dose-response and the
  AUC use only days on which every arm they compare is evaluable. By default
  they evaluate the last such day, and a requested day that is not evaluable
  is an error. Each returns an `evaluability` record: the rule, the day used,
  and the days and arms it excluded.

### Fixed — Critical

- **Endpoint TGI extrapolated the removed control arm (R20.1, R20.29).**
  - The endpoint model forced log volume to be linear in time, and synergy
    evaluated the last study day by default. On the Combo demo that put the
    control at 28,544 mm³ against about 3,000 observed.
  - The model now gives each arm a natural spline in time (3 df) and each
    animal a random slope, falling back as above. It leaves out zero volumes
    measured before a tumour was palpable, instead of flooring them at half
    the smallest volume.
  - On simulated Gompertz studies, the default output's TGI errors were 35–53
    points (R20.1). They are now about 3 points (mean over 30 studies), with a
    Bliss-excess bias of +0.015.
- **Intervals described a different estimator (R20.2, synergy half).**
  - Under the model estimand, the synergy intervals now come from draws of the
    endpoint model's fixed effects. The combination-versus-agent tests are
    Wald tests of the log volume ratio, and the diagnostics are that model's
    residuals and fitted curves.
  - Coverage in the Gompertz simulation was 92–93 % for a nominal 95 %
    (43–59 % before), and every estimate lies inside its own interval.
  - The point estimate is reported, not the median of the draws, under every
    estimand.
  - The therapeutic window's TGI intervals come from the same draws. Its TWM
    ratio has no interval under the model estimand until the two-axis summary
    replaces it.
- **The AUC integrated each animal over its own follow-up (R20.4; R3.3 was
  never applied).**
  - It is now the area under each arm's fitted curve, from the first study day
    to the last day on which every arm is evaluable.
  - Arms are compared by the ratio of their AUCs, with intervals and Wald
    p-values from model draws. On the review's case, where the per-animal
    trapezoids reversed the effect, the drug/control ratio is below 1 with
    p < 0.05.
  - `auc_bootstrap_n` and `auc_permutations` are ignored, with a warning.
- **The default random effects gave 73 % false positives for Treatment × Day
  (R20.5).**
  - `tumor_growth_statistics()` now defaults to correlated random slopes. A fit
    that errors or fails to converge falls back to uncorrelated slopes, then to
    a random intercept, with a warning. The structure used is reported in
    `random_effects`.
  - The ANOVA reports Satterthwaite F-tests (lmerTest).
  - `bayesian_tumor_growth()` also defaults to random slopes.

### Fixed

- **Dose-response used each animal's own last observation (R20.17).**
  - It now analyses the last day on which every dose group is evaluable, and a
    requested day on which the control has thinned out is refused.
  - `tgi_table` reports TGI per dose group from the shared endpoint model.
  - `control_group_name`, which changed nothing before, now chooses the
    reference.
- **Bayesian per-animal slopes used the control slope whenever brms renamed a
  label (R20.37).** Labels with spaces or "+" are renamed by brms, and every
  dose-mapped label has a space. Arms are now matched to coefficients by
  position.
- **The power simulation now names the analysis it powers (R20.34):** the
  default random-slope model.
- The "Bliss Expected" row of the synergy summary no longer carries the
  control's row name (R20.86, first half).
- `dose_response_statistics(verbose = FALSE)` no longer prints the growth-rate
  model.
- **Influence diagnostics refitted the model once per observation (R20.76).**
  That was 97–99 % of a tumour-growth run, and the random-slope default made
  it slower (12.8 s on the Master demo). Cook's distance and DFBETAS now leave
  out one animal at a time: one row per animal, labelled by arm, ID and cage,
  with the threshold 4 / n_animals. On the Master demo a random-slope run with
  diagnostics takes 2.0 s. The same applies to `analyze_body_weight()`.

### Changed

- Over-time synergy fits one endpoint model and evaluates it on every
  evaluable day, adding per-day interval columns to `synergy_summary`.
- **Breaking:** the synergy flag for "a single agent did not inhibit growth,
  so Bliss does not apply" is renamed `bliss_applies` (was `evaluable`), and
  its over-time column `Bliss_Applies` (was `Evaluable`). "Evaluable" now
  refers only to evaluable days.
- `splines` joins Imports.

## [0.25.2] - 2026-09-30

### Fixed

- **Two spurious warnings on every tumour-growth fit (R20.76 part, R20-N
  follow-up).** The dashboard now shows backend warnings (its R20.D34), and
  these two were raised on every run:
  - "disregarded additional arguments": the influence diagnostics passed
    `influence.merMod()` an `obs` argument it does not have. Removing it
    changes no result. The per-animal influence and its speed-up remain R20.76.
  - "Chi-squared approximation may be incorrect": `tumor_growth_statistics()`
    ran a chi-square of cage against treatment on measurement rows. Its
    p-value meant nothing, and nothing had read it since R3.17.

### Removed

- `cage_analysis$collinearity_test` from `tumor_growth_statistics()`. The cage
  design is described by `cage_analysis$structure`.

## [0.25.1] - 2026-09-30

### Fixed

- **`make_mouse_key()` refused a frame with no rows (R20-N follow-up).** v0.25.0
  made it reject empty parts, which also caught a data frame with no rows. The
  error then blamed missing ID, treatment or cage columns. An all-empty key is
  now `character(0)`. A NULL part, or an empty part beside non-empty ones, is
  still an error.

## [0.25.0] - 2026-09-30

Third implementation step of the Round 20 review (`CODE_REVIEW.md` R20-N): animal
identity, column names, declared volume units, and survival by the declared unit
of randomisation.

### Fixed — Critical

- **Reused IDs pooled different animals (R20.3, T1).** The random effects of
  `tumor_growth_statistics()`, `analyze_body_weight()` and
  `bayesian_tumor_growth()` grouped on the raw ID, so mouse "1" in every arm
  was one animal.
  - The tumour-growth SE fell from 0.097 to 0.030, and the null false-positive
    rate per contrast rose to 0.52.
  - Every entry point now groups by treatment + ID + cage, and on a fixture
    whose IDs restart in each arm the fits match the unique-ID fits.
  - `analyze_drug_synergy()` and `dose_response_statistics()` gain
    `cage_column` for the key.
- **Units were inferred, and wrongly (R20.83).** The median-volume heuristic read
  small-tumour mm³ studies as cm³, which put the dashboard's default Toxicity
  run at a net weight of −1,070 g.
  - `volume_units` is now required whenever tumour mass is subtracted.
  - The data are checked against the declared unit using the 90th percentile.
  - A tumour mass above half the body weight is an error, not a warning.
- **Survival with cages was anti-conservative (R20.6).** `cluster(cage)` from
  4–10 clusters gave 28 % false positives. `survival_statistics()` gains
  `randomisation_unit`:
  - `"mouse"` uses ordinary standard errors, and reports a caveat when each cage
    holds one arm.
  - `"cage"` compares arms by a cage-level permutation log-rank and reports the
    smallest attainable p-value.
  - In 300 null simulations per design, the cage permutation never exceeded
    α = 0.05 (0–1.3 % rejections).

### Fixed — Major

- **A column literally named "ID" was required (R20.15).**
  `analyze_drug_synergy_over_time()` gains `id_column`, `cage_column`,
  `endpoint_method`, `n_boot` and `boot_seed`. A missing ID column is now a
  clear error instead of one "mouse" per arm, and `make_mouse_key()` rejects
  empty parts.
- **Column names with spaces broke formulas (R20.43).**
  - Survival and both Bayesian functions copy their columns into fixed internal
    names, and dose-response quotes names in its formulas.
  - "Study Day", "Tumor Volume" and the like now work.
  - So do the dashboard's `.__Derived*` columns, which brms rejected (dashboard
    R20.D8).
- `bayesian_survival()` read a factor event column by its level codes, which
  inverted censoring (R20.62).

### Changed — breaking

- `volume_units` is required with `adjust_tumor_weight = TRUE` in
  `analyze_body_weight()`, `weight_loss_threshold()` and
  `therapeutic_window_metric()`.
- `survival_statistics()` no longer adds `cluster(cage)`. `cage_cluster_used` is
  always FALSE, and the results add `randomisation_unit`, `cage_permutation` and
  `cage_caveat`.

Suite: 272 tests / 728 expectations → 285 / 777, all passing. Every new test
fails on 0.24.0.

## [0.24.0] - 2026-09-30

Second implementation step of the Round 20 review (`CODE_REVIEW.md` R20-M): the
two near-one-line Criticals.

### Fixed

- **Analytic power for three or more groups (R20.7).** `apriori_power_analysis()`
  now powers each treated-vs-control comparison: a two-sample t-test at the
  per-comparison alpha. That is how these studies are analysed.
  - The old path powered a one-way ANOVA with f = d/√2 (the conversion for its
    own configuration is d/√(2k)) and applied the Bonferroni per-comparison
    alpha to that omnibus test.
  - Required N was 2.6–4× too small. For k = 3, d = 1 it recommended 8 per
    group, where each comparison then has power 0.338 (confirmed by
    simulation). The correct figure is 21.
  - The SD sensitivity table now uses the same per-comparison alpha.
- **A harmful agent was still reported as synergy (R20.8).** When a single agent
  does not inhibit growth, `analyze_drug_synergy()` already labelled the result
  "Not evaluable", but the synergy flag, Bliss expectation, difference and
  excess interval still carried the harm-driven values.
  - All four are now NA, and a new `evaluable` element records why.
  - `analyze_drug_synergy_over_time()` gains an `Evaluable` column and takes its
    peak over evaluable days only. When no day is evaluable there is no peak (a
    0-row data frame).
  - `plot_synergy_trend()` draws no synergy or antagonism ribbon on
    non-evaluable days.

### Changed — defaults

- `apriori_power_analysis(p_adjust_method =)` defaults to `"bonferroni"` (was
  `"none"`), with `n_comparisons` defaulting to k − 1. This matches the package's
  own analysis default. With two groups there is one comparison, so nothing
  changes.

### Removed

- `pwr` from Imports; it was used only by the omnibus path.

### Decided

- The evaluable-day rule for synergy and endpoint TGI is confirmed: an arm is
  evaluable on a day when at least 50 % of its enrolled animals, and at least 3
  animals, are still on study. It is implemented in a later step, together with
  the record of excluded days that the dashboard will display.

Suite: 267 tests / 703 expectations → 272 / 728, all passing. The five new
tests are in `test-code_review_round20.R`, and on 0.23.0 the substantive ones
fail.

## [0.23.0] - 2026-09-29

First implementation step of the Round 20 review (`CODE_REVIEW.md` R20-K): the
package is narrowed to the models the maintainer decided to keep. The package
has no external users, so these are removed outright rather than deprecated.

### Removed — breaking

- **Bayesian models other than tumour growth and survival:** `bayesian_synergy()`,
  `bayesian_synergy_over_time()`, `bayesian_dose_response()`,
  `bayesian_body_weight()`, `bayesian_therapeutic_window()`,
  `bayesian_twm_from_data()`, `bayesian_power_analysis()`. Two of them carried
  open Critical defects: the dose-response model failed on its default
  `endpoint_day = NULL` (R20.12), and the therapeutic-window model scored weight
  gain as toxicity (R20.13).
- **Toxicity composites whose estimands were biased toward calling a toxic arm
  safe or efficacious:** `body_weight_auc()` (R20.10), `total_benefit_area()`
  (R20.11), `efficacy_toxicity_bivariate()` (R20.9), `weight_corrected_tgi()`
  (R20.45).
- **GAMM:** `model_type = "gam"` in `tumor_growth_statistics()`, the GAM option
  of `analyze_body_weight()` (whose `model_type` argument is removed), and the
  Bayesian GAMM (`bayesian_tumor_growth()` loses its `model_type` argument).
  The GAM path's contrasts used residual degrees of freedom and were
  anti-conservative (R20.28).
- **`tumor_auc_analysis()`** — a second AUC implementation that always
  extrapolated on the raw scale (R20.47). AUC remains available as
  `tumor_growth_statistics(model_type = "auc")`.
- **`repeated_measures_anova()`** (R20.26) and the `me_result` class it alone
  produced: `new_me_result()`, its `print`/`summary`/`plot` methods, and
  `export_diagnostics()`.
- **Bayesian survival families `"exponential"` and `"gamma"`.** Exponential is
  Weibull with shape fixed at 1; gamma was the family most distorted by the
  shape prior (R20.38). Weibull and log-normal remain.
- **Dependencies:** `gamm4` and `mgcv` are no longer imported.

### Changed

- `tumor_doubling_time()` moved to its own file, and its `cage_column` argument
  is now documented.
- Internal helpers used only by the removed code were deleted, as was the unused
  `by` argument of the internal contrast builder.
- The vignette's AUC section uses `tumor_growth_statistics(model_type = "auc")`
  instead of `tumor_auc_analysis()`. The rest of the vignette is still broken
  (R20.49).

Suite: 391 tests / 986 expectations → 267 / 703, all passing (the difference is
the removed functions' tests); the full run drops from 8.8 to 3.1 minutes. R CMD
check status is unchanged from 0.22.0; the pre-existing examples error (R20.50)
remains.

## [0.22.0] - 2026-08-05

`R CMD check` had never been run during this review. It immediately found what
testthat structurally cannot.

### Fixed — five `pkg::fn` calls that could never resolve (R18.1)

`::` requires an **exported** object. `lme4::influence`, `stats::make.names`,
`brms::Gamma`, `brms::update` and `brms::ebfmi` are all visible inside their
namespaces via imports but not exported, so every call throws.

The influence case was silent and therefore the worst: `build_lmm_influence()`
wraps the call in `tryCatch`, so `diag_cooks_distance` and `diag_dfbetas` came
back **NULL on every lme4 run** — while the dashboard Info tab advertised them.

Fixing the namespace was not enough. `influence.merMod` refits by case deletion
and re-evaluates the model call, whose `data = analysis_df` names a local of the
fitting function that is gone once a caller holds the result. The repair refits
once from the stored model frame, where the data is in scope.

### Fixed — roxygen markdown mode corrupted six help files (R18.2)

`Roxygen: list(markdown = TRUE)` means `\%` is a *markdown* escape, so roxygen
emitted a literal backslash plus an escaped percent — `\\%` — which Rd cannot
parse. The error cascades: every following `\item` and section header is lost.
`apriori_power_simulation.Rd` lost the documentation of **ten parameters** that
way.

Boundary worth knowing: roxygen does not escape `%` inside `\code{}`, `\eqn{}`
or `\deqn{}`, so there it must stay `\%`. Both directions are pinned by tests.

`R CMD check`: 8 WARNINGs / 5 NOTEs → 5 / 5, the remainder cosmetic.

### Fixed — two datasets shipped without `.rda` or documentation (R18.3)

`necrotic_synthetic_data` and `weight_synthetic_data` were CSV-only in `data/`
while the other four ship as both CSV and `.rda`. Now consistent and documented.

### Fixed — a trailing comma broke `bayesian_synergy_over_time()` (R19.3)

The v0.21.0 Loewe removal left `peak_synergy = list(bliss = peak_bliss_day,)`,
so every call failed with `argument 2 is empty`. It survived a green 906-test
suite because the function had no test at all.

### Added — tests for the five exports that had none (R19.1–R19.5)

`bayesian_power_analysis`, `bayesian_synergy_over_time`, `bayesian_twm_from_data`,
`tg_mcmc`, `tg_priors`. Two of the five were broken rather than merely unverified
— the other being the `brms::update` call fixed under R18.1.

`tg_mcmc()` and `tg_priors()` get behavioural tests: their job is to override the
individual arguments, and silent failure there would ignore the user's sampler
settings with no symptom. A standing scan now asserts every export is referenced
by at least one test.

### Verified — nine analysis surfaces against known answers

All six volume formulas (exact vs hand calculation), doubling time (`ln(2)/r` to
1e-6), AUC (exact trapezoid), volume-to-mass and unit detection, cage ICC (agrees
with `VarCorr` to 1e-8), GAMM recovery of a plateauing trajectory (RMSE 0.038,
effect correctly absent early and present late), and the bivariate toxicity
metric (recovers simulated 2 %/12 % loss and hand-computed TGI).

Caveat: every check used constructed data. That catches wrong formulas and broken
plumbing — which is what it found — but not a formula that is right for a
simulation and wrong for a real assay.

## [0.21.0] - 2026-07-31

### Removed — the Loewe / Combination Index path (**breaking**)

R14.5 left the decision open; mapping the disagreement settled it. With the
combination set to *exactly* Bliss-additive across the (FE_A, FE_B) grid, **42 %
of cells disagree and every disagreement is antagonistic — not one reads
synergistic.**

What was labelled "Loewe" was not Loewe. True Loewe additivity is
dose-equivalence and needs a dose-response curve per agent, which single-dose
designs do not collect. The stand-in, `min(FE_A + FE_B, 1) / FE_combo`, is
response additivity, which fails the sham-combination test: combine a drug with
itself and it predicts twice the effect, so an agent at 50 % inhibition should
reach 100 %, and when it does not the method calls the drug antagonistic with
itself.

Gone: `loewe_additivity`, `combination_index`, the `Loewe_CI` bootstrap draw,
`loewe_summary`, the `Loewe Expected` rows, the `Loewe_Difference` /
`Combination_Index` over-time columns, `peak_ci_synergy`, and the exported
`plot_combination_index()`. `plot_synergy_combined()` went with them — its only
job was stacking the CI plot.

The verdict is now Bliss alone, read against its bootstrap interval. On a worked
example a combination the CI called antagonistic is now correctly **Synergy**.

Surfaced during removal: `plot_combination_index()` was defined **twice** — once
in its own file and again inside `analyze_drug_synergy_over_time.R`. Whichever R
sourced last won.

### Added — `analysis_data` in the dose-response result (R17.3)

The per-observation frame the analysis ran on. The dashboard had been calling
`mouseExperiment::prepare_dose_data()` to re-derive it — an internal helper that
is not exported, so the call threw on every run and three plots rendered blank.
Returning what was analysed also removes the chance of a re-derivation drifting
from it.

## [0.20.0] - 2026-07-31

### Fixed — the max-treedepth diagnostic counted healthy sampling as saturation (R16.1)

`n_max_treedepth` compared each draw against `max(treedepth)` — the maximum the
sampler *happened to reach* — rather than against the configured `max_treedepth`
limit. When sampling is healthy and never approaches the limit, that counts every
draw at the modal depth as a hit.

On a two-parameter Weibull AFT whose treedepths were 1, 2 and 3 against a limit
of 10, it reported **1425 of 1500 draws** hitting max treedepth. The true count
was **zero**.

This is the first finding in the review that errs toward false alarm rather than
silence, and the cost is the same: a number that is always large is one nobody
can act on, and it masks the genuine saturation the metric exists to detect. Now
reads the configured limit from the fitted object, falling back to Stan's default
of 10 rather than inferring it from the draws.

The roxygen also claimed `clean = TRUE` required "no max-treedepth hits", which
`clean_flag` has never enforced. The code is right — hitting the limit makes
sampling slow, not wrong — so the documentation was corrected to match.

### Verified — the last two Bayesian modules

- **Bayesian dose-response** — from a known Emax curve (EC50 25, Hill 1.5, Emax
  0.90): posterior medians 25.65 [22.27, 29.66], 1.48 [1.28, 1.74] and 0.902
  [0.848, 0.952]. All three intervals contain the truth. On the same generating
  curve the frequentist `drc` fit gave EC50 29.83 [24.4, 35.2] — also containing
  the truth but shifted high and wider.
- **Bayesian body weight** — true interaction −0.08 recovered as −0.0845
  [−0.0908, −0.0783].

`n_max_treedepth` reads 0 on both, confirming the R16.1 fix generalises beyond
the model it was found on.

### Correction

A note in the previous round's review stated that no probability-of-direction
implementation exists. That was wrong: `emm_p_direction()` computes
`max(P(θ>0), P(θ<0))` from the posterior draws and is reported as `P_direction`
in the pairwise tables of `bayesian_tumor_growth()` and `bayesian_body_weight()`.
The probe behind that claim printed `posterior_summary` and `treatment_effects`
but not `pairwise_comparisons`. ROPE genuinely is absent.

### Verified — the survival internals and Bayesian modules are sound

Recorded so none of this is re-audited:

- **Competing risks / Aalen-Johansen** — with heavy tumour-burden removals, 1 − KM
  gives 0.4366 and 0.3190 against AJ estimates of 0.30 and 0.25. KM overstates
  weight-loss incidence by 14 and 7 points, exactly as the estimator exists to
  correct. `pstate` rows sum to 1.0.
- **Firth correction** — under monotone likelihood (an arm with zero events) it
  returns a finite HR of 0.0066, CI [0.00033, 0.133] via `coxphf`, degrading to
  log-rank when disabled.
- **Proportional hazards** — `cox.zph` p = 0.426 when PH holds, p = 0.011 when
  hazards deliberately cross.
- **Bayesian survival** — true time ratio 2.0 recovered as 1.798 [1.259, 2.490],
  true HR 0.5 as 0.549, with near-nominal posterior-predictive coverage
  (0.5125 / 0.800 / 0.975) and zero divergences.
- **Bayesian synergy** — true interactions −0.030 / −0.025 / −0.070 recovered as
  −0.0319 / −0.0272 / −0.0727, with a credible interval on Bliss excess
  (median 0.071, lower 0.040).

## [0.19.0] - 2026-07-30

Audit of the surface the previous round left uncovered: survival, the toxicity
metrics, and the analytic power path.

### Fixed — weight-loss baselines silently dropped animals (R15.2, **Critical**)

Four functions computed a baseline as `data[data$Day == min(data$Day), ]` — the
**global** earliest study day. Any animal without an observation on that exact day
was dropped by the following merge (`therapeutic_window_metric`) or given an `NA`
baseline that propagated into every percentage derived from it
(`weight_corrected_tgi`, `efficacy_toxicity_bivariate`, `total_benefit_area`).
Staggered enrolment, a missed first weighing, or an animal added after the study
opened all produce it.

The bias has a direction, and it is the dangerous one: excluded animals leave the
toxicity *denominator*, so weight loss is understated and the therapeutic window
reads safer than it is. Worked case — two of six animals enrolling on day 3 and
losing 30 % against 10 % for the rest — reported **10.0 %**, exactly the mean of
the four retained animals, against a true **15.6 %**. The two most-toxic animals
in the arm vanished from the safety metric without a warning.

Now uses each animal's own first observation, which is the correct estimand
anyway: percentage weight change is a within-animal quantity, and anchoring it to
a day the animal was not measured on is meaningless even when the row exists.

### Fixed — survival could not run without a cage column (R15.1)

`cage_column = NULL` (what the dashboard passes when no cage is mapped) gave
`argument is of length zero`; the `"Cage"` default on data lacking that column
gave `undefined columns selected`. `NULL %in% colnames(df)` is `logical(0)`, so
the unguarded `if` errors instead of skipping — and the Survival tab failed for
every upload without a cage column, with a message pointing nowhere near the
cause.

`classify_cage_structure()`, added later under §G.2, guards this correctly. The
newer code knew; the older code was never revisited.

### Verified — survival estimates and analytic power are correct

Exponential survival at 0.10/day against 0.05/day (true HR 0.5): estimated
**0.5216**, 95 % CI [0.345, 0.788]. Median survival matches `survfit` exactly.

Analytic power matches `stats::power.t.test` to printed precision across six
(effect size × n) cells — differences of 0.00000 throughout.

## [0.18.0] - 2026-07-30

### Fixed — `p_value` meant "adjusted" on one path and "raw" on another (R14.6)

Closing the R14.4 return-type finding surfaced something worse underneath. The
GAM path adjusts its p-values in place and calls the result `p_value`; the AUC
path keeps `p_value` raw and puts the adjusted values in `p_adjusted`. The
dashboard's forest plot sniffed `intersect(c("p.value", "p_value", ...))` and
never listed `p_adjusted`, so significance markers came from **unadjusted**
p-values on the AUC path and adjusted ones on GAM — the same plot, the same
legend, two different multiplicity regimes depending on a model selection the
reader cannot see from the figure.

### Fixed — `pairwise_comparisons` returned three different classes (R14.4)

`emmGrid` for lme4 (not a data frame at all), `summary_emm`/`data.frame` for GAM,
plain `data.frame` for AUC — with `contrast` on two paths and `comparison` on the
third.

Both are fixed additively, following the B7.1 precedent of declaring rather than
renaming. Every path now returns a data frame carrying `contrast`,
`P_Value_Adjusted`, `P_Value_Raw` (where the path reports one), `Adjust_Scope`,
`Comparison_Family` and `P_Adjust_Method`. All original columns are preserved, so
existing consumers keep working.

This also fixes the consequence R14.4 recorded: `comparisons_title()` guards with
`is.data.frame()` before reading `Adjust_Scope`, so the default path had been
silently dropping the adjustment scope from the table header.

### Verified — the Bayesian growth model recovers a known truth

Simulated at control 0.120/day against treated 0.070/day (true interaction
−0.050): estimate −0.0487, 95 % CrI [−0.0514, −0.0459], Rhat 1.001, bulk ESS
> 3600. Both intervals contain the truth. The prior scaling repaired under §R3.34
is not distorting the posterior. Recorded so it is not re-audited.

## [0.17.0] - 2026-07-30

Statistical-correctness audit driven by known-answer tests. Both fixes below are
defects that ran without error and produced output the dashboard rendered.

### Fixed — every dose-response curve parameter was NA (R14.1)

`ec50`, `hill_slope`, `lower_limit` and `upper_limit` were `NA` on every run.
`LL.4()`/`LL.5()` are called with `names = c("Slope","Lower Limit","Upper
Limit","EC50")`, so the fitted object carries those; the extraction looked up the
drc defaults `b`/`c`/`d`/`e`. Zero of four matched. The direction check twenty
lines earlier had been updated when the names were introduced; this block was
not.

A second bug sat underneath: `exp(params[...])` on the EC50. In `LL.4` the `e`
parameter is already on the natural dose scale, so fixing only the names would
have replaced NA with a number wrong by twelve orders of magnitude.

Parameters are now read by position with a name-based fast path. Verified by
recovering a known curve: simulated at EC50 25 / slope 1.5 / top 1000, fitted
29.8 / 1.24 / 997.

### Added — a confidence interval on EC50 (R14.1)

`drc::ED(model, 50, interval = "delta")` gives it from the same fit at no cost. A
potency estimate published without one is a point estimate presented as a fact.

### Fixed — a harmful single agent was reported as synergy (R14.2)

Fractional effect is `1 − treated/control`, so an arm that accelerates growth has
FE < 0, and `min(FE_A + FE_B, 1) / FE_combo` goes negative. The verdict thresholds
are one-sided (`CI < 0.85 ⇒ synergistic`), so every negative CI cleared the
synergy threshold.

Worked case: DrugA accelerating growth, DrugB inert, combination near control
gave **CI = −29.2, "Synergistic (CI < 0.85)"** — the verdict exactly inverted, on
the configuration a reviewer would scrutinise hardest.

Both models are defined for inhibitory agents. When either single agent fails to
inhibit, the CI is now `NA`, the interpretation and overall assessment read "Not
evaluable", and a warning fires. This also aligns synergy with the Toxicity path,
which already clamped via `max(TGI, 0)`.

## [0.16.0] - 2026-07-30

### Removed — the dosing-schedule annotation added in 0.15.0 (**breaking**)

`parse_dose_schedule()`, `dose_schedule_style()` and `annotate_dose_schedule()`
are removed. The feature did not work in practice and has been withdrawn rather
than patched.

`plot_treatments()` and the two schedule datasets removed in 0.15.0 stay removed
— nothing in the app ever reached them, and restoring them was not the ask. The
package now has no dosing-schedule functionality of any kind.

The unit tests for the annotation passed, which is worth recording: they asserted
that layers were added, that marks fell below the data range on linear, log and
sqrt scales, and that the plot rendered to a PNG without error. None of that
established the annotation was usable in the app, which is the gap between
"builds and draws" and "works". A layer can be present, correctly positioned in
data space, and still be wrong on screen.

## [0.15.0] - 2026-07-30

### Removed — `plot_treatments()` and the two schedule datasets (**breaking**)

`plot_treatments()`, `combo_treatment_schedule` and `dose_levels_treatment_schedule`
are gone. The function drew a standalone panel (y = arm, x = day, down-triangles
at each dosing day) intended to be stacked beneath a growth curve with the axes
aligned by hand. Two things made that not worth keeping: it required a schedule
uploaded as a separate file, and keeping two independently-built plots aligned is
fragile. The dashboard never exposed it, and the schedule CSVs shipped there for
months with nothing able to open them.

### Added — dosing-schedule annotation drawn into the plot itself

`parse_dose_schedule()`, `dose_schedule_style()` and `annotate_dose_schedule()`
replace it. Dosing days are drawn in a strip below the panel of any time-axis
plot: down-triangles for an intermittent schedule, a shaded window for a
continuous one, switching automatically above eight doses or at daily dosing.
Arms with differing schedules stack one row each, colour-matched to their curves,
which is the information the removed panel carried — without a second plot to
keep aligned.

Marks sit below the panel rather than crossing it. Vertical lines through the
data region compete with the curves, which is exactly why the original put the
schedule in its own panel.

**The constraint that shaped this:** dosing timing is not recoverable from
measurement data. `Dose` is constant within an animal in every dataset this
package ships — it records how much, not when — and dosing days are typically not
measurement days (1, 5, 9, 13 against a 0, 2, 4, 6 grid). So the schedule has to
be supplied by the user, and the design problem was getting a handful of integers
out of them without a file-upload path. Hence a text field:

```r
parse_dose_schedule("1, 5, 9, 13", groups = c("Control", "DrugA"))  # all arms
parse_dose_schedule("DrugA: 1,5,9,13\nCombo: 1,5", groups = ...)    # per arm
```

Placement inverts the y-scale transform, so the strip sits below the data on
linear, log and sqrt axes alike — a mark landing among the curves is the failure
mode, and it is asserted against on all three.

Unmatched group names warn rather than being dropped silently (§K.2), and blank
input returns `NULL` rather than erroring, since the dashboard's toggle can be on
with the field still empty.

50 assertions in `test-dose_schedule.R`, including an end-to-end render, since
ggplot defers errors to draw time and building a plot is not proof it draws.

## [0.14.0] - 2026-07-30

Follow-through on the first working coverage baseline (54.4 % of the non-Bayesian
surface). The breakdown named `R/apriori_power_simulation.R` at **0.00 %** —
exported, used by the dashboard, and never once called by a test. Everything here
came out of writing its first tests.

### Added — `dropout_limit` for `apriori_power_simulation()` (K.15)

The simulation gave every animal every timepoint. Real studies euthanise on an
IACUC volume limit, which is the mechanism the whole of Round 3 turned on, so
every power figure the package produced was an idealised upper bound.

Measured on a two-arm design (control 0.13/day, effect 0.018/day, 400 replicates):
power runs 0.770 at complete data, 0.708 at 30 % observations lost, and 0.645 at
39 %. The optimism is real but graceful — this dropout is MAR given the observed
trajectory, so the LMM stays unbiased and loses only information. A design
reported at 0.77 is really near 0.71 at 30 % attrition: worth an extra animal or
two per arm, not worth alarm.

`dropout_limit` defaults to `Inf`, so no existing result changes. Results now
carry an `attrition` table, and the dashboard states the assumption even when no
dropout is modelled.

### Fixed — `baseline_sd` does not affect power, and never could (K.14)

v0.4.5 wired `baseline_sd` into the simulation under §J.4 with the comment that
this "makes the baseline_sd argument materially affect the simulation". It does
not. Power is identical at `baseline_sd` = 1, 20, 60 and 200.

This is structural, not a coding error: the test is on `Treatment:Day`, a contrast
of growth *rates*, while `baseline_sd` injects only per-mouse *intercept*
variation, which `(Day | ID)` absorbs exactly. The same data at `baseline_sd` = 1
and 200 give the same p-value to ten significant figures. `random_intercept_sd` is
inert for the same reason across a 30-fold range, and the two are aliased with
each other — only their root-sum-square is identifiable.

No attempt was made to force the parameter to matter; that would fabricate an
effect. The invariance is now documented as a property of the estimand, and the
tests pin it. The dashboard claimed "Random intercept SD … Higher values require
larger N" — false — while under-describing `random_slope_sd`, which actually moves
power from 1.00 to 0.15. Both corrected.

### Fixed — `rnorm(sd = 0)` silently shifted the RNG stream (K.14b)

R's `rnorm()` returns `mu` without calling `norm_rand()` when `sigma == 0`, so an
SD of zero consumed fewer draws and reshuffled everything downstream. That made
`baseline_sd = 0` *appear* to change power when nothing else did — an artefact
easily misread as evidence the parameter worked. Now draws standard normals and
scales; bit-identical for `sd > 0`.

### Fixed — two tests that had never actually run (R8.6, R8.7)

v0.13.0 reported that no `skip()` call remained. True of bare `skip()`, but the
full run still showed three skips, and two were masking real gaps.

The dose-response trend test sniffed for a p-value across
`c("p.value", "p_value", "P_Value", ...)`. The function names its p-values
`linear_pvalue` and `linear_trend_pvalue`, so the sniff always came back empty,
the skip always fired, and the assertion under it — in a test called *"trend test
detects significant dose-response (p < 0.01)"* — had never executed. The values
were never the problem: linear 5.0e-06, linear-trend 6.0e-12, Jonckheere–Terpstra
1.6e-08. It would always have passed. That is the point — a skip that fires every
run looks exactly like a pass in the summary line. Now asserts the real field
names, plus the sign of the slope, which no sniff could have caught.

The demo-date test looked for its CSV under `inst/sample_data/`, where nothing has
ever shipped — the demo data lives in `data/`. It had skipped on every run since it
was written, reporting an environment problem that did not exist. Both guards are
now hard assertions.

The third skip (brms missing-package path, which cannot run where brms is
installed) is legitimate and left as is.

### Added — first tests for `apriori_power_simulation()` (K.13)

29 assertions: structure, monotonicity in N and effect size, type-I error under
the null, argument validation, reproducibility, and parameter-sensitivity checks.
The function had been the target of three prior fixes (§2.2, §3.7, §J.4) with
nothing exercising it — the third instance this review has found of a fix marked
"Fixed" that never worked.

## [0.13.0] - 2026-07-30

Closes K.11 and K.2. No test in the suite can now skip.

### Added — regression tests for the Round 1/2 fixes (K.11)

`test-code_review_rounds12.R`, 42 assertions. K.11 flagged that ~40 Round 1/2 fixes
shipped without tests; Round 3 then showed the cost twice — **R3.35**
(`bayesian_synergy()` non-functional across five releases) and **R3.37** (the TWM
scatter plot always `NULL`). Both were *fixes that stopped working*, and neither had
a test.

Selection criterion: **fixes whose failure mode is silent.** A fix that fails loudly
announces itself; one that quietly returns a wrong number or an empty result does
not, and those are the ones that survived.

Covered: composite keys round-tripping through every separator that occurs in real
labels; same-ID-different-arm staying two animals; `calculate_auc()` checked against
a hand computation including unsorted input and NA pairs; LOCF AUC returning an
*area*, pinned by requiring a carried-forward animal to land on exactly the same area
as animals that ran the full course; baselines invariant to row order; the shared
Bliss formula including its ceiling; the gamm4 stub patch actually enabling emmeans
dispatch; diagnostic plot slots holding ggplots rather than silent `NULL`s;
`in_place` not mutating the caller's environment; `cox.zph()` and the C-index
surviving on the Cox path.

### Fixed — content-based skips (K.2)

Three `skip()` calls keyed on result *content* rather than package availability, e.g.
`if (!is.null(res$model)) { ... } else skip("model not available")`.
`return_model = TRUE` is the default, so a missing model is a regression — the skip
made it indistinguishable from a pass. All three are now assertions, and the
`ph_test` one asserts the contract in both directions. **No live `skip()` call
remains anywhere in the suite.**

### Changed

`coverage.R`'s stale caveat (about tests removed in v0.5.0) replaced with a warning
that matters more: the script excludes the seven Bayesian entry points by default,
and that is the package's most defect-prone surface — R3-L found two Critical bugs
there that survived five releases. Read its figure as "coverage of the non-Bayesian
surface".

### Declined

The 9 remaining `if (requireNamespace(x)) { plot } else { NULL }` guards. A
mechanical collapse was attempted and reverted — the guards sit inside assignment
expressions where a bare block does not substitute, and the package stopped parsing.
Dead-code removal with no behavioural change; recorded under §R4.6 so it is not
re-attempted blindly.

### Tests

748 passing, 0 failing, 0 errors (was 702).

## [0.12.0] - 2026-07-30

Closes B7.1 and B7.2, open since Round 1.

### Added — canonical result provenance (`$meta`)

Every analysis entry point now returns a `$meta` block naming what the object is:
`analysis_type`, `model_type_used`, `inference` (frequentist/bayesian),
`interval_type` (confidence/credible/none), `interval_columns`, `transform_used`,
`estimate_scale`, `comparison_family`, `p_adjust_method`, and the package version
that built it.

**B7.1 asked for the schema to be harmonised; renaming would have been wrong.**
The difference was `Lower_CL` versus `Lower_CrI`, and Round 1 §B1.4 separated those
deliberately — that finding exists *because* the Bayesian functions were
mislabelling credible intervals as confidence limits. Undoing it to make a `grep`
easier would reintroduce the defect. The real problem is that a consumer could not
tell which it held without guessing, so `meta$interval_columns` declares it.

`meta$estimate_scale` is what a caller needs to back-transform correctly. The AUC
path reports `"AUC (volume x day, raw scale)"` with `transform_used = "none"`,
which is the R3.16 truth rather than the requested transform.

New `me_interval_cols()` reads a result's interval columns from that declaration
and **warns** when `meta` disagrees with the actual columns — that is a bug in the
analysis function, not something a caller should paper over.

**B7.2** falls out: every function reports `transform_used`, with `"none"` meaning
none was applied, so "no transform" is distinguishable from "field absent".
`bayesian_survival()` reports `"none"` with `estimate_scale = "log time ratio"`, and
carries an `interval_columns_override` because it reports hazard ratios in
`CI_Lower`/`CI_Upper` rather than marginal means.

Entirely additive — no existing field renamed or removed.

### Why it mattered immediately

Building the accessor found a live bug in the dashboard (its R4.D5): the
treatment-effects plot resolved error bars with
`intersect(c("lower.CL", "lower_CL", "Lower", "lower"), ...)`, none of which
matches the `Lower_CL` that `treatment_effects` actually contains. So `has_ci` was
always `FALSE` and the plot had been drawing SE-derived bars instead of the model's
confidence interval. A failed sniff yields `NA`, the caller takes a fallback, and
nothing fails — the §K.2 pattern with a concrete cost.

## [0.11.0] - 2026-07-30

Closes H.3, the one Round 3 finding deliberately left open. Round 3 is now fully
closed.

### Added — randomisation test with a declared unit

`perm_spec()` and `trajectory_permutation_test()`, plus a `permutation_test =`
argument on `tumor_growth_statistics()`.

H.3 was held open because a permutation test is a *randomisation* test: it is only
valid if what you permute mirrors how the study randomised, and building it on a
guess produces something that looks rigorous while being calibrated for the wrong
design. The maintainer confirmed mice are usually the unit but that it varies — so
the caller **declares** the unit and the test is built to match.
`perm_spec(unit = "mouse")` is the default; `unit = "cage"` relabels whole cages and
is rejected on a crossed design, where a cage has no single label to permute.

**Why it is worth having.** On a 3-arm, 24-mouse fixture with a real interaction the
asymptotic chi-square LRT reports p = 3.35e-28; the randomisation test reports
0.0033 at mouse level and 0.0667 at cage level. The asymptotic value is off by ~25
orders of magnitude — the denominator-df problem flagged since Round 2 §C, made
concrete. And the mouse/cage gap shows the unit is not bookkeeping: if cages were
the assignment unit, that dataset yields the most extreme result the design can
produce and it is still 0.067.

**Validity was checked, not assumed.** 60 datasets under the strict null give
P(p<0.05) = 0.050 and mean p = 0.491 at mouse level — essentially exact
calibration.

### Fixed — two bugs the null calibration exposed before release

- **The resolution floor was understated by a factor of g! (R5.3).** The
  interaction statistic depends only on the *partition* of units into groups, not
  on which label each group gets, so with g equal-sized groups g! assignments tie
  with the observed one. For 6 cages in 3 arms of 2 there are 90 assignments but
  only 15 distinct statistic values, making the floor 6/90 = 0.067 rather than the
  1/90 = 0.011 first reported — and p < 0.05 **unattainable**. The cage column's
  0-of-60 was arithmetic, not conservatism. `min_attainable_p` is now
  `n_sym / n_assign`, `n_distinct_statistics` is returned, and the warning names
  the floor and says outright when p < 0.05 cannot be reached.
- **A Monte-Carlo p-value could land below the exact floor (R5.4)** — 0.040 against
  a 0.067 floor — because too few sampled relabellings happened to tie with the
  observed one. Designs with few distinct assignments (≤ 2000) are now
  **enumerated exhaustively**: exact, deterministic, floor-respecting by
  construction, and often cheaper than sampling (90 assignments vs a 999-permutation
  run). `exhaustive` in the return value says which route ran.

### Worth knowing when designing studies

**Two cages per arm cannot produce a significant cage-level randomisation test, at
any effect size.** If cage is the unit of assignment, three or more cages per arm is
the minimum for this test to be able to say anything.

### Tests

159 passing in the Round 3/5 regression file, including the crossed-design
rejection, floor arithmetic, exactness, and reproducibility.

## [0.10.0] - 2026-07-29

Dependency declarations (CODE_REVIEW.md Round 4). The statistical dependencies are
now **required rather than optional**, because optionality was not free — it was
the mechanism that let two Critical Bayesian bugs survive five releases behind a
test skip (§R3-L).

### BREAKING — installation now requires a Stan toolchain

`brms` (and therefore `rstan`/`StanHeaders`) moved from `Suggests` to `Imports`, so
installing this package now needs a working C++ toolchain and pulls the Stan
stack. That is a real cost, accepted deliberately: roughly half the advertised
feature surface is Bayesian, the VPS image already installs it, and its being
optional is precisely what hid the defects. `library(mouseExperiment)` will fail on
a machine without Stan where it previously loaded with the Bayesian functions
non-functional.

### Moved `Suggests` → `Imports`

`bayesplot`, `brms`, `clinfun`, `coin`, `gamm4`, `mgcv`, `pwr`, `ggpubr`.

### Added to `Imports` — these were used but declared nowhere (R4.1)

- **`posterior`** — `posterior::as_draws_array()` in four Bayesian files. v0.4.13
  deliberately switched the trace-plot code *to* this interface when
  `brms::as.array` was withdrawn, so the package has depended directly on it ever
  since without declaring it. It arrived transitively via brms, which brms is free
  to change at any release.
- **`rstan`** — `rstan::get_bfmi()` in the E-BFMI NUTS diagnostic.
- **`tools`** — `tools::toTitleCase()` in `bayesian_survival()`. Ships with R but
  is not attached by default.

### Removed from `Imports` (R4.2)

`cowplot` and `MASS` had no `pkg::` call, no bare call, no `NAMESPACE` entry and no
`@import` anywhere — three installs forced for nothing. `survminer` is used only by
`vignettes/mouseExperiment_combo_demo.qmd`, so it moved to `Suggests` where
vignette-only dependencies belong.

### Fixed

- **`importFrom(ggpubr, ggarrange)` with ggpubr in `Suggests` (R4.3)** — an
  `R CMD check` violation, and the declared namespace imports disagreed with the
  declared dependencies.
- **`pwr` had never actually run (R4.4).** It was absent from the development
  environment, so `apriori_power_analysis(n_groups >= 3)` always took its fallback
  — a hand-rolled non-central F approximation — and the `pwr` branch had never
  executed. The two return **different numbers**, so whether a user had `pwr`
  installed silently changed the reported power and required N. Same shape for
  `car` (its dead fallback ran `stats::anova()` instead of
  `car::Anova(type = "III")`, a *different hypothesis test* for a `merMod`) and
  `ggpubr` (its fallback returned a *different plot*). All three fallbacks are gone;
  there is one numerical path.

### Removed dead code

Making a package required makes its `requireNamespace()` guard unreachable: 14
`if (!requireNamespace(x)) stop(...)` blocks, 6 single-line `return(NULL)` guards,
and 4 dead clauses inside compound conditions.

Nine `if (requireNamespace(x)) { build plot } else { NULL }` blocks in the Bayesian
plot sections were **deliberately left** — their dead branch yields a NULL plot, so
they are inert rather than wrong, and collapsing each means restructuring plot
assembly for no functional gain. Tracked in §R4.6.

### Tests — the change that actually delivers

**26 `skip_if_not_installed()` calls removed and all 7 `skip_bayes_*` / `skip_gam`
helpers neutralised to no-ops.** No test can now silently skip a required
dependency. The `DESCRIPTION` edit alone would have left the suite free to keep
skipping exactly the paths where the bugs live.

`cmdstanr` remains in `Suggests` — a user-selected *alternative* Stan backend, not
on CRAN, and the code already fails loudly with install instructions when it is
chosen and missing. `Additional_repositories: https://stan-dev.r-universe.dev`
added so tooling can resolve it.

## [0.9.0] - 2026-07-29

Round 3, final batch: Bayesian prior scaling, permutation tests, and the
deprecation of statistical extrapolation. Completes every non-blocked Round 3
finding.

### BREAKING — Bayesian posteriors will shift

- **Priors are now data-scaled and per-coefficient (R3.8 / G.5).** The old block
  applied one `normal(0, b_sd)` to *every* fixed effect and a fixed
  `normal(0, b_sd * 2.5)` to the Intercept. Two consequences:

  The Intercept prior ignored the response scale. The maintainer confirms mm³ is
  the common input unit, which for the bundled `master_synthetic_data` means
  log-volume centred near 6 — about **nine prior SDs** from the default
  "skeptical" `normal(0, 0.625)`. The prior predictive implied tumours of ~1 mm³,
  and `prior_posterior_plot` (the package's own prior-sensitivity tool) showed
  extreme conflict on every real dataset. The Intercept prior is now
  `normal(median(y), 2.5 * mad(y))` on the modelling scale, as brms itself
  defaults to.

  One blanket `class = "b"` prior covered coefficients on incommensurable
  scales: Treatment main effects (log-volume differences, ±0.5), the `Day` slope
  (~0.10–0.25 per day) and the `Treatment:Day` interactions (~0.01–0.08 per day).
  Under `prior_strength = "skeptical"` (`b_sd = 0.25`) the prior was informative
  on the main effect but **effectively flat on the interaction** — the parameter
  the analysis exists to estimate. So "skeptical" was not skeptical about the
  treatment effect.

  `b_sd` is now interpreted as the prior SD on the **total log-fold change across
  the study**, divided by the observed time span to give the per-day slope and
  interaction scales. That makes the prior-strength ladder invariant to whether
  time is recorded in days, weeks, or hours (verified: rescaling days to weeks
  multiplies the per-time scale by exactly 7), and gives the ladder a concrete
  meaning — under "skeptical" a total treatment-vs-control difference of
  exp(0.25) ≈ 1.3× is already a large effect.

  Applied to `bayesian_tumor_growth()`, `bayesian_body_weight()`,
  `bayesian_synergy()`, and the Intercept of `bayesian_survival()` (an AFT model,
  where the Intercept is on the log-time scale and centred near log(35) ≈ 3.6 for
  a 35-day study).

- **`extrapolation_points` is deprecated and ignored (R3.9 / G.4).** It performed
  single imputation: one synthetic final-day row per animal, produced by an OLS
  fit to the last ≤3 points on the raw (exponential) scale, then handed to the
  model as measured data. Residual variance, standard errors and p-values were
  all computed as if the imputed points had been observed, making everything
  anti-conservative; the linear fit biased a log-linear process downward; and
  covariates were copied from the animal's *first* row. `tgs_extrapolate()` is
  removed. It is unnecessary as of v0.8.0 — `endpoint_method = "model"`
  extrapolates inside the model and propagates the uncertainty.
  **Extrapolation for plotting is unaffected**: `plot_tumor_growth()` keeps its
  own implementation and already draws projected segments dashed.

### Added

- **Permutation p-value for AUC comparisons (H.2).** New `auc_permutations`
  argument adds `perm_p_value` and `perm_p_adjusted`. At n = 8–10 per arm on a
  right-skewed derived statistic, this is more trustworthy than Welch's
  normal-theory approximation, and the null here genuinely is label
  exchangeability. Pairs with the existing bootstrap: interval from the
  bootstrap, p-value from the permutation. Warns when the group sizes make the
  permutation distribution too coarse to resolve small p-values — with 3 vs 3
  there are only 20 label splits, so the smallest attainable two-sided p-value
  is 0.1 regardless of the observed difference.
- **Exact permutation log-rank (H.4).** New `permutation_logrank` (default TRUE)
  on `survival_statistics()`. The log-rank fallback runs precisely when a group
  has zero events — where the Cox partial likelihood is not estimable and the
  asymptotic chi-square approximation is least trustworthy. The permutation test
  is valid there without any large-sample appeal. Uses the exact distribution
  when the pair is small enough to enumerate and a seeded Monte Carlo
  approximation otherwise, so results are deterministic either way. Requires the
  new `coin` suggested dependency; falls back with a message when absent.
  Note the division of labour with Firth: Firth corrects the *estimate's*
  small-sample bias, permutation gives a valid *p-value*.
- `bayes_prior_scales()` — the prior scale arithmetic, split out so it is
  unit-testable without brms installed.

### Fixed

- **Prior metadata reported reconstructed priors, not the real ones.** The
  `methods$prior_*` fields rebuilt strings from `b_sd`; once priors became
  data-scaled and per-coefficient that would have reported something the model
  never saw — the same reporting-lie class as R3.16 and R3.19. New
  `describe_priors()` reads the actual `brmsprior` object, and the result now
  carries `prior_table` and `prior_scaling` too.

### Fixed — surfaced by installing brms locally for the first time

Installing `brms` 2.23 and `coin` 1.4.5 made ~150 previously-skipped assertions
run, immediately exposing two pre-existing defects (CODE_REVIEW.md §R3-L):

- **`bayesian_survival()` errored on every fit without a cage random effect
  (R3.32).** It declared a `class = "sd"` prior unconditionally, but the formula
  only contains a random effect when `include_cage_effect = TRUE` and a cage
  column is present. brms rejects a prior matching no model parameter, so every
  call with `include_cage_effect = FALSE` — a documented code path — failed
  outright. The `sd` prior is now conditional. This had shipped since the
  function was written; it was invisible because the test file skips wholesale
  without brms.
- **`test-bayesian_survival.R` passed `include_frailty` (R3.33)**, renamed to
  `include_cage_effect` by Round 1 §B1.5. 38 assertions errored the moment brms
  became available — the same "fix landed, test did not follow, nothing ran"
  pattern as §K.1.
- **`bayesian_synergy()` and `bayesian_synergy_over_time()` failed on every call
  (R3.35).** Both referenced a bare `re_term` while assembling their summary; it
  is built inside `bs_fit_synergy_model()` and returned as `fit$re_term`. The
  v0.4.6 §G.6 refactor that extracted the shared helper left both consumers
  pointing at the old local variable, so every call died with
  `object 're_term' not found` *after* the Stan fit finished — the user paid the
  full 3–12 minute fit and then got an error. **`bayesian_synergy()` has been
  non-functional since v0.4.6**, across five releases, while the dashboard
  advertised a Bayesian synergy mode. The test file went from 2 passing /
  24 errors to 45 passing / 0 errors on a one-line fix.
- **`bayesian_therapeutic_window()`'s efficacy-vs-safety plot was always NULL
  (R3.37).** The TWM=1 isoline computed its x-range from `plot_df`, which is
  never created — the frame is `scatter_df`. The undefined variable threw inside
  the enclosing `tryCatch`, so `tgi_wl_plot` was permanently `NULL` and the
  dashboard's TWM scatter tab always empty. Introduced by the v0.4.5 fix for
  Round 2 §J.2, making that a third instance of a fix marked resolved that never
  ran.
- **The body-weight fixture had zero between-animal variance (R3.36).** Every
  mouse started at exactly 22 g, making the random intercept unidentifiable and
  Intercept ESS collapse. Given a realistic 0.8 g per-animal SD. This also
  explains why the old mis-located Intercept prior passed where the corrected one
  initially did not: a prior tight around the wrong value pins the intercept and
  suppresses the funnel.

### Tests

- **644 passing, 0 failing, 0 errors, 3 skipped** — full suite, verified after all
  Round 3 work. Skips fell from 112 to 3 because `brms` 2.23 and `coin` 1.4.5 are
  now installed, so the Bayesian and permutation paths actually execute instead
  of skipping.
- New regression tests for R3.8 (data-driven and time-unit-invariant scales,
  interaction gets its own prior), R3.9 (deprecation is a true no-op, helper
  gone), H.2 (permutation p-values distinct, never zero, off by default, coarse-n
  warning), H.4 (flavour recorded, differs from asymptotic, deterministic across
  runs).

## [0.8.0] - 2026-07-29

Round 3, fourth batch: the endpoint estimand (CODE_REVIEW.md R3.5 / R3.3 / G.3).
**This changes the headline efficacy number in five functions.**

### BREAKING — TGI values will change, substantially

Every endpoint metric was computed as a raw mean among animals still observed at
the global last study day:

```r
max_day <- max(wd$Day); final <- wd[wd$Day == max_day, ]
ctrl_mean <- mean(final$Volume[final$Treatment == reference_group])
```

Animals leave these studies *because their tumours got large*, so conditioning on
survival selects the slowest growers in every arm — most severely in the control
arm, which loses animals earliest. The TGI denominator was therefore biased
downward and every TGI with it, understating efficacy. When no control animal
reached the last day the denominator was `NaN` and every TGI silently became
`NaN`.

`therapeutic_window_metric()`, `analyze_drug_synergy()`,
`weight_corrected_tgi()`, and `efficacy_toxicity_bivariate()` now take
`endpoint_method`:

- **`"model"` (new default)** — each arm's geometric mean at the endpoint day,
  read off a log-scale mixed model fitted to *every observation from every
  animal*. An animal euthanised on day 20 still informs its arm's intercept and
  slope at day 28. Nothing is discarded, nothing is truncated, and no synthetic
  data rows are fabricated: the extrapolation is the model's and carries the
  model's uncertainty. This is what makes the v0.4.5 `tgs_extrapolate()`
  machinery unnecessary rather than merely unwise.
- **`"last_obs"`** — each animal's last observation at or before the endpoint
  day. Uses all animals, but evaluates them at *different days*, so it is not an
  estimate of volume at the endpoint. On the simulation below it was *more*
  biased than `"survivors"`, not less, because it understates the control arm
  most. Kept as a fallback for when the model cannot be fitted.
- **`"survivors"`** — the pre-0.8.0 behaviour, for reproducing existing numbers.
  Warns when animals were lost.

Measured on a simulated study with the real dropout mechanism (per-animal growth
rates; each animal removed the first day its volume crosses a 2000 mm³ limit;
60 % of controls lost by day 28), against ground truth computed from the
simulation's own growth rates:

| estimand | TGI DrugA | TGI DrugB | mean absolute error |
|---|---|---|---|
| truth | 65.6 | 83.0 | — |
| `"survivors"` (old default) | 38.4 | 63.6 | 23.3 |
| `"last_obs"` | 35.4 | 55.6 | 28.9 |
| `"model"` (new default) | 58.5 | 79.5 | **5.3** |

Because `exp()` of a log-scale marginal mean is a geometric mean, this also
resolves the arithmetic-vs-geometric inconsistency noted in R3.6: the TGI
denominator and the modelling scale now describe the same population parameter.

### Added

- `attrition` on every affected result — `N_Enrolled`, `N_At_Endpoint`,
  `Pct_Lost` per arm. This is the number that made survivor selection invisible.
- `R/utils_endpoint.R`: `endpoint_volumes()`, `model_endpoint_means()`,
  `endpoint_tgi()`.

### Fixed

- **An animal with no row at the endpoint day is no longer dropped.**
  `efficacy_toxicity_bivariate()` used `sub$Volume[sub$Day == max_day]`, which
  is `numeric(0)` for any animal removed early (Round 2 flagged this under
  R3.5). Every enrolled animal now contributes.

### Tests

- 418 passing, 0 failing. New assertions compare each estimand against
  simulation ground truth and require the model estimand's error to be less than
  half the survivor estimand's.

## [0.7.0] - 2026-07-29

Round 3, third batch. Adds uncertainty to the derived metrics (the maintainer
chose G.6 Option A), makes cage clustering count in the Cox model, and connects
the power calculation to the analysis it is meant to size.

### BREAKING — results will change

- **Cox standard errors now account for cage clustering (R3.13).** `cage_column`
  was accepted, printed about, and never entered the model. When cage is crossed
  with treatment or nested with replication, the fit gains
  `+ cluster(cage)` — point estimates are unchanged, the variance becomes a
  robust sandwich estimate that accounts for within-cage dependence. Completely
  confounded designs (one cage per arm) get a warning instead, since there is no
  replication to estimate from.

- **The AUC omnibus test is now Welch's ANOVA (R3.22).** It was `aov()`, which
  assumes equal variances, while the pairwise tests deliberately used
  `var.equal = FALSE` because "variances between treatment groups may differ".
  The two now make the same assumption. A Brown-Forsythe variance-homogeneity
  check is reported in `variance_test`.

### Added — uncertainty for the derived metrics (G.6 Option A)

- **`analyze_drug_synergy()` returns `synergy_ci` (R3.6, R3.7).** A mouse-level
  bootstrap (default 2000 resamples) gives 95 % percentile intervals for TGI of
  each single agent, combination TGI, Bliss excess, and the Loewe combination
  index. Mice are resampled *within group including the control arm*, so the
  interval propagates the uncertainty of the TGI denominator that was previously
  treated as a known constant — R3.6 and R3.7 close in the same pass. Also
  returns `group_n`.
- **`therapeutic_window_metric()` returns `twm_ci` and `n_at_endpoint`.** Same
  bootstrap, applied to TGI, mean weight loss, and TWM. The table is still
  sorted by TWM, but now carries `TWM_Lower` / `TWM_Upper` so a reader can see
  that adjacent arms are usually not separable, plus the number of animals that
  actually reached the endpoint day.
- **Competing-risks view for the weight-loss endpoint (R3.26).** Censoring there
  is informative — an animal whose record ends early usually ended because it
  was euthanised for tumour burden, which shares a cause with weight loss.
  `event_data` gains `Censor_Type` ("event" / "administrative" /
  "early_removal") and `Status_CR`; new `cuminc` gives the Aalen-Johansen
  cumulative incidence treating early removal as a competing event, and
  `censoring_summary` shows how much of the censoring is informative. `1 - km_fit`
  overstates weight-loss incidence whenever such removals occur.
- **`apriori_power_analysis()` gains `n_comparisons`, `p_adjust_method`, and
  `dropout_rate` (R3.15).** Two omissions made `Required_N` an underestimate:
  the calculation used the nominal alpha while the analysis applies a
  multiplicity adjustment (a 4-arm study powered at 0.05 is analysed at an
  effective 0.0167), and `Required_N` counted analysable animals with no
  allowance for attrition. The scenario table now reports
  `Alpha_Per_Comparison`, `N_Comparisons`, and `Enroll_N` alongside
  `Required_N`. Defaults are backward compatible (`"none"`, `dropout_rate = 0`).

### Fixed

- **Synergy thresholds are arguments, not magic numbers (R3.28).** The Loewe
  band (`ci_thresholds`, default `c(0.85, 1.15)`) and the strong-synergy cut
  (`strong_synergy_delta`, default 0.1) were hardcoded and undocumented; both
  are conventions rather than derived quantities and are now explicit and
  tunable, with the chosen values interpolated into the interpretation string.
- **A single missing volume no longer NAs the whole synergy analysis (R3.7).**
  `tapply(..., mean)` used the default `na.rm = FALSE`. A named arm that is
  absent or has no usable observations now errors clearly instead of silently
  propagating `NA` through every derived quantity.
- **`split()` no longer allocates the full factor cross-product (R3.24).**
  Per-subject growth rates split on a list of three factors, allocating one
  element per *combination of levels* — 6 treatments x 60 IDs x 12 cages is
  4,320 elements of which ~60 are non-empty. Splits on the composite mouse key
  now.
- TWM's documentation described the removed `abs(TGI)` branch; corrected to the
  continuous denominator-floor form actually implemented in v0.5.0.

### Tests

- 398 passing, 0 failing (unchanged count; these changes are additive or
  covered by existing assertions — batch-specific regression tests follow with
  the remaining Round 3 work).

## [0.6.0] - 2026-07-29

Round 3 code review, second batch (CODE_REVIEW.md §R3). **Contains two
deliberate behaviour changes that will alter published numbers — see the
BREAKING section.**

### BREAKING — results will change

- **Pairwise p-values on the `lme4` and `gam` tumour-growth paths are now
  adjusted (R3.1).** They previously were not. `p_adjust_method` was documented
  with `"bonferroni"` as the default but only ever reached the AUC path; the
  lme4 path passed a custom contrast list to `emmeans::contrast()`, for which
  emmeans defaults to `adjust = "none"`, and the gam path hardcoded by-day
  Dunnett. Any previously-reported p-value from the default model path was
  unadjusted despite the signature promising Bonferroni. **Re-run anything you
  have published from those paths.**

- **Cage now enters the model as a random intercept on nested designs
  (R3.17).** The default `handle_cage_effects` changes from
  `"include_if_not_collinear"` to `"auto"`, which classifies the design
  structurally instead of by a chi-square p-value on observation counts. In the
  standard preclinical layout — one treatment per cage, two or more cages per
  arm — cage is *not* estimable as a fixed effect but *is* estimable as
  `(1|cage)`, and the old default dropped it entirely. Standard errors were
  correspondingly too small: on a 2-cages-per-arm, 4-mice-per-cage design with a
  real cage effect, the SEs of the treatment contrasts more than doubled once
  cage was restored. Pass `handle_cage_effects = "include_if_not_collinear"` to
  reproduce the old numbers.

### Added

- **`comparison_family` (G.1)** on `tumor_growth_statistics()` and
  `analyze_body_weight()`: `"vs_reference"` (default), `"all_pairs"`, or
  `"custom"` with `custom_contrasts`. The multiplicity adjustment now covers
  exactly the set of comparisons returned, so the family and the correction can
  no longer disagree — previously the AUC path adjusted over all k(k-1)/2 pairs
  while returning a reference-ordered table, and the lme4 path returned k-1
  contrasts adjusted over nothing (R3.21).
- **`p_adjust_method` gains `"dunnett"` and `"tukey"`.** `"dunnett"` maps to
  emmeans' exact `"mvt"`; note that passing the literal string `"dunnett"` to
  emmeans silently downgrades to the `dunnettx` approximation, which is what the
  dashboard was doing. Invalid family/method pairings are rejected rather than
  silently substituted: Dunnett requires `vs_reference`, Tukey requires
  `all_pairs`, and both are refused on the AUC path because independent Welch
  t-tests have no joint covariance to exploit.
- **`analyze_body_weight()` returns `pairwise_comparisons` (R3.12).** It
  previously returned group marginal means and nothing inferential, so it could
  not answer "did this arm lose more weight than control" — the primary
  toxicity question. Its EMMs are now also marginalised explicitly at the mean
  study day, matching how `tumor_growth_statistics()` defines an adjusted mean.
- **Cage design diagnostics.** `cage_analysis$structure` (crossed /
  nested_replicated / nested_confounded, classified from *mice* rather than
  observations), `cage_analysis$handling`, `cage_analysis$icc` (cage-level
  intraclass correlation), and `cage_placement` / `cage_reason` in the summary.
  The ICC is the number that tells a reader how much the clustering mattered.
- `R/utils_contrasts.R` and `R/utils_cage.R`.

### Fixed

- **Body-weight GAM path returned an empty marginal-means table (R3.4).**
  `analyze_body_weight()` fits gamm4 inline rather than calling
  `tgs_fit_gamm4_model()`, so it never received the v0.4.11 patch that repairs
  the `$gam` stub's class vector and `$call` for emmeans dispatch. Every
  `emmeans()` call errored, `tryCatch` turned it into `NULL`, and the result was
  indistinguishable from "no effect". The patch is now a shared helper
  (`patch_gamm4_stub()`) used by both paths.
- **`always_include` no longer produces a rank-deficient design.** Asking for a
  fixed cage effect on a nested design now errors with an explanation instead
  of silently fitting an aliased term.
- Complete cage/treatment confounding (one cage per arm) now emits a warning
  that the two are inseparable, rather than passing silently.

### Tests

- **398 passing, 0 failing** (was 359/0 at v0.5.0, 352/7 at v0.4.14).
- 15 new regression tests covering R3.1, R3.4, R3.12, R3.17 and R3.21,
  including assertions that the adjustment demonstrably changes the p-values,
  that Bonferroni over 6 pairs is exactly twice as harsh as over 3, that Dunnett
  is never more conservative than Bonferroni, and that restoring the cage random
  intercept increases the contrast standard errors.

## [0.5.0] - 2026-07-29

Round 3 code review (CODE_REVIEW.md §R3) — first batch of fixes. Two of these
correct earlier fixes that were written but never executed at runtime.

### Fixed

- **Pairwise log-rank tests now actually run (R3.2).** Round 1 §2.8 replaced the
  omnibus log-rank p-value with per-group pairwise tests, but the replacement
  built `survdiff(cox_formula, data = pair_data)` where `cox_formula` referenced
  a full-length `Surv` object from the calling environment. Every call failed
  with "variable lengths differ" and a `tryCatch` handler silently substituted
  the omnibus p-value for every group — reproducing exactly the defect §2.8 was
  written to remove. The formula is now built from column names, and failures
  surface as `NA` plus a warning instead of a plausible-looking wrong number.

- **`p_adjust_method` is applied to survival comparisons (R3.1, partial).**
  New `p_adjust_method` argument on `survival_statistics()`, applied once
  centrally across the k-1 vs-reference comparisons so all three model paths
  (Cox / Firth / log-rank) agree. Results gain `P_Value_Unadjusted`,
  `P_Adjust_Method`, and `Comparison_Family` so the output is self-describing.
  The omnibus log-rank result is retained as an attribute, never as a per-group
  p-value. *The lme4 / gam tumour-growth paths are not yet fixed — see R3.1.*

- **`survival_statistics()` rejects longitudinal input (R3.14).** The function
  builds its `Surv` object from `df` directly, so a frame with one row per
  measurement occasion made every measurement an independent subject at risk.
  The one-row-per-animal contract is now documented and enforced. The roxygen
  example, which previously passed a 448-row longitudinal frame (and referenced
  a column that dataset does not have), has been rewritten.

- **All-events groups no longer routed to Firth (R3.27).** Both
  `survival_statistics()` and `weight_loss_threshold()` treated a group in
  which every animal has an event as separation, contradicting the former's own
  message that this "is not a problem for Cox models". Only zero-event groups
  cause separation.

- **Tumour-mass adjustment no longer assumes mm³ (R3.30).** `analyze_body_weight()`,
  `weight_loss_threshold()` and `therapeutic_window_metric()` hard-coded
  `Volume / 1000 * tumor_density`. On a cm³ upload the subtracted mass was
  1000× too small, so `Net_Weight` was effectively unadjusted body weight while
  still labelled "Net Weight (body - tumor)" — silently disabling the very
  adjustment that stops a large tumour masking treatment-induced weight loss.
  New `volume_units` argument (`"mm3"` / `"cm3"` / `NULL` to auto-detect and
  report), with a plausibility check against body weight. Shared helpers in
  `R/utils_volume.R`.

- **Body weight no longer double-adjusts for tumour burden (R3.10).** The
  shipped defaults subtracted tumour mass from the response *and* entered
  `Volume` as a covariate predicting that response, making the coefficient
  uninterpretable and adjusting for the same confounder twice. The redundant
  covariate is now dropped with a message.

- **Body-weight baseline uses the composite mouse key (R3.11).** `Initial_Mass`
  was aggregated by `ID` alone, collapsing mice that share a numeric ear-tag ID
  across groups or cages. Now keyed on Treatment/ID/Cage and filtered to each
  mouse's own earliest day rather than relying on row order.

- **TWM is continuous across the noise floor (R3.18).** The two-branch form
  returned TGI (percentage points) below the floor and TGI/WL% (a ratio) above
  it, then sorted both into one ranking; the branches agreed only at the default
  `noise_floor = 1.0`. Now `TGI / pmax(WL%, noise_floor)` — identical at 1.0,
  continuous everywhere else.

- **`weight_loss_threshold()` keys mice on cage (R3.25).** New `cage_column`
  argument; the composite key previously omitted it, so same-ID mice in
  different cages within one arm collapsed into a single subject.

- **Jonckheere-Terpstra trend test re-enabled (R3.31).** It was hardwired to
  `NULL` under a comment referencing "mentioned issues" that appear nowhere in
  the source, leaving `clinfun` a declared dependency the package never loaded,
  `trend_test$jonckheere_test` permanently `NULL`, and two reporting branches
  unreachable — while the test suite verified the test by calling `clinfun`
  directly, so it was green on disabled functionality. JT is the canonical
  permutation test for an ordered dose alternative and, because it uses only
  the *ordering* of dose levels, is immune to the unequal-dose-spacing problem
  affecting the polynomial decomposition (Round 2 §G.7). Direction is derived
  from the data rather than hard-coded, so stimulatory data works too.

- **AUC path no longer claims a transform it did not apply (R3.16).** The AUC
  working copy is taken before the transform, so AUC is always computed on the
  raw volume scale — but the methods metadata reported the requested transform,
  putting a false statement into the dashboard methods panel and the HTML
  report export.

- **Growth-rate methods text corrected (R3.19).** Claimed `log1p`-transformed
  volumes; the code uses `log()` with a half-minimum-positive fill.

- **Log transform guards the all-non-positive case (R3.20).** `min(numeric(0))`
  is `Inf`, so the zero-fill silently became `Inf` and `log(Inf)` corrupted the
  fit. The Bayesian path was hardened against this in §B3.3; the frequentist
  entry point and the per-subject growth-rate loop were not.

### Added

- `transform_used` and `model_type_used` on all frequentist tumour-growth
  returns (R3.29). Every `bayesian_*` function returned these; no frequentist
  path did, so a caller handed a result object had no programmatic way to learn
  what scale the numbers were on.
- `R/utils_volume.R` — `detect_volume_units()`, `volume_to_mass()`,
  `resolve_volume_units()`, `check_tumor_mass_plausible()`.

### Removed

- Dead `unique_id` construction and merge in `tgs_compute_auc()` (R3.23) — built
  and merged on, then never used; the merge also silently reordered rows.
- `tests/testthat/test-post_power_analysis.R` — tested `post_power_analysis()`,
  deleted in v0.3.4 (Round 2 §K.11).

### Tests

- **359 passing, 0 failing** (was 352 passing / 7 failing). All seven
  pre-existing failures were stale tests referencing removed APIs; they are now
  fixed or removed, unblocking the `covr` baseline noted in §K.10.
- New `tests/testthat/test-code_review_round3.R` — a regression test per fix,
  labelled with its finding ID, closing the §K.11 process gap. R3.1 and R3.2
  assert observable behaviour rather than the presence of code, since both
  correct fixes that existed but never ran.
- `@noRd` added to three internal helpers in `utils_diagnostics.R` that were
  generating manual pages (Round 1 §4.2 pattern).

## [0.4.14] - 2026-06-18 (staging)

### Fixed

- **Bayesian dose-response: ref-group "Control 0" no longer fails when
  controls were euthanised before the global max day.** When
  `endpoint_day` was unspecified (dashboard "All dates") the function
  filtered to the single global max day, which dropped any reference
  animals that had reached the IACUC volume limit and been euthanised
  earlier — leaving zero reference-group rows and the error
  "Reference group 'X' has no valid volume observations at day N."
  Mirrors the frequentist path: when `endpoint_day` is NULL, take each
  mouse's last observation (grouped by `id_column`, filter on per-mouse
  max day). When `endpoint_day` is set, behaviour is unchanged.

## [0.4.13] - 2026-06-18 (staging)

### Fixed

- **MCMC trace + posterior-density plots now populate on the Bayesian
  "MCMC Diagnostics" tab.** Two bugs combined to leave them blank:
    1. `brms::as.array(model)` was used to extract a 3-D draws array,
       but brms 2.23 (the VPS image) no longer exports `as.array`
       (errors with "'as.array' is not an exported object from
       'namespace:brms'"). Replaced all 4 call sites (TG, BW, DR,
       survival) with `posterior::as_draws_array(model)`, which has
       been the canonical interface since posterior 1.0 and is a hard
       dependency of brms.
    2. The treatment-column regex-escape `gsub("([.^$*+?()\\[\\]{}|])",
       ...)` failed on R 4.4's TRE engine with "Invalid contents of
       {}" because TRE rejects `{}` inside a character class. Added
       `perl = TRUE` at all 6 call sites; the same regex is well-formed
       under PCRE. Previously masked because the upstream
       `brms::as.array` failure short-circuited the path via
       tryCatch-NULL.

  Net effect: `posterior_dist_plot`, `mcmc_trace_plot`, and
  `prior_posterior_plot` populate for all Bayesian analyses.

## [0.4.12] - 2026-06-18

### Fixed

- **Bayesian tumor growth / body weight no longer fails with "non-numeric
  argument to mathematical function".** User-reported on production
  immediately after the v0.4.11 GAMM fix went live: the brms-LMM fit
  completed, then `bayesian_tumor_growth()` blew up inside the
  `treatment_effects` `data.frame()` call. Root cause: for brmsfit
  models, `summary(emmeans::emmeans(...), point.est = median)` returns
  a frame with `emmean`, `lower.HPD`, `upper.HPD` but **no** `SE`
  column. The code path that builds `treatment_effects` accessed
  `emm_df$SE` directly, yielding `NULL`, then `round(NULL, 3)` threw
  the math error. The sibling pairwise-contrast block already guarded
  this with `if ("SE" %in% names(pc_df))`; the treatment-effects block
  did not. Same fix applied to `bayesian_body_weight()` which had the
  identical pattern.

## [0.4.11] - 2026-06-17

### Fixed

- **GAMM model_type now fits successfully on real data.** User-reported
  on production: `tumor_growth_statistics(model_type = "gam")` failed
  with "model_type = 'gam' failed to fit. See warnings above." The
  underlying gamm4 warning — swallowed by the dashboard's
  `safe_analysis` wrapper — was `"Can't find by variable"`. Root
  cause: `gamm4::gamm4()` requires the `by` variable in
  `s(x, by = …)` to be a factor, but `tgs_fit_gamm4_model` was
  passing `analysis_df` with `Treatment` (and sometimes `Cage`)
  as character columns. Now coerced inside the GAM fit helper so
  the caller doesn't have to know. Same coercion applied to
  `cage_column` when it's used as a fixed-effect by-variable.

- **GAM result populates `treatment_effects` + `pairwise_comparisons`
  correctly.** Latent bug uncovered once the GAM fit succeeded:
  `gamm4`'s `$gam` "stub" object lacks two things emmeans dispatch
  needs — `c("glm","lm")` in the class vector and a non-NULL `$call`.
  Without them, `emmeans::recover_data.gam` rejects with the same
  unhelpful "Can't handle an object of class 'NULL'" error and the
  downstream Treatment Effects + Pairwise Comparisons tables come
  back empty. `tgs_fit_gamm4_model` now restores both before
  returning so every emmeans-based downstream helper works.

- **`stop()` message now includes the underlying gamm4 error.**
  Was: "model_type = 'gam' failed to fit. See warnings above." —
  but the dashboard's `safe_analysis` only catches the stop, not the
  preceding warning, so users saw a generic message with no
  actionable info. Now the gamm4 error is captured via an attribute
  on the helper's NULL return and surfaced in the stop message
  ("model_type = 'gam' failed to fit: Can't find by variable.").

### Tests

- 316 PASS (was 311) — five `test-gam.R` cases that were latently
  broken now pass. Pre-existing 7 K.11 stale-test failures unchanged.

## [0.4.10] - 2026-06-17

### Fixed

- **Diagnostic plot titles compressed**. The ggplots produced by
  `build_residual_diagnostic_plots()` and
  `build_random_effects_qq_plot()` previously used the default
  `theme_classic()` title size, which ate vertical space in the
  dashboard's constrained-height `plotOutput` containers, causing
  axis labels to overflow into the help-text below. New compact
  theme: smaller title (size 11) + subtitle (size 9) + tighter
  plot margins so the same plot fits ~30% more plot area at the
  same canvas height. Shortened titles too ("Q-Q of residuals"
  instead of "Q-Q Plot of Residuals" etc.).

## [0.4.9] - 2026-06-02

Closes the remaining items from `docs/DIAGNOSTICS.md` — gaps (6), (8),
(13). After this release the only DIAGNOSTICS items still open are
dashboard-side rendering improvements (PPC bar chart, Pareto-k
histogram, rank plots, wasted Bayesian plots), shipped in dashboard
v26.06.008.

### Added — features

- **Per-group synergy diagnostics** (`analyze_drug_synergy()`,
  CODE_REVIEW.md DIAGNOSTICS gap 6). New fields on the result list:
  - `diag_group_qq_plot` — Q-Q of per-mouse volumes, one panel per
    treatment group. Checks the t-test normality assumption.
  - `diag_group_boxplot` — boxplot of per-mouse volumes per group
    with individual mice jittered, outliers in red. Spots whether
    the synergy / antagonism call is being driven by a single
    extreme mouse.

- **`repeated_measures_anova()` residual diagnostics** (gap 8).
  Returns `diag_qq_plot`, `diag_resid_fitted_plot`,
  `diag_scale_location_plot`, `diag_re_qq_plot` — same shape as
  every other LMM fit in the package. Closes the longstanding gap
  where rmANOVA returned only `model` + `anova_table` with no
  assumption checks.

- **LMM influence diagnostics** (`build_lmm_influence()`, gap 13).
  New helper in `R/utils_diagnostics.R` that wraps
  `lme4::influence.merMod()` to compute per-observation Cook's
  distance + DFBETAS with a `4/n` threshold flag. Wired into
  `tumor_growth_statistics()` LME4 path and `analyze_body_weight()`
  as top-level `diag_cooks_distance` + `diag_dfbetas` data frames.
  Gated on `include_diagnostics = TRUE` because case-deletion
  refit is O(n_subjects).

### Documentation

- `docs/DIAGNOSTICS.md` status updated to reflect the new fixes.

### Tests

- Same 301 PASS as v0.4.8; no regressions.

## [0.4.8] - 2026-06-02

Closes the bugs and high-priority gaps surfaced by the
`docs/DIAGNOSTICS.md` audit. The dashboard's diagnostic surface was
broken in one place and thinly populated in several others; this
release fixes the bug and substantially expands what the user can
inspect.

### Added — features

- **Standard residual-diagnostic ggplots** for every frequentist
  fitting path. New helper `R/utils_diagnostics.R::build_residual_
  diagnostic_plots()` produces `diag_qq_plot`, `diag_resid_fitted_
  plot`, and `diag_scale_location_plot` from any model object
  supporting `residuals()` / `fitted()`. Used by:
  - `tumor_growth_statistics()` LME4 path — fixes
    DIAGNOSTICS.md bug (1): the dashboard's TG Diagnostics tab
    looked for `diag_qq_plot` / `diag_resid_fitted_plot` fields the
    function never produced, so every LME4 fit showed "not
    available". Now produces them, mirroring the
    `analyze_body_weight` pattern from J.12.
  - `tgs_path_auc()` — AUC path now produces the same shape.
  - `tgs_gam_diagnostics()` (GAMM) — same shape, plus GAM-specific
    fields (see below).
  - `analyze_body_weight()` — gains `diag_scale_location_plot` and
    `diag_re_qq_plot` for parity.

- **Random-effects Q-Q plot** for LME4 fits via
  `build_random_effects_qq_plot()`. Surfaces the LMM assumption
  that BLUPs are normally distributed. Returns one panel per random
  effect (intercept + slope when present) faceted via ggplot2.
  Available on TG LME4 and BW results as `diag_re_qq_plot`.

- **GAM-specific diagnostics** (`tgs_gam_diagnostics()`):
  - `mgcv::concurvity()` results — the GAM analog of multicollinearity
    for smooths. Returns a long-format data frame with one row per
    smooth × component (worst / observed / estimate).
  - Existing `k.check` output now promoted to top-level fields
    (`gam_k_check`, `gam_concurvity`, `gam_deviance_explained`) so
    the dashboard can render them uniformly without descending into
    `$diagnostics`.

- **Frequentist dose-response goodness-of-fit**
  (`dose_response_statistics`): three new fields on the `statistics`
  sub-list when the drc Hill / Emax fit converges:
  - `dr_lack_of_fit` — `drc::modelFit()` output (lack-of-fit F-test
    against a one-mean-per-dose smoother)
  - `dr_residuals_df` — per-observation (Dose, Observed, Fitted,
    Residual) data frame
  - `dr_residuals_plot` — ggplot residuals-vs-dose with a loess
    smoother. Closes DIAGNOSTICS.md gap (5).

- **ESS adequacy flag** for Bayesian fits
  (`R/utils_bayes.R::make_mcmc_diagnostics`): new `ESS_Adequate`
  column on `mcmc_diagnostics` that flags `Bulk_ESS >= 400 &
  Tail_ESS >= 400` per parameter (parallels the existing `Converged`
  flag for Rhat). Closes DIAGNOSTICS.md gap (9).

### Tests

- Same 301 PASS as v0.4.7; no regressions. (7 pre-existing failures
  from K.11 stale tests are unchanged.)

## [0.4.7] - 2026-06-02

Closes CODE_REVIEW.md Round 2 items **D.2**, **D.3**, and **K.10** —
the long-deferred architecture / process items from the v0.3.6 Round 2
review.

### Added

- **`tg_priors()` and `tg_mcmc()` config helpers** (CODE_REVIEW.md D.2).
  New exported helpers that bundle the five prior-related and four
  MCMC-related arguments accepted by every `bayesian_*` entry point.
  Lets callers replace
  `bayesian_tumor_growth(df, prior_strength = "weakly_informative", n_chains = 2, n_iter = 800, ...)`
  with
  `bayesian_tumor_growth(df, priors = tg_priors(strength = "weakly_informative"), mcmc = tg_mcmc(chains = 2, iter = 800), ...)`.
  The change is **fully additive** — every individual `prior_*` /
  `n_chains` / `n_warmup` / `n_iter` / `seed` / `backend` argument
  continues to work exactly as before. When a config object is
  supplied, its fields take precedence over the legacy individual
  arguments. The two helpers live in `R/bayesian_config.R`.
- Wired the `priors` and `mcmc` arguments into
  `bayesian_tumor_growth()`, `bayesian_body_weight()`,
  `bayesian_survival()` (priors$sigma → prior_aux mapping documented),
  and `bayesian_synergy()`. `bayesian_dose_response()` accepts `mcmc`
  only because its Hill-model priors (`prior_emax`, `prior_ec50`,
  `prior_hill`) are model-specific and not bundled by `tg_priors()`.

- **Coverage measurement infrastructure** (CODE_REVIEW.md K.10).
  - `covr (>= 3.6.0)` added to `Suggests`.
  - `coverage.R` script in the package root: `Rscript coverage.R`
    produces a `covr::package_coverage()` summary; `--html` emits an
    HTML report. Bayesian functions are excluded by default (Stan
    compilation dominates the run).
  - Known caveat: the script's first run surfaces pre-existing test
    failures in `test-post_power_analysis.R` (function removed in
    v0.3.4) and `test-toxicity_functions.R` (`efficacy_metric =
    "log_cell_kill"` is no longer a valid choice). Both are stale-test
    issues tracked under CODE_REVIEW.md K.11 and block `covr` from
    producing a clean summary until they're cleaned up.

### Changed — documentation

- **Separating analysis from visualization** (CODE_REVIEW.md D.3).
  Added a new `@section Separating analysis from visualization` to
  `bayesian_tumor_growth()`'s roxygen documentation. Documents the
  pattern that every analysis function in this package already follows:
  data frames (`treatment_effects`, `posterior_summary`,
  `pairwise_comparisons`, …) are returned alongside pre-rendered plot
  objects (`pp_check_plot`, `credible_intervals_plot`, …), and callers
  can pass `plots = FALSE` to skip plot generation entirely and receive
  data-only results suitable for headless / CI pipelines. Verified that
  every `bayesian_*` function guards plot generation with
  `if (isTRUE(plots))`. The Shiny dashboard already uses this pattern.

## [0.4.6] - 2026-06-01

Closes 12 more CODE_REVIEW.md Round 2 items, including every open
"Enhancement" entry and three of the four open Bayesian-power
"Missing" entries. Only the two invasive API refactors (D.2, D.3)
remain deferred at this point.

### Added — Bayesian diagnostics & features
- **PSIS posterior predictive interval coverage** (`bayes_ppc_coverage()`,
  E.6). One-row data frame (`cov_50`, `cov_80`, `cov_95`, `n_obs`) for
  every Bayesian fit. Mis-calibration flags model mis-specification
  cheaply; complements the existing `loo_diagnostics` (out-of-sample).
- **Per-animal posterior growth rates from brms** (E.3). When
  `bayesian_tumor_growth(random_effects_specification = "slope")` is
  used, `growth_rates` is now derived from per-animal posterior random
  slopes (with credible intervals) instead of OLS on log-volumes. New
  internal helper `tg_brms_per_animal_growth_rates()`.
- **Bayesian power: multi-group, random-slope, null calibration**
  (J.5 / J.6 / J.7). `bayesian_power_analysis()` gains:
  - `n_groups`: total groups including control; per-arm
    `treatment_effect` accepted as scalar or vector of length
    `n_groups - 1`. Success criterion is "max P(β < −δ) > target_prob"
    across treated groups.
  - `random_effects_specification = c("intercept_only", "slope")` to
    match the downstream fitting pipeline; new `animal_slope_sd`
    parameter for the slope variance.
  - `null_calibration = TRUE` re-runs the simulation with
    `treatment_effect = 0` and reports the empirical Type-I rate
    (should be ≤ `1 - target_prob`). Power curve plot now overlays
    a dot-dash Type-I line.
- **Percentile bootstrap CIs for AUC pairwise differences** (E.4).
  `tumor_growth_statistics(model_type = "auc")` gains
  `auc_bootstrap_n` and `auc_bootstrap_seed`. When active,
  `pairwise_comparisons` gets `boot_ci_lower` / `boot_ci_upper`
  alongside the parametric Welch's t-CI. New helper
  `tgs_boot_diff_ci()`.
- **cmdstanr backend option** (E.1). All six Bayesian entry points and
  `bayesian_power_analysis()` accept `backend = c("rstan", "cmdstanr")`.
  cmdstanr is 3-10× faster to compile and produces better diagnostics;
  rstan stays the default for out-of-the-box use. New helper
  `resolve_brms_backend()` validates the choice and emits installation
  instructions on missing toolchain rather than silently falling back.

### Changed — Architecture & code organisation
- **`bs_fit_synergy_model()` helper extracts shared synergy fit code**
  (G.6). `bayesian_synergy()` and `bayesian_synergy_over_time()` each
  had ~180 LOC of bit-identical transform / cage-setup / RE-formula /
  priors / brms::brm / diagnostics extraction. Both call sites now
  delegate to the helper; any future synergy-fit change lands in one
  place. No behaviour change.
- **`tgs_path_auc()` extracted to R/tgs_path_auc.R** (D.1 partial).
  The 210-LOC AUC path inside `tumor_growth_statistics()` is now a
  separate file, dropping the main file from 1,389 → 1,197 LOC. Pure
  code-organisation refactor. The two other D-class items (D.2:
  config helpers for 20+ arg signatures, D.3: separating ggplot
  generation from statistical computation) remain open — both break
  the dashboard call sites and need paired upstream design.

### Changed — Documentation
- **`me_result` class scope corrected** (J.8). The docstring claimed
  every analysis function returns an `me_result`; in reality the main
  surface returns bespoke lists and only `repeated_measures_anova()`
  uses the class. Documentation rewritten to accurately describe the
  class as a small optional utility. No code change; no API change.

### Tests — discipline & regression
- **Defensive column-name masks tightened** (K.2). Tests that used
  `if (!is.na(col)) <real assertions>` would have silently passed if
  the column was renamed. `test-tumor_growth_statistics.R` (three
  blocks) now asserts `expect_false(is.na(col))` before the real
  expectations.
- **Test-side warning capture helpers** (K.3). New
  `capture_warnings()` + `expect_no_unexpected_warnings()` in
  `helper-fixtures.R`. Existing tests aren't switched in bulk (most
  use benign `lme4` warning suppression that's still appropriate);
  the helpers are in place for incremental adoption.
- **Parameter-sensitivity regression tests** (K.4). New
  `test-param_sensitivity.R` covers six assertions that the
  silent-ignore bug class catches: `random_effects_specification`,
  `transform`, `auc_bootstrap_n`, `ph_test` presence, `cage_column`
  formula entry, and TWM `TGI < 0` clamping. Locks in the post-Round-2
  behaviour and prevents the entire bug class from recurring.

### Open — still deferred
- D.2 (config-helper grouping for 20+ arg signatures): invasive API
  break across every dashboard call site; needs paired design with the
  dashboard module that consumes the configs.
- D.3 (separate ggplot from stat functions): same scope; affects every
  exported analysis function's return shape.

## [0.4.5] - 2026-05-31

Resolves 29 items from `CODE_REVIEW.md` Round 2 across statistical
validity, Bayesian diagnostics, composite-key consistency, and
documentation. See the individual commits for per-item context.

### Added — Bayesian diagnostics (every brms-based function)
- **NUTS sampler diagnostics** (`make_nuts_diagnostics()`, A.2):
  per-fit count of divergent transitions, max-treedepth hits, and
  the minimum per-chain E-BFMI. The Bayesian path no longer reports
  `Converged = TRUE` while hiding 500 divergent transitions.
- **PSIS-LOO + Pareto-k** (`bayes_loo()`, A.4): one-row summary of
  `elpd_loo / p_loo / looic / n_high_k` plus the per-observation
  Pareto-k vector. The Bayesian counterparts of AIC and Cook's
  distance — both previously absent.
- **bayes_R2 posterior summary** (`bayes_r2_summary()`, C.1): posterior
  median / 95 % CrI of variance explained.
- **ESS / N efficiency** (C.3): `make_mcmc_diagnostics()` now appends
  `ESS_per_draw = Bulk_ESS / total_draws`.
- **Directional posterior probability** for emmeans contrasts
  (`emm_p_direction()`, C.2): `P_direction` column on
  `pairwise_comparisons` for `bayesian_tumor_growth()` /
  `bayesian_body_weight()`. Replaces "does the 95 % CrI exclude zero?"
  with a quantitative posterior statement.
- **Standard diagnostic plots for synergy and TWM** (G.4, G.5): the
  four-plot battery (`pp_check_plot`, `prior_posterior_plot`,
  `mcmc_trace_plot`, plus the existing `posterior_dist_plot` /
  `synergy_plot`) now shipped by `bayesian_synergy()`; the TWM wrapper
  surfaces aliases from the two input models.

### Added — Survival diagnostics
- **Proportional-hazards check via `cox.zph()`** (A.1, J.17). Both
  `survival_statistics()` and `weight_loss_threshold()` now return a
  `ph_test` Schoenfeld-residual test object on the standard-Cox path
  and warn on the console when the global p < 0.05.
- **Concordance / C-index** in `survival_statistics()` (E.2).
- **Firth fallback** in `weight_loss_threshold()` (J.17), matching
  `survival_statistics()`'s coxphf path for complete-separation cases.

### Changed — Statistical validity
- **`tumor_growth_statistics()` `auc_method` argument removed** (A.3).
  It was matched but never propagated; users requesting LOCF silently
  received trapezoidal output. Same silent-ignore bug class as the
  Round 1 1.1 `handle_cage_effects` fix. For LOCF AUC, call
  `tumor_auc_analysis(method = "last_observation")` directly.
- **Cox CI uses `summary(coxph)$conf.int`** (B.2). The magic `1.96`
  literal is gone; CI bounds now come from the proper qnorm-derived
  `lower .95` / `upper .95` columns.
- **`analyze_polynomial_trends()` uses true dose scores** (G.7 — *Major,
  silent wrong answer*). `contr.poly()` is now called with the actual
  numeric dose values as `scores`, so linear / quadratic / cubic trend
  decompositions are on the dose axis rather than the (incorrect) index
  axis. Critical for the common unequally-spaced dose designs.
- **DR model labels separate shape from direction** (G.2): the model
  comparison now stores `dr_model_type ∈ {symmetric, asymmetric}` (the
  LL.4-vs-LL.5 axis the AIC actually selects on) plus a new
  `dr_model_direction ∈ {inhibition, stimulation}` derived from
  `sign(coef(model)["Slope:(Intercept)"])`. The previous labels
  (`inhibition`/`stimulation` on shape selection) were misleading.
- **`bayesian_dose_response()` warns on stimulatory data** (G.3): the
  Hill formula bounds Emax in [0, 1] and the Hill exponent > 0, so the
  curve is inhibition-only by construction. Documented prominently and
  surfaced via `warning()` at fit time when mean TGI is materially
  negative.
- **`analyze_body_weight()` actually uses `cage_column`** (J.11). The
  argument was previously attached to the working frame as `wd$Cage`
  but never appeared in the model formula. The LMM and the fallback
  random-intercept formulas now include `(1 | Cage)` when a cage column
  is supplied. Same bug class as Round 1 1.1.

### Changed — Bayesian fit hygiene
- **`bayesian_synergy()` / `bayesian_synergy_over_time()` no longer
  `suppressWarnings()` around `brms::brm()`** (G.1 — Critical). Stan's
  divergent-transition / max-treedepth / Rhat warnings are exactly the
  signals to surface; the prior session would silently report
  `Converged = TRUE` on broken fits. The new NUTS diagnostics provide
  programmatic detection (A.2) and Stan's warnings provide the
  user-visible second line.
- **`bayes_prior_params()` `stop()`s on unknown `prior_strength`** (B.4).

### Changed — Composite-key consistency
- **`tumor_doubling_time()` / `therapeutic_window_metric()` /
  `efficacy_toxicity_bivariate()` toxicity arm** (J.9 / J.14 / J.18).
  All three switched from `ID`-only or `ID + Treatment` aggregation to
  the canonical `make_mouse_key(ID, Treatment, Cage)` composite key so
  reused IDs across cages or treatments no longer collapse. Same fix
  class as Round 1 1.5 / 1.8.
- **`tgs_extrapolate()` reports the actual count of extrapolated
  subjects** (B.1). Previously
  `length(unique(df$Extrapolated[df$Extrapolated]))` always evaluated
  to 0 or 1.

### Changed — Zero-handling canonicalisation
- **`analyze_growth_rate()` and `repeated_measures_anova()` now use the
  canonical `log(x); x[x<=0] <- min(positive)/2` zero-handling pattern**
  (G.8, J.10), matching `tumor_growth_statistics()` and
  `bayesian_tumor_growth()`. The previous `log1p()` / `log(x + 1)`
  patterns introduced a fixed +1 mm^3 bias on the small early-day
  volumes that matter most.

### Changed — TWM / safety scoring
- **`therapeutic_window_metric()` clamps `TGI < 0` to 0** (J.13). A
  treatment that *accelerated* tumour growth (negative TGI) and caused
  weight loss previously earned a *positive* TWM via `abs(TGI)` — the
  worst case the metric is supposed to flag. Now scores 0.
- **`bayesian_therapeutic_window()` renders the exact TWM = 1 piecewise
  isoline** (J.2). The single-line `geom_abline()` approximation is
  replaced with a four-corner `geom_path()` matching the true
  horizontal-then-linear shape.
- **Independence-assumption caveat** documented in `@section` (J.1):
  the draw-pairing across the two independently-fitted TG/BW posteriors
  ignores within-animal correlation between efficacy and toxicity, so
  the TWM CrI can be too wide or too narrow depending on the sign of
  that correlation.

### Changed — Power / synergy / dose-response
- **`apriori_power_simulation()` `baseline_sd` is no longer a ghost
  parameter** (J.4). It's now converted to a log-scale SD via the
  first-order delta method and added as a per-mouse jitter on
  `log(baseline_volume)`. Setting `baseline_sd = 0` reproduces the
  previous deterministic behaviour.
- **`analyze_drug_synergy()` / `bayesian_synergy()` /
  `bayesian_synergy_over_time()` share `synergy_bliss_expected()` and
  `synergy_loewe_ci()` helpers** (I.1) in `R/utils_synergy.R`. All three
  formulas are scalar/vector polymorphic so a single implementation
  serves point-estimate and posterior-draw call sites.
- **`plot_combination_index()` annotation positions use additive
  offsets** (J.3). Round 1 3.9 fixed `plot_synergy_trend()` for studies
  that don't start at day 0; this finishes the pair.

### Changed — Documentation
- **`apriori_power_analysis()` clarifies effect-size scale** (E.5):
  Cohen's d is on the *modelling scale* (log-volume by default), not
  on raw volume. Adds a worked example of converting log-scale d to
  approximate fold-difference.
- **`bayesian_dose_response()` documents the data-aware EC50 prior**
  (G.9): the prior is centred on `log(median(non_zero_doses))` so it
  stays sensible regardless of dose units.
- **`total_benefit_area()` `lambda` parameter** documents the
  unit-mismatch between TGI-point-days and weight-loss-point-days, and
  the clinically arbitrary equivalence at the `lambda = 1` default
  (J.16).
- **`therapeutic_window_metric()` `noise_floor` default** of 1.0 % is
  now explicitly an experimentally pragmatic threshold for numerical
  stability with no formal clinical basis (I.2).

### Fixed — Utility hygiene
- **`calculate_volume()` `formula` argument is `match.arg`'d** (J.19).
  Unknown values (e.g. the typo `"ellipsoid_3axes"`) previously fell
  through a default-catch branch that silently computed the ellipsoid
  volume. Now fails loudly.
- **`calculate_dates()` `in_place = TRUE` is deprecated** (J.20). The
  `parent.frame()` + `assign()` mechanism silently failed when called
  from inside another function. Matches the calculate_volume()
  deprecation from Round 1 3.3.
- **Removed unused `my_data` example dataset** (J.21). Template
  scaffolding unrelated to the package's purpose; the two roxygen
  examples that referenced it now point at `master_synthetic_data`.
- **`total_benefit_area()` `is.finite()` guard** catches both NaN and
  ±Inf TGI values, not just NaN (J.15).

### Fixed — Tests
- **Stale Bayesian TG / BW / Survival tests updated to current API**
  (K.1): `model_type_used = "bayes_tg"` (not `"bayes"`), CrI columns
  use `Lower_CrI`/`Upper_CrI` (not `Lower_CL`). Tests previously would
  have failed whenever brms was installed; CI skips masked the
  staleness.
- **Bayesian convergence assertions tightened** (K.6): `Rhat <= 1.01`
  (Vehtari 2021) instead of the legacy `< 1.1`, plus new `Bulk_ESS`
  and `Tail_ESS` ≥ 400 assertions across all four Bayesian test files.

### Open — deferred to follow-up sessions
- G.6: extract `bs_fit_synergy_model()` helper to dedupe the
  ~300 LOC shared between `bayesian_synergy()` and
  `bayesian_synergy_over_time()`.
- J.5 / J.6 / J.7: multi-group support, random-slope option, and
  null-distribution / type-I calibration in `bayesian_power_analysis()`.
- J.8: decide whether to wire the analysis functions into the `me_result`
  S3 class (currently defined but unused by main analysis functions)
  or delete the class entirely.
- K.2 / K.3: replace defensive `if (!is.na(col))` masking + blanket
  `suppressWarnings()` patterns in the test suite.
- K.4: per-function parameter-sensitivity tests (the missing safety net
  that would have caught Round 1 1.1, A.3, J.11).
- D.1 / D.2 / D.3: file-size refactors (1000+ LOC `tumor_growth_statistics.R`,
  `bayesian_synergy.R`, `bayesian_body_weight.R`); param-group config
  helpers for 20+ arg signatures; separating ggplot generation from
  statistical computation.
- E.1: `cmdstanr` backend option across all Bayesian functions.
- E.3: per-animal posterior growth rates drawn from the brms model itself
  instead of via OLS on log-volumes.
- E.4: bootstrap CIs for AUC treatment effects.
- E.6: posterior predictive interval coverage check.

## [0.4.4] - 2026-05-30

### Added
- **GAM model option for tumor growth, body weight, and Bayesian tumor growth.**
  Replaces the previous mechanism of fitting higher-order polynomials in time:
  - `tumor_growth_statistics()` — new `model_type = "gam"` choice. Fits via
    `gamm4` (lme4 random effects + mgcv smoothers) with a group-specific
    smoother on Day: `y ~ Treatment + s(Day, by = Treatment, k)`. Smoother
    basis dimension is auto-chosen from the number of unique time points
    (clamped to `[3, 10]`). Returns the same result-list shape as the LME4
    path — `treatment_effects` (at mean day), `treatment_effects_over_time`
    (at the five study-day quantiles), `pairwise_comparisons` (smooth-vs-
    smooth differences at quantile days, pairwise vs the reference group),
    `anova` (mgcv smooth-term significance), and a `diagnostics` block
    including `k_check` (basis adequacy) and `deviance_explained`.
  - `bayesian_tumor_growth()` — new `model_type = c("lmm", "gam")` argument
    (default `"lmm"` preserves prior behaviour). When `"gam"`, brms fits
    `y ~ Treatment + s(Day, by = Treatment, k)` with the same random-effects
    spec. The returned `model_type_used` is `"bayes_tg_gam"`.
  - `analyze_body_weight()` — new `model_type = c("lmm", "gam")` argument.
    GAM path uses `gamm4` with `(1 | Cage) + (1 | ID)` random effects when a
    cage column is supplied.
- `R/tgs_gam.R` — new internal helpers shared across these paths:
  `tgs_fit_gamm4_model()`, `tgs_gam_treatment_effects()`, `tgs_gam_emm_time()`,
  `tgs_gam_pairwise()`, `tgs_gam_anova_table()`, `tgs_gam_diagnostics()`.

### Removed
- **`polynomial_degree` argument** removed from `tumor_growth_statistics()`
  entirely. Higher-order polynomial-in-time fits were a workaround for
  non-linear growth; `model_type = "gam"` is the principled replacement and
  extrapolates more honestly. Existing callers that previously passed
  `polynomial_degree = 1` are unaffected (linear time is still the default
  LME4 behaviour). Callers passing `polynomial_degree > 1` should migrate
  to `model_type = "gam"`.

### Dependencies
- `gamm4 (>= 0.2-6)` and `mgcv (>= 1.8-40)` added to `Suggests`. Required
  only when `model_type = "gam"` is requested.

## [0.4.3] - 2026-05-20

### Added
- `R/utils_bayes.R` — new internal module centralising shared Bayesian helpers
  (B2.1–B2.4, B4.4):
  - `bayes_backtransform(x, transform)` — single back-transform helper replacing
    three identical `bt()` closures in `bayesian_body_weight`, `bayesian_synergy`,
    and `bayesian_therapeutic_window`.
  - `make_mcmc_diagnostics(posterior_summary_df)` — standardised MCMC diagnostic
    data frame builder (Rhat, Bulk_ESS, Tail_ESS, Converged); replaces duplicated
    inline construction in five functions.
  - `bayes_prior_params(prior_strength)` — centralised prior-hyperparameter lookup
    (`b_sd`, `exp_rate`) replacing five independent `switch()` blocks.
  - `setup_cage_column(df, cage_column)` — cage placeholder setup (returns
    `list(df, cage_column, no_cage_mode)`); replaces duplicated inline logic in
    four functions.
  - `build_posterior_summary(model)` — standardised `summary(model)$fixed`
    extractor with `Lower_95_CrI`/`Upper_95_CrI` column renaming.
  - `bayes_prior_posterior_plot(model, treatment_column)` — moved from
    `bayesian_tumor_growth.R`; prior vs posterior density overlay shared by all
    Bayesian functions.
- `bayesian_power_analysis()` — simulation-based Bayesian a priori power analysis
  (B6.1). Estimates Bayesian power (fraction of simulated experiments where
  `P(β_trt:Day < -δ | data) > target_prob`) across a grid of sample sizes.
  Uses `brms::update()` to reuse compiled Stan programs across simulations.
  Returns `power_table`, `power_curve_data`, `params`, and `power_curve_plot`.
- `bayesian_twm_from_data()` — single-call convenience wrapper for the
  Therapeutic Window Metric (B6.2). Internally fits `bayesian_tumor_growth()`
  and `bayesian_body_weight()` then passes results to
  `bayesian_therapeutic_window()`. Returns the full TWM result list plus
  `tg_result` and `bw_result` sub-model outputs.
- `bayesian_synergy_over_time()` — time-series extension of `bayesian_synergy()`
  (B6.3). Fits the same `Treatment × Day` brms model then evaluates draw-wise
  Bliss excess and Loewe CI at every study day via a single
  `posterior_epred()` call on the full day-by-group grid. Returns
  `synergy_by_day`, `tgi_by_day`, `peak_bliss_day`, `peak_loewe_day`, and
  `synergy_time_plot` (faceted ribbon plot).

### Fixed
- **B1.1** `model_type_used` in `bayesian_tumor_growth()` changed from `"bayes"`
  to `"bayes_tg"` for consistency with `"bayes_bw"`, `"bayes_survival"`, etc.
- **B1.2** `prior_strength` default in `bayesian_body_weight()` aligned to
  `"skeptical"` (was `"weakly_informative"`).
- **B1.3** `"informative"` prior preset added to `bayesian_dose_response()`.
- **B1.4** `Lower_CL`/`Upper_CL` renamed to `Lower_CrI`/`Upper_CrI` throughout
  all Bayesian function outputs (`bayesian_tumor_growth`, `bayesian_body_weight`,
  `bayesian_survival`). "CL" (confidence limit) is frequentist terminology;
  "CrI" (credible interval) is correct for Bayesian posteriors.
- **B1.5** `include_frailty` parameter in `bayesian_survival()` renamed to
  `include_cage_effect` for consistency with all other Bayesian functions.
- **B1.6** Intercept prior width in `bayesian_synergy()` corrected from
  `b_sd * 2.0` to `b_sd * 2.5` to match all other Bayesian functions.
- **B1.7** `set_prior()` in `bayesian_synergy()` replaced with `prior_string()`
  (matching the brms API used everywhere else).
- **B3.1** Loewe floor in `bayesian_synergy()` changed from a fixed `1e-6` to a
  data-relative `max(max(FE_combo) * 1e-4, 1e-4)`. `Floor_Applied` flag added to
  `loewe_summary`.
- **B3.2** `bayesian_synergy()` MCMC diagnostics now include Bulk_ESS and
  Tail_ESS (previously missing; only Rhat was reported via `neff_ratio`).
- **B3.3** All-zero/negative volume guard added before log transform in
  `bayesian_tumor_growth()`, `bayesian_body_weight()`, and `bayesian_synergy()`.
  Stops with an informative error instead of silently producing `log(Inf)`.
- **B3.4** TWM group-name intersection in `bayesian_therapeutic_window()`
  normalised with `trimws()` to prevent mismatches from leading/trailing
  whitespace.
- **B3.5** `bliss_summary` rounding standardised to 3 dp throughout
  `bayesian_synergy()` (was inconsistently 3 vs 4 dp).
- **B4.1** `@param reference_group` in `bayesian_tumor_growth()` now documents
  the alphabetical auto-detection strategy.
- **B4.2** `@return` for `bayesian_body_weight()` now documents that weight-loss
  percentages use the earliest/latest day in the model data and are
  population-level predictions.
- **B4.3** `@section Assumptions and Limitations:` added to `bayesian_synergy()`
  documenting the Bliss ceiling effect and Loewe linear-dose approximation.
- **B5.1** `bayesian_body_weight()` endpoint weight-loss computation reduced from
  three `posterior_epred()` calls to two by batching first-day and last-day
  prediction grids into a single call.

## [0.4.2] - 2026-05-20

### Added
- `bayesian_synergy()` — new exported function for Bayesian drug combination synergy analysis with full posterior uncertainty quantification. Fits a single Bayesian linear mixed-effects model (Treatment × Day) on all four groups (control, drug A, drug B, combination) using `brms`, then propagates posterior uncertainty through both Bliss Independence and Loewe Combination Index metrics via draw-wise arithmetic on `posterior_epred` samples. Key features:
  - `tgi_summary`: per-group posterior median TGI with 95 % CrI at the endpoint day.
  - `bliss_summary`: posterior distribution of Bliss excess (Δ = observed FE_combo − Bliss expected FE); `P_Synergy = P(Δ > 0)` directly interpretable as the probability that the combination exceeds Bliss-independence additivity. Includes `Expected_FE_Median` and `Observed_FE_Median` for direct comparison.
  - `loewe_summary`: posterior distribution of Loewe CI (single-dose approximation: CI = min(FE_A + FE_B, 1) / max(FE_combo, ε)); `P_Synergy = P(CI < 1)`; `Interpretation` string ("Synergistic", "Additive", or "Antagonistic") based on the posterior-median CI.
  - `synergy_table`: combined six-row summary (four observed groups + Bliss-expected + Loewe-expected) with posterior median volumes, TGI %, and 95 % CrI.
  - `synergy_plot`: bar chart of observed TGI per group with 95 % CrI error bars; dashed blue line = Bliss expected TGI; dotted red line = Loewe expected TGI.
  - `posterior_dist_plot`: side-by-side density overlays of Bliss excess and Loewe CI draw distributions with reference lines at 0 / 1 respectively and P(synergy) annotation.
  - Same prior-strength presets, transform options, and cage random-intercept support as `bayesian_tumor_growth()`. Returns `model_type_used = "bayes_synergy"`, `transform_used`, `posterior_summary`, and `mcmc_diagnostics`.
- Tests for `bayesian_synergy()` in `tests/testthat/test-bayesian_synergy.R` (22 tests): return structure, `model_type_used`, `transform_used`, `brmsfit` class, `tgi_summary` row count and columns, control TGI near zero, treated groups positive TGI, `bliss_summary` fields, Bliss P_Synergy ∈ [0,1], CrI brackets median, `loewe_summary` fields, Loewe CI positive and finite, Loewe P_Synergy ∈ [0,1], Interpretation string, `synergy_table` row count and Type column, MCMC diagnostics, summary metadata, `synergy_plot`/`posterior_dist_plot` ggplot class, input-validation errors, `return_model = FALSE`, `plots = FALSE`.

## [0.4.1] - 2026-05-20

### Added
- `bayesian_therapeutic_window()` — new exported function that propagates full posterior uncertainty through the Therapeutic Window Metric (TWM = TGI / |weight-loss %|) via draw-wise arithmetic on posterior predictive samples from `bayesian_tumor_growth()` and `bayesian_body_weight()` results. Key features:
  - Accepts `tg_result` (from `bayesian_tumor_growth(return_model = TRUE)`) and `bw_result` (from `bayesian_body_weight(return_model = TRUE)`); validates that both contain a `brmsfit` object.
  - Calls `brms::posterior_epred(..., re_formula = NA)` on each model for population-level predictions, back-transforms from the model scale using each model's `transform_used` field (`log` → `exp`, `sqrt` → `x^2`, otherwise identity).
  - TGI per draw: `1 - V_trt^(d) / V_ctrl^(d)` using the posterior predictive volume at the endpoint day. Weight-loss % per draw: `(W_last^(d) - W_first^(d)) / W_first^(d) × 100`.
  - `noise_floor` (default 1 %) clamps the TWM denominator so that near-zero weight-loss values do not inflate the metric to infinity: `TWM^(d) = TGI^(d) / max(|WL%^(d)|, noise_floor) / 100`.
  - Draws from the two independently fitted models are aligned draw-by-draw (using the minimum draw count when chains differ), yielding a proper posterior distribution of TWM with a direct probability interpretation.
  - `twm_table`: one row per treated group with `TWM_Median`, `TWM_Lower` (2.5 % CrI), `TWM_Upper` (97.5 % CrI), `TGI_Median`, `WL_Pct_Median`, `N_Draws`.
  - `tgi_summary` and `wl_summary`: per-group posterior medians and 95 % CrI for TGI and weight-loss % respectively, including the reference group.
  - `twm_plot`: forest plot of TWM ± 95 % CrI per treated group; vertical dashed line at TWM = 1 (break-even efficacy-safety boundary).
  - `tgi_wl_plot`: scatter of posterior-median TGI vs weight-loss % per group with the TWM = 1 isoline (dotted red) and the noise-floor vertical dashed reference.
  - Returns `model_type_used = "bayes_twm"`.
- `make_tg_for_twm()` test fixture added to `tests/testthat/test-bayesian_therapeutic_window.R`: 2 groups × 5 mice × 4 time-points (days 0, 7, 14, 21); Control log_slope = 0.12 (fast growth), TreatmentA log_slope = 0.03 (strongly inhibited), yielding positive TGI > 0 for TreatmentA. Combined with `make_bw_simple()` for weight-loss data.
- Tests for `bayesian_therapeutic_window()` in `tests/testthat/test-bayesian_therapeutic_window.R` (18 tests): return structure, `model_type_used`, `twm_table` columns and row count, exclusion of reference group, `TWM_Median` finiteness, positive `TGI_Median`, CrI brackets median, `N_Draws` positive integer, `tgi_summary` and `wl_summary` row count and columns, control TGI near zero, TreatmentA negative weight loss, summary metadata, `twm_plot`/`tgi_wl_plot` ggplot class, input-validation errors (NULL model, invalid reference group), and `plots = FALSE` returns NULL plots.

## [0.4.0] - 2026-05-19

### Added
- `bayesian_dose_response()` — new exported function for Bayesian Hill/Emax dose-response modelling via `brms`. Fits the nonlinear inhibition model TGI = Emax / (1 + (EC50/Dose)^Hill) to per-mouse Tumour Growth Inhibition values computed relative to the vehicle control mean at the endpoint day. Key features:
  - Log/logit reparameterisation ensures positivity constraints without hard bounds: Emax = inv_logit(logEmax) ∈ (0,1), EC50 = exp(logEC50) > 0, Hill = exp(logHill) > 0. The model is fitted on treated animals only (Dose > 0); the reference group defines TGI = 0 at Dose = 0 by construction.
  - Data-adaptive EC50 prior centred at the log geometric mean of the observed non-zero doses, so the prior is automatically reasonable across different dose scales.
  - Prior-strength presets: `"skeptical"` (default; narrow priors centred at Emax ≈ 0.82, Hill = 1, EC50 at geometric mean dose), `"weakly_informative"`, `"diffuse"`, and `"manual"` (supply `prior_emax`, `prior_ec50`, `prior_hill`, `prior_sigma` directly as brms prior strings on the log/logit scale).
  - `dr_parameters` table: EC50, Emax, and Hill back-transformed to interpretable scale with posterior median and 95 % CrI.
  - `dose_response_summary`: per-dose observed TGI mean/SD alongside posterior-predicted median and 95 % CrI.
  - `dose_response_curve_plot`: posterior median ± 95 % CrI ribbon over a dense dose grid with observed points; vertical red dashed line at the posterior median EC50 and horizontal reference at TGI = 0.5.
  - `prior_posterior_plot`, `pp_check_plot`, `mcmc_trace_plot` all returned when `plots = TRUE`.
  - Returns `model_type_used = "bayes_dr"`, `tgi_data` (analysis data frame), and `control_mean_volume`.
- Tests for `bayesian_dose_response()` in `tests/testthat/test-bayesian_dose_response.R` (17 tests): return structure, `model_type_used`, `brmsfit` class, EC50/Emax/Hill presence and biological validity (Emax ∈ (0,1), EC50 > 0, Hill > 0, CI brackets median), dose-response summary columns and row count, monotone observed TGI with dose, `tgi_data` content, `control_mean_volume` finiteness, MCMC diagnostics, summary metadata, input-validation errors, `return_model = FALSE`, and `dose_response_curve_plot` ggplot class.

## [0.3.9] - 2026-05-19

### Added
- `bayesian_body_weight()` — new exported function for Bayesian linear mixed-effects analysis of longitudinal body weight data using `brms`. Mirrors the `analyze_body_weight()` API with Bayesian-specific additions:
  - Default `transform = "none"` (body weight is approximately normal; `"log"` and `"sqrt"` also supported).
  - Optional tumor weight subtraction: `adjust_tumor_weight = TRUE` subtracts `Volume / 1000 × tumor_density` from gross body weight before modelling.
  - `weight_loss_summary` — per-group posterior percentage weight change from the first to last study day (median + 95 % CrI), computed via `brms::posterior_epred(..., re_formula = NA)` and back-transformed to the original weight scale.
  - `weight_trajectory_plot` — population-level posterior median ± 95 % CrI ribbon over the full study timeline with observed data points overlaid per treatment group.
  - Same prior-strength presets as `bayesian_tumor_growth()` (default `"weakly_informative"`), cage random-intercept support (`include_cage_effect`), `prior_posterior_plot`, `residuals_plot`, `pp_check_plot`, `posterior_dist_plot`, `credible_intervals_plot`, and `mcmc_trace_plot`.
  - Returns `model_type_used = "bayes_bw"` and `weight_data` (prepared analysis data frame, analogous to `analyze_body_weight()$weight_data`).
- `make_bw_simple()` test fixture added to `tests/testthat/helper-fixtures.R`: 2 groups × 5 mice × 5 time-points (days 0, 7, 14, 21, 28); Control stable at 22 g, TreatmentA losing −0.08 g/day (≈−10 % by day 28).
- Tests for `bayesian_body_weight()` in `tests/testthat/test-bayesian_body_weight.R` (15 tests): return structure, `model_type_used`, transform, `brmsfit` class, treatment-effects columns, reference-group labelling, MCMC diagnostics, `weight_loss_summary` columns and sign-check for the treated group, `weight_data` row count, summary metadata, input-validation errors, `return_model = FALSE`, and `weight_trajectory_plot` ggplot class.

## [0.3.8] - 2026-05-19

### Added
- `bayesian_survival()` — new exported function for Bayesian parametric survival / accelerated-failure-time (AFT) analysis using `brms`. Key features:
  - Families: `"weibull"` (default), `"lognormal"`, `"exponential"`, `"gamma"` — all fitted in AFT parameterisation.
  - Effect metric: Time Ratio (TR = exp(coef)); for Weibull and exponential, a Hazard Ratio (HR = TR^(−shape)) is also computed draw-wise from the joint posterior and summarised as a posterior median.
  - Frailty model: optional cage-level random intercept (`include_frailty = TRUE`) when `cage_column` is supplied, modelling inter-cage heterogeneity in baseline survival.
  - `treatment_effects` table schema is compatible with `survival_statistics()`: columns `Group`, `Time_Ratio`, `Lower_CL`, `Upper_CL`, `HR`, `Median_Survival`, `Events`, `Total`, `Event_Rate`, `Note`.
  - Censoring: automatically handles the brms censoring convention inversion (`event = 1` → `brms_cens = 0`; censored = 0 → `brms_cens = 1`).
  - Prior-strength presets (`"skeptical"` default through `"diffuse"`) with auxiliary-class priors (`"shape"` for Weibull/gamma, `"sigma"` for lognormal, none for exponential); manual prior specification via `prior_b`, `prior_intercept`, `prior_sd`, `prior_aux`.
  - `sample_prior = "yes"` enables `prior_posterior_plot` (grey prior vs blue posterior density overlay for each treatment coefficient).
  - Plots: `pp_check_plot`, `posterior_dist_plot`, `prior_posterior_plot`, `mcmc_trace_plot`, `survival_curve_plot` (200-draw posterior credible bands with KM overlay).
  - Returns `model_type_used = "bayes_survival"`, `family_used`, `frailty_used`, `survival_data` (standardised analysis data frame).
- Tests for `bayesian_survival()` in `tests/testthat/test-bayesian_survival.R` (13 tests plus 2 standalone): return structure, `model_type_used`, family, treatment-effects columns, reference TR = 1 and HR = 1, non-reference TR < 1 and Upper_CL < 1, event counts, positive-finite median survival, posterior_summary Rhat, MCMC diagnostics Converged logical, survival_data row count, missing-column error, invalid reference-group error, summary metadata, lognormal HR = NA, frailty_used = FALSE without cage column.

## [0.3.7] - 2026-05-19

### Added
- `bayesian_tumor_growth()` — cage random-intercept modelling via new `include_cage_effect` parameter (default `TRUE`). When a `cage_column` is supplied and `include_cage_effect = TRUE`, the random-effects structure is `(1|cage/ID)` for intercept-only or `(Day|ID) + (1|cage)` for random slopes, capturing between-cage heterogeneity. Set `include_cage_effect = FALSE` to use `cage_column` solely for composite mouse-key construction without modelling it.
- `bayesian_tumor_growth()` — `"skeptical"` prior preset added and set as the new default (`b ~ N(0, 0.25)`, `sd/σ ~ Exponential(2)`). Expresses the scientifically motivated belief that treatment effects are small and requires stronger evidence to support large posterior differences. Previous default `"weakly_informative"` remains available.
- `bayesian_tumor_growth()` — `"manual"` prior-strength option: supply `prior_b`, `prior_intercept`, `prior_sd`, and `prior_sigma` as brms prior strings for full control over the prior specification.
- `bayesian_tumor_growth()` — `prior_posterior_plot` in the return list: overlaid density plot of prior (grey) and posterior (blue) for each treatment-effect coefficient, with a dashed zero-effect reference line. Produced by fitting with `sample_prior = "yes"` and calling the new internal helper `bayes_prior_posterior_plot()`.
- `bayesian_tumor_growth()` — `residuals_plot` in the return list: posterior-mean residuals vs study day, faceted by treatment group with a loess smoother. Systematic curvature flags violations of the log-linear time assumption.
- Internal helper `bayes_prior_posterior_plot(model, treatment_column)` defined at the bottom of `R/bayesian_tumor_growth.R` (`@noRd`); shared by `bayesian_survival()` and `bayesian_body_weight()`.
- `summary$model_specification` now includes `random_effects` (the RE formula term) and `cage_effect_modelled` (logical).

## [0.3.6] - 2026-05-14

### Added
- `bayesian_tumor_growth()` — new exported function for Bayesian linear mixed-effects analysis of tumor growth data using `brms` (Stan backend). Accepts the same data format and column arguments as `tumor_growth_statistics()` and returns a compatible result structure (`treatment_effects`, `pairwise_comparisons`, `growth_rates`, `data_summary`) alongside Bayesian-specific outputs: `posterior_summary` (fixed-effect parameters with 95 % credible intervals, Rhat, ESS), `mcmc_diagnostics` (per-parameter Rhat, Bulk_ESS, Tail_ESS, Converged flag), `pp_check_plot` (posterior predictive density overlay), `posterior_dist_plot` (mcmc_areas for treatment parameters), `mcmc_trace_plot`, and `credible_intervals_plot` (forest plot of credible intervals). Three prior-strength presets: `"weakly_informative"` (default: b ~ N(0,1), σ ~ Exp(1)), `"informative"` (b ~ N(0,0.5)), `"diffuse"` (b ~ N(0,2.5)). Supports `log`, `sqrt`, and `none` volume transformations and both `intercept_only` and `slope` random-effects specifications. Requires `brms (>= 2.19)` and `bayesplot (>= 1.10)` (both in `Suggests`).
- `brms (>= 2.19)` and `bayesplot (>= 1.10)` added to `Suggests` in DESCRIPTION.
- Tests for `bayesian_tumor_growth()` in `tests/testthat/test-bayesian_tumor_growth.R`: return-structure coverage, column-name compatibility with the lme4 path, Rhat convergence check, `return_model = FALSE` path, and graceful error when `brms` is absent. All tests are skipped when `brms` is not installed.

## [0.3.5] - 2026-05-14

### Fixed
- `apriori_power_simulation()` — data are now generated on the **log scale** (`log(V) = log(baseline) + b0 + (rate + b1)*t + ε`; volumes exponentiated) and the LMM is fitted as `log(Volume) ~ Treatment * Day + (Day | ID)`, matching `tumor_growth_statistics()`. The previous linear data-generating model produced anti-conservative power estimates when the fitted model uses log-transformation. Function argument defaults updated to log-scale values: `control_growth_rate = 0.15`, `treatment_effect = 0.10`, `random_intercept_sd = 0.20`, `random_slope_sd = 0.05`, `residual_sd = 0.10`.
- `apriori_power_analysis()` — the Cohen's d → f conversion (`f = d / sqrt(2)`) used for ANOVA power (k ≥ 3 groups) is now fully documented: it assumes two extreme groups and overestimates f (and therefore power) when all treated groups are uniformly reduced vs. control. A `method_note` field is returned when `n_groups >= 3` to surface this at runtime.
- `tumor_auc_analysis()` — the `last_observation` (LOCF) AUC method was dimensionally incoherent: it returned `last_volume` (mm³) added to `extrapolated_value` (mm³·day). Fixed to compute the trapezoidal AUC for the observed period first, then add the LOCF extension (time gap × last volume) as a properly dimensioned mm³·day area.
- `survival_statistics()` — in the logrank fallback path (zero-event groups), the omnibus chi-squared p-value was assigned to every non-reference group. Replaced with per-pair log-rank tests (`survdiff()` restricted to each treatment vs. reference, df = 1) so each group receives its own p-value.
- `therapeutic_window_metric()` — TWM denominator changed from the single worst-case mouse in each group (`FUN = max`) to the group mean of per-mouse maximum weight loss (`FUN = mean`), making the metric less sensitive to outliers. Column renamed `Max_Pct_Weight_Loss` → `Mean_Pct_Weight_Loss`.
- `tumor_growth_statistics()` — the lme4 path now additionally computes estimated marginal means (EMMs) at five quintile study days (min, Q1, median, Q3, max) via `emmeans::emmeans()`, returned as `treatment_effects_over_time`. Marginalising at a single mean time point (the existing `treatment_effects`) discards the Treatment × Day interaction that is the primary analysis target.
- `dose_response_statistics()` — AIC and BIC from `stats::lm` and `drc::drm` are stored with a warning comment and an `aic_comparison_note` return field: the two likelihoods use different parameterisations and their information criteria are not directly comparable for model selection.
- `analyze_drug_synergy()`, `analyze_drug_synergy_over_time()` — added `@section Assumptions and Limitations:` documenting the Bliss ceiling effect (individual TGI > 50% makes synergy detection nearly impossible) and the Loewe single-dose linear approximation limitation.

## [0.3.4] - 2026-05-14

### Removed
- `post_power_analysis()` — eliminated entirely. Post-hoc power computed from observed effect sizes is uninformative: it is a 1-to-1 monotone function of the p-value and provides no information beyond it (Hoenig & Heisey, 2001). All power and sample-size questions should be answered prospectively with `apriori_power_analysis()` or `apriori_power_simulation()`. The `export(post_power_analysis)` entry has been removed from `NAMESPACE`.

### Fixed
- `body_weight_auc()`, `efficacy_toxicity_bivariate()`, `total_benefit_area()` — removed local `trap_auc()` definitions; all three now call the shared `calculate_auc()` from `utils_auc.R`. Identical implementations had drifted into three separate files.
- `apriori_power_simulation()` — likelihood-ratio test (LRT via `lme4`) is now the preferred method for extracting a p-value from the fitted LMM, with Satterthwaite (`lmerTest`) as a fallback. Previously the branches were inverted: because `lme4` does not populate p-values in the coefficient table, the LRT path was almost never taken and Satterthwaite was always used.
- `analyze_drug_synergy_over_time()` — removed internal Bliss-validation recalculation block that duplicated logic already computed by `analyze_drug_synergy()`; the Bliss Expected TGI is now read directly from the per-timepoint summary. Annotation x-coordinates in the synergy-trend plot now use additive range-based offsets instead of multiplicative offsets, which broke at `Time_Point = 0`. Row accumulation in the timepoint loop replaced with list-based pre-allocation.
- `survival_statistics()` — `print_results()` no longer re-derives median survival by refitting `survfit` internally; it now reads from the already-computed `results` data frame passed by the caller. The previous approach updated only a local copy, leaving `NA` values in the returned result list.
- `dose_response_statistics()` — `verbose` is now forwarded to `generate_summary_statistics()`, so message output is properly suppressed when `verbose = FALSE`. All `if (verbose)` guards standardised to `if (isTRUE(verbose))`.
- `survival_statistics()`, `tumor_growth_statistics()` — all `if (verbose)` guards standardised to `if (isTRUE(verbose))`.
- `tumor_auc_analysis()` — removed dead `exists("plot_auc", mode = "function")` guard and its unreachable fallback branch; `plot_auc()` is always available via the package namespace.

## [0.3.3] - 2026-05-12

### Added
- `apriori_power_analysis()` — analytic a priori power analysis for prospective sample-size planning. Supports two-sample t-test (two groups) and one-way ANOVA via `pwr::pwr.anova.test` (≥3 groups, with non-central F fallback). Accepts Cohen's d directly or a raw mean difference + pooled SD. Two modes: `"find_n"` (required N per group for a target power × alpha grid) and `"find_power"` (achieved power at a specified N). Optionally generates a variability-sensitivity table showing how required N changes as the assumed SD is perturbed by ±20% and ±40%.
- `apriori_power_simulation()` — LMM-based a priori power analysis via Monte Carlo. Simulates longitudinal tumour-growth data with per-mouse random intercepts and slopes, fits `Volume ~ Treatment * Day + (Day|ID)` via `lme4::lmer`, and uses a likelihood-ratio test to determine significance. Power is the proportion of simulations where the Treatment × Day interaction is significant. Supports a `progress_fn` callback for Shiny integration.

## [0.3.2] - 2026-05-05

### Removed
- `efficacy_toxicity_bivariate()` — Log Cell Kill (`log_cell_kill`) efficacy metric removed. The metric required exponential control-group tumor growth and reliable volume observations at a common target size, conditions that are rarely satisfied in practice. The `efficacy_metric` argument now accepts `"tgi"` or `"tumor_auc"` only; the control-group doubling-time computation and `ctrl_doubling_time` return-list element are also gone.

## [0.3.1] - 2026-05-04

### Fixed
- `body_weight_auc()` — now uses a composite `Treatment + ID` key when grouping observations per mouse. Previously, IDs shared across treatment groups (e.g. reused ear tags or cage labels) caused all mice to be attributed to the first treatment group encountered, so AUC results showed only the control group.
- `weight_loss_threshold()` — same composite-key fix applied to the per-mouse baseline computation, event detection, and KM strata. KM curves previously collapsed to a single stratum (control group) when IDs were not unique across treatments.

## [0.3.0] - 2026-04-20

### Added
- `analyze_body_weight()` — longitudinal mixed-effects modeling of body weight
  - Tumor weight adjustment (Volume × density / 1000)
  - Optional covariates: tumor volume, sex, initial mass
  - REML or ML estimation; auto-fallback from random slope+intercept to intercept-only on convergence failure
  - Returns fixed effects, random effects, emmeans, and model diagnostics
- `body_weight_auc()` — trapezoidal AUC of body weight change
  - Per-mouse AUC, % change from baseline, nadir weight analysis
  - Group summaries with pairwise comparisons (Welch t-tests)
- `weight_loss_threshold()` — time-to-threshold survival analysis
  - Kaplan-Meier + log-rank test for time to specified % weight loss
  - Optional Cox PH model; configurable baseline day and threshold
- `therapeutic_window_metric()` — TWM = TGI / MaxWeightLoss%
  - Noise floor: when weight loss ≤ threshold, safety score = TGI
  - Per-group ranking
- `efficacy_toxicity_bivariate()` — safety-efficacy data for bivariate plots
  - Per-mouse and per-group toxicity (max % weight loss) vs efficacy
  - Supports three efficacy metrics: Final TGI, Tumor AUC, Log-Cell Kill
  - Log-Cell Kill uses growth delay formula: LCK = (T − C) / (3.32 × Td)
- `total_benefit_area()` — integrated efficacy-toxicity benefit score
  - B = AUC_efficacy − λ × AUC_toxicity with adjustable λ
  - Per-group benefit ranking
- `weight_corrected_tgi()` — TGI excluding mice exceeding weight loss threshold
  - Compares corrected vs uncorrected TGI per group
  - Reports excluded mouse counts and identities

## [0.2.1] - 2026-04-17

### Changed
- Replaced simplified arithmetic mean synergy model with proper Loewe Additivity (Berenbaum, 1989)
  - Expected fractional effect: `min(FE_A + FE_B, 1.0)` (was `(FE_A + FE_B) / 2`)
  - Combination Index: `(FE_A + FE_B) / FE_combo` (was `(FE_A + FE_B) / (2 * FE_combo)`)
  - CI thresholds: < 0.85 synergistic, 0.85–1.15 additive, > 1.15 antagonistic
- Renamed `analyze_drug_synergy()` output field `$additive_model` to `$loewe_additivity`
- Renamed `analyze_drug_synergy_over_time()` columns `Additive_Mean_Expected_TGI` / `Additive_Mean_Difference` to `Loewe_Expected_TGI` / `Loewe_Difference`
- Updated `synergy_metrics` data frame labels to reference Loewe Additivity

### Fixed
- Fixed Combination Index formula: numerator now uses capped Loewe expected FE `min(FE_A + FE_B, 1.0) / FE_combo` — previously the uncapped sum `(FE_A + FE_B) / FE_combo` inflated CI and falsely indicated antagonism when individual drug effects sum to > 1.0
