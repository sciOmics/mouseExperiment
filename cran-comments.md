## Submission

The first submission of mouseExperiment.

<!-- At submission: fill in the results of the checks below, and remove this note. -->

## Test environments

* Local: macOS (aarch64), R 4.5.2.
* GitHub Actions, `R CMD check --as-cran`: ubuntu-latest (R release and
  R-devel), macos-latest and windows-latest (R release).
* win-builder: R-devel.

## R CMD check results

0 errors | 0 warnings | 2 notes

* This is a new submission.
* Suggests or Enhances not in mainstream repositories: cmdstanr, available
  from the repository in `Additional_repositories`
  (https://stan-dev.r-universe.dev). cmdstanr is an optional second backend
  for the Bayesian models. The package uses it only when a user asks for it
  (`backend = "cmdstanr"`), after `requireNamespace()`; the default backend is
  rstan.

## Notes

* The examples that fit a Bayesian model (`bayesian_tumor_growth()`,
  `bayesian_survival()`, `plot_posterior()`) are in `if (interactive())`.
  Each compiles a 'Stan' model, which takes about 30 s and several GB of
  memory. `run_dashboard()` starts a 'shiny' app, so its example is
  interactive only as well.
* Under `R CMD check` without `NOT_CRAN=true`, `tests/testthat.R` runs the core
  of the tests (the analysis functions and their reference values), about
  1.5 minutes. The full suite, which also fits 'Stan' models and drives the
  dashboard, runs on GitHub Actions, where the whole check takes 45 to 60
  minutes.
