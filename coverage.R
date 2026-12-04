# Coverage baseline runner (CODE_REVIEW.md Round 2 K.10).
#
# Usage from package root:
#   Rscript coverage.R           # non-Bayesian surface (fast)
#   Rscript coverage.R --bayes   # include the Bayesian paths (slow: Stan compiles)
#   Rscript coverage.R --html    # also write HTML report (covr_report.html)
#
#   Rscript coverage.R --filter=REGEX   # only the matching test files
#
# Output is a `covr::package_coverage()` result with line-, branch-, and
# function-level coverage rolled up per file plus the overall total.
# The Bayesian test files (test-bayesian*) are left out by default because
# `brms::brm()` requires Stan compilation that won't fit in a quick coverage
# run. Use --bayes to run them too (slow).
#
# CI tip: piping the printed result through `grep "Coverage:"` gives a
# single-line summary suitable for a build status check.
#
# The 2026-06-02 caveat is resolved: the stale tests that blocked this script
# (`test-post_power_analysis.R`, and the `"log_cell_kill"` assertions in
# `test-toxicity_functions.R`) were removed or repaired in v0.5.0, so
# `covr::package_coverage()` now produces a summary.
#
# Read the Bayesian exclusion carefully. Those seven functions are the package's
# heaviest and most defect-prone surface -- CODE_REVIEW.md R3-L found two Critical
# bugs in them that had survived five releases -- so a headline number computed
# with them excluded flatters the package. Treat the figure this script prints as
# "coverage of the non-Bayesian surface", and run with --bayes (slow: every
# Stan model compiles) before making any claim about overall coverage.

stopifnot(requireNamespace("covr", quietly = TRUE))

args <- commandArgs(trailingOnly = TRUE)
want_html     <- "--html"  %in% args
# Bayesian coverage requires compiling every Stan model -- slow, but the only
# honest way to quote an overall figure. Off by default.
include_bayes <- "--bayes" %in% args
# --filter=REGEX limits the test files (as testthat's filter), e.g. to try
# the script on one file.
filter_arg <- sub("^--filter=", "", grep("^--filter=", args, value = TRUE))

# R25.45 (review 12.2): covr::file_coverage() sourced the R files and the
# tests into one environment. It stopped at the first failing test, and the
# roughly 55 test files that reach internals through asNamespace() /
# getNamespace("mouseExperiment") read the installed, uninstrumented package,
# so their lines counted as not covered. package_coverage(type = "none",
# code = ...) installs an instrumented copy and runs the tests against it,
# through testthat, which does not stop at a failure and loads the helpers.
test_dir <- normalizePath("tests/testthat")
filter <- if (length(filter_arg)) filter_arg else if (include_bayes) NULL else "^(?!bayesian)"
code <- sprintf(paste0(
  'Sys.setenv(NOT_CRAN = "true"); ',
  'testthat::test_dir(%s, package = "mouseExperiment", load_package = "installed", ',
  'stop_on_failure = FALSE, reporter = "summary"%s)'),
  deparse(test_dir),
  if (is.null(filter)) "" else sprintf(", filter = %s, perl = TRUE", deparse(filter)))

cov <- covr::package_coverage(".", type = "none", code = code, quiet = TRUE)

cat(sprintf("\n%s LINE COVERAGE: %.1f%%\n",
            if (include_bayes) "OVERALL" else "NON-BAYESIAN TESTS ONLY",
            covr::percent_coverage(cov)))
if (!include_bayes) {
  cat("NOTE: the bayesian_*.R files are measured but their tests were not run,\n",
      "      so their low figures are an artefact of this lane, not a finding.\n",
      "      Use --bayes for a number you can quote.\n", sep = "")
}
print(cov)

if (want_html) {
  out <- normalizePath("covr_report.html", mustWork = FALSE)
  covr::report(cov, file = out, browse = FALSE)
  message("Wrote HTML report: ", out)
}
