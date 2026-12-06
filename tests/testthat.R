library(testthat)
library(mouseExperiment)

# Under R CMD check without NOT_CRAN=true (as on CRAN), only the core runs: the
# analysis functions, their reference values and the data they read, in about a
# minute and a half. CRAN expects a whole check to take about 10 minutes. The
# other files (the dashboard, the downloadable R scripts, the review-round
# regression files and the Stan fits) take about eight minutes more. They run
# when NOT_CRAN is "true": in this package's CI and under devtools::test().
# A new test file runs on CRAN only once it is added here.
cran_core <- c(
  # Reference values and the analysis functions
  "r25-reference-values", "tumor_growth_statistics", "survival_statistics",
  "dose_response_statistics", "analyze_drug_synergy", "additional_functions",
  "auc_and_doubling_time", "endpoints", "r23-aft", "r23-dose-models",
  "r23-posterior", "r24-growth-delay", "r24-perm-arms", "r25-decisions",
  "r25-cage-rates", "r25-endpoint-cage", "r25-ec50-profile", "r25-statistics",
  "r25-minor-stats", "toxicity_functions", "necrotic_handling",
  "param_sensitivity", "power-survival-dunnett", "power-params",
  "firth_drc_warnings", "stan-eigen-clash", "result-classes", "plot_functions",
  # Reading and checking data
  "calculate_volume", "calculate_dates", "helpers_data", "master_dataset",
  "demo_data", "data-check", "prepare-study", "r25-data-in", "r25-excel-wide",
  "r24-data-template"
)

if (identical(tolower(Sys.getenv("NOT_CRAN")), "true")) {
  test_check("mouseExperiment")
} else {
  test_check("mouseExperiment", filter = paste0("^(", paste(cran_core, collapse = "|"), ")$"))
}
