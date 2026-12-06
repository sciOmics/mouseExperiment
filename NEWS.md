# mouseExperiment 1.0.0

Not yet released: the first release on CRAN. The full history of the
versions before it is in `CHANGELOG.md` on GitHub
(<https://github.com/sciOmics/mouseExperiment/blob/production/CHANGELOG.md>).

## What the package does

* **Data in.** `read_study_csv()` and `read_study_excel()` read a study as it
  was recorded, report what they decided, and refuse what they cannot read
  safely. `wide_to_long()` reshapes a sheet with a column per day,
  `calculate_volume()` computes volumes from calipers by six formulas,
  `study_days()` turns dates into study days, `check_study_data()` looks for
  problems before an analysis, and `data_template()` gives a template to start
  from.
* **Tumor growth.** `tumor_growth_statistics()` compares the arms' growth
  rates with a linear mixed model of log volume (cages as a random effect where
  they can be estimated), with Dunnett or Tukey adjustment, or compares the
  area under the curve. `trajectory_permutation_test()` is a randomization test
  that counts every animal equally. `growth_delay()` gives the time to a
  volume.
* **Survival.** `survival_statistics()` fits Kaplan-Meier curves and a Cox
  model, with Firth's penalized likelihood when an arm has no events, and
  permutation log-rank tests for small studies. `aft_survival()` fits
  accelerated failure time models. Both take `randomization_unit`; the earlier
  spelling, `randomisation_unit`, still works, with a warning.
* **Dose response and combinations.** `dose_response_statistics()` fits
  log-logistic curves and reports the EC50 only where the doses determine it.
  `analyze_drug_synergy()` and `analyze_drug_synergy_over_time()` test Bliss
  independence. `therapeutic_window_metric()` sets efficacy against toxicity.
* **Body weight.** `analyze_body_weight()` models body weight over time, and
  `weight_loss_threshold()` gives the time to a weight-loss limit.
* **Power.** `apriori_power_analysis()`, `apriori_power_simulation()` and
  `apriori_survival_power()`.
* **Bayesian models.** `bayesian_tumor_growth()` and `bayesian_survival()`
  fit the growth and survival models with 'brms' and 'Stan'; `plot_posterior()`
  and `posterior_hdi()` show the results.
* **The dashboard.** `run_dashboard()` runs every analysis in a 'shiny' app
  and writes an R script that repeats each run with the package.
