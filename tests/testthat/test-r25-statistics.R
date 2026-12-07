# Statistics (CODE_REVIEW.md Round 25, R25-C: R25.2, R25.6, R25.8,
# R25.18-R25.29).

.pkg <- tryCatch(getNamespace("mouseExperiment"), error = function(e) NULL)
skip_if(is.null(.pkg), "mouseExperiment namespace not loadable")
g <- function(nm) get(nm, envir = .pkg)
quiet <- function(expr) suppressWarnings(suppressMessages(expr))
warnings_of <- function(expr) {
  w <- character(0)
  val <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, conditionMessage(x))
    invokeRestart("muffleWarning")
  })
  list(value = val, warnings = w)
}

# ---- R25.2: a monotone likelihood goes to Firth -----------------------------

test_that("R25.2: one arm's events all before the other's: Firth, not p = 1", {
  d <- data.frame(ID = 1:18, Treatment = rep(c("Vehicle", "Drug"), each = 9),
                  Time = c(11:18, 18, 21:28, 35), Event = c(rep(1, 9), rep(1, 8), 0))
  s <- survival_statistics(d, time_column = "Time", event_column = "Event",
                           cage_column = NULL, reference_group = "Vehicle", verbose = FALSE)
  expect_identical(s$method_used, "coxphf")
  r <- s$results[s$results$Group == "Drug", ]
  expect_true(is.finite(r$CI_Upper))
  expect_lt(r$HR, 0.2)
  expect_lt(r$P_Value, 0.001)          # coxph gave 0.998
  expect_match(s$firth_reason, "monotone likelihood")
  # The detector itself.
  fit <- quiet(survival::coxph(survival::Surv(Time, Event) ~ Treatment, data = d))
  expect_true(g("cox_monotone")(fit, "Loglik converged before variable  1 ; coefficient may be infinite. "))
  ok <- survival::coxph(survival::Surv(Time, Event) ~ Treatment,
                        data = transform(d, Time = c(11:18, 18, 12, 14, 16, 21:26)))
  expect_false(g("cox_monotone")(ok, character(0)))
})

test_that("R25.2: ordinary data stay with Cox", {
  set.seed(4)
  d <- data.frame(ID = 1:20, Treatment = rep(c("Vehicle", "Drug"), each = 10),
                  Time = round(c(rexp(10, 1 / 15), rexp(10, 1 / 25))) + 1, Event = 1)
  s <- survival_statistics(d, time_column = "Time", event_column = "Event",
                           cage_column = NULL, reference_group = "Vehicle", verbose = FALSE)
  expect_identical(s$method_used, "cox")
  expect_null(s$firth_reason)
})

# ---- R25.8: doses in a log series ------------------------------------------

test_that("R25.8: doses 0, 0.5, 1, 10, 100, 1000 are labelled without scientific notation", {
  expect_identical(g("me_dose_label")(c(0, 0.5, 1, 10, 100, 1000)),
                   c("0", "0.5", "1", "10", "100", "1000"))
  set.seed(1)
  d <- expand.grid(ID = 1:5, Dose = c(0, 0.5, 1, 10, 100, 1000), Day = c(0, 7, 14))
  d$Treatment <- "Drug"
  d$ID <- paste(d$Dose, d$ID)
  d$Volume <- 100 * exp(d$Day * (0.12 - 0.02 * log10(d$Dose + 0.1)) + rnorm(nrow(d), 0, 0.1))
  r <- quiet(dose_response_statistics(d, dose_column = "Dose", verbose = FALSE))
  expect_false(is.null(r$tgi_table))
  expect_equal(r$tgi_table$TGI[r$tgi_table$Dose == 0], 0)
  expect_identical(nrow(r$tgi_table), 6L)
})

# ---- R25.18: AFT with a t reference -----------------------------------------

test_that("R25.18: AFT p-values and intervals use a t reference with events - arms df", {
  ev <- survival_events(master_synthetic_data, volume_column = "Volume",
                        volume_limit = 1000, cage_column = "Cage")
  r <- quiet(aft_survival(ev, reference_group = "Vehicle", distribution = "weibull",
                          return_model = TRUE))
  fit_arms <- unique(as.character(r$survival_data$Treatment[
    r$survival_data$Treatment %in% r$time_ratios$Treatment[r$time_ratios$Events > 0]]))
  n_ev <- sum(r$survival_data$Event[r$survival_data$Treatment %in% fit_arms] == 1)
  expect_identical(r$df, n_ev - length(fit_arms))
  co <- summary(r$model)$table
  i <- which(is.finite(r$time_ratios$P_Value))[1]
  term <- paste0("Treatment", r$time_ratios$Treatment[i])
  se <- co[term, "Std. Error"] * sqrt(n_ev / r$df)
  expect_equal(r$time_ratios$P_Value[i],
               2 * stats::pt(-abs(co[term, "Value"] / se), r$df), tolerance = 1e-10)
  expect_equal(r$time_ratios$Lower_CL[i],
               exp(co[term, "Value"] - stats::qt(0.975, r$df) * se), tolerance = 1e-10)
})

# ---- R25.19: growth-rate differences as the primary comparison --------------

test_that("R25.19: lme4 compares growth rates; volume at the mean day is kept beside", {
  tg <- quiet(tumor_growth_statistics(master_synthetic_data, reference_group = "Vehicle",
                                      cage_column = "Cage", plots = FALSE,
                                      p_adjust_method = "holm"))
  pw <- tg$pairwise_comparisons
  gr <- tg$growth_rate_estimates
  expect_identical(gr$Treatment[1], "Vehicle")
  row <- pw[pw$contrast == "Drug_A High - Vehicle", ]
  expect_equal(row$estimate, gr$Growth_Rate[gr$Treatment == "Drug_A High"] -
                 gr$Growth_Rate[gr$Treatment == "Vehicle"], tolerance = 1e-8)
  expect_equal(row$Growth_Inhibition_Pct,
               100 * (1 - gr$Growth_Rate[gr$Treatment == "Drug_A High"] /
                        gr$Growth_Rate[gr$Treatment == "Vehicle"]), tolerance = 1e-8)
  expect_lt(row$Growth_Inhibition_Lower, row$Growth_Inhibition_Pct)
  expect_match(tg$posthoc$method, "Growth-rate differences")
  lc <- tg$level_comparisons
  expect_equal(lc$Ratio, exp(lc$estimate))
  # The verified level contrast (-2.398 on the log scale) is now here.
  expect_equal(lc$estimate[lc$contrast == "Drug_A High - Vehicle"], -2.398, tolerance = 1e-3)
  expect_true(all(is.finite(lc$Day)))
})

test_that("R25.19: all-pairs comparisons give the inhibition with the reference on either side", {
  # emmeans orders an all-pairs contrast by factor level, so a reference that
  # sorts first ("Control") is on the left: "Control - Drug_A High". Those rows
  # had no inhibition (0.77.0), nor did an arm whose name has " - " in it.
  d <- master_synthetic_data
  d$Treatment[d$Treatment == "Vehicle"] <- "Control"
  d$Treatment[d$Treatment == "Drug_B"] <- "Drug_B - low"
  tg <- quiet(tumor_growth_statistics(d, reference_group = "Control",
                                      cage_column = "Cage", plots = FALSE,
                                      comparison_family = "all_pairs"))
  pw <- tg$pairwise_comparisons
  gr <- tg$growth_rate_estimates
  rate <- stats::setNames(gr$Growth_Rate, gr$Treatment)
  with_ref <- grepl("Control", pw$contrast, fixed = TRUE)
  expect_equal(sum(with_ref), 5L)
  expect_true(all(grepl("^Control - ", pw$contrast[with_ref])))
  arm <- sub("^[(](.*)[)]$", "\\1", sub("^Control - ", "", pw$contrast[with_ref]))
  expect_setequal(arm, setdiff(gr$Treatment, "Control"))
  expect_equal(pw$Growth_Inhibition_Pct[with_ref],
               unname(100 * (1 - rate[arm] / rate[["Control"]])), tolerance = 1e-8)
  expect_true(all(pw$Growth_Inhibition_Lower[with_ref] < pw$Growth_Inhibition_Pct[with_ref]))
  expect_true(all(pw$Growth_Inhibition_Upper[with_ref] > pw$Growth_Inhibition_Pct[with_ref]))
  # Two other arms: inhibition is against the reference, so none.
  expect_true(all(is.na(pw$Growth_Inhibition_Pct[!with_ref])))
})

# ---- R25.20: the body-weight fallback keeps the animal slope ----------------

test_that("R25.20: the cage term is dropped before the animal slope", {
  set.seed(7)
  animals <- data.frame(ID = 1:24, Treatment = rep(c("Vehicle", "Drug A", "Drug B"), each = 8),
                        Cage = rep(paste0("C", 1:6), each = 4))
  d <- merge(animals, data.frame(Day = c(0, 3, 7, 10, 14, 17, 21)))
  slope <- stats::rnorm(24, 0.05, 0.03)[d$ID]
  d$Weight <- 20 + stats::rnorm(24, 0, 1)[d$ID] + slope * d$Day + stats::rnorm(nrow(d), 0, 0.15)
  r <- quiet(analyze_body_weight(d, cage_column = "Cage", reference_group = "Vehicle"))
  # Whatever was simplified, each animal keeps its own rate.
  expect_match(r$model_info$random_effects, "1 \\+ Day \\| Animal")
})

# ---- R25.21: synergy over time ----------------------------------------------

test_that("R25.21: the peak is a day whose interval lies above zero, and the caveat is given", {
  r <- quiet(analyze_drug_synergy_over_time(
    master_synthetic_data, drug_a_name = "Drug_A Mid", drug_b_name = "Drug_B",
    combo_name = "Drug_A Mid + Drug_B", reference_group = "Vehicle", verbose = FALSE))
  pk <- r$peak_bliss_synergy
  if (nrow(pk)) expect_gt(pk$Bliss_Difference_Lower, 0)
  ss <- r$synergy_summary
  above <- ss[is.finite(ss$Bliss_Difference_Lower) & ss$Bliss_Difference_Lower > 0, ]
  expect_identical(nrow(pk), as.integer(nrow(above) > 0))
  expect_match(r$per_day_note, "not corrected over the")
})

# ---- R25.22: the tolerability flag ------------------------------------------

test_that("R25.22: a t interval, and not Tolerated while an animal reached the threshold", {
  wl <- data.frame(Treatment = rep(c("A", "B"), each = 5),
                   Pct_Loss = c(2, 4, 3, 5, 6, 2, 3, 25, 4, 3))
  ci <- g("twm_wl_interval")(wl)
  v <- wl$Pct_Loss[1:5]
  expect_equal(ci$WL_Upper[1], mean(v) + stats::qt(0.975, 4) * stats::sd(v) / sqrt(5))
  tw <- quiet(therapeutic_window_metric(master_synthetic_data, reference_group = "Vehicle", volume_units = "mm3",
                                        n_boot = 200, seed = 1))
  w <- tw$window_table
  expect_false(any(w$Tolerability %in% "Tolerated" & w$N_Over_Threshold > 0))
  expect_match(tw$tolerability_rule, "no animal lost")
})

# ---- R25.23: the floor after the multiplicity correction --------------------

test_that("R25.23: cage-randomised survival warns when the corrected floor exceeds 0.05", {
  d <- data.frame(Treatment = rep(c("Vehicle", "A", "B"), each = 8),
                  Cage = paste0("C", rep(1:12, each = 2)), ID = 1:24,
                  Time = c(10:17, 20:27, 30:37), Event = 1)
  r <- warnings_of(survival_statistics(d, time_column = "Time", event_column = "Event",
                                       cage_column = "Cage", randomization_unit = "cage",
                                       reference_group = "Vehicle", verbose = FALSE))
  cp <- r$value$cage_permutation
  expect_true(all(cp$Min_Attainable_P <= 0.05))
  expect_true(all(cp$Min_Attainable_P_Adjusted > 0.05))
  expect_true(any(grepl("cannot reach p < 0.05 at any effect size", r$warnings)))
})

test_that("R25.23: the randomisation test's per-arm floor after Holm", {
  set.seed(2)
  d <- merge(data.frame(Treatment = rep(c("Vehicle", "A", "B"), each = 8),
                        Cage = paste0("C", rep(1:12, each = 2)), ID = 1:24),
             data.frame(Day = c(0, 4, 8, 12)))
  rate <- c(Vehicle = 0.2, A = 0.1, B = 0.05)[d$Treatment]
  d$Volume <- 100 * exp(rate * d$Day + stats::rnorm(nrow(d), 0, 0.1))
  r <- warnings_of(trajectory_permutation_test(
    d, cage_column = "Cage", reference_group = "Vehicle",
    spec = perm_spec(unit = "cage", n_perm = 99, seed = 1)))
  ba <- r$value$by_arm
  expect_false("Model_P" %in% names(ba))   # R25.28
  expect_equal(ba$Min_Attainable_P_Adjusted, stats::p.adjust(ba$Min_Attainable_P, "holm"))
  if (all(ba$Min_Attainable_P <= 0.05 & ba$Min_Attainable_P_Adjusted > 0.05)) {
    expect_true(any(grepl("after Holm's correction", r$warnings)))
    expect_match(ba$Note, "after Holm's correction")
  }
})

# ---- R25.24: t reference for the endpoint model -----------------------------

test_that("R25.24: the endpoint model carries animals - arms df, and AUC tests use it", {
  d <- master_synthetic_data
  em <- g("me_endpoint_model")(data.frame(MouseKey = paste(d$Treatment, d$ID), Treatment = d$Treatment,
                                          Day = d$Day, Volume = d$Volume))
  expect_identical(em$df, length(unique(paste(d$Treatment, d$ID))) - length(unique(d$Treatment)))
  # Without cages (R25.17: with nested cages the df are Satterthwaite's,
  # test-r25-endpoint-cage.R).
  tg <- quiet(tumor_growth_statistics(d, reference_group = "Vehicle", model_type = "auc",
                                      cage_column = NULL, plots = FALSE, include_diagnostics = FALSE))
  expect_identical(tg$anova$Den_Df, em$df)
})

# ---- R25.25: power wording --------------------------------------------------

test_that("R25.25: the power summary gives the range of N, not a 'recommended' N", {
  src <- paste(deparse(g("power_server")), collapse = "\n")
  expect_false(grepl("Recommended N per group (smallest scenario)", src, fixed = TRUE))
  expect_match(src, "N per group needed:", fixed = TRUE)
})

# ---- R25.26: Bayesian survival without events -------------------------------

test_that("R25.26: Bayesian survival stops when no animal has an event", {
  skip_if_not_installed("brms")
  d <- data.frame(ID = 1:10, Treatment = rep(c("Vehicle", "Drug"), each = 5),
                  Time = 20, Event = 0)
  expect_error(bayesian_survival(d, time_column = "Time", event_column = "Event",
                                 reference_group = "Vehicle"),
               "no animal has an event")
})

# ---- R25.29: the EC50 --------------------------------------------------------

test_that("R25.29: an EC50 the data do not determine is said to be so", {
  set.seed(3)
  doses <- c(0, 1, 3, 10, 30, 100)
  d <- expand.grid(ID = 1:6, Dose = doses, Day = c(0, 7, 14))
  d$Treatment <- "Drug"
  d$ID <- paste(d$Dose, d$ID)
  eff <- 1 / (1 + (d$Dose / 80)^-1.5)
  eff[d$Dose == 0] <- 0
  d$Volume <- 100 * exp(d$Day * 0.15 * (1 - 0.8 * eff) + stats::rnorm(nrow(d), 0, 0.25))
  r <- quiet(dose_response_statistics(d, dose_column = "Dose", verbose = FALSE))$statistics
  ci <- r$ec50_ci
  expect_identical(r$ec50_in_range,
                   r$ec50 >= 1 && r$ec50 <= 100 && ci[["lower"]] >= 1 && ci[["upper"]] <= 100)
  expect_identical(r$ec50_determined, ci[["upper"]] / ci[["lower"]] <= 1000 &&
                     ci[["lower"]] >= 0.1 && ci[["upper"]] <= 1000)
  if (identical(r$selected_model, "Linear")) {
    expect_match(r$ec50_note, "The EC50 is from the .* log-logistic curve.*Linear model, which has no EC50")
  }
  # The fallback fit: unbounded when the bounded one fails, kept with a
  # lower asymptote of 0 or more.
  f <- g("dr_fit_ll4")(Volume ~ Dose, transform(d[d$Day == 14, ], Dose = pmax(Dose, 0.1)),
                       drc::LL.4())
  expect_false(is.null(f))
  expect_gte(stats::coef(f)[[2]], 0)
})

# ---- R25.6, R25.27: the Bayesian fit -----------------------------------------

test_that("R25.6, R25.27: the Bayesian contrasts do not depend on where days start", {
  skip_on_cran()
  skip_if_not_installed("brms")
  m <- master_synthetic_data[master_synthetic_data$Treatment %in% c("Vehicle", "Drug_A High"), ]
  fit <- function(k) {
    d <- m
    d$Day <- d$Day + k
    quiet(bayesian_tumor_growth(d, cage_column = "Cage", reference_group = "Vehicle",
                                n_chains = 2L, n_warmup = 300L, n_iter = 200L, seed = 5L,
                                plots = FALSE))
  }
  a <- fit(0)
  b <- fit(7)
  expect_identical(b$day_offset, a$day_offset + 7)
  ea <- as.data.frame(a$pairwise_comparisons)
  eb <- as.data.frame(b$pairwise_comparisons)
  est <- intersect(c("estimate", "Estimate"), names(ea))[1]
  expect_equal(eb[[est]], ea[[est]], tolerance = 1e-6)
  expect_equal(a$model$fit@stan_args[[1]]$control$adapt_delta, 0.95)
})
