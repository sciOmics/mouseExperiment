# Regression tests for CODE_REVIEW.md Round 20 fixes, labelled by finding ID.
# Each asserts observable behaviour, not the presence of code: two earlier
# "fixes" in this package existed in the source and never executed.

# ---- R20.7 ------------------------------------------------------------------

test_that("R20.7: k >= 3 powers each treated-vs-control comparison", {
  # Bonferroni, explicitly: the default is Dunnett since 0.72.0.
  n_for <- function(k, d) {
    apriori_power_analysis(effect_size = d, n_groups = k, alpha = 0.05,
                           target_power = 0.8, p_adjust_method = "bonferroni")$scenario_table$Required_N
  }
  # power.t.test at alpha / (k - 1), the reference column in R20.7. The old
  # omnibus path returned 27, 8, 10 and 7.
  expect_equal(n_for(3, 0.5), 78)
  expect_equal(n_for(3, 1.0), 21)
  expect_equal(n_for(4, 0.8), 35)
  expect_equal(n_for(4, 1.0), 23)

  # At the old recommendation (n = 8 for k = 3, d = 1) each comparison has about
  # a third of the intended power; a 20,000-study simulation of Bonferroni
  # t-tests against control gave 0.338.
  fp <- apriori_power_analysis(effect_size = 1, n_groups = 3, alpha = 0.05,
                               n_per_group = 8, mode = "find_power",
                               p_adjust_method = "bonferroni")
  expect_equal(fp$scenario_table$Achieved_Power, 0.338, tolerance = 0.005)
  expect_equal(fp$scenario_table$Alpha_Per_Comparison, 0.025)
  expect_match(fp$method_note, "treated-vs-control comparison")
})

test_that("R20.7: the default correction changes nothing with two groups", {
  a <- apriori_power_analysis(effect_size = 0.8, n_groups = 2, alpha = 0.05,
                              target_power = 0.8)
  b <- apriori_power_analysis(effect_size = 0.8, n_groups = 2, alpha = 0.05,
                              target_power = 0.8, p_adjust_method = "none")
  expect_equal(a$scenario_table$Required_N, b$scenario_table$Required_N)
  expect_null(a$method_note)
})

test_that("R20.7: the SD sensitivity table uses the per-comparison alpha", {
  r <- apriori_power_analysis(delta = 0.5, pooled_sd = 0.5, n_groups = 4,
                              alpha = 0.05, target_power = 0.8, p_adjust_method = "bonferroni")
  mid <- r$sensitivity_table[r$sensitivity_table$SD_Change == "0%", ]
  # d = 1 at the assumed SD, so the middle row must match the scenario table.
  expect_equal(mid$Required_N, r$scenario_table$Required_N[1])
  expect_equal(mid$Alpha_Per_Comparison, 0.05 / 3)
})

# ---- R20.8 ------------------------------------------------------------------

# Four arms with log-linear growth; `rates` are per-day growth rates.
r20_synergy_df <- function(rates, n = 8, days = seq(0, 28, by = 3.5), seed = 1) {
  set.seed(seed)
  do.call(rbind, lapply(names(rates), function(arm) {
    do.call(rbind, lapply(seq_len(n), function(i) {
      b0 <- stats::rnorm(1, log(100), 0.1)
      r  <- rates[[arm]] + stats::rnorm(1, 0, 0.005)
      data.frame(ID = paste(arm, i), Treatment = arm, Day = days,
                 Volume = exp(b0 + r * days + stats::rnorm(length(days), 0, 0.08)))
    }))
  }))
}

test_that("R20.8: an agent that accelerates growth yields no Bliss quantities", {
  # The R20.8 scenario: DrugA accelerates growth, DrugB is inert, the
  # combination equals control.
  df <- r20_synergy_df(c(Control = 0.10, DrugA = 0.13, DrugB = 0.10, Combo = 0.10))
  res <- suppressWarnings(analyze_drug_synergy(
    df, drug_a_name = "DrugA", drug_b_name = "DrugB", combo_name = "Combo",
    reference_group = "Control", verbose = FALSE, n_boot = 200, seed = 1))

  expect_false(res$bliss_applies)
  expect_true(is.na(res$bliss_independence$synergy))      # was TRUE
  expect_true(is.na(res$bliss_independence$difference))
  expect_true(is.na(res$bliss_independence$expected_effect))
  excess <- res$synergy_ci[res$synergy_ci$Metric == "Bliss_Excess_FE", ]
  expect_true(is.na(excess$CI_Lower) && is.na(excess$CI_Upper))  # was [0.80, 3.79]
  expect_match(res$overall_assessment, "Bliss does not apply")

  ot <- suppressWarnings(suppressMessages(analyze_drug_synergy_over_time(
    df, drug_a_name = "DrugA", drug_b_name = "DrugB", combo_name = "Combo",
    reference_group = "Control", verbose = FALSE)))
  expect_false(any(ot$synergy_summary$Bliss_Applies))
  expect_equal(nrow(ot$peak_bliss_synergy), 0L)            # was day 28, 173.8 %

  p <- suppressWarnings(plot_synergy_trend(ot))
  built <- suppressWarnings(ggplot2::ggplot_build(p))
  ribbon_rows <- vapply(seq_along(p$layers), function(i) {
    if (inherits(p$layers[[i]]$geom, "GeomRibbon")) nrow(built$data[[i]]) else 0L
  }, integer(1))
  expect_equal(sum(ribbon_rows), 0L)                       # was drawn on all 9 days
})

test_that("R20.8: inhibitory agents are unaffected", {
  df <- r20_synergy_df(c(Control = 0.10, DrugA = 0.07, DrugB = 0.075, Combo = 0.03))
  res <- suppressWarnings(analyze_drug_synergy(
    df, drug_a_name = "DrugA", drug_b_name = "DrugB", combo_name = "Combo",
    reference_group = "Control", verbose = FALSE, n_boot = 200, seed = 1))
  expect_true(res$bliss_applies)
  expect_true(is.logical(res$bliss_independence$synergy) &&
                !is.na(res$bliss_independence$synergy))
  excess <- res$synergy_ci[res$synergy_ci$Metric == "Bliss_Excess_FE", ]
  expect_true(is.finite(excess$CI_Lower) && is.finite(excess$CI_Upper))

  ot <- suppressWarnings(suppressMessages(analyze_drug_synergy_over_time(
    df, drug_a_name = "DrugA", drug_b_name = "DrugB", combo_name = "Combo",
    reference_group = "Control", verbose = FALSE)))
  expect_equal(nrow(ot$peak_bliss_synergy), 1L)
  expect_true(ot$synergy_summary$Bliss_Applies[
    ot$synergy_summary$Time_Point == ot$peak_bliss_synergy$Time_Point])
})

# ---- T1 / R20.3 / R20.15 / R20.43: animal identity and column names ----------

# Four arms x 2 cages x 4 animals, 7 days. Three ID schemes for the same animals:
#   UID     unique across the study;
#   RID_arm 1..8 within each arm (reused across arms);
#   RID_cg  1..4 within each cage (reused across cages and arms).
r20_t1_df <- function(seed = 11) {
  set.seed(seed)
  rates <- c(Control = 0.12, DrugA = 0.09, DrugB = 0.095, Combo = 0.05)
  doses <- c(Control = 0, DrugA = 10, DrugB = 20, Combo = 30)
  days  <- c(0, 3, 7, 10, 14, 17, 21)
  out <- list(); uid <- 0L
  for (arm in names(rates)) for (cg in 1:2) for (k in 1:4) {
    uid <- uid + 1L
    b0  <- stats::rnorm(1, log(100), 0.15)
    r   <- rates[[arm]] + stats::rnorm(1, 0, 0.02)
    w0  <- stats::rnorm(1, 22, 1)
    out[[uid]] <- data.frame(
      UID = uid, RID_arm = (cg - 1L) * 4L + k, RID_cg = k,
      Treatment = arm, Cage = paste0(arm, "-C", cg), Day = days,
      Volume = exp(b0 + r * days + stats::rnorm(length(days), 0, 0.1)),
      Weight = w0 - 0.05 * days * (arm == "Combo") +
        stats::rnorm(length(days), 0, 0.2),
      Dose = doses[[arm]], stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}

# One row per animal: time to 1,000 mm3, censored at day 21.
r20_t1_surv <- function(d) {
  keys <- unique(d[, c("UID", "RID_arm", "RID_cg", "Treatment", "Cage")])
  do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
    a <- d[d$UID == keys$UID[i], ]
    hit <- a$Day[a$Volume >= 1000]
    cbind(keys[i, ], Time = if (length(hit)) min(hit) else 21,
          Event = as.integer(length(hit) > 0))
  }))
}

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

test_that("T1: make_mouse_key() refuses a missing component", {
  expect_error(make_mouse_key(c("A", "B"), NULL), "NULL or empty")
  expect_error(make_mouse_key(c("A", "B"), character(0)), "NULL or empty")
  expect_error(make_mouse_key(c("A", "B"), c("1", "2", "3")), "different lengths")
  expect_equal(make_mouse_key(c("A", "B"), "1"), c("A|||1", "B|||1"))
  # A frame with no rows is not a missing column: no animals, no keys. The
  # weight-loss and body-weight functions reached this on an empty subset and
  # reported missing columns.
  expect_identical(make_mouse_key(character(0), character(0), character(0)),
                   character(0))
  expect_error(make_mouse_key(character(0), NULL), "NULL or empty")
})

test_that("R20.3: tumour-growth and body-weight models give the same answer with reused IDs", {
  d <- r20_t1_df()
  tg <- function(id) quiet(tumor_growth_statistics(
    d, id_column = id, cage_column = NULL, plots = FALSE, verbose = FALSE,
    reference_group = "Control"))
  a <- tg("UID"); b <- tg("RID_arm")
  expect_equal(lme4::fixef(b$model), lme4::fixef(a$model), tolerance = 1e-8)
  # Same partition of the data, so the fits agree up to optimiser noise (the
  # grouping levels are ordered differently). Since R20-W both start at the
  # optimum found on centred time and stop within the optimiser's tolerance:
  # log-likelihoods agree to 1e-9, the covariance to about 6e-6.
  expect_equal(as.numeric(logLik(b$model)), as.numeric(logLik(a$model)), tolerance = 1e-8)
  expect_equal(as.matrix(stats::vcov(b$model)), as.matrix(stats::vcov(a$model)),
               tolerance = 1e-4)
  expect_equal(lme4::ngrps(b$model)[["RID_arm"]], 32L)   # was 8

  bw <- function(id) quiet(analyze_body_weight(
    d, weight_column = "Weight", id_column = id, volume_column = "Volume",
    adjust_tumor_weight = FALSE, reference_group = "Control"))
  x <- bw("UID"); y <- bw("RID_arm")
  expect_equal(y$fixed_effects, x$fixed_effects, tolerance = 1e-8)
  expect_equal(y$model_info$n_subjects, 32L)               # was 8
})

test_that("R20.3: synergy counts animals by treatment + ID + cage", {
  d <- r20_t1_df()
  syn <- function(id, cage) quiet(analyze_drug_synergy(
    d, drug_a_name = "DrugA", drug_b_name = "DrugB", combo_name = "Combo",
    reference_group = "Control", id_column = id, cage_column = cage,
    n_boot = 0, verbose = FALSE))
  a <- syn("UID", NULL); b <- syn("RID_cg", "Cage")
  expect_equal(unname(b$group_n), rep(8L, 4L))            # was 4 per arm
  expect_equal(b$bliss_independence, a$bliss_independence, tolerance = 1e-8)
})

test_that("R20.15: over-time synergy takes an ID column that is not called ID", {
  d <- r20_t1_df()
  names(d)[names(d) == "UID"] <- "Animal"
  ot <- quiet(analyze_drug_synergy_over_time(
    d, drug_a_name = "DrugA", drug_b_name = "DrugB", combo_name = "Combo",
    reference_group = "Control", id_column = "Animal", n_boot = 0, verbose = FALSE))
  expect_equal(nrow(ot$synergy_summary), 7L)               # was an error
  d$Animal <- NULL
  expect_error(quiet(analyze_drug_synergy_over_time(
    d, drug_a_name = "DrugA", drug_b_name = "DrugB", combo_name = "Combo",
    reference_group = "Control", verbose = FALSE)), "Missing required columns")
})

test_that("R20.3 / R20.15: survival works with reused IDs and a differently named ID column", {
  s <- r20_t1_surv(r20_t1_df())
  sv <- function(id) quiet(survival_statistics(
    s, time_column = "Time", event_column = "Event", treatment_column = "Treatment",
    id_column = id, cage_column = NULL, reference_group = "Control", verbose = FALSE))
  a <- sv("UID"); b <- sv("RID_arm")
  expect_equal(b$results$HR, a$results$HR, tolerance = 1e-8)
  expect_error(sv("NoSuchColumn"), "ID column 'NoSuchColumn' not found")
})

test_that("R20.3: dose-response groups animals by the key", {
  d <- r20_t1_df()
  # The fixture's treated arms stand in for one agent's three doses, so they
  # are named as the series (R20.16).
  dr <- function(id, cage = NULL) quiet(dose_response_statistics(
    d, dose_column = "Dose", treatment_column = "Treatment", volume_column = "Volume",
    time_column = "Day", id_column = id, cage_column = cage,
    treatments = c("DrugA", "DrugB", "Combo"), verbose = FALSE))
  # IDs restart in every cage, so only treatment + ID + cage identifies an animal.
  a <- dr("UID"); b <- dr("RID_cg", "Cage")
  expect_equal(nrow(b$analysis_data), 32L)                  # 16 before: cage-mates merged
  expect_equal(stats::coef(b$linear_model), stats::coef(a$linear_model), tolerance = 1e-8)
})

test_that("R20.43: entry points accept column names with spaces", {
  d <- r20_t1_df()
  s <- r20_t1_surv(d)
  ren <- c(Day = "Study Day", Volume = "Tumor Volume", UID = "Animal ID",
           Treatment = "Treatment Group", Cage = "Cage No", Weight = "Body Weight",
           Dose = "Dose mg", Time = "Days On Study", Event = "Death Event")
  rn <- function(x) { names(x)[names(x) %in% names(ren)] <- ren[names(x)[names(x) %in% names(ren)]]; x }
  dd <- rn(d); ss <- rn(s)

  tg0 <- quiet(tumor_growth_statistics(d, id_column = "UID", cage_column = "Cage",
    plots = FALSE, verbose = FALSE, reference_group = "Control"))
  tg1 <- quiet(tumor_growth_statistics(dd, time_column = "Study Day",
    volume_column = "Tumor Volume", treatment_column = "Treatment Group",
    id_column = "Animal ID", cage_column = "Cage No", plots = FALSE,
    verbose = FALSE, reference_group = "Control"))
  expect_equal(unname(lme4::fixef(tg1$model)), unname(lme4::fixef(tg0$model)),
               tolerance = 1e-8)

  sv0 <- quiet(survival_statistics(s, time_column = "Time", event_column = "Event",
    treatment_column = "Treatment", id_column = "UID", cage_column = NULL,
    reference_group = "Control", verbose = FALSE))
  sv1 <- quiet(survival_statistics(ss, time_column = "Days On Study",
    event_column = "Death Event", treatment_column = "Treatment Group",
    id_column = "Animal ID", cage_column = NULL, reference_group = "Control",
    verbose = FALSE))                                       # "unexpected symbol" before
  expect_equal(sv1$results$HR, sv0$results$HR, tolerance = 1e-8)

  tx <- c("DrugA", "DrugB", "Combo")               # one series, for the test (R20.16)
  dr0 <- quiet(dose_response_statistics(d, id_column = "UID", treatments = tx,
                                        verbose = FALSE))
  dr1 <- quiet(dose_response_statistics(dd, dose_column = "Dose mg",
    treatment_column = "Treatment Group", volume_column = "Tumor Volume",
    time_column = "Study Day", id_column = "Animal ID", treatments = tx, verbose = FALSE))
  expect_equal(unname(stats::coef(dr1$linear_model)), unname(stats::coef(dr0$linear_model)),
               tolerance = 1e-8)                             # "unexpected symbol" before

  ot1 <- quiet(analyze_drug_synergy_over_time(dd, treatment_column = "Treatment Group",
    volume_column = "Tumor Volume", time_column = "Study Day", drug_a_name = "DrugA",
    drug_b_name = "DrugB", combo_name = "Combo", reference_group = "Control",
    id_column = "Animal ID", n_boot = 0, verbose = FALSE))
  expect_equal(nrow(ot1$synergy_summary), 7L)
})

test_that("R20.3 / R20.43 / R20.62: Bayesian fits group by animal and accept any column names", {
  skip_on_cran()
  d <- r20_t1_df()
  d <- d[d$Day %in% c(0, 7, 14, 21), ]
  names(d)[names(d) == "RID_arm"] <- "Ear Tag"
  names(d)[names(d) == "Day"]     <- "Study Day"
  # R20.37: labels as the dashboard builds them with a dose column -- with
  # spaces and "+", which brms renames.
  labs <- c(Control = "Control", DrugA = "Drug A 10", DrugB = "Drug B 20",
            Combo = "Drug A + B")
  d$Treatment <- unname(labs[d$Treatment])
  bt <- quiet(bayesian_tumor_growth(
    d, time_column = "Study Day", volume_column = "Volume", id_column = "Ear Tag",
    reference_group = "Control", random_effects_specification = "slope",
    plots = FALSE, verbose = FALSE,
    mcmc = tg_mcmc(chains = 1, warmup = 150, iter = 150, seed = 1)))
  expect_equal(brms::ngrps(bt$model)$Animal, 32L)          # was 8 ear tags
  expect_setequal(unique(bt$growth_rates$ID), as.character(1:8))  # original IDs shown
  expect_equal(nrow(bt$growth_rates), 32L)
  # R20.37: each arm's animals get their arm's slope, not the control's. The
  # fixture's true rates are 0.12 (Control) and 0.05 (Drug A + B).
  gr <- tapply(bt$growth_rates$growth_rate, bt$growth_rates$Treatment, mean)
  expect_lt(gr[["Drug A + B"]], gr[["Control"]] - 0.04)    # equal before
  expect_equal(gr[["Drug A + B"]], 0.05, tolerance = 0.3)

  s <- r20_t1_surv(r20_t1_df())
  s$`.__DerivedEvent` <- factor(as.character(s$Event), levels = c("0", "1"))
  names(s)[names(s) == "Time"] <- ".__DerivedTime"
  bs <- quiet(bayesian_survival(
    s, time_column = ".__DerivedTime", event_column = ".__DerivedEvent",
    treatment_column = "Treatment", id_column = "RID_arm", reference_group = "Control",
    family = "weibull", plots = FALSE, verbose = FALSE,
    mcmc = tg_mcmc(chains = 1, warmup = 150, iter = 150, seed = 1)))
  expect_equal(bs$summary$data_description$subjects, 32L)  # was 8
  expect_equal(bs$summary$data_description$total_events, sum(s$Event))
})

# ---- R20.83: declared volume units -------------------------------------------

test_that("R20.83: a small-tumour mm3 study is not read as cm3", {
  # The dashboard's weight demo: 0.1-1,092.6 mm3, median 6.21 -- read as cm3
  # before, which made every net weight 1000x wrong.
  set.seed(3)
  v <- c(stats::runif(300, 0.1, 10), stats::runif(60, 200, 1092.6))
  expect_lt(stats::median(v), 20)
  expect_identical(detect_volume_units(v), "mm3")
  expect_identical(detect_volume_units(v / 1000), "cm3")
})

test_that("R20.83: mass adjustment needs declared units and refuses implausible masses", {
  d <- r20_t1_df()
  bw <- function(...) analyze_body_weight(d, weight_column = "Weight",
    id_column = "UID", volume_column = "Volume", reference_group = "Control", ...)
  expect_error(bw(), "volume_units is required")
  expect_error(quiet(bw(volume_units = "cm3")), "exceeds 50% of body weight")
  ok <- quiet(bw(volume_units = "mm3"))
  expect_true(all(is.finite(ok$fixed_effects$Estimate)))
  # Declaring mm3 for cm3 data is plausible by mass but flagged by the data.
  d_cm3 <- d; d_cm3$Volume <- d_cm3$Volume / 1000
  # Collect every warning, in case the fit adds unrelated ones.
  msgs <- character(0)
  withCallingHandlers(
    analyze_body_weight(d_cm3, weight_column = "Weight", id_column = "UID",
      volume_column = "Volume", reference_group = "Control", volume_units = "mm3"),
    warning = function(w) {
      msgs <<- c(msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_true(any(grepl("look like 'cm3'", msgs, fixed = TRUE)))
  expect_error(weight_loss_threshold(d, weight_column = "Weight", id_column = "UID",
    volume_column = "Volume"), "volume_units is required")
  expect_error(therapeutic_window_metric(d, weight_column = "Weight", id_column = "UID",
    volume_column = "Volume", reference_group = "Control"), "volume_units is required")
})

# ---- R20.6: survival by declared unit of randomisation ------------------------

# Two arms x `n_cages` cages x `per_cage` mice, one row per animal. A shared cage
# frailty makes cage-mates correlated.
r20_cage_surv <- function(n_cages = 2, per_cage = 5, hr = 1, seed = 1) {
  set.seed(seed)
  out <- list()
  for (arm in c("Control", "Drug")) for (cg in seq_len(n_cages)) {
    frail <- stats::rnorm(1, 0, 0.8)
    rate  <- 0.08 * exp(frail) * (if (arm == "Drug") hr else 1)
    t     <- stats::rexp(per_cage, rate)
    out[[length(out) + 1]] <- data.frame(
      ID = seq_len(per_cage), Treatment = arm, Cage = paste0(arm, "-", cg),
      Time = pmin(t, 30), Event = as.integer(t <= 30))
  }
  do.call(rbind, out)
}

test_that("R20.6: randomisation by animal uses ordinary standard errors, no cluster()", {
  s <- r20_cage_surv()
  r <- quiet(survival_statistics(s, time_column = "Time", event_column = "Event",
    treatment_column = "Treatment", cage_column = "Cage", id_column = "ID",
    reference_group = "Control", verbose = FALSE))
  expect_identical(r$randomisation_unit, "mouse")
  expect_false(r$cage_cluster_used)
  expect_false(any(grepl("cluster", deparse(stats::formula(r$model)))))
  expect_true(is.finite(r$results$CI_Lower[r$results$Group == "Drug"]))
  # Housing by arm is reported, not hidden.
  expect_match(r$cage_caveat, "cage-mates as independent")
})

test_that("R20.6: randomisation by cage permutes whole cages and reports the floor", {
  s <- r20_cage_surv(n_cages = 2, hr = 0.2)
  expect_warning(
    r <- survival_statistics(s, time_column = "Time", event_column = "Event",
      treatment_column = "Treatment", cage_column = "Cage", id_column = "ID",
      randomisation_unit = "cage", reference_group = "Control", verbose = FALSE),
    "cannot reach p <")
  cp <- r$cage_permutation
  expect_equal(cp$Assignments, 6)                    # choose(4, 2)
  expect_equal(cp$Min_Attainable_P, 1 / 3)
  drug <- r$results[r$results$Group == "Drug", ]
  expect_gte(drug$P_Value_Unadjusted, 1 / 3)         # however strong the effect
  expect_true(is.na(drug$CI_Lower) && is.na(drug$CI_Upper))
  expect_identical(drug$P_Method, "cage-level permutation log-rank")

  # Three cages per arm: floor 0.1.
  s3 <- r20_cage_surv(n_cages = 3, hr = 0.2)
  r3 <- quiet(survival_statistics(s3, time_column = "Time", event_column = "Event",
    treatment_column = "Treatment", cage_column = "Cage", id_column = "ID",
    randomisation_unit = "cage", reference_group = "Control", verbose = FALSE))
  expect_equal(r3$cage_permutation$Min_Attainable_P, 0.1)
})

test_that("R20.6: cage randomisation is refused when cages hold several treatments", {
  s <- r20_cage_surv()
  s$Cage <- rep(c("C1", "C2"), length.out = nrow(s))   # every cage mixes arms
  expect_error(quiet(survival_statistics(s, time_column = "Time", event_column = "Event",
    treatment_column = "Treatment", cage_column = "Cage", id_column = "ID",
    randomisation_unit = "cage", reference_group = "Control", verbose = FALSE)),
    "hold more than one treatment")
})

# ---- Warnings the dashboard now shows (dashboard R20.D34) ----------------------

test_that("R20.76 / R20-N: an ordinary tumour-growth fit raises no spurious warnings", {
  # Two warnings reached dashboard users on every lme4 run once its warnings
  # were surfaced: "disregarded additional arguments" (influence() was given
  # an obs argument it does not have) and "Chi-squared approximation may be
  # incorrect" (an unused cage-treatment chi-square on measurement rows).
  d <- r20_t1_df()
  msgs <- character(0)
  res <- withCallingHandlers(
    tumor_growth_statistics(d, time_column = "Day", volume_column = "Volume",
                            id_column = "UID", treatment_column = "Treatment",
                            cage_column = "Cage", reference_group = "Control",
                            model_type = "lme4", include_diagnostics = TRUE,
                            plots = FALSE, verbose = FALSE),
    warning = function(w) {
      msgs <<- c(msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_false(any(grepl("disregarded additional arguments", msgs, fixed = TRUE)))
  expect_false(any(grepl("Chi-squared approximation", msgs, fixed = TRUE)))
  expect_null(res$cage_analysis$collinearity_test)
  expect_false(is.null(res$diag_cooks_distance))    # influence still computed
})

# ---- Step 4 (v0.26.0): evaluable days, the endpoint model, AUC, random slopes --

# Gompertz growth, V(t) = V0 exp((a / b)(1 - exp(-b t))), with removal once a
# tumour passes `limit`: the shape the old log-linear endpoint model could not
# follow (R20.1).
r20_gompertz <- function(seed = 1, n = 10, limit = 2000,
                         a = c(Control = 0.41, A = 0.30, B = 0.32, Combo = 0.20),
                         b = 0.1, days = c(0, 3, 7, 10, 14, 17, 21, 24, 28)) {
  set.seed(seed)
  out <- list()
  for (arm in names(a)) for (i in seq_len(n)) {
    lv <- log(100) + stats::rnorm(1, 0, 0.2) +
      (a[[arm]] * exp(stats::rnorm(1, 0, 0.08)) / b) * (1 - exp(-b * days)) +
      stats::rnorm(length(days), 0, 0.1)
    stop_at <- which(exp(lv) > limit)[1]
    keep <- if (is.na(stop_at)) seq_along(days) else seq_len(stop_at)
    out[[length(out) + 1L]] <- data.frame(ID = i, Treatment = arm, Day = days[keep],
                                          Volume = exp(lv[keep]))
  }
  do.call(rbind, out)
}
r20_gompertz_truth <- function(arm, t,
                               a = c(Control = 0.41, A = 0.30, B = 0.32, Combo = 0.20),
                               b = 0.1) {
  100 * exp((a[[arm]] / b) * (1 - exp(-b * t)))
}

test_that("R20-K: evaluable_days() applies the 50 % and 3-animal rule", {
  # 8 animals; the last measurements fall on days 7 (x2), 14 (x3) and 21 (x3).
  d <- do.call(rbind, lapply(1:8, function(i) {
    last <- c(7, 7, 14, 14, 14, 21, 21, 21)[i]
    data.frame(ID = i, Treatment = "A", Day = seq(0, last, 7))
  }))
  ev <- evaluable_days(d)
  tab <- ev$table
  expect_equal(tab$N_On_Study, c(8, 8, 6, 3))      # days 0, 7, 14, 21
  expect_equal(tab$Evaluable, c(TRUE, TRUE, TRUE, FALSE))  # 3/8 < 50 %
  expect_equal(ev$last_day, 14)
  expect_equal(ev$excluded$Day, 21)
  expect_match(ev$excluded$Arms, "A 3/8")
  expect_match(ev$rule, "at least 50%")
  # An arm of two animals is never evaluable (fewer than 3).
  two <- d[d$ID %in% 1:2, ]
  expect_true(is.na(evaluable_days(two)$last_day))
})

test_that("R20.1: synergy defaults to the last evaluable day and refuses later days", {
  d <- r20_gompertz(1)
  ev <- evaluable_days(d)
  r <- quiet(analyze_drug_synergy(d, drug_a_name = "A", drug_b_name = "B",
    combo_name = "Combo", reference_group = "Control", n_boot = 0, verbose = FALSE))
  expect_equal(r$eval_time_point, ev$last_day)
  expect_lt(r$eval_time_point, 28)                  # the last study day before
  expect_equal(r$evaluability$last_day, ev$last_day)
  expect_error(quiet(analyze_drug_synergy(d, drug_a_name = "A", drug_b_name = "B",
    combo_name = "Combo", reference_group = "Control", endpoint_day = 28,
    n_boot = 0, verbose = FALSE)), "is not evaluable")
})

test_that("R20.1: with Gompertz growth the endpoint model recovers TGI and the Bliss excess", {
  # The straight-line model put the control at ~10x its true volume on the
  # last day and read TGIs of 81 / 75 / 94 against a truth of 28 / 22 / 60.
  est <- vapply(1:6, function(s) {
    d <- r20_gompertz(s)
    r <- quiet(analyze_drug_synergy(d, drug_a_name = "A", drug_b_name = "B",
      combo_name = "Combo", reference_group = "Control", n_boot = 0, verbose = FALSE))
    t <- r$eval_time_point
    tru <- vapply(c("Control", "A", "B", "Combo"), r20_gompertz_truth, numeric(1), t = t)
    fe  <- 1 - tru[2:4] / tru[["Control"]]
    ctrl_est <- r$summary$Mean_Volume[1] / (1 - r$summary$TGI_Percent[1] / 100)
    c(ctrl_ratio = ctrl_est / tru[["Control"]],
      err_a = r$summary$TGI_Percent[1] - 100 * fe[[1]],
      err_combo = r$summary$TGI_Percent[3] - 100 * fe[[3]],
      err_bliss = r$bliss_independence$difference -
        (fe[[3]] - synergy_bliss_expected(fe[[1]], fe[[2]])))
  }, numeric(4))
  expect_true(all(abs(est["ctrl_ratio", ] - 1) < 0.25))
  expect_lt(abs(mean(est["err_a", ])), 6)
  expect_lt(abs(mean(est["err_combo", ])), 6)
  expect_lt(abs(mean(est["err_bliss", ])), 0.05)
})

test_that("R20.2: synergy intervals, tests and point estimates describe one estimand", {
  d <- r20_gompertz(2)
  r <- quiet(analyze_drug_synergy(d, drug_a_name = "A", drug_b_name = "B",
    combo_name = "Combo", reference_group = "Control", n_boot = 500, seed = 1,
    verbose = FALSE))
  ci <- r$synergy_ci
  # The point estimate is reported (not the median of the draws), and it lies
  # inside its own interval.
  expect_equal(ci$Estimate[ci$Metric == "TGI_A_pct"], r$summary$TGI_Percent[1])
  expect_equal(ci$Estimate[ci$Metric == "Bliss_Excess_FE"],
               r$bliss_independence$difference)
  expect_true(all(ci$CI_Lower <= ci$Estimate & ci$Estimate <= ci$CI_Upper))
  expect_match(r$interval_method, "endpoint model")
  expect_match(r$statistical_tests$Method[1], "endpoint model")
  # The per-animal estimand pairs with a per-animal bootstrap, and also reports
  # its point estimate.
  s <- quiet(analyze_drug_synergy(d, drug_a_name = "A", drug_b_name = "B",
    combo_name = "Combo", reference_group = "Control", endpoint_method = "last_obs",
    n_boot = 300, seed = 1, verbose = FALSE))
  expect_equal(s$synergy_ci$Estimate[1], s$summary$TGI_Percent[1])
  expect_match(s$interval_method, "bootstrap of animals")
})

test_that("R20.1 / R20.29: the endpoint model uses random slopes and leaves out pre-palpable zeros", {
  d <- r20_gompertz(3)
  # Two animals not yet palpable at day 0, one regressing to 0 at its last day.
  d$Volume[d$Treatment == "A" & d$ID %in% 1:2 & d$Day == 0] <- 0
  last_combo <- max(d$Day[d$Treatment == "Combo" & d$ID == 1])
  d$Volume[d$Treatment == "Combo" & d$ID == 1 & d$Day == last_combo] <- 0
  r <- quiet(analyze_drug_synergy(d, drug_a_name = "A", drug_b_name = "B",
    combo_name = "Combo", reference_group = "Control", n_boot = 0, verbose = FALSE))
  info <- r$endpoint_model
  expect_true(info$random_effects %in% c("correlated", "uncorrelated"))
  expect_identical(info$time_basis, "natural spline, 3 df")
  expect_equal(info$n_prepalpable_excluded, 2L)
  expect_equal(info$n_zero_after_positive, 1L)
})

test_that("R20.1: over-time synergy analyses evaluable days only, and lists the others", {
  d <- r20_gompertz(4)
  ev <- evaluable_days(d)
  r <- quiet(analyze_drug_synergy_over_time(d, drug_a_name = "A", drug_b_name = "B",
    combo_name = "Combo", reference_group = "Control", n_boot = 200, seed = 1,
    verbose = FALSE))
  expect_equal(r$synergy_summary$Time_Point, ev$days)
  expect_equal(r$evaluability$excluded$Day, ev$excluded$Day)
  s <- r$synergy_summary
  expect_true(all(s$TGI_Combo_Lower <= s$TGI_Combo & s$TGI_Combo <= s$TGI_Combo_Upper))
})

test_that("R20.17: dose-response analyses the last evaluable day and reports TGI per dose", {
  set.seed(5)
  days <- c(0, 4, 8, 12, 16, 20)
  d <- do.call(rbind, lapply(c(0, 10, 30), function(dose) do.call(rbind, lapply(1:6, function(i) {
    lv <- log(100) + stats::rnorm(1, 0, 0.15) + (0.22 - 0.005 * dose) * days +
      stats::rnorm(length(days), 0, 0.08)
    stop_at <- which(exp(lv) > 2000)[1]
    keep <- if (is.na(stop_at)) seq_along(days) else seq_len(stop_at)
    data.frame(ID = i, Treatment = if (dose == 0) "Control" else "Drug", Dose = dose,
               Day = days[keep], Volume = exp(lv[keep]))
  }))))
  ev <- evaluable_days(transform(d, Treatment = as.character(Dose)))
  r <- quiet(dose_response_statistics(d, verbose = FALSE))
  expect_equal(r$endpoint_day, ev$last_day)
  expect_lt(r$endpoint_day, 20)       # controls are removed before day 20
  expect_true(all(r$analysis_data$Day == r$endpoint_day))
  tt <- r$tgi_table
  expect_equal(tt$Dose, c(0, 10, 30))
  expect_true(tt$Control[tt$Dose == 0])
  expect_true(all(diff(tt$TGI) > 0))
  expect_true(all(tt$TGI_Lower <= tt$TGI & tt$TGI <= tt$TGI_Upper))
  # A day on which the control has thinned out is refused, not silently
  # analysed without it.
  expect_error(quiet(dose_response_statistics(d, endpoint_day = 20, verbose = FALSE)),
               "is not evaluable")
})

test_that("R20.4: the AUC compares fitted curves over a common window", {
  # The review's case: control 0.15/day, drug 0.08/day, removal at 2,000.
  # Per-animal trapezoids integrate each animal over its own follow-up, so the
  # early-removed controls get small AUCs.
  set.seed(8)
  days <- seq(0, 30, 3)
  d <- do.call(rbind, lapply(names(c(Control = 0.15, Drug = 0.08)), function(arm) {
    rate <- c(Control = 0.15, Drug = 0.08)[[arm]]
    do.call(rbind, lapply(1:10, function(i) {
      lv <- log(150) + stats::rnorm(1, 0, 0.2) + (rate + stats::rnorm(1, 0, 0.01)) * days +
        stats::rnorm(length(days), 0, 0.08)
      stop_at <- which(exp(lv) > 2000)[1]
      keep <- if (is.na(stop_at)) seq_along(days) else seq_len(stop_at)
      data.frame(ID = i, Treatment = arm, Day = days[keep], Volume = exp(lv[keep]))
    }))
  }))
  r <- quiet(tumor_growth_statistics(d, cage_column = NULL, model_type = "auc",
    reference_group = "Control", p_adjust_method = "holm", plots = FALSE))
  # The descriptive trapezoids reverse the effect here...
  ind <- r$auc_analysis$individual
  expect_gt(mean(ind$AUC[ind$Treatment == "Drug"]),
            mean(ind$AUC[ind$Treatment == "Control"]))
  # ...the model-based AUC does not.
  pw <- r$posthoc$pairwise
  expect_lt(pw$ratio, 1)
  expect_lt(pw$ratio_upper, 1)
  expect_lt(pw$p_adjusted, 0.05)
  expect_equal(unname(r$auc_window["end"]), evaluable_days(d)$last_day)
  te <- r$treatment_effects
  expect_true(all(te$Lower_CL <= te$AUC & te$AUC <= te$Upper_CL))
})

test_that("R20.5: tumour growth uses random slopes and F-tests by default", {
  d <- r20_t1_df()
  r <- quiet(tumor_growth_statistics(d, id_column = "UID", cage_column = "Cage",
    reference_group = "Control", plots = FALSE, include_diagnostics = FALSE))
  expect_identical(r$random_effects$requested, "slope")
  expect_true(r$random_effects$used %in% c("slope", "slope_uncorrelated"))
  expect_true(all(c("F value", "DenDF") %in% names(r$anova)))
  expect_match(r$anova_method, "Satterthwaite")
  # Intercept-only stays available on request.
  r0 <- quiet(tumor_growth_statistics(d, id_column = "UID", cage_column = "Cage",
    reference_group = "Control", random_effects_specification = "intercept_only",
    plots = FALSE, include_diagnostics = FALSE))
  expect_identical(r0$random_effects$used, "intercept_only")
})

# ---- Step 5 (v0.27.0): therapeutic window, synergy verdict, dose-response, ----
# ---- weight-loss threshold ----------------------------------------------------

# Two arms x `n` animals weighed daily for 21 days, callipered twice a week (days
# 0, 3, 7, 10, 14, 17, 21). "Drug" animals dip to 78 % of baseline the day after
# each weekly dose (days 1, 8 and 15), which are never calliper days (R20.22).
r20_daily_weights <- function(n = 6, seed = 2) {
  set.seed(seed)
  days <- 0:21
  do.call(rbind, lapply(c("Control", "Drug"), function(arm) do.call(rbind, lapply(seq_len(n), function(i) {
    w <- 22 + stats::rnorm(length(days), 0, 0.1)
    if (arm == "Drug") w[days %in% c(1, 8, 15)] <- 22 * 0.78
    v <- 100 * exp((if (arm == "Control") 0.12 else 0.06) * days)
    data.frame(ID = i, Treatment = arm, Day = days, Weight = w,
               Volume = ifelse(days %% 7 %in% c(0, 3), v, NA_real_))
  }))))
}

test_that("R20.22: weighings without a same-day calliper reading are kept", {
  d <- r20_daily_weights()
  tw <- quiet(therapeutic_window_metric(d, reference_group = "Control",
                                        volume_units = "mm3", n_boot = 0))
  wl <- tw$window_table$Worst_Loss[tw$window_table$Treatment == "Drug"]
  expect_gt(wl, 20)                                   # was about 1: the dips were dropped
  thr <- quiet(weight_loss_threshold(d, volume_column = "Volume",
                                     volume_units = "mm3", reference_group = "Control"))
  ev <- thr$event_data
  expect_equal(sum(ev$Event[ev$Treatment == "Drug"]), 6L)    # was 0 of 6
  bw <- quiet(analyze_body_weight(d, volume_column = "Volume", volume_units = "mm3",
                                  reference_group = "Control"))
  expect_equal(bw$model_info$n_obs, nrow(d))           # was 84 of 264
})

# Weights of two arms, 10 animals each, days 0-21: "Toxic" loses 1.2 % a day, so
# it reaches the 20 % threshold on day 18; "Vehicle" loses nothing.
r20_wl_df <- function(short = integer(0), seed = 4) {
  set.seed(seed)
  do.call(rbind, lapply(c("Vehicle", "Toxic"), function(arm) do.call(rbind, lapply(1:10, function(i) {
    days <- seq(0, 21, 3)
    if (i %in% short) days <- days[days <= 12]
    loss <- if (arm == "Toxic") 0.012 * days else 0
    data.frame(ID = i, Treatment = arm, Day = days,
               Weight = 22 * (1 - loss) + stats::rnorm(length(days), 0, 0.1))
  }))))
}

test_that("R20.21: a zero-event arm sends the Cox model down the Firth path", {
  skip_if_not_installed("coxphf")
  msgs <- character(0)
  r <- withCallingHandlers(
    suppressMessages(weight_loss_threshold(r20_wl_df(), reference_group = "Vehicle")),
    warning = function(w) {
      msgs <<- c(msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_identical(r$cox_method, "coxphf")                   # was "cox"
  expect_lt(abs(unname(r$cox_model$coefficients[1])), 10)    # was log HR 22 (HR 6e9)
  expect_false(any(grepl("converged before variable", msgs)))
})

test_that("R20.23: without a removal-reason column an early end is censoring", {
  # Half of the animals are followed only to day 12, as with staggered
  # enrolment or a data cut. None of them was removed for anything.
  r <- quiet(weight_loss_threshold(r20_wl_df(short = 1:5), reference_group = "Vehicle"))
  expect_equal(r$n_competing_risk, 0L)                         # was 10
  expect_setequal(unique(r$event_data$Censor_Type), c("administrative", "event"))
  expect_match(r$assumption, "No removal-reason column")
  s <- summary(r$cuminc, times = 21, extend = TRUE)
  aj <- unname(s$pstate[s$strata == "Treatment=Toxic", "weight_loss"])
  expect_equal(aj, 1)                                          # was 0.5
})

test_that("R20.23: a removal-reason column separates weight loss, planned ends and other removals", {
  d <- r20_wl_df(short = 1:3)
  d$Reason <- ""
  last12 <- d$Day == 12 & d$ID %in% 1:3
  d$Reason[last12 & d$Treatment == "Vehicle" & d$ID == 1] <- "Tumour burden"
  d$Reason[last12 & d$Treatment == "Vehicle" & d$ID == 2] <- "Body condition"
  d$Reason[last12 & d$Treatment == "Vehicle" & d$ID == 3] <- "Scheduled sacrifice"
  r <- quiet(weight_loss_threshold(
    d, reference_group = "Vehicle", removal_reason_column = "Reason",
    weight_loss_reasons = "Body condition", planned_end_reasons = "Scheduled sacrifice"))
  ed <- r$event_data[r$event_data$Treatment == "Vehicle", ]
  type <- stats::setNames(ed$Censor_Type, ed$ID)
  expect_identical(unname(type[c("1", "2", "3")]),
                   c("competing_removal", "event", "administrative"))
  expect_equal(ed$Time[ed$ID == "2"], 12)       # a weight-loss removal is an event at its last day
  expect_equal(r$n_competing_risk, 1L)
  expect_match(r$assumption, "Removal reasons")
  expect_error(weight_loss_threshold(d, removal_reason_column = "Cause"), "not found")
})

# Four arms, 6 animals each: weight loss by arm and animal (percent at day 21),
# and tumour growth rates, chosen so that each tolerability verdict occurs.
r20_window_df <- function(seed = 8) {
  set.seed(seed)
  loss <- list(Control = rep(0, 6), Safe = rep(5, 6), Toxic = rep(30, 6),
               Mixed = c(8, 14, 21, 26, 32, 21))
  rate <- c(Control = 0.15, Safe = 0.10, Toxic = 0.06, Mixed = 0.08)
  days <- seq(0, 21, 3)
  do.call(rbind, lapply(names(loss), function(arm) do.call(rbind, lapply(1:6, function(i) {
    data.frame(ID = i, Treatment = arm, Day = days,
               Weight = 22 * (1 - loss[[arm]][i] / 100 * days / 21) +
                 stats::rnorm(length(days), 0, 0.05),
               Volume = 100 * exp(rate[[arm]] * days + stats::rnorm(length(days), 0, 0.05)))
  }))))
}

test_that("R20-K: the therapeutic window is two axes with intervals and a tolerability flag", {
  r <- quiet(therapeutic_window_metric(r20_window_df(), reference_group = "Control",
                                       adjust_tumor_weight = FALSE, seed = 3))
  w <- r$window_table
  expect_null(r$twm_table)
  expect_false("TWM" %in% names(w))
  expect_identical(w$Treatment[1], "Control")
  tol <- stats::setNames(w$Tolerability, w$Treatment)
  expect_identical(unname(tol[c("Safe", "Toxic", "Mixed")]),
                   c("Tolerated", "Not tolerated", "Unclear"))
  expect_equal(w$N_Over_Threshold[w$Treatment == "Mixed"], 4L)
  expect_equal(w$Worst_Loss[w$Treatment == "Mixed"], mean(c(8, 14, 21, 26, 32, 21)),
               tolerance = 0.02)
  treated <- w[w$Treatment != "Control", ]
  expect_true(all(treated$TGI_Lower <= treated$TGI & treated$TGI <= treated$TGI_Upper))
  expect_match(r$tolerability_rule, "upper 95% bound")
  # Each animal's own nadir, with the day it happened.
  wl <- r$weight_loss_data
  expect_true(all(c("Nadir_Day", "Over_Threshold") %in% names(wl)))
  expect_true(all(wl$Nadir_Day[wl$Treatment == "Toxic"] == 21))
  # The threshold is in percent; a fraction is refused.
  expect_error(therapeutic_window_metric(r20_window_df(), reference_group = "Control",
                                         adjust_tumor_weight = FALSE,
                                         tolerability_threshold = 0.2), "percent")
})

# Control, A, B and the combination measured on days 0 and 21, 6 animals each;
# day-21 volumes spread symmetrically around the given means, so the survivor
# estimand reproduces the means exactly.
r20_bliss_df <- function(means, spread = 0.1) {
  f <- 1 + spread * c(-1, -0.5, 0, 0, 0.5, 1)
  do.call(rbind, lapply(names(means), function(arm) do.call(rbind, lapply(1:6, function(i) {
    data.frame(ID = i, Treatment = arm, Day = c(0, 21),
               Volume = c(100, means[[arm]] * f[i]))
  }))))
}

test_that("R20.19: the synergy verdict is symmetric and rests on the interval", {
  syn <- function(means, n_boot, spread = 0.1) quiet(analyze_drug_synergy(
    r20_bliss_df(means, spread), drug_a_name = "A", drug_b_name = "B",
    combo_name = "AB", reference_group = "C", endpoint_method = "survivors",
    endpoint_day = 21, n_boot = n_boot, seed = 1, verbose = FALSE))
  # Bliss expects FE 0.4 + 0.5 - 0.2 = 0.7, a combination mean of 300.
  above <- syn(c(C = 1000, A = 600, B = 500, AB = 250), n_boot = 0)   # excess +0.05
  below <- syn(c(C = 1000, A = 600, B = 500, AB = 350), n_boot = 0)   # excess -0.05
  expect_equal(above$bliss_independence$difference, 0.05, tolerance = 1e-8)
  expect_match(above$overall_assessment, "^Additive \\(no interval")   # was "Synergy"
  expect_match(below$overall_assessment, "^Additive \\(no interval")   # was "Additivity"
  expect_match(above$verdict_rule, "No interval")
  # With an interval: a clear excess is synergy; a small, noisy one is not.
  clear <- syn(c(C = 1000, A = 600, B = 500, AB = 100), n_boot = 500)
  noisy <- syn(c(C = 1000, A = 600, B = 500, AB = 250), n_boot = 500, spread = 0.9)
  expect_identical(clear$overall_assessment, "Synergy")
  expect_true(isTRUE(clear$bliss_independence$synergy))
  ci <- noisy$synergy_ci[noisy$synergy_ci$Metric == "Bliss_Excess_FE", ]
  expect_true(ci$CI_Lower < 0 && ci$CI_Upper > 0)
  expect_identical(noisy$overall_assessment,
                   "Additive (no departure from Bliss detected)")    # was "Synergy"
  expect_false(noisy$bliss_independence$synergy)
})

test_that("R20.14: an animal with no usable volume or a missing volume no longer derails dose-response", {
  # Four animals never have a positive volume. The package's old dose demo had
  # exactly that (negative day-0 volumes, then NaN); the dataset was replaced
  # in v0.29.0 (R20.52), so the case is built here.
  set.seed(14)
  dr <- do.call(rbind, lapply(c(0, 10, 50, 100), function(dose) do.call(rbind, lapply(1:5, function(i) {
    days <- seq(0, 14, 2)
    v <- 80 * exp((0.15 - 0.001 * dose) * days + stats::rnorm(length(days), 0, 0.05))
    if (i == 1) v[] <- 0                                   # one never-measurable animal per dose
    data.frame(Treatment = "HDACi", Dose = dose, Cage = dose, ID = i, Day = days, Volume = v)
  }))))
  r <- quiet(dose_response_statistics(dr, cage_column = "Cage", verbose = FALSE))  # was an error
  expect_equal(r$statistics$growth_rate_animals_left_out, 4L)
  expect_true(is.finite(r$statistics$growth_dose_p_value))
  # Missing volumes after an animal's death are not imputed as shrinkage.
  set.seed(6)
  d <- do.call(rbind, lapply(c(0, 10, 30), function(dose) do.call(rbind, lapply(1:6, function(i) {
    days <- seq(0, 12, 2)
    data.frame(ID = i, Treatment = "X", Dose = dose, Day = days,
               Volume = 100 * exp((0.12 - 0.002 * dose) * days + stats::rnorm(7, 0, 0.05)))
  }))))
  died <- d$Dose == 30 & d$ID %in% 1:2 & d$Day > 6
  d_na <- d; d_na$Volume[died] <- NA
  gr <- function(x) quiet(dose_response_statistics(x, endpoint_day = 6,
                                                   verbose = FALSE))$statistics$growth_model
  expect_equal(stats::coef(gr(d_na)), stats::coef(gr(d[!died, ])), tolerance = 1e-10)
})

test_that("R20.16: dose-response analyses one agent's series and a validated control", {
  data(master_synthetic_data, package = "mouseExperiment", envir = environment())
  m <- master_synthetic_data
  dr <- function(...) quiet(dose_response_statistics(m, cage_column = "Cage",
                                                     verbose = FALSE, ...))
  expect_error(dr(), "treatments =")                   # was pooled onto one dose axis
  expect_error(dr(treatments = c("Drug_A Mid", "Drug_A Mid + Drug_B")),
               "Dose 15 holds more than one arm")
  expect_error(dr(reference_group = "does-not-exist",
                  treatments = c("Drug_A Low", "Drug_A Mid", "Drug_A High")),
               "not in column")
  a <- dr(treatments = c("Drug_A Low", "Drug_A Mid", "Drug_A High"))
  expect_identical(a$series$control, "Vehicle")
  expect_setequal(unique(a$analysis_data$Treatment),
                  c("Vehicle", "Drug_A Low", "Drug_A Mid", "Drug_A High"))
  # A vehicle arm coded with a missing dose is the control, not dropped.
  m_na <- m; m_na$Dose[m_na$Treatment == "Vehicle"] <- NA
  b <- quiet(dose_response_statistics(m_na, cage_column = "Cage", verbose = FALSE,
                                      reference_group = "Vehicle",
                                      treatments = c("Drug_A Low", "Drug_A Mid", "Drug_A High")))
  expect_equal(b$statistics$ec50, a$statistics$ec50)
  expect_equal(b$tgi_table, a$tgi_table)
})

# One agent at `doses`, 6 animals per dose, measured on days 0 and 14; the day-14
# volume follows a 4-parameter log-logistic curve.
r20_dr_curve <- function(doses, ec50 = 20, bottom = 50, top = 1500, slope = 1.5,
                         sd = 120, seed = 3) {
  set.seed(seed)
  do.call(rbind, lapply(doses, function(dz) do.call(rbind, lapply(1:6, function(i) {
    mu <- bottom + (top - bottom) / (1 + (max(dz, 1e-9) / ec50)^slope)
    data.frame(ID = i, Treatment = "X", Dose = dz, Day = c(0, 14),
               Volume = c(100, max(0, stats::rnorm(1, mu, sd))))
  }))))
}

test_that("R20.18: the EC50 is ED50 with a positive, log-scale interval, and its limits are flagged", {
  st <- quiet(dose_response_statistics(r20_dr_curve(c(0, 3, 10, 30, 100, 300), bottom = 0),
                                       verbose = FALSE))$statistics
  skip_if(is.null(st$dr_model), "drc unavailable")
  expect_equal(st$ec50, unname(drc::ED(st$dr_model, 50, display = FALSE)[1, "Estimate"]),
               tolerance = 1e-8)
  expect_gte(st$lower_limit, 0)                          # constrained
  ci <- st$ec50_ci
  expect_gt(ci[["lower"]], 0)
  # Symmetric on log dose, unless the profile likelihood raised the upper end
  # (v0.74.0).
  if (identical(st$ec50_interval_method, "delta method on log dose")) {
    expect_equal(log(ci[["upper"]]) - log(st$ec50), log(st$ec50) - log(ci[["lower"]]),
                 tolerance = 1e-8)
  } else {
    expect_gte(log(ci[["upper"]]) - log(st$ec50), log(st$ec50) - log(ci[["lower"]]) - 1e-8)
  }
  expect_true(st$ec50_in_range)
  expect_identical(st$ec50_note, "")
  # Four dose levels: LL.5 is not considered, and a 4-parameter curve through
  # four dose means is flagged; so is an EC50 below the lowest dose.
  st4 <- quiet(dose_response_statistics(r20_dr_curve(c(0, 10, 30, 100), ec50 = 2, sd = 60),
                                        verbose = FALSE))$statistics
  expect_identical(st4$dr_model_type, "symmetric")
  expect_false(st4$ec50_in_range)
  expect_match(st4$ec50_note, "outside the tested doses")
  expect_match(st4$ec50_note, "4 parameters for 4 dose levels")
  expect_null(st4$dr_lack_of_fit)
})

test_that("R20.20: the Jonckheere-Terpstra test is two-sided", {
  skip_if_not_installed("clinfun")
  r <- quiet(dose_response_statistics(r20_dr_curve(c(0, 3, 10, 30, 100, 300)),
                                      verbose = FALSE))
  jt <- r$trend_test$jonckheere_test
  expect_identical(jt$alternative_used, "two.sided")      # was chosen from the data
  expect_identical(jt$direction, "decreasing")
  ad <- r$analysis_data
  ref <- clinfun::jonckheere.test(ad$Volume, ad$Dose, alternative = "two.sided")
  expect_equal(jt$p.value, ref$p.value)
})
