# Reference values and argument sensitivity (CODE_REVIEW.md Round 25, R25.41).
#
# The 2026-12-03 review made 44 one-line mutations; 12 left the suite green: a
# halved Cox or randomisation p, narrower synergy, therapeutic-window, EC50 and
# growth-delay intervals, four ignored arguments, and `>=` -> `>` at the volume
# limit. Each test below fails under one of them. The references are computed
# here, from the packages the functions call (coxphf, survival, lme4, drc), or
# from the same draws with the quantile levels written out.

.pkg <- tryCatch(getNamespace("mouseExperiment"), error = function(e) NULL)
skip_if(is.null(.pkg), "mouseExperiment namespace not loadable")
g <- function(nm) get(nm, envir = .pkg)

# One row per animal: a reference arm with events and a treated arm.
surv_two_arms <- function(trt_events) {
  data.frame(
    ID = 1:16,
    Treatment = rep(c("Ctrl", "Trt"), each = 8),
    Time = c(5, 7, 8, 10, 12, 13, 15, 20,
             9, 11, 14, 16, 18, 21, 24, 30),
    Event = c(1, 1, 1, 1, 1, 1, 0, 1, trt_events),
    stringsAsFactors = FALSE)
}

# ---- Survival: Firth and Cox against their packages ---------------------------

test_that("R25.41: Firth's HR, interval and p are coxphf's", {
  skip_if_not_installed("coxphf")
  df <- surv_two_arms(rep(0, 8))              # no events in the treated arm
  res <- suppressWarnings(survival_statistics(
    df, time_column = "Time", event_column = "Event", reference_group = "Ctrl",
    p_adjust_method = "none", verbose = FALSE))
  expect_identical(res$method_used, "coxphf")
  df$grp <- factor(df$Treatment, levels = c("Ctrl", "Trt"))
  ref <- coxphf::coxphf(survival::Surv(Time, Event) ~ grp, data = df,
                        maxit = 1000, maxstep = 0.05)
  row <- res$results[res$results$Group == "Trt", ]
  expect_equal(row$HR, unname(exp(ref$coefficients)), tolerance = 1e-8)
  expect_equal(c(row$CI_Lower, row$CI_Upper), unname(c(ref$ci.lower, ref$ci.upper)),
               tolerance = 1e-8)
  expect_equal(row$P_Value_Unadjusted, unname(ref$prob), tolerance = 1e-8)
})

test_that("R25.41: Cox HRs, intervals and p-values are summary(coxph)'s, then adjusted", {
  df <- rbind(surv_two_arms(c(1, 1, 0, 1, 1, 0, 1, 0)),
              data.frame(ID = 17:24, Treatment = "Trt2",
                         Time = c(6, 9, 12, 14, 17, 19, 23, 28),
                         Event = c(1, 0, 1, 1, 0, 1, 1, 0)))
  res <- suppressWarnings(survival_statistics(
    df, time_column = "Time", event_column = "Event", reference_group = "Ctrl",
    p_adjust_method = "holm", verbose = FALSE))
  expect_identical(res$method_used, "cox")
  df$grp <- factor(df$Treatment, levels = c("Ctrl", "Trt", "Trt2"))
  s <- summary(survival::coxph(survival::Surv(Time, Event) ~ grp, data = df))
  for (a in c("Trt", "Trt2")) {
    row <- res$results[res$results$Group == a, ]
    k <- paste0("grp", a)
    expect_equal(row$HR, unname(s$conf.int[k, "exp(coef)"]), tolerance = 1e-8)
    expect_equal(c(row$CI_Lower, row$CI_Upper),
                 unname(s$conf.int[k, c("lower .95", "upper .95")]), tolerance = 1e-8)
    expect_equal(row$P_Value_Unadjusted, unname(s$coefficients[k, "Pr(>|z|)"]),
                 tolerance = 1e-8)
  }
  arms <- res$results$Group != "Ctrl"
  expect_equal(res$results$P_Value[arms],
               stats::p.adjust(res$results$P_Value_Unadjusted[arms], "holm"))
})

# ---- The randomisation test on a design small enough to enumerate --------------

test_that("R25.41: the exact randomisation p is the share of all 20 assignments", {
  set.seed(5)
  days <- c(0, 3, 6, 9)
  df <- do.call(rbind, lapply(1:6, function(i) {
    rate <- if (i <= 3) 0.25 else 0.08
    data.frame(ID = i, Treatment = if (i <= 3) "Ctrl" else "Trt", Day = days,
               Volume = 100 * exp(rate * days + stats::rnorm(4, 0, 0.05)))
  }))
  res <- suppressWarnings(trajectory_permutation_test(
    df, cage_column = NULL, spec = perm_spec(unit = "mouse", seed = 1)))
  expect_true(res$exhaustive)
  # The statistic (0.72.0): the one-way ANOVA F of the animals' growth rates
  # (each animal's least-squares slope of log volume on day), for every split
  # of the six animals into two arms of three.
  rate <- vapply(split(df, df$ID), function(s) unname(stats::coef(stats::lm(log(Volume) ~ Day, s))[2]),
                 numeric(1))
  f_of <- function(trt) unname(stats::oneway.test(rate ~ trt, var.equal = TRUE)$statistic)
  observed <- f_of(rep(c("Ctrl", "Trt"), each = 3))
  stats_all <- apply(utils::combn(6, 3), 2, function(ctrl_ids) {
    lab <- rep("Trt", 6)
    lab[ctrl_ids] <- "Ctrl"
    f_of(lab)
  })
  expect_equal(res$observed_statistic, observed, tolerance = 1e-6)
  expect_equal(res$p_value, mean(stats_all >= observed - 1e-9))
  expect_equal(res$p_value, 0.1)     # the observed split and its mirror image
})

# ---- Intervals: the levels are 95 % -------------------------------------------

test_that("R25.41: the synergy interval is the 2.5 % and 97.5 % quantiles of the model draws", {
  d <- master_synthetic_data
  arms <- c("Vehicle", "Drug_A Mid", "Drug_B", "Drug_A Mid + Drug_B")
  s <- suppressWarnings(suppressMessages(analyze_drug_synergy(
    d, drug_a_name = arms[2], drug_b_name = arms[3], combo_name = arms[4],
    reference_group = "Vehicle", cage_column = "Cage", n_boot = 400, seed = 7,
    verbose = FALSE)))
  ep <- g("endpoint_volumes")(
    d, id_column = "ID", treatment_column = "Treatment", time_column = "Day",
    volume_column = "Volume", cage_column = "Cage", endpoint_method = "model",
    arms = arms, zero_floor = g("me_zero_floor")("mm3", NULL), volume_units = "mm3")
  expect_equal(ep$endpoint_day, s$eval_time_point)
  lm_ <- g("me_draw_logmeans")(ep$model, g("me_beta_draws")(ep$model, 400L, 7), arms,
                               ep$endpoint_day)
  fe <- 1 - exp(lm_[, 2:4] - lm_[, 1])
  bliss <- fe[, 3] - (fe[, 1] + fe[, 2] - fe[, 1] * fe[, 2])
  row <- s$synergy_ci[s$synergy_ci$Metric == "Bliss_Excess_FE", ]
  expect_equal(c(row$CI_Lower, row$CI_Upper),
               stats::quantile(bliss, c(0.025, 0.975), names = FALSE), tolerance = 1e-10)
  row <- s$synergy_ci[s$synergy_ci$Metric == "TGI_Combo_pct", ]
  expect_equal(c(row$CI_Lower, row$CI_Upper),
               stats::quantile(100 * fe[, 3], c(0.025, 0.975), names = FALSE),
               tolerance = 1e-10)
})

test_that("R25.41: the therapeutic window's TGI interval is the 2.5 % and 97.5 % quantiles", {
  d <- master_synthetic_data
  arms <- c("Drug_A High", "Drug_A Low", "Vehicle")
  ep <- g("endpoint_volumes")(
    d[d$Treatment %in% arms, ], id_column = "ID", treatment_column = "Treatment",
    time_column = "Day", volume_column = "Volume", endpoint_method = "model",
    arms = arms, zero_floor = 2, volume_units = "mm3")
  ci <- g("twm_model_tgi_ci")(ep$model, arms, "Vehicle", ep$endpoint_day,
                              n_draws = 500L, seed = 3)
  lm_ <- g("me_draw_logmeans")(ep$model, g("me_beta_draws")(ep$model, 500L, 3), arms,
                               ep$endpoint_day)
  for (a in c("Drug_A High", "Drug_A Low")) {
    expect_equal(unlist(ci[ci$Treatment == a, c("TGI_Lower", "TGI_Upper")], use.names = FALSE),
                 stats::quantile(100 * (1 - exp(lm_[, a] - lm_[, "Vehicle"])),
                                 c(0.025, 0.975), names = FALSE),
                 tolerance = 1e-10)
  }
  # The public function reports an interval of that kind around its TGI.
  tw <- suppressWarnings(suppressMessages(therapeutic_window_metric(
    d, reference_group = "Vehicle", volume_units = "mm3", n_boot = 300, seed = 4)))
  w <- tw$window_table[tw$window_table$Treatment == "Drug_A Low", ]
  expect_true(w$TGI_Lower < w$TGI && w$TGI < w$TGI_Upper)
})

test_that("R25.41: the EC50 interval is drc's delta-method SE on log dose with a t(0.975) quantile", {
  skip_if_not_installed("drc")
  dr <- suppressWarnings(suppressMessages(dose_response_statistics(
    master_synthetic_data, treatments = c("Drug_A Low", "Drug_A Mid", "Drug_A High"),
    reference_group = "Vehicle", cage_column = "Cage", verbose = FALSE)))
  st <- dr$statistics
  ed <- drc::ED(st$dr_model, 50, interval = "delta", display = FALSE)
  expect_equal(st$ec50, unname(ed[1, "Estimate"]))
  q <- stats::qt(0.975, stats::df.residual(st$dr_model))
  se_log <- unname(ed[1, "Std. Error"]) / st$ec50
  delta <- st$ec50 * exp(c(-1, 1) * q * se_log)
  # The lower end is the delta method's; the upper end is it or, when larger,
  # the profile likelihood's (v0.74.0).
  expect_equal(unname(st$ec50_ci[["lower"]]), delta[1], tolerance = 1e-10)
  if (identical(st$ec50_interval_method, "delta method on log dose")) {
    expect_equal(unname(st$ec50_ci[["upper"]]), delta[2], tolerance = 1e-10)
  } else {
    expect_gt(unname(st$ec50_ci[["upper"]]), delta[2])
  }
})

test_that("R25.41: the growth-delay interval is the 2.5 % and 97.5 % bootstrap quantiles", {
  d <- master_synthetic_data[master_synthetic_data$Treatment %in% c("Vehicle", "Drug_A Low"), ]
  gd <- suppressWarnings(suppressMessages(growth_delay(
    d, volume = 500, reference_group = "Vehicle", n_boot = 200, seed = 3)))
  # Kaplan-Meier medians from survival, Inf when not reached.
  km_median <- function(time, event) {
    if (!any(event == 1L)) return(Inf)
    m <- unname(summary(survival::survfit(survival::Surv(time, event) ~ 1))$table["median"])
    if (is.na(m)) Inf else m
  }
  pa <- gd$per_animal
  arms <- c("Vehicle", "Drug_A Low")
  by_arm <- split(pa, factor(pa$Treatment, levels = arms))
  set.seed(3, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  boot <- vapply(seq_len(200), function(b) vapply(by_arm, function(a) {
    i <- sample.int(nrow(a), nrow(a), replace = TRUE)
    km_median(a$Time[i], a$Reached[i])
  }, numeric(1)), numeric(2))
  dd <- boot[2, ] - boot[1, ]
  dd <- dd[!is.nan(dd)]
  row <- gd$delay_table[gd$delay_table$Treatment == "Drug_A Low", ]
  expect_equal(c(row$Delay_Lower, row$Delay_Upper),
               stats::quantile(dd, c(0.025, 0.975), names = FALSE, type = 1))
})

# ---- Arguments that must reach the result ---------------------------------------

test_that("R25.41: aft_survival(conf_level =) sets the interval's level", {
  pa <- suppressWarnings(survival_events(master_synthetic_data,
                                         event_column = "Survival_Censor", cage_column = "Cage"))
  fit <- function(cl) suppressWarnings(suppressMessages(aft_survival(
    pa, reference_group = "Vehicle", distribution = "weibull", conf_level = cl)))
  a95 <- fit(0.95)
  a80 <- fit(0.80)
  expect_identical(a80$conf_level, 0.80)
  r95 <- a95$time_ratios[a95$time_ratios$Treatment == "Drug_A Low", ]
  r80 <- a80$time_ratios[a80$time_ratios$Treatment == "Drug_A Low", ]
  expect_equal(r80$Time_Ratio, r95$Time_Ratio)
  half <- function(r) (log(r$Upper_CL) - log(r$Lower_CL)) / 2
  expect_equal(half(r80) / half(r95),
               stats::qt(0.90, a95$df) / stats::qt(0.975, a95$df), tolerance = 1e-8)
  expect_equal((log(r80$Upper_CL) + log(r80$Lower_CL)) / 2, log(r80$Time_Ratio),
               tolerance = 1e-8)
})

test_that("R25.41: tumor_density sets the tumour mass subtracted from body weight", {
  expect_equal(g("volume_to_mass")(1500, tumor_density = 1.1, volume_units = "mm3"), 1.65)
  expect_equal(g("volume_to_mass")(1.5, tumor_density = 1.1, volume_units = "cm3"), 1.65)
  fit <- function(dens) suppressWarnings(suppressMessages(analyze_body_weight(
    master_synthetic_data, volume_column = "Volume", volume_units = "mm3",
    tumor_density = dens, reference_group = "Vehicle")))
  a <- fit(1)
  b <- fit(2)
  expect_false(isTRUE(all.equal(a$emmeans_table$Weight_Change_Per_Day,
                                b$emmeans_table$Weight_Change_Per_Day)))
})

test_that("R25.41: weight_loss_threshold(baseline_day =) sets each animal's baseline", {
  d <- master_synthetic_data
  w <- suppressWarnings(suppressMessages(weight_loss_threshold(
    d, cage_column = "Cage", threshold = 0.1, reference_group = "Vehicle",
    baseline_day = 6)))
  day6 <- d[d$Day == 6, c("ID", "Treatment", "Weight")]
  m <- merge(w$event_data, day6, by = c("ID", "Treatment"))
  expect_identical(nrow(m), nrow(w$event_data))
  expect_equal(m$Baseline_Weight, m$Weight)
  w0 <- suppressWarnings(suppressMessages(weight_loss_threshold(
    d, cage_column = "Cage", threshold = 0.1, reference_group = "Vehicle")))
  day0 <- d[d$Day == 0, c("ID", "Treatment", "Weight")]
  m0 <- merge(w0$event_data, day0, by = c("ID", "Treatment"))
  expect_equal(m0$Baseline_Weight, m0$Weight)
})

test_that("R25.41: additivity_margin sets the bands of a verdict without an interval", {
  syn <- function(margin) suppressWarnings(suppressMessages(analyze_drug_synergy(
    master_synthetic_data, drug_a_name = "Drug_A Mid", drug_b_name = "Drug_B",
    combo_name = "Drug_A Mid + Drug_B", reference_group = "Vehicle",
    cage_column = "Cage", n_boot = 0, additivity_margin = margin, verbose = FALSE)))
  excess <- syn(0.1)$bliss_independence$difference
  expect_true(excess > 0.01 && excess < 0.1)    # the fixture sits between the margins
  expect_match(syn(0.1)$overall_assessment, "^Additive \\(no interval; excess within 0.1")
  expect_match(syn(0.01)$overall_assessment, "^Synergy \\(no interval; excess above \\+0.01")
})

# ---- The volume limit: a volume at the limit is an event -------------------------

test_that("R25.41: a volume exactly at the limit is the event; just below is not", {
  df <- data.frame(
    ID = rep(1:2, each = 4), Treatment = "Vehicle", Day = rep(c(0, 3, 6, 9), 2),
    Volume = c(100, 400, 1500, 1600,
               100, 400, 1499.9, 900))
  ev <- survival_events(df, volume_column = "Volume", volume_limit = 1500)
  ev <- ev[order(ev$ID), ]
  expect_identical(as.integer(ev$Event), c(1L, 0L))
  expect_equal(ev$Time, c(6, 9))
})
