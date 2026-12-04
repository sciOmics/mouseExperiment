# The Round 25 proposals decided on 2026-12-04 (0.72.0): one multiplicity rule,
# a randomization statistic that weights animals equally, and feedback through
# GitHub Issues only (the last is tested in test-ui-notes.R and
# test-r25-dashboard.R).

.pkg <- tryCatch(getNamespace("mouseExperiment"), error = function(e) NULL)
skip_if(is.null(.pkg), "mouseExperiment namespace not loadable")
g <- function(nm) get(nm, envir = .pkg)

# ---- One multiplicity rule ------------------------------------------------------

test_that("the rule: Dunnett or Tukey for comparisons from one model, Holm otherwise", {
  rule <- g("me_default_p_adjust")
  expect_identical(rule("vs_reference", joint = TRUE), "dunnett")
  expect_identical(rule("all_pairs", joint = TRUE), "tukey")
  expect_identical(rule("custom", joint = TRUE), "holm")
  expect_identical(rule("vs_reference", joint = FALSE), "holm")
  expect_identical(rule("all_pairs", joint = FALSE), "holm")
})

test_that("tumor growth follows the rule by default, on each path and family", {
  d <- master_synthetic_data[master_synthetic_data$Treatment %in%
                               c("Vehicle", "Drug_A High", "Drug_B"), ]
  tg <- function(...) suppressWarnings(suppressMessages(tumor_growth_statistics(
    d, reference_group = "Vehicle", plots = FALSE, include_diagnostics = FALSE, ...)))
  expect_identical(tg()$p_adjust_method_used, "dunnett")
  expect_identical(tg(comparison_family = "all_pairs")$p_adjust_method_used, "tukey")
  expect_identical(tg(model_type = "auc")$p_adjust_method_used, "holm")
  # An explicit choice still wins.
  expect_identical(tg(p_adjust_method = "bonferroni")$p_adjust_method_used, "bonferroni")
})

test_that("body weight follows the rule; Cox uses Holm; power matches Tumor Growth", {
  bw <- suppressWarnings(suppressMessages(analyze_body_weight(
    master_synthetic_data, volume_column = "Volume", volume_units = "mm3",
    cage_column = "Cage", reference_group = "Vehicle")))
  expect_identical(bw$p_adjust_method_used, "dunnett")
  expect_identical(formals(survival_statistics)$p_adjust_method[[2]], "holm")
  expect_identical(formals(g("fit_survival_model"))$p_adjust_method, "holm")
  expect_identical(formals(apriori_power_analysis)$p_adjust_method[[2]], "dunnett")
  # Holm never reports a larger adjusted p-value than Bonferroni.
  p <- c(0.01, 0.02, 0.04)
  expect_true(all(stats::p.adjust(p, "holm") <= stats::p.adjust(p, "bonferroni")))
})

test_that("the Survival tab offers the correction for Cox, and passes it on", {
  ui <- paste(as.character(g("survivalUI")("surv")), collapse = "\n")
  expect_match(ui, 'id="surv-surv_p_adjust"', fixed = TRUE)
  src <- paste(deparse(g("survival_server")), collapse = "\n")
  # Both the Cox and the AFT call take it.
  expect_length(gregexpr("input$surv_p_adjust", src, fixed = TRUE)[[1]], 2L)
  expect_false(grepl("surv_aft_p_adjust", src, fixed = TRUE))
})

test_that("Help states the rule", {
  h <- paste(as.character(g("helpUI")()), collapse = " ")
  expect_match(h, "The default follows one rule on every tab", fixed = TRUE)
})

# ---- The randomization statistic ------------------------------------------------

test_that("the statistic is the F of the animals' growth rates, each counted equally", {
  d <- master_synthetic_data[master_synthetic_data$Treatment %in% c("Vehicle", "Drug_B"), ]
  res <- suppressWarnings(trajectory_permutation_test(
    d, spec = perm_spec(unit = "mouse", n_perm = 99, seed = 1)))
  key <- paste(d$Treatment, d$ID, d$Cage)
  d$lv <- log(ifelse(d$Volume <= 0, 2, d$Volume))
  rate <- vapply(split(d, key), function(s) unname(stats::coef(stats::lm(lv ~ Day, s))[2]), numeric(1))
  arm <- vapply(split(as.character(d$Treatment), key), `[`, "", 1L)
  f <- unname(stats::oneway.test(rate ~ arm, var.equal = TRUE)$statistic)
  expect_equal(res$observed_statistic, f, tolerance = 1e-8)
  expect_identical(res$n_animals_without_rate, 0L)
  expect_match(res$method, "weighted equally", fixed = TRUE)
})

test_that("an animal's weight does not depend on how long it was followed", {
  # Two arms of three animals; one fast-growing control is removed early. Its
  # rate counts as much as the others' (the old statistic gave it little).
  days <- c(0, 3, 6, 9, 12, 15)
  rates <- c(0.30, 0.10, 0.12, 0.08, 0.09, 0.10)
  df <- do.call(rbind, lapply(1:6, function(i) {
    dd <- if (i == 1) days[1:2] else days
    data.frame(ID = i, Treatment = if (i <= 3) "Ctrl" else "Trt", Day = dd,
               Volume = 100 * exp(rates[i] * dd))
  }))
  res <- suppressWarnings(trajectory_permutation_test(
    df, cage_column = NULL, spec = perm_spec(unit = "mouse", seed = 1)))
  ctrl_mean <- mean(rates[1:3]); trt_mean <- mean(rates[4:6]); grand <- mean(rates)
  ssb <- 3 * (ctrl_mean - grand)^2 + 3 * (trt_mean - grand)^2
  ssw <- sum((rates[1:3] - ctrl_mean)^2) + sum((rates[4:6] - trt_mean)^2)
  expect_equal(res$observed_statistic, ssb / (ssw / 4), tolerance = 1e-8)
})

test_that("an animal measured once is left out of the statistic, with a warning", {
  d <- master_synthetic_data[master_synthetic_data$Treatment %in% c("Vehicle", "Drug_B"), ]
  one <- d$ID == d$ID[1] & d$Treatment == d$Treatment[1] & d$Cage == d$Cage[1]
  d <- d[!one | d$Day == min(d$Day[one]), ]
  expect_warning(
    res <- trajectory_permutation_test(d, spec = perm_spec(unit = "mouse", n_perm = 99, seed = 1)),
    "1 animal\\(s\\) measured on fewer than two days")
  expect_identical(res$n_animals_without_rate, 1L)
  expect_null(res$lrt_p_asymptotic)
})

test_that("a permutation refits no model", {
  skip_if_not_installed("lme4")
  testthat::local_mocked_bindings(lmer = function(...) stop("no model fits"), .package = "lme4")
  res <- suppressWarnings(trajectory_permutation_test(
    master_synthetic_data, reference_group = "Vehicle",
    spec = perm_spec(unit = "mouse", n_perm = 199, seed = 1)))
  expect_true(is.finite(res$p_value))
  expect_true(all(is.finite(res$by_arm$P_Value)))
})
