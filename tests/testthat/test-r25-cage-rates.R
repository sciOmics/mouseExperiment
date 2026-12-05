# R25-G (CODE_REVIEW.md R25.17, decided 2026-12-03 and 2026-12-04): cages that
# differ in growth rate. The default model assumes they do not, and says so;
# cage_growth_rates = TRUE gives each cage its own rate.

.pkg <- tryCatch(getNamespace("mouseExperiment"), error = function(e) NULL)
skip_if(is.null(.pkg), "mouseExperiment namespace not loadable")
g <- function(nm) get(nm, envir = .pkg)
tg <- function(...) suppressWarnings(suppressMessages(tumor_growth_statistics(
  master_synthetic_data, reference_group = "Vehicle", plots = FALSE,
  include_diagnostics = FALSE, ...)))

test_that("the caveat says what is assumed and what to do, in each place's words", {
  cav <- g("me_cage_rate_caveat")
  m <- cav("model")
  expect_match(m, "assumes that cages do not differ in growth rate", fixed = TRUE)
  expect_match(m, "9 to 28 %", fixed = TRUE)
  expect_match(m, "cage_growth_rates = TRUE", fixed = TRUE)
  expect_match(m, 'perm_spec(unit = "cage")', fixed = TRUE)
  d <- cav("model", dashboard = TRUE)
  expect_match(d, "Cages may differ in growth rate", fixed = TRUE)
  expect_false(grepl("cage_growth_rates|perm_spec", d))
  expect_match(cav("permutation"), "12 to 19 %", fixed = TRUE)
  expect_match(cav("bayes"), "about 79 %", fixed = TRUE)
  expect_false(grepl("cage_growth_rates", cav("bayes", dashboard = TRUE), fixed = TRUE))
})

test_that("cages nested in arms: the default model carries the caveat", {
  r <- tg()
  expect_identical(r$summary$model_specification$cage_structure, "nested_replicated")
  expect_identical(r$cage_rate_caveat, g("me_cage_rate_caveat")("model"))
  expect_true(r$cage_rate_caveat %in% r$summary$notes)
  expect_false(grepl("(0 + Day | Cage)", r$summary$model_specification$random_effects, fixed = TRUE))
})

test_that("cage_growth_rates = TRUE gives each cage its own growth rate", {
  r <- tg(cage_growth_rates = TRUE)
  expect_match(r$summary$model_specification$random_effects, "(1 | Cage) + (0 + Day | Cage)",
               fixed = TRUE)
  expect_identical(r$summary$model_specification$cage_placement, "random intercept and growth rate")
  expect_null(r$cage_rate_caveat)
  vc <- as.data.frame(lme4::VarCorr(r$model))
  expect_true(any(grepl("^Cage", vc$grp) & vc$var1 %in% "Day"))
  expect_true(any(grepl("its own growth rate", r$summary$notes, fixed = TRUE)))
})

test_that("cage_growth_rates = TRUE where cage is not a random intercept is ignored, with a warning", {
  d <- master_synthetic_data
  expect_warning(
    r <- suppressMessages(tumor_growth_statistics(d, cage_column = NULL, reference_group = "Vehicle",
                                                  plots = FALSE, include_diagnostics = FALSE,
                                                  cage_growth_rates = TRUE)),
    "cage_growth_rates = TRUE was not used")
  expect_false(grepl("| Cage)", r$summary$model_specification$random_effects, fixed = TRUE))
  expect_null(r$cage_rate_caveat)
  # The AUC path has no growth-rate test, and no caveat.
  expect_null(tg(model_type = "auc")$cage_rate_caveat)
})

test_that("the randomization test with animals as the unit carries the caveat", {
  pt <- function(unit, ...) suppressWarnings(trajectory_permutation_test(
    master_synthetic_data[master_synthetic_data$Treatment %in% c("Vehicle", "Drug_B"), ],
    spec = perm_spec(unit = unit, n_perm = 99, seed = 1), ...))
  expect_identical(pt("mouse")$cage_caveat, g("me_cage_rate_caveat")("permutation"))
  expect_null(pt("cage")$cage_caveat)
  expect_null(pt("mouse", cage_column = NULL)$cage_caveat)
})

test_that("the Bayesian result carries the caveat too", {
  src <- paste(deparse(bayesian_tumor_growth), collapse = "\n")
  expect_match(src, 'me_cage_rate_caveat("bayes")', fixed = TRUE)
  expect_match(src, "cage_rate_caveat = cage_rate_caveat", fixed = TRUE)
})

test_that("the dashboard offers the option, passes it on and shows the caveat", {
  ui <- paste(as.character(g("tumorGrowthUI")("tg")), collapse = "\n")
  expect_match(ui, 'id="tg-tg_cage_growth_rates"', fixed = TRUE)
  box <- regmatches(ui, regexpr('<input id="tg-tg_cage_growth_rates"[^>]*>', ui))
  expect_false(grepl("checked", box))
  src <- gsub("\\s+", " ", paste(deparse(g("tumor_growth_server")), collapse = " "))
  expect_match(src, "tg_args$cage_growth_rates <- TRUE", fixed = TRUE)
  expect_match(src, "tg_cage_rate_caveat_ui(res)", fixed = TRUE)
  expect_match(src, 'me_cage_rate_caveat("permutation", dashboard = TRUE)', fixed = TRUE)
  res <- list(cage_rate_caveat = "x", model_type_used = "lme4")
  expect_identical(g("tg_cage_rate_caveat_text")(res), g("me_cage_rate_caveat")("model", dashboard = TRUE))
  res$model_type_used <- "bayes_tg"
  expect_identical(g("tg_cage_rate_caveat_text")(res), g("me_cage_rate_caveat")("bayes", dashboard = TRUE))
  expect_null(g("tg_cage_rate_caveat_text")(list()))
})
