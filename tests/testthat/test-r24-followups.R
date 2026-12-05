# What implementing Round 24 found (CODE_REVIEW.md R24.9 to R24.14, R24-F):
# Toxicity's plot download, the navbar (its browser test is in
# test-shiny_app.R), an all-female Sex column, a one-sex covariate, the Weight
# demo's growth rates, and the per-arm randomisation tests made optional.

.pkg <- tryCatch(getNamespace("mouseExperiment"), error = function(e) NULL)
skip_if(is.null(.pkg), "mouseExperiment namespace not loadable")
g <- function(nm) get(nm, envir = .pkg)
warnings_of <- function(expr) {
  w <- character()
  withCallingHandlers(suppressMessages(expr), warning = function(c) {
    w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning")
  })
  w
}
weight_days <- function() {
  d <- suppressMessages(calculate_dates(weight_synthetic_data, reference_date = "March 1",
                                        year = 2025))
  names(d) <- make.names(names(d))
  d
}

# ---- R24.9: Toxicity's plot download ---------------------------------------------------------

test_that("R24.9: the active-plot download draws from the plot reactives, not the outputs", {
  src <- unlist(strsplit(paste(dash_source("R", "mod_toxicity_downloads.R"), collapse = "\n"), "\n"))
  src <- paste(sub("#.*$", "", src), collapse = "\n")   # the code, not its comments
  # A real session refuses to read an output back; only testServer() allows it.
  expect_false(grepl("output$tox_km_plot()", src, fixed = TRUE))
  expect_false(grepl('output[["tox_trajectory_plot"]]()', src, fixed = TRUE))
  expect_true(grepl("plots$km()", src, fixed = TRUE))
  expect_true(grepl("plots$traj()", src, fixed = TRUE))
})

test_that("R24.9: each body-weight plot downloads as the PNG shown", {
  skip_if_not_installed("shiny", minimum_version = "1.5.0")
  rv <- shiny::reactiveValues(
    uploaded_data = utils::read.csv(system.file("sample_data", "all_features_synthetic_data.csv",
                                                package = "mouseExperiment"),
                                    stringsAsFactors = FALSE),
    data_valid = TRUE, session_id = NULL,
    settings = list(col_id = "ID", col_day = "Day", time_method = "day",
                    col_volume = "Volume", volume_method = "precalculated",
                    col_treatment = "Treatment", col_cage = "Cage", col_weight = "Weight",
                    control_group = "Vehicle", volume_units = "mm3",
                    randomisation_unit = "mouse"))
  shiny::isolate(g("ensure_preprocessed")(rv))
  suppressWarnings(shiny::testServer(g("toxicity_server"), args = list(rv = rv), {
    session$setInputs(tox_model_type = "bw", tox_adjust_tumor = TRUE, tox_tumor_density = 1,
                      tox_covariates = "volume", tox_estimation = "REML", tox_threshold = 20,
                      tox_baseline_day = "first", run_tox_analysis = 1)
    for (sel in c("trajectory", "km")) {
      session$setInputs(tox_bw_plot_selector = sel)
      f <- output$download_tox_active_plot
      expect_identical(readBin(f, "raw", 4L), as.raw(c(0x89, 0x50, 0x4e, 0x47)), info = sel)
      expect_gt(file.size(f), 10000)
    }
  }))
})

# ---- R24.10: the navbar ------------------------------------------------------------------------

test_that("R24.10: the centred tabs are as wide as their tabs, and follow the name when narrow", {
  css <- paste(readLines(system.file("www", "css", "custom.css", package = "mouseExperiment")),
               collapse = "\n")
  centre <- regmatches(css, regexpr("\\.navbar-nav\\.navbar-center \\{[^}]*\\}", css))
  expect_match(centre, "width: max-content", fixed = TRUE)
  expect_match(css, "(min-width: 768px) and (max-width: 1379.98px)", fixed = TRUE)
  expect_match(css, "html body { padding-top: 120px; }", fixed = TRUE)
})

# ---- R24.11: an all-female Sex column ---------------------------------------------------------

test_that("R24.11: read_study_csv() reads a sex column of only F as text", {
  d <- data.frame(ID = 1:4, Treatment = "Vehicle", Day = 0, Volume = 100, Sex = "F",
                  Necrotic = c("F", "T", "F", "F"))
  f <- tempfile(fileext = ".csv")
  utils::write.csv(d, f, row.names = FALSE)
  expect_true(is.logical(utils::read.csv(f)$Sex))     # what read.csv() does
  r <- read_study_csv(f)
  expect_identical(r$Sex, rep("F", 4))
  # Only the sex column: a T/F flag column is still a logical.
  expect_identical(r$Necrotic, c(FALSE, TRUE, FALSE, FALSE))
  # "Gender", a missing value, a semicolon file.
  names(d)[5] <- "Gender"; d$Gender[2] <- NA
  utils::write.csv2(d, f, row.names = FALSE, na = "")
  expect_identical(read_study_csv(f)$Gender, c("F", NA, "F", "F"))
  # Both sexes: text, as before.
  d$Gender <- c("F", "M", "F", "M")
  utils::write.csv(d, f, row.names = FALSE)
  expect_identical(read_study_csv(f)$Gender, c("F", "M", "F", "M"))
})

# ---- R24.12: a covariate with one sex ---------------------------------------------------------

test_that("R24.12: with one sex, sex is left out of the body-weight model, with a warning", {
  d <- data_template()
  d <- d[d$Sex == "F", ]
  w <- warnings_of(fit <- analyze_body_weight(d, sex_column = "Sex", covariates = "sex",
                                              cage_column = "Cage", volume_units = "mm3",
                                              reference_group = "Vehicle"))
  expect_true(any(grepl('Every animal\'s sex is "F", so sex was left out', w, fixed = TRUE)))
  expect_identical(fit$model_info$fixed_formula, "Treatment * Day")
  # It failed, and the message blamed convergence.
  expect_false(any(grepl("contrasts can be applied", w, fixed = TRUE)))
  # Both sexes: a covariate, without the warning.
  w2 <- warnings_of(fit2 <- analyze_body_weight(data_template(), sex_column = "Sex",
                                                covariates = "sex", cage_column = "Cage",
                                                volume_units = "mm3", reference_group = "Vehicle"))
  expect_false(any(grepl("so sex was left out", w2, fixed = TRUE)))
  expect_true(any(grepl("Sex", names(lme4::fixef(fit2$model)))))
  # A model that cannot be fitted no longer says it did not converge.
  src <- paste(dash_source("R", "analyze_body_weight.R"), collapse = "\n")
  expect_false(grepl("Mixed model failed to converge", src, fixed = TRUE))
})

test_that("R24.12: the dashboard offers Sex only when the data have both sexes", {
  ch <- g("tox_covariate_choices")
  expect_identical(unname(ch(TRUE, c("F", "M", NA), adjust_tumor = FALSE)),
                   c("volume", "sex", "initial_mass"))
  expect_identical(unname(ch(TRUE, c("F", "F", NA), adjust_tumor = FALSE)),
                   c("volume", "initial_mass"))
  expect_identical(unname(ch(TRUE, c(FALSE, FALSE), adjust_tumor = TRUE)), "initial_mass")
  expect_identical(unname(ch(FALSE, NULL)), "initial_mass")
  expect_identical(names(ch(TRUE, c("F", "M"), adjust_tumor = FALSE)),
                   c("Tumor Volume", "Sex", "Initial Mass"))
})

# ---- R24.13: the Weight demo's growth rates ---------------------------------------------------

test_that("R24.13: each Weight demo tumour grows at its own rate", {
  d <- weight_days()
  key <- paste(d$Treatment, d$Ear.Tag)
  rate <- vapply(split(d, key), function(x)
    stats::coef(stats::lm(log(Tumor.Volume) ~ Day, x))[[2]], numeric(1))
  arm <- sub(" [^ ]+$", "", names(rate))
  cv <- tapply(rate, arm, function(r) stats::sd(r) / mean(r))
  # Every arm's animals differ by about 12 %; they differed by under 1 %.
  expect_true(all(cv > 0.08 & cv < 0.2))
  # The arms' order is kept.
  m <- tapply(rate, arm, mean)
  expect_identical(names(sort(m)), c("Drug A + B", "Drug B", "DMSO", "Drug A"))
  # Drug A grows like DMSO, and the randomisation test agrees with the model.
  # With rates alike to 1 %, it gave p = 0.04 against the model's 0.60.
  pt <- suppressWarnings(suppressMessages(trajectory_permutation_test(
    d, time_column = "Day", volume_column = "Tumor.Volume", treatment_column = "Treatment",
    id_column = "Ear.Tag", reference_group = "DMSO", spec = perm_spec(n_perm = 99, seed = 1))))
  a <- pt$by_arm[pt$by_arm$Treatment == "Drug A", ]
  expect_gt(a$P_Value, 0.3)
  expect_null(a$Model_P)   # R25.28: the chi-square p is no longer in the table
  expect_lt(pt$by_arm$P_Value[pt$by_arm$Treatment == "Drug A + B"], 0.05)
})

# ---- R24.14: the per-arm randomisation tests, optional ----------------------------------------

test_that("R24.14: perm_spec(by_arm = FALSE) runs the overall test alone", {
  expect_true(perm_spec()$by_arm)
  s <- perm_spec(n_perm = 19, seed = 1, by_arm = FALSE)
  expect_false(s$by_arm)
  expect_true(any(grepl("each arm vs ref.  : no", utils::capture.output(print(s)), fixed = TRUE)))
  expect_error(perm_spec(by_arm = NA), "TRUE or FALSE")
  expect_error(perm_spec(by_arm = "yes"), "TRUE or FALSE")
  d <- weight_days()
  run <- function(spec) suppressWarnings(suppressMessages(trajectory_permutation_test(
    d, time_column = "Day", volume_column = "Tumor.Volume", treatment_column = "Treatment",
    id_column = "Ear.Tag", reference_group = "DMSO", spec = spec)))
  off <- run(s)
  on  <- run(perm_spec(n_perm = 19, seed = 1))
  expect_null(off$by_arm)
  expect_identical(nrow(on$by_arm), 3L)
  # The overall test is the same either way.
  expect_identical(off$p_value, on$p_value)
  expect_identical(off$perm_statistics, on$perm_statistics)
  # A spec saved before 0.65.0 has no by_arm, and runs the per-arm tests.
  old <- unclass(perm_spec(n_perm = 19, seed = 1)); old$by_arm <- NULL
  expect_identical(nrow(run(structure(old, class = "perm_spec"))$by_arm), 3L)
})

test_that("R24.14: the dashboard's checkbox reaches the call and the R script", {
  pc <- g("tg_perm_call")
  expect_identical(deparse(pc("mouse", 999)),
                   'perm_spec(unit = "mouse", n_perm = 999L, seed = 20260730L)')
  expect_identical(paste(deparse(pc("cage", 199, by_arm = FALSE)), collapse = ""),
                   'perm_spec(unit = "cage", n_perm = 199L, seed = 20260730L, by_arm = FALSE)')
  expect_false(eval(pc("mouse", 99, by_arm = FALSE), asNamespace("mouseExperiment"))$by_arm)
  html <- paste(as.character(g("tumorGrowthUI")("tg")), collapse = " ")
  expect_match(html, 'id="tg-tg_perm_by_arm"', fixed = TRUE)
  expect_match(html, "Also test each arm against the reference", fixed = TRUE)
  src <- paste(dash_source("R", "mod_tumor_growth.R"), collapse = "\n")
  expect_match(src, "by_arm = !isFALSE(input$tg_perm_by_arm)", fixed = TRUE)
})
