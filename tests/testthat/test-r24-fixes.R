# The maintainer's second manual review (CODE_REVIEW.md Round 24, R24-A): the
# randomisation test's warning in plain words (R24.1), the Weight demo's two
# warnings (R24.3: a cage warning on studies without cages, and volumes at the
# zero floor), and the "Beta" badge (R24.8, issue #52).

skip_if_not_installed("shiny", minimum_version = "1.5.0")

.pkg <- tryCatch(getNamespace("mouseExperiment"), error = function(e) NULL)
skip_if(is.null(.pkg), "mouseExperiment namespace not loadable")
g <- function(nm) get(nm, envir = .pkg)

html_of <- function(x) {
  if (is.null(x)) return("")
  if (is.list(x) && !is.null(x$html)) return(paste(as.character(x$html), collapse = " "))
  paste(as.character(x), collapse = " ")
}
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

# ---- R24.3: no cage warning, and no cage "1", without a cage column ---------------------------

test_that("R24.3: a study without cages gets no cage warning and no cage column", {
  d <- weight_days()
  fit <- function(...) tumor_growth_statistics(
    d, time_column = "Day", volume_column = "Tumor.Volume", treatment_column = "Treatment",
    id_column = "Ear.Tag", reference_group = "DMSO", plots = FALSE, ...)
  w <- warnings_of(res <- fit())
  # The placeholder gave every arm the cage "1", which read as one cage shared
  # by every arm.
  expect_false(any(grepl("cage labels come from one set", w, fixed = TRUE)))
  expect_false("Cage" %in% names(res$growth_rates))
  expect_setequal(unique(res$growth_rates$Treatment), c("DMSO", "Drug A", "Drug B", "Drug A + B"))
  auc <- suppressWarnings(suppressMessages(fit(model_type = "auc")))
  expect_false("Cage" %in% names(auc$auc_analysis$individual))
  # With real cages reused across the arms, it still warns (R22.3).
  d$Cage <- "C1"
  expect_true(any(grepl("cage labels come from one set", fixed = TRUE, warnings_of(
    tumor_growth_statistics(d, time_column = "Day", volume_column = "Tumor.Volume",
                            treatment_column = "Treatment", id_column = "Ear.Tag",
                            cage_column = "Cage", reference_group = "DMSO", plots = FALSE)))))
})

# ---- R24.3: the Weight demo's volumes are a real study's ---------------------------------------

test_that("R24.3: the Weight demo's tumours start near 100 mm3 and reach about 1,200 in DMSO", {
  d <- weight_days()
  v <- d$Tumor.Volume
  expect_gt(stats::median(v[d$Day == 0]), 80)
  expect_lt(stats::median(v[d$Day == 0]), 130)
  dmso_end <- stats::median(v[d$Day == 14 & d$Treatment == "DMSO"])
  expect_gt(dmso_end, 900)
  expect_lt(dmso_end, 1500)
  # The arms keep their order: the combination grows slowest, Drug B next.
  end <- tapply(v[d$Day == 14], d$Treatment[d$Day == 14], stats::median)
  expect_identical(names(sort(end))[1:2], c("Drug A + B", "Drug B"))
  # The analysis no longer says the volumes sit at the zero floor.
  w <- warnings_of(tumor_growth_statistics(
    d, time_column = "Day", volume_column = "Tumor.Volume", treatment_column = "Treatment",
    id_column = "Ear.Tag", reference_group = "DMSO", plots = FALSE))
  expect_false(any(grepl("zero floor", w, fixed = TRUE)))
  # The package's data and the dashboard's demo file are the same.
  csv <- utils::read.csv(system.file("sample_data", "weight_synthetic_data.csv",
                                     package = "mouseExperiment"), check.names = FALSE)
  expect_equal(csv, as.data.frame(weight_synthetic_data), ignore_attr = TRUE)
})

# ---- R24.1: the randomisation test's warning ---------------------------------------------------

test_that("R24.1, R25.28: the randomisation p is shown alone, without the chi-square p", {
  rv <- shiny::reactiveValues(
    uploaded_data = NULL, data_valid = TRUE,
    settings = list(col_id = "ID", col_treatment = "Treatment", col_day = "Day",
                    col_volume = "Volume", col_cage = "Cage"),
    tg_results = list(
      error = FALSE, model_type_used = "lme4",
      permutation_test = list(
        p_value = 0.0476, unit = "mouse", n_units = 20L, n_perm_converged = 999L,
        exhaustive = TRUE, lrt_p_asymptotic = 1e-5, min_attainable_p = 0.004,
        n_distinct_statistics = 252, method = "Randomisation test (mouse-level)")))
  shiny::testServer(g("tumor_growth_server"), args = list(rv = rv), {
    txt <- html_of(output$tg_perm_test_ui)
    expect_match(txt, "Randomization p = 0.0476", fixed = TRUE)
    # R25.28: the chi-square p rejected a true null 41-48 % of the time when
    # animals grow at different rates; it, and R24.1's warning about the gap
    # between the two, are no longer shown.
    expect_false(grepl("The model's p-value for the same question", txt, fixed = TRUE))
    expect_false(grepl("factor of 100", txt, fixed = TRUE))
    expect_false(grepl("asymptotic", txt, ignore.case = TRUE))
  })
})

# ---- R24.8: the Beta badge ---------------------------------------------------------------------

test_that("R24.8: 'Beta' is beside the name and in the start-up Disclaimer", {
  b <- as.character(g("beta_badge")())
  expect_match(b, 'class="beta-badge"', fixed = TRUE)
  expect_match(b, ">Beta<", fixed = TRUE)
  css <- paste(readLines(system.file("www", "css", "custom.css", package = "mouseExperiment")),
               collapse = "\n")
  expect_match(css, ".beta-badge {", fixed = TRUE)
  src <- dash_source("R", "app.R")
  nav <- regmatches(src, regexpr("(?s)ui <- navbarPage\\(.*?id += \"main_nav\"", src, perl = TRUE))
  expect_match(nav, "beta_badge()", fixed = TRUE)
  expect_match(nav, 'windowTitle = "mouseExperiment"', fixed = TRUE)
  modal <- regmatches(src, regexpr("(?s)Startup disclaimer modal.*?easyClose", src, perl = TRUE))
  expect_match(modal, "beta_badge()", fixed = TRUE)
  expect_match(modal, "mouseExperiment is in beta.", fixed = TRUE)
})
