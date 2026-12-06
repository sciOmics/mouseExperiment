# "Y-axis from / to" on the dashboard's plots, through style_plot(y_limits =)
# (CODE_REVIEW.md Round 24, R24.6, R24-C). A zoom: the data outside the range
# are kept.

skip_if_not_installed("shiny", minimum_version = "1.5.0")

.pkg <- tryCatch(getNamespace("mouseExperiment"), error = function(e) NULL)
skip_if(is.null(.pkg), "mouseExperiment namespace not loadable")
g <- function(nm) get(nm, envir = .pkg)
html_of <- function(x) paste(as.character(x), collapse = " ")
y_range_of <- function(p) ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y.range
pts <- ggplot2::ggplot(data.frame(x = 1:10, y = (1:10) * 100), ggplot2::aes(x, y)) +
  ggplot2::geom_point()

# ---- style_plot() ---------------------------------------------------------------------------

test_that("R24.6: style_plot(y_limits =) zooms the y axis and keeps every point", {
  s <- style_plot(pts, y_limits = c(200, 500))
  expect_identical(s$coordinates$limits$y, c(200, 500))
  r <- y_range_of(s)
  expect_lt(r[1], 200); expect_gt(r[1], 150)          # the usual 5 % margin
  expect_gt(r[2], 500); expect_lt(r[2], 550)
  expect_identical(nrow(ggplot2::layer_data(s)), 10L)  # nothing dropped
  # One end open: the other follows the data.
  open_top <- y_range_of(style_plot(pts, y_limits = c(200, NA)))
  expect_gt(open_top[2], 1000)
  expect_lt(open_top[1], 200)
  # Nothing set: the plot is returned as it was.
  expect_identical(style_plot(pts, y_limits = c(NA, NA))$coordinates, pts$coordinates)
  expect_identical(style_plot(pts, y_limits = NULL)$coordinates, pts$coordinates)
})

test_that("R24.6: x and y ranges share one coordinate system; an axis not given keeps its range", {
  s <- style_plot(pts, x_limits = c(2, 8), y_limits = c(0, 400))
  expect_identical(s$coordinates$limits, list(x = c(2, 8), y = c(0, 400)))
  # A plot that already zooms x (as survminer's KM curves do) keeps it.
  zoomed <- pts + ggplot2::coord_cartesian(xlim = c(3, NA))
  s2 <- style_plot(zoomed, y_limits = c(100, 300))
  expect_identical(s2$coordinates$limits, list(x = c(3, NA), y = c(100, 300)))
  # And a later y range replaces an earlier one, keeping x.
  s3 <- style_plot(s, y_limits = c(NA, 900))
  expect_identical(s3$coordinates$limits, list(x = c(2, 8), y = c(NA, 900)))
  # x_limits may now have an open end too (it was ignored before 0.62.0).
  expect_identical(style_plot(pts, x_limits = c(5, NA))$coordinates$limits$x, c(5, NA))
})

test_that("R24.6: on a log10 axis a bound of 0 or below is dropped, with a warning", {
  expect_warning(s <- style_plot(pts, y_scale = "log10", y_limits = c(0, 500)),
                 "log10 y axis has no 0")
  expect_identical(s$coordinates$limits$y, c(NA, 500))
  r <- y_range_of(s)                                    # log10 units
  expect_lt(abs(r[2] - log10(500)), 0.1)
  expect_silent(style_plot(pts, y_scale = "log10", y_limits = c(150, 500)))
  expect_warning(s0 <- style_plot(pts, y_scale = "log10", y_limits = c(-1, NA)), "dropped")
  expect_identical(s0$coordinates, style_plot(pts, y_scale = "log10")$coordinates)
})

test_that("R24.6: a malformed range is an error", {
  expect_error(style_plot(pts, y_limits = 5), "two numbers")
  expect_error(style_plot(pts, y_limits = c("a", "b")), "two numbers")
  expect_error(style_plot(pts, y_limits = c(1, Inf)), "two numbers")
  expect_error(style_plot(pts, y_limits = c(500, 200)), "below the second")
  expect_error(style_plot(pts, x_limits = c(3, 3)), "below the second")
})

# ---- The inputs -----------------------------------------------------------------------------

test_that("R24.6: the inputs give a range only when it makes sense", {
  val <- function(from, to, log = FALSE)
    g("y_range_value")(list(r_from = from, r_to = to), "r", log = log)
  expect_null(val(NA, NA))
  expect_null(val(NULL, NULL))
  expect_identical(val(0, 1500), c(0, 1500))
  expect_identical(val(NA, 1500), c(NA, 1500))
  expect_identical(val(200, NA), c(200, NA))
  expect_null(val(1500, 200))                     # the wrong way round, as while typing
  expect_null(val(0, NA, log = TRUE))             # 0 on a log axis: the bottom of the data
  expect_identical(val(0, 1500, log = TRUE), c(NA, 1500))
  html <- html_of(g("y_range_inputs")(shiny::NS("m"), "m_ylim"))
  expect_match(html, 'id="m-m_ylim_from"', fixed = TRUE)
  expect_match(html, 'id="m-m_ylim_to"', fixed = TRUE)
  expect_match(html, "Y-axis range", fixed = TRUE)
  expect_match(html, ">from</label>", fixed = TRUE)
  expect_match(html, ">to</label>", fixed = TRUE)
})

test_that("R24.6: every plot with a continuous y axis has the inputs", {
  has <- function(ui, ids) for (id in ids)
    expect_match(ui, sprintf('id="%s_from"', id), fixed = TRUE, info = id)
  has(html_of(g("tumorGrowthUI")("tg")),
      paste0("tg-tg_ylim_", c("growth", "rates", "auc", "waterfall")))
  has(html_of(g("survivalUI")("surv")), "surv-surv_ylim_km")
  has(html_of(g("toxicityUI")("tox")), paste0("tox-tox_ylim_", c("traj", "km", "twm")))
  has(html_of(g("doseResponseUI")("dr")), paste0("dr-dr_ylim_", c("scatter", "tgi")))
  has(html_of(g("synergyUI")("syn")), paste0("syn-syn_ylim_", c("main", "trend", "tgi")))
  # Categorical or density axes do not get them: the forest plots, the posteriors.
  tg <- html_of(g("tumorGrowthUI")("tg"))
  expect_false(grepl("tg_ylim_forest|tg_ylim_posterior", tg))
})

# ---- On the dashboard, and in the R script ------------------------------------------------------

af_rv <- function() shiny::reactiveValues(
  uploaded_data = utils::read.csv(system.file("sample_data", "all_features_synthetic_data.csv",
                                              package = "mouseExperiment"),
                                  stringsAsFactors = FALSE),
  data_valid = TRUE, session_id = NULL,
  settings = list(col_id = "ID", col_day = "Day", time_method = "day",
                  col_volume = "Volume", volume_method = "precalculated",
                  col_treatment = "Treatment", col_cage = "Cage", col_weight = "Weight",
                  control_group = "Vehicle", volume_units = "mm3", randomization_unit = "mouse"))

test_that("R24.6: Tumor Growth's plots zoom, and the script's growth curves do too", {
  rv <- af_rv()
  suppressWarnings(shiny::testServer(g("tumor_growth_server"), args = list(rv = rv), {
    session$setInputs(tg_model_type = "lme4", tg_transform = "log", tg_random_effects = "slope",
                      tg_cage_effect = "auto", tg_comparison_type = "reference",
                      tg_p_adjust = "holm", run_tg_analysis = 1)
    expect_false(isTRUE(rv$tg_results$error))
    session$setInputs(tg_opt_yscale = "log10", tg_ylim_growth_from = 0, tg_ylim_growth_to = 2000,
                      tg_ylim_rates_from = -0.1, tg_ylim_rates_to = 0.4,
                      tg_ylim_waterfall_from = 0, tg_ylim_waterfall_to = 30)
    session$elapse(1000)   # the ranges are debounced
    # 0 on the log axis leaves the bottom open.
    expect_identical(tg_plots$growth()$coordinates$limits$y, c(NA, 2000))
    expect_identical(tg_plots$rates()$coordinates$limits$y, c(-0.1, 0.4))
    expect_identical(tg_plots$waterfall()$coordinates$limits$y, c(0, 30))
    # The AUC plot keeps its automatic range until one is typed.
    auto <- tg_plots$auc()$coordinates$limits$y
    expect_length(auto, 2L)
    session$setInputs(tg_ylim_auc_from = 1, tg_ylim_auc_to = 2)
    session$elapse(1000)
    expect_identical(tg_plots$auc()$coordinates$limits$y, c(1, 2))

    ins <- stats::setNames(rep(list(character(0)), 5),
                           paste0("tg_dl_group_", c("tables", "plots", "diagnostics", "data", "report")))
    do.call(session$setInputs, c(ins, list(tg_dl_group_code = "script")))
    dir <- tempfile("yaxis_")
    utils::unzip(output$tg_dl_zip, exdir = dir)
    script <- readLines(file.path(dir, "analysis.R"))
    expect_true(any(grepl("y_limits = c(NA, 2000)", script, fixed = TRUE)))
    env <- new.env(parent = globalenv())
    # with_dir(): an on.exit() inside testServer() did not restore the
    # directory, and the later tests' source reads then skipped.
    grDevices::pdf(NULL)
    withr::with_dir(dir, suppressMessages(suppressWarnings(utils::capture.output(
      sys.source("analysis.R", envir = env, keep.source = FALSE)))))
    grDevices::dev.off()
    expect_identical(env$p_growth$coordinates$limits$y, c(NA, 2000))
    expect_identical(env$p_growth$coordinates$limits$x,
                     tg_plots$growth()$coordinates$limits$x)
  }))
})

test_that("R24.6: the Body Weight Trajectory zooms (the note that started R24.6)", {
  rv <- af_rv(); shiny::isolate(g("ensure_preprocessed")(rv))
  suppressWarnings(shiny::testServer(g("toxicity_server"), args = list(rv = rv), {
    session$setInputs(tox_model_type = "bw", tox_adjust_tumor = TRUE, tox_tumor_density = 1,
                      tox_covariates = "volume", tox_estimation = "REML", tox_threshold = 20,
                      tox_baseline_day = "first", run_tox_analysis = 1)
    full <- tox_plots$traj()
    expect_null(full$coordinates$limits$y)
    session$setInputs(tox_ylim_traj_from = 15, tox_ylim_traj_to = 25,
                      tox_ylim_km_from = 0.5, tox_ylim_km_to = 1)
    session$elapse(1000)
    p <- tox_plots$traj()
    expect_identical(p$coordinates$limits$y, c(15, 25))
    expect_identical(nrow(ggplot2::layer_data(p)), nrow(ggplot2::layer_data(full)))
    km <- tox_plots$km()
    expect_identical(km$plot$coordinates$limits$y, c(0.5, 1))
  }))
})

test_that("R24.6: the synergy-over-time plots show every TGI by default", {
  v <- g("syn_tgi_view")
  expect_identical(v(data.frame(TGI_Drug_A = c(10, 50), TGI_Combo = c(20, 90))), c(0, 100))
  expect_identical(v(data.frame(TGI_Drug_A = c(-35, 50), TGI_Combo = c(20, 112))), c(-35, 112))
  # ylim() dropped the values outside 0-100; the trend plot no longer calls it.
  syn <- paste(dash_source("R", "mod_synergy.R"), collapse = "\n")
  expect_false(grepl("ggplot2::ylim(0, 100)", syn, fixed = TRUE))
})
