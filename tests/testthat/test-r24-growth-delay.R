# Growth delay as an analysis type (CODE_REVIEW.md Round 24, R24.5, R24-D):
# "Growth delay (time to volume)" in Tumor Growth's Statistical Model menu,
# run with Run Analysis, with its settings in the sidebar, the Growth Delay
# tab showing the run, Kaplan-Meier curves of the time to the volume
# (plot_growth_delay(), on the Plots tab), Download Results, the R script and
# the run history. The Growth Delay tab used to recompute at every change of
# its settings, from whichever model run was shown.

skip_if_not_installed("shiny", minimum_version = "1.5.0")

.pkg <- tryCatch(getNamespace("mouseExperiment"), error = function(e) NULL)
skip_if(is.null(.pkg), "mouseExperiment namespace not loadable")
g <- function(nm) get(nm, envir = .pkg)
html_of <- function(x) {
  if (is.null(x)) return("")
  if (is.list(x) && !is.null(x$html)) return(paste(as.character(x$html), collapse = " "))
  paste(as.character(x), collapse = " ")
}

# Vehicle: four animals reach 1,000 on days log(10) / rate. Drug: two reach
# it (days 32.9 and 35.4), two never do and are censored at their last
# measurements, days 30 and 40.
km_data <- function() {
  mk <- function(arm, id, rate, last = 40) {
    days <- seq(0, last, 5)
    data.frame(ID = id, Treatment = arm, Day = days, Volume = 100 * exp(rate * days))
  }
  rbind(mk("Vehicle", 1, 0.13), mk("Vehicle", 2, 0.14), mk("Vehicle", 3, 0.15),
        mk("Vehicle", 4, 0.16), mk("Drug", 5, 0.065), mk("Drug", 6, 0.07),
        mk("Drug", 7, 0.02, last = 30), mk("Drug", 8, 0.03))
}

# ---- plot_growth_delay() ----------------------------------------------------------------------

test_that("R24.5: plot_growth_delay() draws each arm's Kaplan-Meier curve of the time to the volume", {
  gd <- growth_delay(km_data(), volume = 1000, reference_group = "Vehicle", n_boot = 0)
  p <- plot_growth_delay(gd, volume_units = "mm3")
  expect_s3_class(p, "ggplot")
  # The arms in the delay table's order: the reference first.
  expect_identical(levels(p$data$Treatment), c("Vehicle", "Drug"))
  v <- p$data[p$data$Treatment == "Vehicle", ]
  expect_equal(v$Time, c(0, sort(log(10) / c(0.13, 0.14, 0.15, 0.16))))
  expect_equal(v$Remaining, c(1, 0.75, 0.5, 0.25, 0))
  # Drug: one animal censored at day 30 leaves three at risk, so each of the
  # two events takes a third; the last animal is censored at day 40.
  d <- p$data[p$data$Treatment == "Drug", ]
  expect_equal(d$Time, c(0, 30, log(10) / 0.07, log(10) / 0.065, 40))
  expect_equal(d$Remaining, c(1, 1, 2 / 3, 1 / 3, 1 / 3))
  geoms <- unname(vapply(p$layers, function(l) class(l$geom)[1], ""))   # ggplot2 4 names the layers
  expect_identical(geoms, c("GeomHline", "GeomStep", "GeomPoint"))
  marks <- p$layers[[3]]$data
  expect_equal(marks$Time, c(30, 40))
  expect_identical(p$layers[[3]]$aes_params$shape, 3)
  # The curves cross one half at the Kaplan-Meier medians the delay is read from.
  expect_equal(gd$delay_table$Median_Days[1], mean(v$Time[3:4]))
  expect_match(p$labels$title, "Time to a tumour volume of 1000 mm\u00b3", fixed = TRUE)
  expect_match(p$labels$subtitle, "Dashed line: the median", fixed = TRUE)
  # Without the line and the marks: neither layer, and no subtitle.
  bare <- plot_growth_delay(gd, show_median = FALSE, show_censored = FALSE)
  expect_identical(unname(vapply(bare$layers, function(l) class(l$geom)[1], "")), "GeomStep")
  expect_null(bare$labels$subtitle)
  expect_identical(bare$labels$title, "Time to a tumour volume of 1000")
  expect_error(plot_growth_delay(list(a = 1)), "result of growth_delay")
  # style_plot() zooms it like the dashboard's other plots.
  z <- style_plot(p, y_limits = c(0.25, 1))
  expect_identical(z$coordinates$limits$y, c(0.25, 1))
})

# ---- The sidebar and the tabs ------------------------------------------------------------------

test_that("R24.5: growth delay is in the Statistical Model menu, with its settings in the sidebar", {
  ui <- html_of(g("tumorGrowthUI")("tg"))
  expect_match(ui, '<option value="delay">Growth delay (time to volume)</option>', fixed = TRUE)
  # Its settings sit in a panel shown for it; the models' comparison settings
  # in one hidden for it.
  expect_match(ui, "data-display-if=\"input.tg_model_type == &#39;delay&#39;\"", fixed = TRUE)
  expect_match(ui, "data-display-if=\"input.tg_model_type != &#39;delay&#39;\"", fixed = TRUE)
  side <- regmatches(ui, regexpr("(?s)tg_model_type == &#39;delay&#39;.*?tg-tg_transform", ui, perl = TRUE))
  for (id in c("tg-tg_delay_volume_ui", "tg-tg_delay_n_boot", "tg-tg_delay_p_adjust"))
    expect_match(side, id, fixed = TRUE, info = id)
  # The tab shows the run; it has no settings of its own.
  tab <- html_of(g("tg_endpoints_tab")(shiny::NS("tg")))
  expect_false(grepl("tg_delay_n_boot|tg_delay_p_adjust|tg_delay_volume", tab))
  expect_match(tab, "Time to Volume", fixed = TRUE)
  # The Plots tab's Kaplan-Meier curves, with their own y range.
  expect_match(ui, 'id="tg-tg_plot_delay"', fixed = TRUE)
  expect_match(ui, 'id="tg-tg_ylim_delay_from"', fixed = TRUE)
  expect_identical(unname(g("tg_plot_choices")(TRUE)), c("growth_curves", "delay_km"))
  expect_false("delay_km" %in% g("tg_plot_choices")())
  expect_match(ui, "three statistical models and the growth delay", fixed = TRUE)
  # Its tabs: the run shown decides; with none, the selected type.
  vis <- g("tg_tab_visibility")
  on <- function(v) names(v)[v]
  expect_identical(on(vis("delay", "lme4")), "Growth Delay")
  expect_identical(on(vis(NULL, "delay")), "Growth Delay")
  # A model run on screen keeps its tabs while the delay is selected.
  expect_identical(on(vis("lme4", "delay")),
                   c("ANOVA", "Comparisons", "Treatment Effects", "Growth Rates", "Data Summary",
                     "Diagnostics"))
  expect_false(vis("bayes", "delay")[["ANOVA"]])
  expect_true(vis("bayes", "delay")[["Posterior Summary"]])
})

# ---- A run ------------------------------------------------------------------------------------

delay_rv <- function() shiny::reactiveValues(
  uploaded_data = master_synthetic_data, data_valid = TRUE, session_id = NULL,
  settings = list(col_id = "ID", col_day = "Day", time_method = "day", col_volume = "Volume",
                  volume_method = "precalculated", col_treatment = "Treatment", col_cage = "Cage",
                  col_dose = "", control_group = "Vehicle", volume_units = "mm3",
                  randomization_unit = "mouse"))

test_that("R24.5: Run Analysis runs the growth delay: Summary, curves, downloads, script, history", {
  rv <- delay_rv()
  suppressWarnings(shiny::testServer(g("tumor_growth_server"), args = list(rv = rv), {
    session$setInputs(tg_model_type = "delay", tg_delay_volume = 1000, tg_delay_n_boot = 50,
                      tg_delay_p_adjust = "holm")
    # Nothing runs until Run Analysis.
    expect_null(rv$tg_results)
    session$setInputs(run_tg_analysis = 1)
    res <- rv$tg_results
    expect_false(isTRUE(res$error))
    expect_s3_class(res, "me_growth_delay")
    expect_identical(res$model_type_used, "delay")
    expect_true(g("tg_is_delay")(res))
    expect_identical(res$call_record$fun, "growth_delay")
    expect_identical(res$call_record$args$n_boot, 50L)
    expect_identical(res$reference_group, "Vehicle")
    expect_identical(res$run_settings$volume, 1000)
    expect_identical(rv$tg_reference_used, "Vehicle")
    expect_setequal(rv$tg_plot_groups, unique(master_synthetic_data$Treatment))
    # The same as the package's call.
    pkg <- growth_delay(master_synthetic_data, volume = 1000, cage_column = "Cage",
                        reference_group = "Vehicle", n_boot = 50, seed = 20260730L)
    expect_equal(res$delay_table, pkg$delay_table)

    # Changing a setting does not recompute; the next run does.
    session$setInputs(tg_delay_volume = 800)
    expect_identical(rv$tg_results$volume, 1000)

    sm <- output$tg_summary
    expect_match(sm, "TUMOUR GROWTH DELAY", fixed = TRUE)
    expect_match(sm, "Kaplan-Meier", fixed = TRUE)
    expect_match(sm, "corrected over the arms by Holm", fixed = TRUE)
    note <- html_of(output$tg_delay_note)
    expect_match(note, "<strong>Vehicle</strong>", fixed = TRUE)
    expect_match(note, "corrected over the arms by Holm", fixed = TRUE)
    expect_match(html_of(output$tg_delay_table), "Specific growth delay", fixed = TRUE)
    expect_match(html_of(output$tg_summary_tab_info), "Growth delay summary", fixed = TRUE)

    # The Kaplan-Meier curves, styled and zoomed like the other plots.
    p <- tg_plots$delay()
    expect_identical(levels(p$data$Treatment)[1], "Vehicle")
    expect_null(p$coordinates$limits$y)
    session$setInputs(tg_plot_selector = "delay_km", tg_ylim_delay_from = 0.25, tg_ylim_delay_to = 1,
                      tg_opt_delay_censored = FALSE, tg_plot_title = "Time to 1,000")
    session$elapse(1000)
    p <- tg_plots$delay()
    expect_identical(p$coordinates$limits$y, c(0.25, 1))
    expect_identical(p$labels$title, "Time to 1,000")
    expect_false("GeomPoint" %in% vapply(p$layers, function(l) class(l$geom)[1], ""))
    # The growth curves still draw from the run's data.
    expect_s3_class(tg_plots$growth(), "ggplot")

    # Download Results: the tables, the curves, the R script.
    expect_match(html_of(output$tg_dl_choices), "Time to volume (Kaplan-Meier)", fixed = TRUE)
    groups <- c("tables", "plots", "diagnostics", "data", "report")
    ins <- stats::setNames(rep(list(character(0)), length(groups)), paste0("tg_dl_group_", groups))
    ins$tg_dl_group_tables <- c("growth_delay", "growth_delay_animals")
    ins$tg_dl_group_plots <- "plot_delay"
    ins$tg_dl_group_code <- "script"
    do.call(session$setInputs, ins)
    dir <- tempfile("delay_")
    utils::unzip(output$tg_dl_zip, exdir = dir)
    files <- list.files(dir, recursive = TRUE)
    expect_true(all(c("tables/growth_delay.csv", "tables/growth_delay_by_animal.csv",
                      "plots/time_to_volume.png", "analysis.R") %in% files))
    script <- readLines(file.path(dir, "analysis.R"))
    expect_true(any(grepl("Tumor Growth (growth delay)", script, fixed = TRUE)))
    expect_true(any(grepl("result <- growth_delay(", script, fixed = TRUE)))
    at <- grep("p_delay <- plot_growth_delay(", script, fixed = TRUE)
    expect_length(at, 1L)
    expect_identical(trimws(script[at + 1L]), "x = result,")
    expect_true(any(grepl("y_limits = c(0.25, 1)", script, fixed = TRUE)))
    env <- new.env(parent = globalenv())
    grDevices::pdf(NULL)
    withr::with_dir(dir, suppressMessages(suppressWarnings(utils::capture.output(
      sys.source("analysis.R", envir = env, keep.source = FALSE)))))
    grDevices::dev.off()
    expect_equal(env$result$delay_table, res$delay_table)
    expect_equal(env$result$per_animal, res$per_animal)
    expect_identical(env$p_delay$coordinates$limits$y, c(0.25, 1))
    expect_identical(env$p_delay$labels$title, "Time to 1,000")
    expect_equal(env$p_delay$data, p$data)

    # The report's settings and the Results table's label.
    s <- g("tg_report_settings")(res)
    expect_identical(s$model_type, "growth delay (time to volume)")
    expect_identical(s$volume, "1000 mm3")
    expect_identical(s$interval, "95%, 50 bootstrap resamples")
    expect_identical(g("history_model_label")("tumor_growth", res), "Growth delay to 1000")

    # A model run afterwards is a model run again.
    session$setInputs(tg_model_type = "lme4", tg_transform = "log", tg_random_effects = "slope",
                      tg_cage_effect = "auto", tg_comparison_type = "reference",
                      tg_p_adjust = "holm", run_tg_analysis = 2)
    expect_false(g("tg_is_delay")(rv$tg_results))
    expect_false(is.null(rv$tg_results$anova))
  }))
})

test_that("R24.5: without a volume, Run Analysis says so and keeps the run shown", {
  rv <- delay_rv()
  suppressWarnings(shiny::testServer(g("tumor_growth_server"), args = list(rv = rv), {
    session$setInputs(tg_model_type = "delay", tg_delay_volume = NA, run_tg_analysis = 1)
    expect_null(rv$tg_results)
    expect_false(isTRUE(rv$tg_running))
    expect_match(html_of(output$tg_status_msg), "Set the volume", fixed = TRUE)
  }))
})

test_that("R24.5: the R script names a growth-delay run and prints its two tables", {
  gd <- growth_delay(km_data(), volume = 1000, reference_group = "Vehicle", n_boot = 0)
  gd$model_type_used <- "delay"
  gd$call_record <- g("record_call")("growth_delay", list(df = km_data(), volume = 1000))
  s <- g("tg_script_bundle")(gd)$lines
  expect_true(any(grepl("Tumor Growth (growth delay)", s, fixed = TRUE)))
  expect_true(any(grepl("print(result$delay_table)", s, fixed = TRUE)))
  expect_true(any(grepl("print(result$per_animal)", s, fixed = TRUE)))
  expect_false(any(grepl("perm", s, fixed = TRUE)))
})
