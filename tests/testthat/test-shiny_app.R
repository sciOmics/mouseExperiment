# =============================================================================
# Shinytest2: integration tests for the dashboard server modules
#
# These tests start a real (headless) Shiny session and interact with it
# programmatically.  They require:
#   - shinytest2 >= 0.2.0
#   - chromote / Chrome accessible on PATH  (skipped on CI if absent)
#   - mouseExperiment installed
#   - mouseExperiment package namespace loadable
#
# If any requirement is missing the entire file skips gracefully.
# =============================================================================

skip_if_not_installed("shinytest2")
skip_if_not_installed("shiny")
# R20.D11: skip_if_not_installed() has no `message` argument, so this line
# errored at file level whenever shinytest2 was installed and none of the tests
# below ever ran.
skip_if_not_installed("chromote")

# Check Chrome / Chromium is available
skip_if(
  tryCatch({ chromote::find_chrome(); FALSE }, error = function(e) TRUE),
  message = "Chrome/Chromium not found — skipping Shiny app tests"
)

# The apps live in tests/testthat/apps/<name>/app.R and load the package
# themselves: AppDriver runs them in a separate R process, which cannot see a
# package loaded from source in this one (R20.D11).
upload_app <- test_path("apps", "data-upload")

# ===========================================================================
# Helpers
# ===========================================================================

start_driver <- function(timeout = 15000) {
  shinytest2::AppDriver$new(
    upload_app,
    name              = "dashboard-data-tab",
    timeout           = timeout,
    wait              = TRUE
  )
}

# ===========================================================================
# Test: app starts and renders the Data tab
# ===========================================================================
test_that("app starts and renders the Data tab without error", {
  app <- start_driver()
  on.exit(app$stop(), add = TRUE)

  expect_no_error(app$wait_for_idle(timeout = 10000))
  html <- app$get_html("#shiny-disconnected-overlay") %||% ""
  expect_false(grepl("disconnected", html, ignore.case = TRUE),
               info = "App disconnected immediately after start")
})

# ===========================================================================
# Test: demo data combo loads successfully
# ===========================================================================
test_that("Load Demo Data (combo) sets data_valid to TRUE", {
  app <- start_driver()
  on.exit(app$stop(), add = TRUE)

  # Select the combo dataset
  app$set_inputs(`data-demo_dataset` = "combo", wait_ = FALSE)

  # Click the Load Demo Data button and wait for reactivity to settle
  app$click("data-load_demo_data")
  app$wait_for_idle(timeout = 15000)

  valid_text <- app$get_text("#test_data_valid")
  expect_equal(trimws(valid_text), "TRUE",
               info = paste("Expected data_valid=TRUE after loading combo demo, got:", valid_text))
})

test_that("Load Demo Data (combo) loads non-zero rows", {
  app <- start_driver()
  on.exit(app$stop(), add = TRUE)

  app$set_inputs(`data-demo_dataset` = "combo", wait_ = FALSE)
  app$click("data-load_demo_data")
  app$wait_for_idle(timeout = 15000)

  nrow_text <- app$get_text("#test_nrow")
  nrow_val  <- suppressWarnings(as.integer(trimws(nrow_text)))
  expect_true(!is.na(nrow_val) && nrow_val > 0,
              info = paste("Expected nrow > 0, got:", nrow_text))
})

# ===========================================================================
# Test: demo data dose_levels loads successfully
# ===========================================================================
test_that("Load Demo Data (dose_levels) sets data_valid to TRUE", {
  app <- start_driver()
  on.exit(app$stop(), add = TRUE)

  app$set_inputs(`data-demo_dataset` = "dose_levels", wait_ = FALSE)
  app$click("data-load_demo_data")
  app$wait_for_idle(timeout = 15000)

  valid_text <- app$get_text("#test_data_valid")
  expect_equal(trimws(valid_text), "TRUE",
               info = paste("Expected data_valid=TRUE after loading dose_levels demo, got:", valid_text))
})

# ===========================================================================
# Test: success message visible after loading combo
# ===========================================================================
test_that("success alert appears after loading combo demo data", {
  app <- start_driver()
  on.exit(app$stop(), add = TRUE)

  app$set_inputs(`data-demo_dataset` = "combo", wait_ = FALSE)
  app$click("data-load_demo_data")
  app$wait_for_idle(timeout = 15000)

  html <- app$get_html("body")
  expect_true(
    grepl("alert-success", html, fixed = TRUE) ||
    grepl("Loaded|loaded|success", html, ignore.case = TRUE),
    info = "Expected success message in page HTML after loading demo data"
  )
})

# ===========================================================================
# Test: column mapping UI appears after loading data
# ===========================================================================
test_that("column mapping UI renders after loading demo data", {
  app <- start_driver()
  on.exit(app$stop(), add = TRUE)

  app$set_inputs(`data-demo_dataset` = "combo", wait_ = FALSE)
  app$click("data-load_demo_data")
  app$wait_for_idle(timeout = 15000)

  html <- app$get_html("body")
  # Column mapping selectors should be present
  has_col_mapping <- grepl("col_id|col_treatment|col_day|Column Mapping",
                           html, ignore.case = TRUE)
  expect_true(has_col_mapping,
              info = "Expected column mapping UI to appear after loading demo data")
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

# ===========================================================================
# Test: the Study Design panel and the date note in a real browser (R20-D.H,
# R20.D1)
# ===========================================================================
test_that("F25.1, F25.2: an Excel workbook, its sheets and its layout, in the browser", {
  skip_if_not_installed("readxl")
  app <- start_driver()
  on.exit(app$stop(), add = TRUE)
  app$upload_file(`data-data_file` = system.file("extdata", "study_workbook.xlsx",
                                                  package = "mouseExperiment"))
  app$wait_for_idle(timeout = 15000)
  # "Volumes": eight animals, a column per day, reshaped to 29 rows.
  expect_identical(trimws(app$get_text("#test_nrow")), "29")
  expect_match(app$get_text("#data-file_validation_msg"), "from the sheet 'Volumes'")
  expect_true(isTRUE(app$get_value(input = "data-upload_reshape")))
  # Kept as it is.
  app$set_inputs(`data-upload_reshape` = FALSE)
  app$wait_for_idle(timeout = 15000)
  expect_identical(trimws(app$get_text("#test_nrow")), "8")
  # Another sheet starts reshaped again, the box ticked again by the redrawn options.
  app$set_inputs(`data-upload_sheet` = "Weights")
  app$wait_for_idle(timeout = 15000)
  expect_identical(trimws(app$get_text("#test_nrow")), "24")
  expect_true(isTRUE(app$get_value(input = "data-upload_reshape")))
  expect_identical(app$get_value(input = "data-upload_value_name"), "Volume")
  app$set_inputs(`data-upload_value_name` = "Weight")
  app$wait_for_idle(timeout = 15000)
  expect_identical(trimws(app$get_text("#test_nrow")), "24")
  expect_match(app$get_text("#data-file_validation_msg"), "columns Date, Weight")
  # The long sheet has no day columns: no layout option (Shiny keeps the old
  # box's last value, which then plays no part).
  app$set_inputs(`data-upload_sheet` = "Long")
  app$wait_for_idle(timeout = 15000)
  expect_identical(trimws(app$get_text("#test_nrow")), "4")
  expect_false(grepl("make each day a row", app$get_html("#data-upload_options_ui")))
  expect_match(app$get_html("#data-upload_options_ui"), "Long")
})

test_that("Study Design panel renders, and the date layout is stated", {
  app <- start_driver()
  on.exit(app$stop(), add = TRUE)

  app$set_inputs(`data-demo_dataset` = "combo", wait_ = FALSE)
  app$click("data-load_demo_data")
  # Every demo is in mm3; the control defaults to the arm named Control.
  app$wait_for_js("$('input[name=\"data-volume_units\"]:checked').val() === 'mm3'",
                  timeout = 20000)
  app$wait_for_js("$('#data-control_group').val() === 'Control'", timeout = 20000)
  # The combo demo has dates such as 03/24/2025, which can only be month-first.
  app$wait_for_js(
    "$('#data-reference_date_status').text().indexOf('MM/DD/YYYY') >= 0",
    timeout = 20000)
  expect_match(app$get_text("#data-reference_date_status"), "03/24/2025")

  # A declared order the data contradict is reported where it was set.
  app$set_inputs(`data-date_order` = "dmy")
  app$wait_for_js(
    "$('#data-reference_date_status').text().indexOf('month 24') >= 0",
    timeout = 20000)
  expect_true(isTRUE(app$get_js("Shiny.shinyapp.isConnected()")))
})

# ===========================================================================
# Test: the full dashboard starts a working session (R20.D3)
# ===========================================================================
# The first version of the R20.D3 fix read a reactive value in the top-level
# server body. That closed every session at start-up, while the page still
# loaded with HTTP 200 and testServer() -- which runs the body inside a reactive
# context -- passed.
test_that("the full dashboard starts a working session", {
  app <- shinytest2::AppDriver$new(
    test_path("apps", "dashboard"),
    name         = "dashboard-full",
    timeout      = 30000,
    load_timeout = 90000,
    wait         = TRUE
  )
  on.exit(app$stop(), add = TRUE)

  expect_true(isTRUE(app$get_js("Shiny.shinyapp.isConnected()")))
  # The server sends the disclaimer modal as the session starts.
  expect_true(isTRUE(app$get_js("$('.modal-dialog').length > 0")))

  # And the modules respond: loading a demo maps the weight column.
  app$run_js("$('.modal-footer button').click();")
  app$set_inputs(`data-demo_dataset` = "all_features", wait_ = FALSE)
  app$click("data-load_demo_data")
  app$wait_for_js("$('#data-col_weight').val() === 'Weight'", timeout = 30000)
  expect_true(isTRUE(app$get_js("Shiny.shinyapp.isConnected()")))
})

# ===========================================================================
# Test: the help icons show their text on a click, and the click stays on the
# icon (user report 2026-10-11)
# ===========================================================================
# help_tip() used the browser's title attribute: no tooltip on a click or a
# tap, and the icon sits in the input's label, so a click opened the Control
# group menu. Real mouse events, not $.click(): the label's handling of a click
# is what went wrong.
test_that("a help icon shows its tooltip on a click and does not open the menu", {
  app <- shinytest2::AppDriver$new(
    test_path("apps", "dashboard"),
    name = "dashboard-help-tips", timeout = 30000, load_timeout = 90000, wait = TRUE)
  on.exit(app$stop(), add = TRUE)
  app$run_js("$('.modal-footer button').click();")
  app$set_inputs(`data-demo_dataset` = "combo", wait_ = FALSE)
  app$click("data-load_demo_data")
  app$wait_for_js("$('#data-control_group').val() === 'Control'", timeout = 30000)

  icon_js <- "$('#data-control_group-label').find('.fa-circle-question').closest('span')"
  expect_true(isTRUE(app$get_js(paste0(icon_js, ".length === 1"))))
  app$run_js(paste0(icon_js, "[0].scrollIntoView({block: 'center'});"))
  r <- app$get_js(paste0("(function () { var b = ", icon_js,
                         "[0].getBoundingClientRect(); return [b.left + b.width / 2, b.top + b.height / 2]; })()"))
  cdp <- app$get_chromote_session()
  cdp$Emulation$setFocusEmulationEnabled(enabled = TRUE)
  # Before the fix, the label passed the click on: the log read "mousedown:I
  # click:I focusin:data-control_group-selectized click:data-control_group-selectized".
  app$run_js(paste0("window.__ev = []; ['click', 'focusin'].forEach(function (t) {",
                    " document.addEventListener(t, function (e) {",
                    " window.__ev.push(t + ':' + (e.target.id || e.target.tagName)); }, true); });"))
  for (type in c("mouseMoved", "mousePressed", "mouseReleased")) {
    cdp$Input$dispatchMouseEvent(type = type, x = r[[1]], y = r[[2]],
                                 button = if (type == "mouseMoved") "none" else "left",
                                 clickCount = if (type == "mouseMoved") 0L else 1L)
  }
  app$wait_for_js("$('.tooltip.in').length === 1", timeout = 5000)
  expect_match(app$get_text(".tooltip.in .tooltip-inner"), "reference arm for every comparison")
  events <- unlist(app$get_js("window.__ev"))
  expect_false(any(grepl("control_group", events)), info = paste(events, collapse = " "))
  expect_false(isTRUE(app$get_js("$('#data-control_group')[0].selectize.isOpen")))
  expect_identical(app$get_js("$('#data-control_group').val()"), "Control")

  # It stays while the pointer rests on it, and goes once the pointer and the
  # focus leave. Keyboard users reach it with Tab: focus alone shows it too.
  cdp$Input$dispatchMouseEvent(type = "mouseMoved", x = 5, y = 5)
  app$run_js("document.activeElement.blur();")
  app$wait_for_js("$('.tooltip.in').length === 0", timeout = 5000)
  app$run_js(paste0(icon_js, ".focus();"))
  app$wait_for_js("$('.tooltip.in').length === 1", timeout = 5000)
})

# ===========================================================================
# Test: the group colour and shape controls stay inside the plot-options panel
# (user report 2026-10-22)
# ===========================================================================
# At a 1400 px window the panel is about 209 px wide. Each group was one row
# (handle, name, colour, a 125 px shape menu) that needed about 275 px, so the
# shape menus ran out of the box by 66 px.
test_that("the group colour and shape controls fit the plot-options panel at 1400 px", {
  app <- shinytest2::AppDriver$new(
    test_path("apps", "dashboard"),
    name = "dashboard-group-rows", timeout = 30000, load_timeout = 90000, wait = TRUE,
    width = 1400, height = 1000)
  on.exit(app$stop(), add = TRUE)
  app$run_js("$('.modal-footer button').click();")
  app$set_inputs(`data-demo_dataset` = "all_features", wait_ = FALSE)
  app$click("data-load_demo_data")
  app$wait_for_js("$('#data-col_weight').val() === 'Weight'", timeout = 30000)
  app$run_js("$('a[data-value=\"Tumor Growth\"]').click();")
  app$wait_for_js("$('#tg-run_tg_analysis').is(':visible')", timeout = 20000)
  app$click("tg-run_tg_analysis")
  app$wait_for_js("$('#tg-tg_status_msg').text().indexOf('completed') >= 0", timeout = 90000)
  app$set_inputs(`tg-tg_results_tabs` = "Plots")
  app$wait_for_js("$('#tg-tg_group_order_color_ui').length > 0", timeout = 30000)
  # Outputs in a collapsed section render only once it is opened.
  app$run_js("$('#tg-tg_group_order_color_ui').closest('.collapse').collapse('show');")
  app$wait_for_js("$('#tg-tg_group_order_color_ui li').length === 6", timeout = 30000)
  Sys.sleep(1)
  overflow <- app$get_js(paste0(
    "(function () { var w = $('#tg-tg_group_order_color_ui').closest('.well')[0].getBoundingClientRect();",
    " var worst = -1e9; $('#tg-tg_group_order_color_ui li *').each(function () {",
    " var r = this.getBoundingClientRect(); if (r.width > 0) worst = Math.max(worst, r.right - w.right); });",
    " return worst; })()"))
  expect_lte(overflow, 0)
})

test_that("R24.10: the navbar's tabs stay on one line from 1,000 to 1,920 px", {
  app <- shinytest2::AppDriver$new(
    test_path("apps", "dashboard"),
    name = "dashboard-navbar", timeout = 30000, load_timeout = 90000, wait = TRUE,
    width = 1400, height = 800)
  on.exit(app$stop(), add = TRUE)
  app$run_js("$('.modal-footer button').click();")
  layout <- paste0(
    "(function () { var b = function (s) { return document.querySelector(s).getBoundingClientRect(); };",
    " var tops = [].slice.call(document.querySelectorAll('.navbar-center > li, #nav-right > li'))",
    "   .map(function (l) { return Math.round(l.getBoundingClientRect().top); });",
    " return { rows: tops.filter(function (t, i) { return tops.indexOf(t) === i; }).length,",
    "   gapLeft: b('.navbar-center').left - b('.navbar-brand').right,",
    "   gapRight: b('#nav-right').left - b('.navbar-center').right }; })()")
  # "Results" wrapped to a second line below about 1,600 px, over the page.
  for (w in c(1000, 1100, 1280, 1400, 1500, 1920)) {
    app$set_window_size(width = w, height = 800)
    Sys.sleep(0.5)
    l <- app$get_js(layout)
    expect_identical(l$rows, 1L, info = paste(w, "px"))
    expect_gte(l$gapLeft, 0)
    expect_gte(l$gapRight, 0)
  }
})

test_that("R24.9: Toxicity's Download button saves the trajectory and the Kaplan-Meier curves", {
  app <- shinytest2::AppDriver$new(
    test_path("apps", "dashboard"),
    name = "dashboard-tox-download", timeout = 30000, load_timeout = 90000, wait = TRUE,
    width = 1400, height = 1000)
  on.exit(app$stop(), add = TRUE)
  app$run_js("$('.modal-footer button').click();")
  app$set_inputs(`data-demo_dataset` = "weight", wait_ = FALSE)
  app$click("data-load_demo_data")
  app$wait_for_idle(timeout = 30000)
  app$run_js("$('a[data-value=\"Toxicity\"]').click();")
  app$wait_for_js("$('#tox-run_tox_analysis').is(':visible')", timeout = 20000)
  app$click("tox-run_tox_analysis")
  app$set_inputs(`tox-tox_results_tabs` = "Plots", wait_ = FALSE)
  app$wait_for_js("document.querySelector('#tox-tox_trajectory_plot img') !== null",
                  timeout = 90000)
  # The button is in "Plot Size / Export": a download link gets its address
  # only once its section is open.
  app$run_js("$('a[href=\"#ctrl-tox-export\"]').click();")
  app$wait_for_js("($('#tox-download_tox_active_plot').attr('href') || '').length > 1",
                  timeout = 20000)
  png_sig <- as.raw(c(0x89, 0x50, 0x4e, 0x47))
  for (sel in c("trajectory", "km")) {
    app$set_inputs(`tox-tox_bw_plot_selector` = sel, wait_ = FALSE)
    app$wait_for_idle(timeout = 20000)
    # It read the plots back from their outputs, which only testServer()
    # allows: in a browser both downloads failed.
    f <- app$get_download("tox-download_tox_active_plot")
    expect_identical(readBin(f, "raw", 4L), png_sig, info = sel)
    expect_gt(file.size(f), 10000)
  }
})

# ===========================================================================
# Test: end-to-end upload → run TG LME4 → verify results populate
# (CODE_REVIEW.md Round 2 I.5)
# ===========================================================================
#
# Extends shinytest2 coverage beyond the Data tab. Drives a complete
# user workflow: load combo demo, switch to the TG tab, accept defaults,
# run the LME4 fit, wait for completion, assert tg_results is non-NULL.
#
# LME4 on the combo fixture completes in < 10s. Bayesian paths
# are NOT exercised here because they require brms + Stan and would
# blow CI budgets. They're covered by mouseExperiment's unit tests.

test_that("end-to-end: load combo demo + run TG LME4 populates results", {
  skip_if_not_installed("mouseExperiment")

  app <- shinytest2::AppDriver$new(
    test_path("apps", "workflow"),
    name    = "dashboard-workflow",
    timeout = 30000,
    wait    = TRUE
  )
  on.exit(app$stop(), add = TRUE)

  # Step 1 — load combo demo data
  app$set_inputs(`data-demo_dataset` = "combo", wait_ = FALSE)
  app$click("data-load_demo_data")
  app$wait_for_idle(timeout = 15000)
  expect_equal(trimws(app$get_text("#test_data_valid")), "TRUE",
               info = "Data should load successfully")

  # Step 2 — switch to TG tab
  app$set_inputs(main_tabs = "TG")
  app$wait_for_idle(timeout = 5000)

  # Step 3 — click Run; LME4 is the default model_type
  app$click("tg-run_tg_analysis")

  # Step 4 — poll up to 30s for results to populate
  deadline <- Sys.time() + 30
  populated <- FALSE
  while (Sys.time() < deadline) {
    app$wait_for_idle(timeout = 2000)
    tg_state <- trimws(app$get_text("#test_tg_has_results") %||% "FALSE")
    if (identical(tg_state, "TRUE")) {
      populated <- TRUE
      break
    }
    Sys.sleep(1)
  }
  expect_true(populated,
              info = "TG LME4 analysis should populate rv$tg_results within 30s")
})
