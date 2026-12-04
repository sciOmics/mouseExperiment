# The dashboard (CODE_REVIEW.md Round 25, R25-E: R25.34-R25.39, R25.46,
# F25.4, F25.7).

.pkg <- tryCatch(getNamespace("mouseExperiment"), error = function(e) NULL)
skip_if(is.null(.pkg), "mouseExperiment namespace not loadable")
g <- function(nm) get(nm, envir = .pkg)
html_of <- function(x) paste(as.character(x), collapse = " ")

twelve_arms <- function() {
  set.seed(1)
  arms <- c("Vehicle", paste("Compound", LETTERS[1:11], "10 mg/kg twice daily"))
  do.call(rbind, lapply(seq_along(arms), function(a) do.call(rbind, lapply(1:3, function(m)
    data.frame(Treatment = arms[a], ID = paste(a, m), Day = seq(0, 21, 7),
               Volume = 100 * exp((0.12 - a * 0.005) * seq(0, 21, 7) + stats::rnorm(4, 0, 0.1)))))))
}

contrast <- function(a, b) {
  lum <- function(h) {
    v <- grDevices::col2rgb(h)[, 1] / 255
    v <- ifelse(v <= 0.03928, v / 12.92, ((v + 0.055) / 1.055)^2.4)
    sum(c(0.2126, 0.7152, 0.0722) * v)
  }
  l <- sort(c(lum(a), lum(b)), decreasing = TRUE)
  (l[1] + 0.05) / (l[2] + 0.05)
}

# ---- R25.37: one colour-blind-safe colour per arm -----------------------------

test_that("R25.37: Okabe-Ito up to eight arms, and an arm keeps its colour whatever the order", {
  oi <- g("okabe_ito_colors")()
  expect_identical(g("default_group_colors")(6), oi[1:6])
  expect_length(unique(g("default_group_colors")(12)), 12L)   # hues beyond eight
  a <- g("arm_colors")(c("Vehicle", "Drug B", "Drug A"))
  b <- g("arm_colors")(c("Drug A", "Drug B", "Vehicle"))
  expect_identical(a[c("Vehicle", "Drug A", "Drug B")], b[c("Vehicle", "Drug A", "Drug B")])
  # A preset with fewer colours than arms no longer repeats colours.
  expect_length(unique(g("palette_colors")("set2", 10)), 10L)
  expect_length(unique(g("palette_colors")("wes_anderson", 7)), 7L)
})

test_that("R25.37: in a session, the control comes first and a tab showing some arms keeps their colours", {
  s <- shiny::MockShinySession$new()
  d <- data.frame(Treatment = c("Vehicle", "Alpha", "Beta", "Gamma"), Dose = c(0, 1, 2, 3))
  g("set_session_arms")(s, d, "Treatment", "Dose", control = "Vehicle")
  shiny::withReactiveDomain(s, {
    all4 <- g("arm_colors")(c("Alpha", "Beta", "Gamma", "Vehicle"))
    some <- g("arm_colors")(c("Gamma", "Vehicle"))
    expect_identical(unname(all4["Vehicle"]), g("okabe_ito_colors")()[1])
    expect_identical(some, all4[c("Gamma", "Vehicle")])
    # The Tumor Growth groups ("Drug - Dose: 1") and the dose labels too.
    tg <- g("arm_colors")(c("Vehicle - Dose: 0", "Beta - Dose: 2"))
    expect_identical(unname(tg["Vehicle - Dose: 0"]), g("okabe_ito_colors")()[1])
  })
})

test_that("R25.37: a plot whose pickers are not open takes the arms' default colours and shapes", {
  input <- list()
  cols <- g("build_color_vector")(input, "tg_color", c("B", "A"))
  expect_identical(cols, g("arm_colors")(c("B", "A")))
  shp <- g("build_shape_vector")(input, "tg_shape", c("B", "A"))
  expect_identical(shp, g("arm_shapes")(c("B", "A")))
  # A picker that is set wins.
  input <- list(tg_color_A = "#123456")
  expect_identical(unname(g("build_color_vector")(input, "tg_color", c("B", "A"))["A"]), "#123456")
})

test_that("R25.37: the group pickers are labelled and can be reordered without dragging", {
  h <- html_of(g("group_order_and_color_ui")("tg", c("Vehicle", "Drug A")))
  expect_match(h, "Color for Vehicle", fixed = TRUE)
  expect_match(h, "Point shape for Drug A", fixed = TRUE)
  expect_match(h, 'aria-label="Move Vehicle up"', fixed = TRUE)
  expect_match(h, 'value="okabe_ito" selected', fixed = TRUE)
})

# ---- R25.34: more than six arms ----------------------------------------------

test_that("R25.34: twelve arms keep their points, shapes and colours", {
  p <- suppressMessages(plot_tumor_growth(twelve_arms()))
  b <- ggplot2::ggplot_build(p)
  pts <- b$data[[2]]
  expect_false(anyNA(pts$shape))
  expect_length(unique(pts$colour), 12L)
  expect_silent(g("style_plot")(p, colors = g("arm_colors")(unique(twelve_arms()$Treatment))))
  # The mean lines differ by line type.
  mean_layer <- b$data[[3]]
  expect_gt(length(unique(mean_layer$linetype)), 1L)
})

test_that("R25.34: long arm names wrap, and the KM legend reads the arm alone", {
  w <- g("wrap_labels")(c("Compound A 10 mg/kg twice daily", "Drug_A_High_30", "Vehicle"), 10)
  expect_true(all(nchar(unlist(strsplit(w[1], "\n"))) <= 10))
  expect_match(w[2], "\n", fixed = TRUE)
  expect_identical(w[3], "Vehicle")
  fit <- survival::survfit(survival::Surv(c(3, 5, 7, 9), c(1, 1, 0, 1)) ~ c("A", "A", "B", "B"))
  expect_identical(g("km_strata_labels")(fit), c("A", "B"))
  h <- html_of(g("survivalUI")("surv"))
  expect_match(h, '<option value="bottom" selected>', fixed = TRUE)
})

# ---- F25.4: spider plots ---------------------------------------------------------

test_that("F25.4: one panel per arm", {
  p <- suppressMessages(plot_tumor_growth(master_synthetic_data, facet_by_arm = TRUE))
  b <- ggplot2::ggplot_build(p)
  expect_identical(nrow(b$layout$layout), length(unique(master_synthetic_data$Treatment)))
  expect_match(html_of(g("tumorGrowthUI")("tg")), "tg-tg_opt_by_arm", fixed = TRUE)
  src <- paste(readLines(pkg_source_files("mod_tumor_growth_plots.R"), warn = FALSE), collapse = "\n")
  expect_match(src, "facet_by_arm        = isTRUE(input$tg_opt_by_arm)", fixed = TRUE)
})

# ---- F25.7: the seed ---------------------------------------------------------------

test_that("F25.7: one seed, set on Study Design, reaches every random analysis", {
  expect_identical(g("analysis_seed")(list(settings = list(seed = 7))), 7L)
  expect_identical(g("analysis_seed")(list(settings = list())), 20260730L)
  expect_identical(g("analysis_seed")(list(settings = list(seed = -3))), 1L)
  expect_match(deparse(g("tg_perm_call")("mouse", 99, seed = 7L)), "seed = 7L", fixed = TRUE)
  h <- html_of(g("study_design_ui")(c("Vehicle", "A"), list(seed = 11), ns = shiny::NS("data")))
  expect_match(h, 'id="data-random_seed"', fixed = TRUE)
  expect_match(h, 'value="11"', fixed = TRUE)
  # No module keeps the old constant.
  for (f in c("mod_power.R", "mod_synergy.R", "mod_toxicity.R", "mod_tumor_growth.R",
              "mod_tumor_growth_endpoints.R")) {
    src <- readLines(pkg_source_files(f), warn = FALSE)
    src <- src[!grepl("function(", src, fixed = TRUE)]   # a default is not a call
    expect_false(any(grepl("seed *= *20260730L", src)), info = f)
  }
})

# ---- R25.35: settings changed since the run -----------------------------------

test_that("R25.35: a banner when the settings have changed since the run", {
  rv <- shiny::reactiveValues(settings = list(control_group = "Vehicle"),
                              uploaded_data = data.frame(x = 1:3))
  mod <- function(id, rv) shiny::moduleServer(id, function(input, output, session) {
    g("watch_stale_results")(input, output, rv, "res", "run", c("opt"))
  })
  shiny::testServer(mod, args = list(rv = rv), {
    banner <- function() paste(output$stale_banner$html, collapse = "")
    session$setInputs(opt = "a")
    session$setInputs(run = 1)
    rv$res <- list(table = 1)
    session$flushReact()
    expect_false(grepl("Settings changed", banner()))
    session$setInputs(opt = "b")
    expect_match(banner(), "Settings changed since this run")
    session$setInputs(opt = "a")
    expect_false(grepl("Settings changed", banner()))
    rv$settings <- list(control_group = "Drug")       # the Study Design's control
    session$flushReact()
    expect_match(banner(), "Settings changed since this run")
    rv$res <- NULL
    session$flushReact()
    expect_false(grepl("Settings changed", banner()))
  })
  ids <- g("sidebar_input_ids")(g("tumorGrowthUI")("tg"), "tg")
  expect_true(all(c("tg_transform", "tg_p_adjust", "tg_perm_n") %in% ids))
  expect_false(any(grepl("-label$", ids)))
  for (ui in c("tumorGrowthUI", "survivalUI", "toxicityUI", "doseResponseUI", "synergyUI")) {
    expect_match(html_of(g(ui)("m")), 'id="m-stale_banner"', fixed = TRUE, info = ui)
  }
})

# ---- R25.38: SVG ------------------------------------------------------------------

test_that("R25.38: no SVG is listed that was not written", {
  item <- list(kind = "plot", file = "growth",
               value = function() ggplot2::ggplot(data.frame(x = 1, y = 1), ggplot2::aes(x, y)) +
                 ggplot2::geom_point())
  dir <- tempfile("svg_")
  dir.create(dir)
  old <- setwd(dir)
  on.exit(setwd(old), add = TRUE)
  testthat::local_mocked_bindings(svg_available = function() FALSE, .package = "mouseExperiment")
  expect_null(g("dl_write")(item, dir, "svg", list()))
  expect_false(file.exists(file.path(dir, "Rplots.pdf")))
  expect_identical(g("dl_write")(item, dir, "png", list()), "growth.png")
  expect_true(file.exists(file.path(dir, "growth.png")))
})

# ---- R25.39: the report records the run -------------------------------------------

test_that("R25.39: the README and report name the file, the exclusions, the seed and the call", {
  rec <- g("record_call")("growth_delay", list(df = data.frame(a = 1), reference_group = "Vehicle",
                                               n_boot = 200L, seed = 5L))
  ex <- g("record_call")("apply_exclusions",
                          list(df = data.frame(a = 1), animals = data.frame(arm = "Vehicle", id = "1"),
                               treatments = "Drug B"), keep_data = FALSE)
  ex$rows <- c(before = 100L, after = 90L)
  bytes <- charToRaw("a,b\n1,2\n")
  res <- list(call_record = rec, source_file = list(name = "study.csv", bytes = bytes),
              prep_steps = list(ex))
  h <- g("dl_readme_header")("Tumor Growth", res)
  tmp <- tempfile()
  writeBin(bytes, tmp)
  expect_true(any(startsWith(h, "Run: ")))
  expect_true(any(grepl(paste0("study.csv (8 bytes; MD5 ", unname(tools::md5sum(tmp)), ")"), h, fixed = TRUE)))
  expect_true(any(grepl("Excluded: 1 animal; arms Drug B (10 of 100 rows left out)", h, fixed = TRUE)))
  expect_true("Random seed: 5" %in% h)
  expect_true(any(grepl("n_boot = 200L", h, fixed = TRUE)))
  # Nothing excluded is said too.
  h2 <- g("dl_readme_header")("Tumor Growth", list(call_record = rec))
  expect_true("Excluded: nothing" %in% h2)
})

# ---- R25.36, R25.37: layout, contrast and keyboard ------------------------------

test_that("R25.36, R25.37: plots fit their card; text contrast; the dark-mode switch is a button", {
  css <- paste(readLines(system.file("www", "css", "custom.css", package = "mouseExperiment")),
               collapse = "\n")
  dark <- paste(readLines(system.file("www", "css", "dark.css", package = "mouseExperiment")),
                collapse = "\n")
  expect_match(css, ".shiny-plot-output img {\n  max-width: 100%;", fixed = TRUE)
  expect_match(css, "@media (max-width: 991.98px)", fixed = TRUE)
  expect_match(css, ".text-muted {\n  color: #545b62;", fixed = TRUE)
  expect_gte(contrast("#545b62", "#e0e0e0"), 4.5)   # help text on the grey panels
  expect_gte(contrast("#ffffff", "#1f7a99"), 4.5)   # info badges and buttons
  expect_gte(contrast("#b8c0c8", "#2a2a2a"), 4.5)   # dark mode: help text
  expect_gte(contrast("#e0e0e0", "#2a2a2a"), 4.5)   # dark mode: Info panels
  expect_match(dark, "body.dark-mode .panel,", fixed = TRUE)
  expect_match(html_of(g("status_alert")("x", "danger")), 'role="alert"', fixed = TRUE)
  expect_match(html_of(g("status_alert")("x", "success")), 'role="status"', fixed = TRUE)
  js <- system.file("www", "js", "a11y.js", package = "mouseExperiment")
  expect_true(file.exists(js))
  src <- paste(deparse(g("dashboard_app")), collapse = "\n")
  expect_match(src, 'id = "dark-mode-toggle"', fixed = TRUE)
  expect_match(src, '`aria-pressed` = "false"', fixed = TRUE)
  expect_match(src, 'lang = "en"', fixed = TRUE)
  expect_match(src, "Skip to the main content", fixed = TRUE)
  expect_match(src, "js/a11y.js", fixed = TRUE)
  expect_match(src, "Map an event column on the Data tab", fixed = TRUE)
})

# ---- R25.46: feedback without a GitHub account -----------------------------------

test_that("R25.46: About and the start-up window send feedback to Issues and ask for made-up data", {
  # 0.72.0: GitHub Issues only, as in 0.40.0; no email address.
  about <- html_of(g("citationUI")())
  expect_match(about, "github.com/sciOmics/mouseExperiment/issues", fixed = TRUE)
  expect_match(about, "made-up rows", fixed = TRUE)
  expect_false(grepl("mailto:", about, fixed = TRUE))
  src <- paste(deparse(g("dashboard_app")), collapse = "\n")
  expect_match(src, "github.com/sciOmics/mouseExperiment/issues", fixed = TRUE)
  expect_match(src, "made-up rows", fixed = TRUE)
  expect_false(grepl("mailto:", src, fixed = TRUE))
})
