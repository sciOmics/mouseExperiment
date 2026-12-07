# Excel workbooks and sheets with a column per day (CODE_REVIEW.md Round 25,
# R25-B: F25.1, F25.2). The workbook is inst/extdata/study_workbook.xlsx (also
# read_study_excel()'s example), made by data-raw/excel_fixtures.R: "Volumes" (a title
# above the header, a column per day), "Weights" (date cells as the day
# columns' names) and "Long" (date cells, IDs "007", an all-"F" sex column, a
# "<50" among the volumes, an empty row).

.pkg <- tryCatch(getNamespace("mouseExperiment"), error = function(e) NULL)
skip_if(is.null(.pkg), "mouseExperiment namespace not loadable")
g <- function(nm) get(nm, envir = .pkg)

workbook <- function() system.file("extdata", "study_workbook.xlsx", package = "mouseExperiment")
write_csv_lines <- function(lines) {
  f <- tempfile(fileext = ".csv")
  writeLines(lines, f)
  f
}

# ---- F25.1: reading a workbook ----------------------------------------------

test_that("F25.1: a sheet is read as Excel stores it, below its title", {
  skip_if_not_installed("readxl")
  expect_identical(excel_sheet_names(workbook()), c("Volumes", "Weights", "Long"))
  v <- read_study_excel(workbook())
  expect_identical(names(v), c("ID", "Treatment", "Cage", "Day.0", "Day.3", "Day.7", "Day.10"))
  expect_identical(attr(v, "header")[4:7], c("Day 0", "Day 3", "Day 7", "Day 10"))
  expect_type(v$Day.0, "integer")
  expect_identical(v$Day.7[4], NA_integer_)
  # Rows 1-2 are the title and a blank line; the header is row 3.
  expect_identical(attr(v, "file_lines"), 4:11)
  notes <- attr(v, "notes")
  expect_match(notes, "The workbook has 3 sheets .* 'Volumes' was read", all = FALSE)
  expect_match(notes, "1 row\\(s\\) above the header \\(row 3\\) were skipped", all = FALSE)
})

test_that("F25.1: date cells are dates, labels stay labels, text among numbers is said", {
  skip_if_not_installed("readxl")
  l <- read_study_excel(workbook(), sheet = "Long")
  expect_identical(l$Date, c("2025-03-24", "2025-03-27", "2025-03-24", "2025-03-27"))
  expect_identical(l$ID, c("007", "007", "008", "008"))
  expect_identical(l$Sex, rep("F", 4))
  expect_type(l$Volume, "character")
  expect_match(attr(l, "notes"), "Column 'Volume' looks numeric, but 1 of 4 values", all = FALSE)
  expect_match(attr(l, "notes"), "1 empty row\\(s\\) were dropped", all = FALSE)
  expect_identical(attr(l, "file_lines"), c(2L, 3L, 5L, 6L))
  # Study days from the date cells.
  expect_equal(study_days(l, "Date", "2025-03-24")$Day, c(0, 3, 0, 3))
  w <- read_study_excel(workbook(), sheet = 2)
  expect_identical(attr(w, "header")[4:6], c("2025-03-24", "2025-03-27", "2025-03-31"))
})

test_that("F25.1: a missing sheet, and a workbook named .csv", {
  skip_if_not_installed("readxl")
  expect_error(read_study_excel(workbook(), "Raw"), "no sheet 'Raw'.*'Volumes', 'Weights', 'Long'")
  expect_error(read_study_excel(workbook(), 4), "has 3 sheet\\(s\\); there is no sheet 4")
  expect_error(read_study_csv(workbook()), "Excel workbook.*read_study_excel")
  f <- tempfile(fileext = ".csv")
  file.copy(workbook(), f)
  r <- g("validate_uploaded_file")(f, "csv")
  expect_true(r$valid)
  expect_identical(r$sheet, "Volumes")
})

# ---- F25.2: a column per day ------------------------------------------------

test_that("F25.2: day columns become rows, empty cells give none", {
  wide <- data.frame(ID = 1:2, Treatment = c("Vehicle", "Drug"), "Day 0" = c(100, 95),
                     "Day 3" = c(150, 110), "Day 7" = c(300, NA), check.names = FALSE)
  l <- wide_to_long(wide)
  expect_identical(names(l), c("ID", "Treatment", "Day", "Volume"))
  expect_equal(l$Day, c(0, 3, 7, 0, 3))
  expect_equal(l$Volume, c(100, 150, 300, 95, 110))
  expect_identical(attr(l, "file_lines"), c(2L, 2L, 2L, 3L, 3L))
  expect_match(attr(l, "notes"), "3 day column\\(s\\) \\(Day 0 to Day 7\\) became 5 row\\(s\\)")
})

test_that("F25.2: the names give the day, the date and the measure", {
  p <- g("wide_parse_names")(c("Day 0", "D7", "day_14", "21", "D-1", "Vol D7", "Day 3 L",
                               "D3W", "Day 0 (mm3)", "2025-03-24", "24/03/2025", "24-Mar",
                               "Mar 24", "45740", "X3", "Dose", "Width", "ID"))
  expect_identical(p$kind, c(rep("day", 9), rep("date", 5), "day", NA, NA, NA))
  expect_identical(p$time[1:9], c("0", "7", "14", "21", "-1", "7", "3", "3", "0"))
  expect_identical(p$time[10:14], c("2025-03-24", "24/03/2025", "24-Mar", "Mar 24", "2025-03-24"))
  m <- g("wide_measure_names")(p$label[1:9], "Volume")
  expect_identical(m, c(rep("Volume", 6), "Length", "Width", "Volume"))
})

test_that("F25.2: wide CSV files, by day, by date, with a length and a width", {
  d <- read_study_csv(write_csv_lines(c("ID,Treatment,0,3,7", "1,Vehicle,100,150,300",
                                        "2,Drug,95,110,")))
  expect_identical(attr(d, "header"), c("ID", "Treatment", "0", "3", "7"))
  expect_equal(wide_to_long(d)$Day, c(0, 3, 7, 0, 3))
  d <- read_study_csv(write_csv_lines(c("Mouse;Group;24-Mar;27-Mar;31-Mar",
                                        "1;Vehicle;100,5;150;300", "2;Drug;95;110;")))
  l <- wide_to_long(d)
  expect_identical(l$Date[1:3], c("24-Mar", "27-Mar", "31-Mar"))
  expect_equal(l$Volume[1], 100.5)
  expect_equal(study_days(l, "Date", "2025-03-24")$Day, c(0, 3, 7, 0, 3))
  d <- read_study_csv(write_csv_lines(c("ID,Treatment,D0 L,D0 W,D3 L,D3 W",
                                        "1,Vehicle,6,4,8,5", "2,Drug,6.1,4.2,6.5,4.3")))
  l <- wide_to_long(d)
  expect_identical(names(l), c("ID", "Treatment", "Day", "Length", "Width"))
  expect_equal(calculate_volume(l)$Volume[1], pi / 6 * 6 * 4^2)
})

test_that("F25.2: what is not a wide sheet is left alone, and mistakes are said", {
  for (f in list.files(system.file("sample_data", package = "mouseExperiment"), full.names = TRUE)) {
    expect_identical(g("wide_day_columns")(read_study_csv(f)), character(0), info = basename(f))
  }
  expect_identical(g("wide_day_columns")(data_template()), character(0))
  expect_identical(g("wide_day_columns")(master_synthetic_data), character(0))
  expect_error(wide_to_long(data.frame(ID = 1, "Day 3" = 1, D3 = 2, "Day 5" = 3, check.names = FALSE)),
               "'Day 3' and 'D3' both hold Volume on day 3")
  expect_error(wide_to_long(data.frame(ID = 1, Volume = 3, "Day 3" = 1, "Day 4" = 2, "Day 5" = 3,
                                       check.names = FALSE)),
               "already have a column named 'Volume'")
  expect_error(wide_to_long(data.frame(ID = 1, x = 2)), "No day columns were found")
  expect_warning(l <- wide_to_long(data.frame(ID = 1:2, "Day 0" = c("100", "95"), "Day 3" = c("dead", "110"),
                                              "Day 7" = c(NA, "130"), check.names = FALSE)),
                 "1 value\\(s\\) in the day columns are not numbers \\(for example 'dead'\\)")
  expect_identical(nrow(l), 4L)
})

test_that("F25.1, F25.2: the upload reshapes a wide sheet, or keeps it on request", {
  skip_if_not_installed("readxl")
  v <- g("validate_uploaded_file")
  r <- v(workbook(), "xlsx")
  expect_true(r$valid)
  expect_identical(r$sheets, c("Volumes", "Weights", "Long"))
  expect_identical(r$wide$day_columns, c("Day.0", "Day.3", "Day.7", "Day.10"))
  expect_true(r$wide$applied)
  expect_identical(names(r$data), c("ID", "Treatment", "Cage", "Day", "Volume"))
  expect_identical(nrow(r$data), 29L)
  expect_match(r$message, "29 rows and 5 columns \\(from 8 rows with a column per day\\), from the sheet 'Volumes'")
  r <- v(workbook(), "xlsx", reshape = FALSE)
  expect_false(r$wide$applied)
  expect_identical(nrow(r$data), 8L)
  r <- v(workbook(), "xlsx", sheet = "Weights", value_name = "Weight")
  expect_identical(names(r$data), c("ID", "Treatment", "Cage", "Date", "Weight"))
  r <- v(workbook(), "xlsx", sheet = "Long")
  expect_null(r$wide)
  expect_false(v(tempfile(fileext = ".sav"), "sav")$valid)
})

test_that("F25.1: the data check names the sheet's own rows", {
  skip_if_not_installed("readxl")
  # Each long row carries its animal's row in the sheet (M02 is row 5).
  r <- g("validate_uploaded_file")(workbook(), "xlsx")
  d <- r$data
  fl <- attr(d, "file_lines")
  expect_identical(unique(fl[d$ID == "M02"]), 5L)
  d$.File_Line <- fl
  d$Volume[d$ID == "M02" & d$Day == 3] <- -1
  f <- check_study_data(d, cage_column = "Cage", row_column = ".File_Line")$flagged
  expect_identical(f$Row[f$Check == "Negative volume"], 5L)
  # A CSV file with blank lines: each row's line in the file.
  f <- write_csv_lines(c("ID,Day,Volume", "1,0,100", "", "1,3,150", ",,", "2,0,90"))
  x <- read_study_csv(f)
  expect_identical(attr(x, "file_lines"), c(2L, 4L, 6L))
  # An ordinary file has no extra attributes (it reads as read.csv() reads it).
  y <- read_study_csv(write_csv_lines(c("ID,Day,Volume", "1,0,100", "1,3,150")))
  expect_null(attr(y, "file_lines"))
  expect_null(attr(y, "header"))
})

# ---- On the dashboard -------------------------------------------------------

test_that("F25.1, F25.2: Data Upload offers the sheet and the layout, and reloads on a change", {
  skip_if_not_installed("readxl")
  skip_if_not_installed("shiny", minimum_version = "1.5.0")
  rv <- shiny::reactiveValues(settings = list())
  suppressMessages(shiny::testServer(g("data_upload_server"), args = list(rv = rv), {
    session$setInputs(data_file = data.frame(name = "study.xlsx", datapath = workbook(),
                                             stringsAsFactors = FALSE))
    expect_identical(names(rv$uploaded_data), c("ID", "Treatment", "Cage", "Day", "Volume"))
    expect_identical(rv$source_file$sheet, "Volumes")
    expect_identical(rv$source_file$wide$day_columns, c("Day.0", "Day.3", "Day.7", "Day.10"))
    expect_identical(rv$source_file$ext, "xlsx")
    h <- output$upload_options_ui$html
    expect_match(h, "upload_sheet")
    expect_match(h, "make each day a row")
    # Keep the sheet as it is.
    session$setInputs(upload_sheet = "Volumes", upload_reshape = FALSE, upload_value_name = "Volume")
    expect_identical(nrow(rv$uploaded_data), 8L)
    expect_null(rv$source_file$wide$day_columns)
    # Another sheet: body weights by date. It starts reshaped, and the options
    # are drawn again with the box ticked (as the browser then reports).
    session$setInputs(upload_sheet = "Weights")
    expect_true(upload_info()$wide$applied)
    session$setInputs(upload_reshape = TRUE)
    expect_identical(names(rv$uploaded_data), c("ID", "Treatment", "Cage", "Date", "Volume"))
    session$setInputs(upload_value_name = "Weight")
    expect_identical(names(rv$uploaded_data), c("ID", "Treatment", "Cage", "Date", "Weight"))
    expect_identical(rv$detected_cols$weight, "Weight")
    expect_identical(rv$detected_cols$date, "Date")
    expect_identical(ref_default()$value, "2025-03-24")
    # A demo clears the options.
    session$setInputs(demo_dataset = "combo", load_demo_data = 1)
    expect_null(upload_info())
  }))
})

test_that("F25.1, F25.2: the R script reads the sheet and reshapes it as the dashboard did", {
  skip_if_not_installed("readxl")
  skip_if_not_installed("shiny", minimum_version = "1.5.0")
  path <- workbook()
  r <- g("validate_uploaded_file")(path, "xlsx")
  rv <- shiny::reactiveValues(
    uploaded_data = r$data, data_valid = TRUE, session_id = NULL,
    source_file = g("source_file_record")(path, "study.xlsx", sheet = r$sheet, wide = r$wide),
    settings = list(col_id = "ID", col_day = "Day", time_method = "day", col_volume = "Volume",
                    volume_method = "precalculated", col_treatment = "Treatment",
                    col_cage = "Cage", control_group = "Vehicle", volume_units = "mm3",
                    randomization_unit = "mouse"))
  suppressWarnings(shiny::testServer(g("tumor_growth_server"), args = list(rv = rv), {
    session$setInputs(tg_model_type = "lme4", tg_transform = "log", tg_random_effects = "intercept",
                      tg_cage_effect = "auto", tg_comparison_type = "reference",
                      tg_p_adjust = "holm")
    session$setInputs(run_tg_analysis = 1)
    expect_false(isTRUE(rv$tg_results$error))
    groups <- c("tables", "plots", "diagnostics", "data", "report")
    ins <- stats::setNames(rep(list(character(0)), length(groups)), paste0("tg_dl_group_", groups))
    ins$tg_dl_group_code <- "script"
    ins$tg_dl_include_upload <- TRUE
    do.call(session$setInputs, ins)
    z <- output$tg_dl_zip
    dir <- tempfile("xl_")
    utils::unzip(z, exdir = dir)
    expect_true(file.exists(file.path(dir, "data", "original_upload.xlsx")))
    script <- readLines(file.path(dir, "analysis.R"))
    expect_true(any(grepl('read_study_excel("data/original_upload.xlsx", sheet = "Volumes")',
                          script, fixed = TRUE)))
    expect_true(any(grepl('wide_to_long(prepared, day_columns = c("Day.0", "Day.3", "Day.7", "Day.10"), value_name = "Volume")',
                          script, fixed = TRUE)))
    env <- new.env(parent = globalenv())
    err <- withr::with_dir(dir, tryCatch({
      suppressMessages(suppressWarnings(utils::capture.output(
        sys.source("analysis.R", envir = env, keep.source = FALSE))))
      NULL
    }, error = function(e) conditionMessage(e)))
    expect_null(err)
  }))
})
