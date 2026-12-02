# A downloadable data template and how to collect and record data
# (CODE_REVIEW.md Round 24, R24.7, R24-E; GitHub issue #51).

skip_if_not_installed("shiny", minimum_version = "1.5.0")

.pkg <- tryCatch(getNamespace("mouseExperiment"), error = function(e) NULL)
skip_if(is.null(.pkg), "mouseExperiment namespace not loadable")
g <- function(nm) get(nm, envir = .pkg)
html_of <- function(x) paste(as.character(x), collapse = " ")

test_that("R24.7: data_template() has every column the dashboard reads, required first", {
  tpl <- data_template()
  expect_s3_class(tpl, "data.frame")
  expect_identical(names(tpl)[1:4], c("ID", "Treatment", "Day", "Volume"))
  expect_setequal(names(tpl), c("ID", "Treatment", "Day", "Volume", "Date", "Length", "Width",
                                "Cage", "Dose", "Weight", "Sex", "Necrotic", "Survival_Censor",
                                "Removal_Reason"))
  # Data Upload recognises every column by its name.
  det <- g("detect_columns")(names(tpl))
  expect_identical(
    unlist(det[c("id", "treatment", "day", "volume", "date", "length", "width", "cage", "dose",
                 "weight", "sex", "necrotic", "survival_event", "removal_reason")]),
    c(id = "ID", treatment = "Treatment", day = "Day", volume = "Volume", date = "Date",
      length = "Length", width = "Width", cage = "Cage", dose = "Dose", weight = "Weight",
      sex = "Sex", necrotic = "Necrotic", survival_event = "Survival_Censor",
      removal_reason = "Removal_Reason"))
  # Eight animals, two arms of two cages, one row per animal per day.
  expect_identical(length(unique(tpl$ID)), 8L)
  expect_identical(as.vector(table(unique(tpl[c("ID", "Treatment")])$Treatment)[c("Vehicle", "Drug A")]),
                   c(4L, 4L))
  expect_false(anyDuplicated(tpl[c("ID", "Day")]) > 0)
  expect_true(all(tapply(tpl$Cage, tpl$ID, function(x) length(unique(x))) == 1L))
  # One sex per cage, both sexes: a column of only "F" would read back as FALSE.
  expect_true(all(tapply(tpl$Sex, tpl$Cage, function(x) length(unique(x))) == 1L))
  expect_setequal(tpl$Sex, c("F", "M"))
  # The derived columns agree with their sources.
  v <- calculate_volume(tpl[setdiff(names(tpl), "Volume")], length_column = "Length",
                        width_column = "Width")
  expect_equal(v$Volume, tpl$Volume, tolerance = 1e-3)
  d <- suppressMessages(calculate_dates(tpl[setdiff(names(tpl), "Day")], date_column = "Date",
                                        reference_date = "2025-03-03"))
  expect_equal(d$Day, tpl$Day)
  expect_true(all(tpl$Length >= tpl$Width))
  # One animal left at the volume limit: its last row says so, and only that row.
  last <- tpl[!duplicated(tpl$ID, fromLast = TRUE), ]
  expect_identical(sum(tpl$Survival_Censor), 1L)
  expect_identical(last$Removal_Reason[last$Survival_Censor == 1L], "Tumour volume limit")
  expect_true(all(nzchar(last$Removal_Reason)))
  expect_true(all(is.na(tpl$Removal_Reason[duplicated(tpl$ID, fromLast = TRUE)])))
  # It analyses as it is.
  gd <- growth_delay(tpl, volume = 500, cage_column = "Cage", reference_group = "Vehicle",
                     n_boot = 0)
  expect_identical(gd$delay_table$Treatment, c("Vehicle", "Drug A"))
})

test_that("R24.7: data_template(file) writes the CSV the dashboard reads back", {
  f <- tempfile(fileext = ".csv")
  out <- withVisible(data_template(f))
  expect_false(out$visible)
  back <- utils::read.csv(f, stringsAsFactors = FALSE, na.strings = c("NA", ""))
  expect_equal(back, data_template(), ignore_attr = TRUE)
  # Missing values are empty cells, not "NA".
  expect_false(any(grepl("NA", readLines(f), fixed = TRUE)))
  # As the dashboard reads an upload, too.
  expect_equal(read_study_csv(f), data_template(), ignore_attr = TRUE)
  expect_identical(readLines(f, n = 1L),
                   paste0('"', paste(names(data_template()), collapse = '","'), '"'))
})

test_that("R24.7: Data Upload offers the template and links to the Help section", {
  ui <- html_of(g("dataUploadUI")("data"))
  expect_match(ui, 'id="data-download_template"', fixed = TRUE)
  expect_match(ui, "Download data template", fixed = TRUE)
  expect_match(ui, 'id="data-help_collecting"', fixed = TRUE)
  help <- html_of(g("helpUI")())
  expect_match(help, 'id="help-collecting-data"', fixed = TRUE)
  expect_match(help, "Collecting and recording data", fixed = TRUE)
  expect_match(help, "One row per animal per measurement day", fixed = TRUE)
  expect_match(help, "0 and blank are different", fixed = TRUE)
  rv <- shiny::reactiveValues(uploaded_data = NULL, data_valid = FALSE, settings = list())
  shiny::testServer(g("data_upload_server"), args = list(rv = rv), {
    f <- output$download_template
    expect_equal(read_study_csv(f), data_template(), ignore_attr = TRUE)
  })
})
