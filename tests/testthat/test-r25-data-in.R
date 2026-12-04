# Data in: reading files, columns, dates, animals and the data check
# (CODE_REVIEW.md Round 25, R25-A: R25.1, R25.3-R25.5, R25.9-R25.16).

.pkg <- tryCatch(getNamespace("mouseExperiment"), error = function(e) NULL)
skip_if(is.null(.pkg), "mouseExperiment namespace not loadable")
g <- function(nm) get(nm, envir = .pkg)

write_lines <- function(lines, ext = ".csv", encoding = "UTF-8") {
  f <- tempfile(fileext = ext)
  con <- file(f, "w", encoding = encoding)
  writeLines(lines, con)
  close(con)
  f
}
warnings_of <- function(expr) {
  w <- character(0)
  val <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, conditionMessage(x))
    invokeRestart("muffleWarning")
  })
  list(value = val, warnings = w)
}

# ---- R25.1: a row with no day ----------------------------------------------

test_that("R25.1: rows without a day are dropped, counted when they carried a volume", {
  d <- data.frame(Day = c(0, 3, NA, NA), Volume = c(100, 150, 120, NA))
  r <- warnings_of(g("me_drop_dayless")(d, "Day", "Volume", "f"))
  expect_identical(nrow(r$value), 2L)
  expect_match(r$warnings, "f\\(\\): 1 row\\(s\\) with a measurement but no day")
  # Empty rows go quietly.
  r <- warnings_of(g("me_drop_dayless")(d[c(1, 2, 4), ], "Day", "Volume", "f"))
  expect_identical(nrow(r$value), 2L)
  expect_length(r$warnings, 0L)
})

test_that("R25.1: one missing day no longer makes every comparison p = 1", {
  skip_on_cran()
  m <- master_synthetic_data
  clean <- suppressWarnings(suppressMessages(tumor_growth_statistics(
    m, reference_group = "Vehicle", plots = FALSE)))$pairwise_comparisons
  m$Day[10] <- NA
  r <- warnings_of(suppressMessages(tumor_growth_statistics(
    m, reference_group = "Vehicle", plots = FALSE)))
  pw <- r$value$pairwise_comparisons
  expect_true(any(grepl("with a measurement but no day", r$warnings)))
  expect_true(all(is.finite(pw$P_Value_Adjusted)))
  expect_false(all(pw$P_Value_Adjusted == 1))
  expect_equal(pw$P_Value_Adjusted, clean$P_Value_Adjusted, tolerance = 0.2)
})

test_that("R25.1: comparisons are at the mean day of the rows the model used", {
  fit <- lm(Volume ~ Day, data = data.frame(Day = c(0, 10, 20), Volume = c(1, 2, 3)))
  extra <- data.frame(Day = c(0, 10, 20, 100, NA), Volume = c(1, 2, 3, NA, NA))
  expect_equal(g("me_model_mean_day")(fit, extra, "Day"), 10)
})

# ---- R25.3: the reference arm ----------------------------------------------

test_that("R25.3: the control's own dose labels are the reference, not a prefix match", {
  labels <- c("Vehicle 0", "Vehicle + RT 0", "Drug 10")
  rv <- list(settings = list(control_group = "Vehicle"))
  # "Vehicle + RT 0" sorts first; it is not the control.
  expect_identical(g("study_reference")(rv, labels), "Vehicle 0")
  d <- data.frame(Treatment = c("Vehicle", "Vehicle + RT", "Drug"), Dose = c(0, 0, 10))
  rv <- list(settings = list(control_group = "Vehicle", col_treatment = "Treatment",
                             col_dose = "Dose"), uploaded_data = d)
  expect_identical(g("control_labels")(rv, labels), "Vehicle 0")
  expect_identical(g("study_reference")(rv, labels), "Vehicle 0")
  # A control named exactly.
  expect_identical(g("study_reference")(rv, c("Drug", "Vehicle")), "Vehicle")
})

# ---- R25.4: the reference date ----------------------------------------------

test_that("R25.4: the Reference Date box starts at the earliest date in the column", {
  e <- g("earliest_study_date")
  expect_identical(e(data.frame(Date = c("2026-03-09", "2026-03-02", "", NA)), "Date"), "2026-03-02")
  expect_identical(e(data.frame(Date = c("03/02/2026", "13/02/2026")), "Date"), "2026-02-03")
  expect_identical(e(combo_treatment_synthetic_data, "Date"), "2025-03-24")
  # Not decidable: no year, an undecided order, no column.
  expect_identical(e(dose_levels_synthetic_data, "Date"), "")
  expect_identical(e(data.frame(Date = c("03/02/2026", "04/02/2026")), "Date"), "")
  expect_identical(e(data.frame(Date = c("03/02/2026", "04/02/2026")), "Date", "mdy"), "2026-03-02")
  expect_identical(e(data.frame(Date = "2026-03-02"), NULL), "")
  expect_identical(e(data.frame(Date = "2026-03-02"), "Other"), "")
  # The box shows it; it is no longer a fixed 2025 date.
  ui <- paste(as.character(g("column_mapping_ui")(c("ID", "Date"), list(date = "Date"),
                                                  reference_date = "2026-03-02")), collapse = "")
  expect_match(ui, 'value="2026-03-02"', fixed = TRUE)
  expect_false(grepl("2025-03-24", paste(deparse(g("column_mapping_ui")), collapse = ""), fixed = TRUE))
})

test_that("R25.4: a first measurement long after the reference date is reported", {
  info <- g("study_days_info")(data.frame(Date = c("2026-03-02", "2026-03-30")), "Date", "2025-03-24")
  expect_match(paste(info$notes, collapse = " "),
               "first measurement is 343 days after the reference date 2025-03-24")
  info <- g("study_days_info")(data.frame(Date = c("2026-03-02", "2026-03-30")), "Date", "2026-03-02")
  expect_false(any(grepl("first measurement", info$notes)))
})

# ---- R25.5: column auto-detection -------------------------------------------

test_that("R25.5: names match as whole words; Width is not the ID", {
  dc <- g("detect_columns")
  d <- dc(c("Mouse", "Group", "Date", "Length_mm", "Width_mm"))
  expect_identical(d$id, "Mouse")
  expect_identical(d$width, "Width_mm")
  expect_identical(d$length, "Length_mm")
  expect_identical(d$treatment, "Group")
  d <- dc(c("Animal", "Arm", "Study Day", "Tumor Volume (mm3)", "Body Weight (g)"))
  expect_identical(unlist(d[c("id", "treatment", "day", "volume", "weight")]),
                   c(id = "Animal", treatment = "Arm", day = "Study Day",
                     volume = "Tumor Volume (mm3)", weight = "Body Weight (g)"))
  d <- dc(c("MouseID", "TreatmentGroup", "Days", "TumorVolume"))
  expect_identical(unlist(d[c("id", "treatment", "day", "volume")]),
                   c(id = "MouseID", treatment = "TreatmentGroup", day = "Days",
                     volume = "TumorVolume"))
  expect_null(dc(c("Width", "Day"))$id)
})

test_that("R25.5: a column takes one role, exact names first", {
  d <- g("detect_columns")(c("Cage_ID", "Mouse ID", "Treatment", "Day", "Volume"))
  expect_identical(d$id, "Mouse ID")
  expect_identical(d$cage, "Cage_ID")
  roles <- unlist(d)
  expect_false(anyDuplicated(roles) > 0)
  d <- g("detect_columns")(c("Mouse_ID", "ID", "Day"))
  expect_identical(d$id, "ID")
})

test_that("R25.5: a word within a longer name is a suggestion to check", {
  d <- g("detect_columns")(c("Ear Tag Number", "Treatment", "Day", "Final Tumor Volume"))
  expect_identical(d$id, "Ear Tag Number")
  expect_identical(d$volume, "Final Tumor Volume")
  expect_setequal(attr(d, "fuzzy"), c("id", "volume"))
  expect_length(attr(g("detect_columns")(names(data_template())), "fuzzy"), 0L)
  ui <- paste(as.character(g("column_mapping_ui")(names(d), d)), collapse = "")
  expect_match(ui, "Please check these suggestions")
  expect_match(ui, "Mouse/Subject ID: &#39;Ear Tag Number&#39;|Mouse/Subject ID: 'Ear Tag Number'")
  # Data Upload marks the box until another column is chosen.
  src <- paste(deparse(g("data_upload_server")), collapse = "\n")
  expect_match(src, "please check", fixed = TRUE)
})

# ---- R25.9, R25.10: numbers -------------------------------------------------

test_that("R25.10: English thousands separators in a tab file are thousands", {
  f <- write_lines(c("ID\tDay\tVolume", "1\t0\t901", "2\t0\t1,234", "3\t0\t999", "4\t0\t1,120"), ".tsv")
  r <- read_study_csv(f)
  expect_equal(r$Volume, c(901, 1234, 999, 1120))
  expect_match(attr(r, "notes"), "'1,234' was read as 1234, taking ',' as a thousands separator")
})

test_that("R25.10: a semicolon file with decimal commas, and a dot for thousands", {
  f <- write_lines(c("ID;Day;Volume", "1;0;101,5", "2;0;1.611,3", "3;0;99,0"))
  expect_equal(read_study_csv(f)$Volume, c(101.5, 1611.3, 99))
  # A decimal comma after line 50 is still read.
  f <- write_lines(c("ID;Day;Volume", sprintf("%d;0;%d", 1:60, 100:159), "61;0;101,5"))
  expect_equal(utils::tail(read_study_csv(f)$Volume, 1), 101.5)
})

test_that("R25.9: a column that is mostly numbers, with text, is reported", {
  f <- write_lines(c("ID,Day,Volume", "1,0,100", "2,0,<50", "3,0,120", "4,0,n/a", "5,0,130"))
  r <- read_study_csv(f)
  expect_type(r$Volume, "character")
  expect_match(attr(r, "notes"), "Column 'Volume' looks numeric, but 1 of 4 values are not numbers \\(for example '<50'\\)")
  r <- validate_uploaded_file(f, "csv")
  expect_true(r$valid)
  expect_match(r$notes, "looks numeric")
})

test_that("R25.9: the analyses say which values are not numbers", {
  num <- g("me_as_number")
  r <- warnings_of(num(c("100", "<50", "120", "n/a"), "Volume", "f"))
  expect_equal(r$value, c(100, NA, 120, NA))
  expect_match(r$warnings, "f\\(\\): 1 of 3 values in 'Volume' are not numbers \\(for example '<50'\\)")
  expect_error(num(c("101,5", "99,0", "1"), "Volume", "f"), "decimal comma.*read_study_csv")
  m <- master_synthetic_data
  m$Volume <- as.character(m$Volume)
  m$Volume[3] <- "<50"
  r <- warnings_of(growth_delay(m, volume = 500, reference_group = "Vehicle", n_boot = 50L, seed = 1))
  expect_true(any(grepl("growth_delay\\(\\): 1 of .* values in 'Volume' are not numbers", r$warnings)))
})

test_that("R25.9: reading keeps labels, drops empty rows, and refuses workbooks", {
  f <- write_lines(c("ID,Cage,Day,Volume,", "001,1,0,100,", "002,1,0,120,", ",,,,", ",,,,"))
  r <- read_study_csv(f)
  expect_identical(r$ID, c("001", "002"))
  expect_identical(names(r), c("ID", "Cage", "Day", "Volume"))
  expect_identical(nrow(r), 2L)
  expect_match(attr(r, "notes"), "2 empty row\\(s\\) were dropped")
  w <- tempfile(fileext = ".csv")
  writeBin(as.raw(c(0x50, 0x4B, 0x03, 0x04, 1, 2)), w)
  expect_error(read_study_csv(w), "Excel workbook, not a CSV file")
})

test_that("R25.9: a Windows-1252 file keeps its en dash", {
  f <- tempfile(fileext = ".csv")
  writeBin(c(charToRaw("ID,Treatment,Day,Volume\n1,Drug "), as.raw(0x96),
             charToRaw(" low,0,100\n")), f)
  r <- read_study_csv(f)
  expect_identical(r$Treatment, "Drug – low")
})

test_that("R25.9: the data template and demos read as before", {
  f <- tempfile(fileext = ".csv")
  data_template(f)
  expect_equal(read_study_csv(f), data_template(), ignore_attr = TRUE)
  d <- read_study_csv(system.file("sample_data", "combo_treatment_synthetic_data.csv",
                                  package = "mouseExperiment"))
  expect_type(d$Length, "double")
  expect_type(d$Date, "character")
})

# ---- R25.11: survival with a full grid of rows ------------------------------

test_that("R25.11: an animal is censored at its last measurement, not a blank row", {
  d <- data.frame(ID = rep(1:2, each = 4), Treatment = "Vehicle", Day = rep(c(0, 7, 14, 21), 2),
                  Volume = c(100, 200, NA, NA, 100, 200, 400, 800))
  ev <- survival_events(d, volume_column = "Volume", volume_limit = 5000)
  expect_identical(ev$Time[ev$ID == 1], 7)
  expect_identical(ev$Time[ev$ID == 2], 21)
})

# ---- R25.12: an animal in two cages -----------------------------------------

recaged <- function() {
  d <- data.frame(ID = rep(c("1", "2"), each = 4), Treatment = "Vehicle",
                  Cage = c("A", "A", "B", "B", "A", "A", "A", "A"),
                  Day = rep(c(0, 7, 14, 21), 2), Volume = c(100, 150, 200, 300, 90, 140, 180, 260),
                  stringsAsFactors = FALSE)
  d$Cage[6] <- NA
  d
}

test_that("R25.12: an animal moved to another cage stays one animal, in its first cage", {
  r <- warnings_of(g("me_resolve_cages")(recaged(), "Treatment", "ID", "Cage", "Day", "f"))
  expect_identical(r$value$Cage, rep("A", 8))
  expect_true(any(grepl("1 animal\\(s\\) are in more than one cage, one after the other \\(for example ID '1'", r$warnings)))
  expect_true(any(grepl("1 animal\\(s\\) have rows with no cage", r$warnings)))
  ev <- suppressWarnings(survival_events(recaged(), cage_column = "Cage", volume_column = "Volume",
                                         volume_limit = 5000))
  expect_identical(nrow(ev), 2L)
})

test_that("R25.12: ear tags reused between cages are still two animals", {
  d <- data.frame(ID = "L", Treatment = "Vehicle", Cage = rep(c("1", "2"), each = 3),
                  Day = rep(c(0, 7, 14), 2), Volume = 100)
  expect_identical(g("me_resolve_cages")(d, "Treatment", "ID", "Cage", "Day", "f"), d)
  cb <- study_days(combo_treatment_synthetic_data, "Date", "2025-03-24")
  expect_identical(g("me_resolve_cages")(cb, "Treatment", "ID", "Cage", "Day", "f"), cb)
  # Measured on alternate days, the two cages interleave: two animals.
  d$Day <- c(0, 7, 14, 1, 8, 15)
  expect_identical(g("me_resolve_cages")(d, "Treatment", "ID", "Cage", "Day", "f"), d)
})

test_that("R25.12: the data check reports a cage change, a missing cage and an arm change", {
  qc <- suppressWarnings(check_study_data(recaged(), cage_column = "Cage"))
  f <- qc$flagged
  expect_identical(f$Row[f$Check == "Animal changes cage"], c(3L, 4L))
  expect_identical(unique(f$Severity[f$Check == "Animal changes cage"]), "Problem")
  expect_match(f$Detail[f$Check == "No cage"], "the animal's cage, A")
  m <- master_synthetic_data
  m$Treatment <- as.character(m$Treatment)
  k <- which(m$Treatment == "Vehicle" & m$ID == m$ID[m$Treatment == "Vehicle"][1])
  m$Treatment[k[5:length(k)]] <- "Drug_A Low"
  f <- check_study_data(m, cage_column = "Cage")$flagged
  expect_identical(f$Row[f$Check == "Animal changes arm"], k[5:length(k)])
  expect_match(f$Detail[f$Check == "Animal changes arm"][1], "was in arm 'Vehicle' before")
  # Clean data: nothing.
  expect_identical(nrow(check_study_data(master_synthetic_data, cage_column = "Cage",
                                         weight_column = "Weight",
                                         event_column = "Survival_Censor")$summary), 0L)
})

# ---- R25.13: a treatment column named Group ---------------------------------

test_that("R25.13: the growth plot keeps its arms when the treatment column is Group", {
  d <- master_synthetic_data
  names(d)[names(d) == "Treatment"] <- "Group"
  p <- suppressWarnings(plot_tumor_growth(d, treatment_column = "Group", dose_column = "Dose",
                                          id_column = "Mouse_ID", cage_column = "Cage"))
  b <- ggplot2::ggplot_build(p)
  expect_false(anyNA(b$plot$data$.me_group))
  expect_gt(nlevels(b$plot$data$.me_group), 1L)
  expect_false(anyNA(b$data[[1]]$colour))
})

# ---- R25.14: dates without anytime ------------------------------------------

test_that("R25.14: calculate_dates() reads tibbles, date-times and refuses serial numbers", {
  skip_if_not_installed("tibble")
  expect_equal(calculate_dates(tibble::tibble(Date = c("2025-03-24", "2025-03-27")), "2025-03-24")$Day,
               c(0, 3))
  expect_equal(study_days(tibble::tibble(Date = c("2025-03-24", "2025-03-27")), "Date", "2025-03-24")$Day,
               c(0, 3))
  expect_equal(calculate_dates(data.frame(Date = c("2025-03-24 09:00", "2025-03-27 17:00",
                                                   "2025-03-28 23:00")), "2025-03-24")$Day,
               c(0, 3, 4))
  expect_error(calculate_dates(data.frame(Date = c(45740, 45743)), "2025-03-24"),
               "are numbers .* not dates")
  expect_equal(range(calculate_dates(combo_treatment_synthetic_data, reference_date = "03/24/2025")$Day),
               c(0, 32))
  expect_equal(calculate_dates(data.frame(Date = c("24-Mar", "31-Mar")), reference_date = "24-Mar",
                               date_format = "%d-%b", year = 2025)$Day, c(0, 7))
  desc <- read.dcf(system.file("DESCRIPTION", package = "mouseExperiment"))
  expect_false(grepl("anytime", desc[, "Imports"]))
})

# ---- R25.15: AFT when only the reference arm has events ---------------------

test_that("R25.15: aft_survival() returns the table when the only treated arm has no events", {
  ev <- survival_events(data_template(), cage_column = "Cage", event_column = "Survival_Censor")
  r <- warnings_of(aft_survival(ev, reference_group = "Vehicle"))
  expect_match(r$warnings, "no arm other than the reference .* has an event", all = FALSE)
  tr <- r$value$time_ratios
  expect_identical(tr$Treatment, c("Vehicle", "Drug A"))
  expect_match(tr$Note[2], "no events")
  expect_true(is.na(tr$Time_Ratio[2]))
  expect_gt(nrow(r$value$fitted_curves), 0L)
  expect_s3_class(g("aft_fit_plot")(r$value), "ggplot")
})

# ---- R25.16: the data check -------------------------------------------------

test_that("R25.16: arm names differing only in case or spaces are a Problem", {
  m <- master_synthetic_data
  m$Treatment <- as.character(m$Treatment)
  m$Treatment[m$Treatment == "Vehicle" & m$ID == 1] <- "vehicle "
  s <- check_study_data(m, cage_column = "Cage")$summary
  expect_identical(s$Severity[s$Check == "Arm names differing only in case or spaces"], "Problem")
})

test_that("R25.16: event values, negative days, shared cages, slips, units and text", {
  m <- master_synthetic_data
  m$Survival_Censor <- as.character(m$Survival_Censor)
  # "2", not "Yes": since 0.71.0 (R25.45) Yes/No events are read as 1 and 0.
  m$Survival_Censor[20] <- "2"
  m$Day[30] <- -3
  m$Volume <- as.character(m$Volume)
  m$Volume[7] <- "<50"
  k <- which(m$Treatment == "Vehicle" & m$ID == 2)
  m$Volume[k[5]] <- as.character(as.numeric(m$Volume[k[5]]) / 10)
  m$Cage <- as.character(m$Cage)
  m$Cage[m$Treatment == "Drug_A Low" & m$ID == 10] <- m$Cage[m$Treatment == "Vehicle"][1]
  f <- check_study_data(rbind(m, NA), cage_column = "Cage", event_column = "Survival_Censor")$flagged
  expect_identical(f$Row[f$Check == "Event value not 0 or 1"], 20L)
  expect_identical(f$Row[f$Check == "Day before 0"], 30L)
  expect_identical(f$Row[f$Check == "Not a number"], 7L)
  expect_match(f$Detail[f$Check == "Not a number"], "'<50' in Volume is not a number")
  expect_true(k[5] %in% f$Row[f$Check == "Large jump"])
  expect_true(any(f$Check == "Cage holding several arms"))
  # The empty row is not "Missing ID, arm or day".
  expect_false(any(f$Check == "Missing ID, arm or day"))
  u <- master_synthetic_data
  u$Volume <- u$Volume / 1000
  u$Weight <- u$Weight / 1000
  f <- check_study_data(u, weight_column = "Weight")$flagged
  expect_identical(sum(f$Check == "Units"), 2L)
})
