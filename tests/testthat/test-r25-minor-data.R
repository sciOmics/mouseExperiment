# Minor items in reading and checking data (CODE_REVIEW.md Round 25, R25.45;
# review sections 1.10 and 2.6).

.pkg <- tryCatch(getNamespace("mouseExperiment"), error = function(e) NULL)
skip_if(is.null(.pkg), "mouseExperiment namespace not loadable")
g <- function(nm) get(nm, envir = .pkg)

csv_of <- function(lines) {
  f <- tempfile(fileext = ".csv")
  writeLines(lines, f)
  f
}

test_that("R25.45: doubling time does not count missing volumes", {
  d <- data.frame(ID = 1, Treatment = "A", Day = c(0, 3, 6, 9), Volume = c(100, 200, NA, NA))
  dt <- tumor_doubling_time(d)
  expect_true(is.na(dt$doubling_time[1]))
  d$Volume <- c(100, 210, 390, NA)
  slope <- unname(stats::coef(stats::lm(log(c(100, 210, 390)) ~ c(0, 3, 6)))[2])
  expect_equal(tumor_doubling_time(d)$doubling_time[1], log(2) / slope, tolerance = 1e-8)
})

test_that("R25.45: Excel's sep= line and title lines above the header are skipped", {
  r <- read_study_csv(csv_of(c("sep=;", "ID;Day;Volume", "1;0;100", "2;3;120")))
  expect_identical(names(r), c("ID", "Day", "Volume"))
  expect_identical(r$Volume, c(100L, 120L))
  expect_match(attr(r, "notes"), "sep=;", fixed = TRUE)
  r <- read_study_csv(csv_of(c("Study 12, run 2", "", "ID,Day,Volume,Note", "1,0,100,a", "2,3,120,b")))
  expect_identical(names(r), c("ID", "Day", "Volume", "Note"))
  expect_identical(attr(r, "file_lines"), 4:5)
  # A malformed first data row is not a title line: its line is named.
  expect_error(read_study_csv(csv_of(c("ID,Day,Volume", "1,0,1,00", "2,3,120"))),
               "Line 2 has 4 fields")
})

test_that("R25.45: a malformed line is named by its line in the file, blank lines included", {
  expect_error(read_study_csv(csv_of(c("ID,Day,Volume", "", "1,0,100", "", "2,3,1,20"))),
               "Line 5 has 4 fields")
})

test_that("R25.45: IDs and cages like 001 and 1E2 stay labels", {
  r <- read_study_csv(csv_of(c("ID,Cage,Day,Volume", "001,1E2,0,100", "002,1E3,3,120")))
  expect_identical(r$ID, c("001", "002"))
  expect_identical(r$Cage, c("1E2", "1E3"))
  expect_identical(r$Volume, c(100L, 120L))
})

test_that("R25.45: dates written 24-Mar-25 are read, as Excel displays them", {
  d <- data.frame(ID = 1, Date = c("24-Mar-25", "27-Mar-25", "31-Mar-25"))
  expect_identical(study_days(d, "Date", "2025-03-24")$Day, c(0, 3, 7))
  expect_identical(study_days(d, "Date", "24-Mar-25")$Day, c(0, 3, 7))
})

test_that("R25.45: calculate_volume() says when it swaps L and W; a negative dimension gives NA", {
  d <- data.frame(Length = c(10, 5, 8), Width = c(5, 10, -2))
  expect_message(expect_warning(v <- calculate_volume(d), "negative length, width"),
                 "in 1 row\\(s\\) the width was larger")
  expect_equal(v$Volume[1:2], rep(10 * 5^2 * pi / 6, 2))
  expect_true(is.na(v$Volume[3]))
  expect_silent(calculate_volume(data.frame(Length = 10, Width = 5)))
})

test_that("R25.45: Yes/No and TRUE/FALSE event columns are events", {
  d <- data.frame(ID = rep(1:6, each = 2), Treatment = rep(c("Vehicle", "Drug"), each = 6),
                  Day = rep(c(0, 10), 6),
                  Event = rep(c("No", "Yes", "No", "No", "no", "YES"), 2))
  yes_no <- survival_events(d, event_column = "Event")
  d$Event <- rep(c(0, 1, 0, 0, 0, 1), 2)
  expect_identical(yes_no$Event, survival_events(d, event_column = "Event")$Event)
  d$Event <- d$Event == 1
  expect_identical(yes_no$Event, survival_events(d, event_column = "Event")$Event)
  sd <- data.frame(ID = 1:8, Treatment = rep(c("Vehicle", "Drug"), each = 4),
                   Time = 5:12, Event = rep(c(TRUE, FALSE), 4))
  a <- suppressWarnings(aft_survival(sd, reference_group = "Vehicle", distribution = "weibull"))
  sd$Event <- as.integer(sd$Event)
  b <- suppressWarnings(aft_survival(sd, reference_group = "Vehicle", distribution = "weibull"))
  expect_equal(a$time_ratios$Time_Ratio, b$time_ratios$Time_Ratio)
  sd$Event <- rep(c("dead", "alive"), 4)
  expect_error(aft_survival(sd, reference_group = "Vehicle"), "it has 'dead'")
  # The data check reads them too.
  cd <- data.frame(ID = 1:4, Treatment = rep(c("Vehicle", "Drug"), each = 2), Day = 0,
                   Volume = 100, Event = c("Yes", "No", "No", "Yes"))
  chk <- check_study_data(cd, event_column = "Event")
  expect_false(any(grepl("Event value not 0 or 1", unlist(chk), fixed = TRUE)))
})

test_that("R25.45: one arm, or one animal in an arm, stops with a clear message", {
  d <- master_synthetic_data
  expect_error(tumor_growth_statistics(d[d$Treatment == "Vehicle", ], plots = FALSE),
               "the data have one arm \\('Vehicle'\\)")
  first_b <- d$ID[d$Treatment == "Drug_B"][1]
  one <- d[!(d$Treatment == "Drug_B" & d$ID != first_b), ]
  expect_error(tumor_growth_statistics(one, reference_group = "Vehicle", plots = FALSE),
               "arm 'Drug_B' has a single animal")
  expect_error(analyze_body_weight(d[d$Treatment == "Vehicle", ], cage_column = "Cage"),
               "the data have one arm")
  sd <- data.frame(ID = 1:4, Treatment = "Vehicle", Time = 5:8, Event = 1)
  expect_error(aft_survival(sd), "the data have one arm")
})

test_that("R25.45: the AUC path does not fit the mixed model, and says what covariate handling does", {
  d <- master_synthetic_data
  testthat::local_mocked_bindings(
    tgs_fit_lme4_models = function(...) stop("the AUC path fitted the mixed model"),
    .package = "mouseExperiment")
  res <- suppressWarnings(tumor_growth_statistics(d, reference_group = "Vehicle",
                                                  model_type = "auc", plots = FALSE))
  expect_false(is.null(res$pairwise_comparisons))
  expect_warning(tumor_growth_statistics(d, reference_group = "Vehicle", model_type = "auc",
                                         plots = FALSE, necrotic_column = "Necrotic",
                                         necrotic_handling = "covariate"),
                 "applies to the mixed model")
})

test_that("R25.45: the AUC window starts when every arm has been measured", {
  d <- master_synthetic_data
  late <- d$Treatment == "Drug_B" & d$Day < 5
  start <- min(d$Day[d$Treatment == "Drug_B" & !late])
  res <- suppressWarnings(tumor_growth_statistics(d[!late, ], reference_group = "Vehicle",
                                                  model_type = "auc", plots = FALSE))
  expect_equal(unname(res$auc_window["start"]), start)
  expect_true(any(grepl("first day on which every arm had been measured", unlist(res), fixed = TRUE)))
})

test_that("R25.45: negative volumes are analysed as 0, with a warning", {
  d <- master_synthetic_data
  d$Volume[which(d$Day > 0)[1]] <- -30
  expect_warning(tumor_growth_statistics(d, reference_group = "Vehicle", plots = FALSE),
                 "1 volume\\(s\\) are negative")
})

test_that("R25.45: a percent weight-loss threshold is refused; a late baseline is said", {
  d <- master_synthetic_data
  expect_error(weight_loss_threshold(d, threshold = 15, reference_group = "Vehicle"),
               "between 0 and 1")
  first <- which(d$Day == min(d$Day))[1]
  d$Weight[first] <- NA
  expect_warning(weight_loss_threshold(d, cage_column = "Cage", reference_group = "Vehicle"),
                 "1 animal\\(s\\) have no weight on their first day")
})

test_that("R25.45: body weight warns about an animal weighed twice on one day", {
  d <- master_synthetic_data
  w <- testthat::capture_warnings(analyze_body_weight(rbind(d, d[1:3, ]), cage_column = "Cage",
                                                      reference_group = "Vehicle"))
  expect_true(any(grepl("3 row(s) repeat an animal and day", w, fixed = TRUE)))
  w <- testthat::capture_warnings(analyze_body_weight(d, cage_column = "Cage",
                                                      reference_group = "Vehicle"))
  expect_false(any(grepl("repeat an animal", w, fixed = TRUE)))
})
