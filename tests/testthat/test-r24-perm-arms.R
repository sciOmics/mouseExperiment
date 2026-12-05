# Each arm against the reference in the randomisation test (CODE_REVIEW.md
# Round 24, R24.2, R24-B). The overall test asks whether any arm grows
# differently; each arm's test asks whether that arm grows differently from
# the reference, relabelling only those two arms' units, Holm-adjusted.

.pkg <- tryCatch(getNamespace("mouseExperiment"), error = function(e) NULL)
skip_if(is.null(.pkg), "mouseExperiment namespace not loadable")
g <- function(nm) get(nm, envir = .pkg)
q <- function(e) suppressWarnings(suppressMessages(e))
warnings_of <- function(expr) {
  w <- character()
  withCallingHandlers(suppressMessages(expr), warning = function(c) {
    w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning")
  })
  w
}
html_of <- function(x) {
  if (is.null(x)) return("")
  if (is.list(x) && !is.null(x$html)) return(paste(as.character(x$html), collapse = " "))
  paste(as.character(x), collapse = " ")
}

# Three arms of `n` animals (two cages each): A grows like Control, B slower.
sim3 <- function(n = 4L) withr::with_seed(7, {
  arms <- c(Control = 0.20, A = 0.20, B = 0.08)
  days <- c(0, 3, 6, 9, 12)
  do.call(rbind, lapply(names(arms), function(a) do.call(rbind, lapply(seq_len(n), function(i) {
    data.frame(ID = paste0(a, i), Treatment = a,
               Cage = paste0(a, "-", (i - 1L) %% 2L + 1L), Day = days,
               Volume = exp(log(100) + stats::rnorm(1, 0, 0.2) +
                              (arms[[a]] + stats::rnorm(1, 0, 0.02)) * days +
                              stats::rnorm(length(days), 0, 0.1)),
               stringsAsFactors = FALSE)
  }))))
})
spec <- function(...) perm_spec(n_perm = 19, seed = 1, ...)

test_that("R24.2: each arm is tested against the reference with only those two arms' animals", {
  d <- sim3()
  pt <- q(trajectory_permutation_test(d, cage_column = NULL, reference_group = "Control",
                                      spec = spec()))
  ba <- pt$by_arm
  expect_s3_class(ba, "data.frame")
  expect_identical(ba$Treatment, c("A", "B"))
  expect_identical(unique(ba$Reference), "Control")
  expect_identical(ba$N_Arm, c(4L, 4L))
  expect_identical(ba$N_Reference, c(4L, 4L))
  # Four animals against four: 70 assignments, enumerated; swapping the two
  # labels gives the same statistic, so the floor is 2/70.
  expect_true(all(ba$Exact))
  expect_equal(ba$Min_Attainable_P, rep(2 / 70, 2))
  expect_equal(ba$P_Adjusted, stats::p.adjust(ba$P_Value, "holm"))
  # B grows slower than Control in every animal: no relabelling beats it.
  expect_equal(ba$P_Value[2], 2 / 70)
  expect_gt(ba$P_Value[1], 0.2)
  # A row is the test run on those two arms alone.
  two <- q(trajectory_permutation_test(d[d$Treatment %in% c("Control", "B"), ],
                                       cage_column = NULL, spec = spec()))
  expect_equal(ba$P_Value[2], two$p_value)
  expect_equal(ba$Statistic[2], two$observed_statistic)
  expect_false("Model_P" %in% names(ba))   # R25.28
  expect_equal(ba$Min_Attainable_P_Adjusted, stats::p.adjust(ba$Min_Attainable_P, "holm"))
  expect_null(two$by_arm)
  # The overall test is unchanged by the reference.
  all3 <- q(trajectory_permutation_test(d, cage_column = NULL, spec = spec()))
  expect_null(all3$by_arm)
  expect_equal(all3$p_value, pt$p_value)
  expect_identical(all3$perm_statistics, pt$perm_statistics)
  expect_identical(pt$reference_group, "Control")
  expect_identical(pt$p_adjust_method, "holm")
})

test_that("R24.2: the arms keep the treatment's level order; a reference must be an arm", {
  d <- sim3()
  d$Treatment <- factor(d$Treatment, levels = c("Control", "B", "A"))
  pt <- q(trajectory_permutation_test(d, cage_column = NULL, reference_group = "Control",
                                      spec = spec()))
  expect_identical(pt$by_arm$Treatment, c("B", "A"))
  expect_error(trajectory_permutation_test(d, cage_column = NULL, reference_group = "Vehicle",
                                           spec = spec()),
               "must be one of the arms")
  # Two arms: the overall test is the arm's test, so there is no table.
  d2 <- droplevels(d[d$Treatment != "A", ])
  expect_null(q(trajectory_permutation_test(d2, cage_column = NULL, reference_group = "Control",
                                            spec = spec()))$by_arm)
})

test_that("R24.2: at the cage level, each arm's floor is noted and warned once", {
  d <- sim3()
  w <- warnings_of(pt <- trajectory_permutation_test(d, reference_group = "Control",
                                                     spec = spec(unit = "cage")))
  ba <- pt$by_arm
  # Two cages against two: 6 assignments, so the floor is 2/6.
  expect_equal(ba$Min_Attainable_P, rep(1 / 3, 2))
  expect_identical(ba$N_Arm, c(2L, 2L))
  expect_true(all(grepl("p < 0.05 cannot be reached with these cages", ba$Note, fixed = TRUE)))
  # One warning for the arms, not one per arm, beside the overall test's own.
  expect_identical(sum(grepl("cannot reach p < 0.05 at the cage level", w, fixed = TRUE)), 1L)
  expect_identical(sum(grepl("distinct label assignments", w, fixed = TRUE)), 1L)
})

test_that("R24.2: an arm that cannot be tested gets a note, not an error", {
  d <- sim3()
  # One cage each for Control and A: two units, too few to permute; B has two.
  d$Cage[d$Treatment == "A"] <- "A-1"
  d$Cage[d$Treatment == "Control"] <- "Control-1"
  w <- warnings_of(pt <- trajectory_permutation_test(d, reference_group = "Control",
                                                     spec = spec(unit = "cage")))
  ba <- pt$by_arm
  expect_true(is.na(ba$P_Value[ba$Treatment == "A"]))
  expect_match(ba$Note[ba$Treatment == "A"], "Not run: Only 2 exchangeable cage", fixed = TRUE)
  expect_true(any(grepl("could not be run", w, fixed = TRUE)))
})

test_that("R24.2: tumor_growth_statistics() tests each arm against its reference", {
  d <- sim3()
  res <- q(tumor_growth_statistics(d, reference_group = "Control", cage_column = NULL,
                                   plots = FALSE, permutation_test = spec()))
  ba <- res$permutation_test$by_arm
  expect_identical(ba$Treatment, c("A", "B"))
  expect_identical(unique(ba$Reference), "Control")
  out <- capture.output(print(res$permutation_test))
  expect_true(any(grepl("Each arm against the reference", out, fixed = TRUE)))
  expect_named(summary(res$permutation_test), "by_arm")
  # One table for the download: the overall test, then each arm.
  tab <- g("me_perm_table")(res$permutation_test)
  expect_identical(tab$Comparison, c("All arms: does any arm grow differently?",
                                     "A vs Control", "B vs Control"))
  expect_true(is.na(tab$P_Adjusted[1]))
  expect_equal(tab$P_Adjusted[-1], ba$P_Adjusted)
  expect_identical(tab$N_Units, c(12L, 8L, 8L))
  expect_null(g("me_perm_table")(NULL))
})

# ---- The dashboard ----------------------------------------------------------------------------

perm_fixture <- function(by_arm = TRUE) {
  pt <- list(p_value = 0.004, unit = "mouse", n_units = 20L, n_perm_converged = 999L,
             exhaustive = FALSE, lrt_p_asymptotic = 1e-5, min_attainable_p = 2e-9,
             n_distinct_statistics = 1e9, method = "Randomisation test (mouse-level)")
  if (by_arm) pt$by_arm <- data.frame(
    Treatment = c("Drug A", "Drug B"), Reference = "DMSO", N_Arm = 5L, N_Reference = 5L,
    Statistic = c(0.3, 56), P_Value = c(0.3968, 0.0079), P_Adjusted = c(0.3968, 0.0159),
    Min_Attainable_P = 0.0079, Min_Attainable_P_Adjusted = 0.0158, Exact = TRUE, Note = "",
    stringsAsFactors = FALSE)
  pt
}
perm_rv <- function(pt) shiny::reactiveValues(
  uploaded_data = NULL, data_valid = TRUE,
  settings = list(col_id = "ID", col_treatment = "Treatment", col_day = "Day",
                  col_volume = "Volume", col_cage = "Cage"),
  tg_results = list(error = FALSE, model_type_used = "lme4", permutation_test = pt))

test_that("R24.2: the per-arm table sits under the overall test, with what each answers", {
  skip_if_not_installed("shiny", minimum_version = "1.5.0")
  shiny::testServer(g("tumor_growth_server"), args = list(rv = perm_rv(perm_fixture())), {
    txt <- html_of(output$tg_perm_test_ui)
    expect_match(txt, "tumour growth differ from the others", fixed = TRUE)
    expect_match(txt, "it does not say which", fixed = TRUE)
    expect_match(txt, "Each arm against DMSO", fixed = TRUE)
    expect_match(txt, "corrected over the 2 arms by Holm", fixed = TRUE)
    expect_match(txt, "<td>Drug B</td>", fixed = TRUE)
    expect_match(txt, "<strong>0.0159</strong>", fixed = TRUE)   # significant after Holm
    expect_match(txt, "<td>5 + 5</td>", fixed = TRUE)
    expect_false(grepl("<th>Note</th>", txt, fixed = TRUE))    # no notes, no column
    # The table follows the overall result.
    expect_lt(regexpr("Randomisation p = 0.0040", txt, fixed = TRUE),
              regexpr("Each arm against DMSO", txt, fixed = TRUE))
  })
  # A result without per-arm tests (two arms, or from before 0.61.0).
  shiny::testServer(g("tumor_growth_server"), args = list(rv = perm_rv(perm_fixture(FALSE))), {
    txt <- html_of(output$tg_perm_test_ui)
    expect_match(txt, "Randomisation p = 0.0040", fixed = TRUE)
    expect_false(grepl("Each arm against", txt, fixed = TRUE))
    expect_false(grepl("The table below", txt, fixed = TRUE))
  })
})

test_that("R24.2: the R script prints the per-arm table when the run has one", {
  res <- list(model_type_used = "lme4",
              call_record = g("record_call")("tumor_growth_statistics", list(df = data.frame())),
              perm_call_record = g("record_call")("tumor_growth_statistics", list(df = data.frame())),
              permutation_test = perm_fixture())
  s <- g("tg_script_bundle")(res)$lines
  expect_true(any(grepl("print(perm$by_arm)", s, fixed = TRUE)))
  expect_true(any(grepl("Holm's method", s, fixed = TRUE)))
  res$permutation_test <- perm_fixture(FALSE)
  expect_false(any(grepl("perm$by_arm", g("tg_script_bundle")(res)$lines, fixed = TRUE)))
})
