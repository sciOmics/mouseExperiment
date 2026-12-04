# Round 25 minor items, statistics and reproducibility (CODE_REVIEW.md R25.45:
# review 2.6, 2.7.4, 3.3, 3.4, 9 and the follow-up).

.pkg <- tryCatch(getNamespace("mouseExperiment"), error = function(e) NULL)
skip_if(is.null(.pkg), "mouseExperiment namespace not loadable")
g <- function(nm) get(nm, envir = .pkg)
html_of <- function(x) paste(as.character(x), collapse = " ")
src_of <- function(f) paste(readLines(pkg_source_files(f), warn = FALSE), collapse = "\n")
no_seed <- function() {
  if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
    rm(".Random.seed", envir = .GlobalEnv)
}
has_seed <- function() exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)

# ---- 3.3: seeded paths give the caller's RNG state back ------------------------

test_that("R25.45 (3.3): a seeded analysis leaves no fixed RNG state in a fresh session", {
  old <- if (has_seed()) get(".Random.seed", envir = .GlobalEnv)
  on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = .GlobalEnv) else no_seed(),
          add = TRUE)
  vols <- list(control = c(100, 120, 110, 105), drug_a = c(80, 70, 90, 85),
               drug_b = c(60, 70, 65, 72), combo = c(30, 40, 35, 38))
  no_seed()
  a <- g("synergy_bootstrap")(vols, n_boot = 50L, seed = 3L)
  expect_false(has_seed())
  no_seed()
  expect_identical(g("synergy_bootstrap")(vols, n_boot = 50L, seed = 3L), a)
  # The cage permutation, sampled (more assignments than max_exact).
  set.seed(9)
  d <- data.frame(Time = stats::rexp(24, 0.1), Event = 1L,
                  Treatment = rep(c("Vehicle", "Drug"), each = 12),
                  Cage = rep(paste0("c", 1:12), each = 2))
  no_seed()
  g("cage_permutation_logrank")(d, "Drug", "Vehicle", max_exact = 10L, n_perm = 49L, seed = 5L)
  expect_false(has_seed())
  # A caller's state is put back as it was.
  set.seed(1)
  x <- stats::runif(1)
  set.seed(1)
  g("synergy_bootstrap")(vols, n_boot = 50L, seed = 3L)
  expect_identical(stats::runif(1), x)
  f <- function() { g("me_local_seed")(7L); stats::runif(1) }
  no_seed()
  y <- f()
  expect_false(has_seed())
  expect_identical(f(), y)
})

test_that("R25.45 (3.3): the randomization test leaves no fixed RNG state either", {
  skip_on_cran()
  old <- if (has_seed()) get(".Random.seed", envir = .GlobalEnv)
  on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = .GlobalEnv) else no_seed(),
          add = TRUE)
  d <- master_synthetic_data[master_synthetic_data$Treatment %in% c("Vehicle", "Drug_A High"), ]
  no_seed()
  suppressWarnings(suppressMessages(trajectory_permutation_test(
    d, spec = perm_spec(unit = "mouse", n_perm = 19L, seed = 2L))))
  expect_false(has_seed())
})

# ---- 2.7.4: Bayesian details ---------------------------------------------------

test_that("R25.45 (2.7.4): tg_priors() says when a manual prior would be ignored", {
  expect_warning(tg_priors(strength = "weakly_informative", sd = 1), "only with strength")
  expect_silent(tg_priors(strength = "weakly_informative"))
  expect_silent(tg_priors(strength = "manual", b = "normal(0, 1)", intercept = "normal(5, 2)",
                          sd = "student_t(3, 0, 1)", sigma = "student_t(3, 0, 1)"))
})

test_that("R25.45: a server can cap the processes of a Bayesian fit", {
  cores <- g("me_brm_cores")
  withr::local_options(mouseExperiment.cores = NULL, mc.cores = NULL)
  withr::local_envvar(MOUSEEXPERIMENT_CORES = "")
  expect_identical(cores(4L), 4L)                    # one per chain, as before
  withr::local_options(mc.cores = 2L)
  expect_identical(cores(4L), 2L)
  withr::local_envvar(MOUSEEXPERIMENT_CORES = "1")
  expect_identical(cores(4L), 1L)
  withr::local_options(mouseExperiment.cores = 3L)
  expect_identical(cores(4L), 3L)
  expect_identical(cores(2L), 2L)                    # never more than the chains
})

# ---- 2.6: power and survival wording -------------------------------------------

test_that("R25.45 (2.6): the power simulation's defaults are a moderate effect, sampled twice weekly", {
  f <- formals(apriori_power_simulation)
  expect_equal(eval(f$control_growth_rate), 0.12)
  expect_equal(eval(f$treatment_effect), 0.04)
  expect_equal(eval(f$residual_sd), 0.15)
  expect_equal(eval(f$timepoints), seq(0, 21, 3))
  ui <- html_of(g("powerAnalysisUI")("pw"))
  expect_match(ui, "No cage structure is simulated", fixed = TRUE)
})

test_that("R25.45 (2.6): no 'PH assumption OK'; R's Cox print is labeled unadjusted", {
  src <- src_of("mod_survival.R")
  expect_false(grepl("PH assumption OK", src, fixed = TRUE))
  expect_false(grepl("PH assumption met", src, fixed = TRUE))
  expect_match(src, "No evidence against proportional hazards", fixed = TRUE)
  expect_match(src, "NOT corrected for", fixed = TRUE)
  expect_match(src, "signif.stars = FALSE", fixed = TRUE)
})

# ---- 3.4: the R script and the run history --------------------------------------

test_that("R25.45 (3.4): the script names a missing data file, draws no Rplots.pdf, rebuilds the tables", {
  d <- data.frame(ID = 1:8, Time = c(3, 5, 7, 9, 6, 8, 10, 12), Event = c(1L, 0L, 1L, 1L, 1L, 1L, 0L, 1L),
                  Treatment = rep(c("Vehicle", "Drug"), each = 4))
  rec <- g("record_call")("survival_statistics",
                          list(df = d, time_column = "Time", event_column = "Event",
                               treatment_column = "Treatment", id_column = "ID",
                               cage_column = NULL, reference_group = "Vehicle", verbose = FALSE))
  b <- g("surv_script_bundle")(list(call_record = rec))
  txt <- paste(b$lines, collapse = "\n")
  expect_match(txt, "Run this script from the folder the ", fixed = TRUE)
  expect_match(txt, "grDevices::pdf(NULL)", fixed = TRUE)
  expect_match(txt, "risk_table.csv", fixed = TRUE)
  # The script runs, from the unzipped folder, and prints the risk table.
  dir <- tempfile("script_")
  dir.create(dir)
  g("write_script_bundle")(b, dir)
  out <- withr::with_dir(dir, utils::capture.output(
    source("analysis.R", local = new.env(), echo = FALSE, print.eval = TRUE)))
  expect_true(any(grepl("N_Risk", out, fixed = TRUE)))
  expect_false(file.exists(file.path(dir, "Rplots.pdf")))
  # From elsewhere, the error says where to run it.
  expect_error(withr::with_dir(tempdir(), source(file.path(dir, "analysis.R"), local = new.env())),
               "Run this script from the folder")
})

test_that("R25.45 (3.4): run-history labels tell runs apart; the several-runs ZIP can include the file", {
  lab <- g("history_model_label")
  a <- lab("tumor_growth", list(model_type_used = "lme4", transform_used = "log",
                                p_adjust_method_used = "holm"))
  b <- lab("tumor_growth", list(model_type_used = "lme4", transform_used = "log",
                                p_adjust_method_used = "dunnett"))
  expect_false(identical(a, b))
  pw <- function(d) lab("power", list(
    mode = "apriori_analytic", endpoint = "volume", ap_submode = "find_n", target_power = 0.8,
    call_records = list(list(fun = "apriori_power_analysis", args = list(effect_size = d)))))
  expect_match(pw(1), "Analytic, volume, N per group for 80% power, d = 1", fixed = TRUE)
  expect_false(identical(pw(1), pw(0.8)))
  expect_match(html_of(g("runHistoryUI")("history")), "history-history_include_upload", fixed = TRUE)
})
