# RcppEigen 0.5.0.1-1 (Eigen 5) and StanHeaders 2.39.1.1: no rstan model
# compiles. A failed compile says what to do in plain words.

.pkg <- tryCatch(getNamespace("mouseExperiment"), error = function(e) NULL)
skip_if(is.null(.pkg), "mouseExperiment namespace not loadable")
g <- function(nm) get(nm, envir = .pkg)

test_that("the clash is RcppEigen 0.5 or later with StanHeaders 2.39.1.1 or earlier", {
  clash <- g("stan_eigen_clash")
  # CRAN on 2026-12-04, and the StanHeaders before it.
  expect_true(clash("0.5.0.1.1", "2.39.1.1"))
  expect_true(clash(package_version("0.5.0"), package_version("2.32.10")))
  # The RcppEigen before Eigen 5, a later StanHeaders, or a package missing.
  expect_false(clash("0.3.4.0.2", "2.39.1.1"))
  expect_false(clash("0.5.0.1.1", "2.39.2"))
  expect_false(clash(NULL, "2.39.1.1"))
  expect_false(clash("0.5.0.1.1", NULL))
  # With no arguments it reads the installed versions.
  expect_type(clash(), "logical")
  expect_length(clash(), 1L)
})

test_that("rstan's two forms of a failed compile are recognized, and nothing else", {
  is_ce <- g("is_stan_compile_error")
  expect_true(is_ce(simpleError("invalid connection", quote(sink(type = "output")))))
  expect_true(is_ce(simpleError("file1.cpp:51:3: error: unknown type name 'EIGEN_EMPTY_STRUCT_CTOR'",
                                quote(compileCode(f, code, language = language, verbose = verbose)))))
  # R keeps only the end of a long message: CI's had no "error:" left in it.
  expect_true(is_ce(simpleError(
    "el, BaseRNG>::T(stan::mcmc::dense_e_point&) [with Model = model1_namespace::model1_]",
    quote(compileCode(f, code, language = language, verbose = verbose)))))
  expect_true(is_ce(simpleError("Compilation ERROR, function(s)/method(s) not created!")))
  expect_false(is_ce(simpleError("The following variables can neither be found in 'data' nor in 'data2'")))
})

test_that("a failed compile under the clash stops with what to do", {
  skip_if_not_installed("brms")
  old <- options(mouseExperiment.cache_compiled_models = FALSE)
  on.exit(options(old), add = TRUE)
  testthat::local_mocked_bindings(
    brm = function(...) stop(simpleError("invalid connection", quote(sink(type = "output")))),
    .package = "brms")
  testthat::local_mocked_bindings(stan_eigen_clash = function(...) TRUE, .package = "mouseExperiment")
  d <- data.frame(y = 1:4, x = 1:4)
  err <- tryCatch(g("me_brm")(y ~ x, d, prior = NULL), error = function(e) e)
  expect_s3_class(err, "mouseExperiment_stan_eigen_clash")
  msg <- conditionMessage(err)
  expect_match(msg, "not the cause", fixed = TRUE)
  expect_match(msg, "RcppEigen 0.3.4.0.2", fixed = TRUE)
  expect_match(msg, 'install.packages("RcppEigen", repos = "https://packagemanager.posit.co/cran/2026-12-02")',
               fixed = TRUE)
  expect_match(msg, 'backend = "cmdstanr"', fixed = TRUE)
  expect_identical(conditionMessage(err$parent), "invalid connection")
  # cmdstanr has its own Eigen: its errors pass through as they are.
  err <- tryCatch(g("me_brm")(y ~ x, d, prior = NULL, backend = "cmdstanr"), error = function(e) e)
  expect_identical(conditionMessage(err), "invalid connection")
})

test_that("other errors pass through as they are, with or without the clash", {
  skip_if_not_installed("brms")
  old <- options(mouseExperiment.cache_compiled_models = FALSE)
  on.exit(options(old), add = TRUE)
  data_error <- simpleError("The following variables can neither be found in 'data' nor in 'data2': 'z'")
  testthat::local_mocked_bindings(brm = function(...) stop(data_error), .package = "brms")
  testthat::local_mocked_bindings(stan_eigen_clash = function(...) TRUE, .package = "mouseExperiment")
  d <- data.frame(y = 1:4, x = 1:4)
  expect_identical(tryCatch(g("me_brm")(y ~ x, d, prior = NULL), error = function(e) e), data_error)
  # A compile that fails for another reason, without the clash.
  compile_error <- simpleError("error: expected ';'", quote(compileCode(f, code)))
  testthat::local_mocked_bindings(brm = function(...) stop(compile_error), .package = "brms")
  testthat::local_mocked_bindings(stan_eigen_clash = function(...) FALSE, .package = "mouseExperiment")
  expect_identical(tryCatch(g("me_brm")(y ~ x, d, prior = NULL), error = function(e) e), compile_error)
})

test_that("the dashboard's form has no backend to choose and no line breaks", {
  pkg_msg <- g("stan_eigen_clash_message")()
  dash <- g("translate_error")(pkg_msg)
  expect_identical(dash, g("stan_eigen_clash_message")(dashboard = TRUE))
  expect_match(dash, "restart R and the dashboard", fixed = TRUE)
  expect_match(dash, "RcppEigen 0.3.4.0.2", fixed = TRUE)
  expect_false(grepl("cmdstanr|backend|\n", dash))
  # The rule for a compile killed for lack of memory is not taken.
  expect_false(grepl("ran out of memory", dash, fixed = TRUE))
})
