# The EC50 near the top dose (decided 2026-12-04, from the EC50 re-check): the
# interval's upper end also comes from the 4PL's profile likelihood. Before,
# intervals marked "determined" near the top dose held the true EC50 in 69-72 %
# of simulated studies; after, 98-100 %.

.pkg <- tryCatch(getNamespace("mouseExperiment"), error = function(e) NULL)
skip_if(is.null(.pkg), "mouseExperiment namespace not loadable")
g <- function(nm) get(nm, envir = .pkg)
quiet <- function(expr) suppressWarnings(suppressMessages(expr))

dr_data <- function(ec50, seed, n = 5, doses = c(1, 3, 10, 30, 100), s = 0.35) {
  set.seed(seed)
  dd <- rep(c(0, doses), each = n)
  mu <- 200 + 1000 / (1 + (dd / ec50)^1.5)
  v <- mu * exp(stats::rnorm(length(mu), 0, s) - s^2 / 2)
  id <- seq_along(dd); tr <- ifelse(dd == 0, "Vehicle", "Drug")
  rbind(data.frame(ID = id, Treatment = tr, Dose = dd, Day = 0, Volume = 100),
        data.frame(ID = id, Treatment = tr, Dose = dd, Day = 21, Volume = round(v, 1)))
}

test_that("the upper bound is where the profile's residual sum of squares has risen by the 95 % F amount", {
  st <- quiet(dose_response_statistics(dr_data(60, 14), reference_group = "Vehicle",
                                       verbose = FALSE))$statistics
  expect_identical(st$dr_model_type, "symmetric")
  expect_match(st$ec50_interval_method, "profile", fixed = TRUE)
  m <- st$dr_model
  ed <- drc::ED(m, 50, interval = "delta", display = FALSE)
  se_log <- ed[1, "Std. Error"] / ed[1, "Estimate"]
  delta_upper <- unname(ed[1, "Estimate"] * exp(stats::qt(0.975, stats::df.residual(m)) * se_log))
  expect_gte(st$ec50_ci[["upper"]], delta_upper - 1e-8)
  if (grepl("profile", st$ec50_interval_method) && is.finite(st$ec50_ci[["upper"]])) {
    dat <- m$data[, 1:2]
    names(dat) <- c("Dose", "Volume")
    f <- quiet(drc::drm(Volume ~ Dose, data = dat, fct = drc::LL.4(fixed = c(NA, NA, NA, st$ec50_ci[["upper"]])),
                        start = unname(stats::coef(m)[1:3]), lowerl = c(-Inf, 0, -Inf)))
    rss0 <- sum(stats::residuals(m)^2); dfr <- stats::df.residual(m)
    rise <- sum(stats::residuals(f)^2) - rss0
    expect_equal(rise, stats::qf(0.95, 1, dfr) * rss0 / dfr, tolerance = 0.05)
  }
})

test_that("near the top dose, the interval widens upward; in the middle of the range it stays determined", {
  skip_on_cran()  # 40 dose-response fits, about 10 s
  # Seeds for which the delta interval near the top dose missed the true EC50 (60).
  widened <- 0L; checked <- 0L
  for (seed in 1:40) {
    st <- quiet(dose_response_statistics(dr_data(60, seed), reference_group = "Vehicle",
                                         verbose = FALSE))$statistics
    if (is.null(st$ec50_ci) || !identical(st$dr_model_type, "symmetric")) next
    m <- st$dr_model
    ed <- tryCatch(drc::ED(m, 50, interval = "delta", display = FALSE), error = function(e) NULL)
    if (is.null(ed)) next
    du <- unname(ed[1, "Estimate"] * exp(stats::qt(0.975, stats::df.residual(m)) *
                                           ed[1, "Std. Error"] / ed[1, "Estimate"]))
    if (du < 60) {
      checked <- checked + 1L
      if (st$ec50_ci[["upper"]] >= 60) widened <- widened + 1L
    }
  }
  expect_gt(checked, 0L)
  expect_gte(widened / checked, 0.8)
  mid <- quiet(dose_response_statistics(dr_data(10, 3, n = 8), reference_group = "Vehicle",
                                        verbose = FALSE))$statistics
  expect_true(mid$ec50_determined)
  expect_true(mid$ec50_ci[["lower"]] <= 10 && 10 <= mid$ec50_ci[["upper"]])
})

test_that("the method is reported, under a name that $ec50_ci cannot partially match", {
  st <- quiet(dose_response_statistics(dr_data(10, 5), reference_group = "Vehicle",
                                       verbose = FALSE))$statistics
  expect_match(st$ec50_interval_method, "^delta method on log dose")
  expect_false(any(startsWith(setdiff(names(st), "ec50_ci"), "ec50_ci")))
})

test_that("dr_profile_upper: NA without a fit", {
  expect_true(is.na(g("dr_profile_upper")(NULL, NULL, NULL, c(1, 100))))
})
