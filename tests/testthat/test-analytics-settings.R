# The dashboard's usage analytics come from the server's settings only
# (dashboard_analytics()): the package names no analytics server.

analytics_env <- function(src = NA, id = NA, domains = NA) {
  c(MOUSEEXPERIMENT_ANALYTICS_SRC = src,
    MOUSEEXPERIMENT_ANALYTICS_ID = id,
    MOUSEEXPERIMENT_ANALYTICS_DOMAINS = domains)
}

test_that("no tracker unless the server names both the script and the website id", {
  tracker <- mouseExperiment:::dashboard_analytics
  src <- "https://stats.example.org/script.js"
  withr::with_envvar(analytics_env(), expect_null(tracker()))
  withr::with_envvar(analytics_env(src = src), expect_null(tracker()))
  withr::with_envvar(analytics_env(id = "site-id"), expect_null(tracker()))
  withr::with_envvar(analytics_env(src = " ", id = "site-id"), expect_null(tracker()))
})

test_that("the tracker carries the server's settings", {
  tracker <- mouseExperiment:::dashboard_analytics
  src <- "https://stats.example.org/script.js"
  html <- withr::with_envvar(analytics_env(src, "site-id"), as.character(tracker()))
  expect_match(html, "<script async", fixed = TRUE)
  expect_match(html, paste0('src="', src, '"'), fixed = TRUE)
  expect_match(html, 'data-website-id="site-id"', fixed = TRUE)
  expect_false(grepl("data-domains", html, fixed = TRUE))

  html <- withr::with_envvar(
    analytics_env(src, "site-id", "example.org,www.example.org"),
    as.character(tracker()))
  expect_match(html, 'data-domains="example.org,www.example.org"', fixed = TRUE)
})
