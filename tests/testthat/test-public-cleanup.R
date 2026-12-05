# The package names no hosted site of its own: the server gives its address
# (0.68.1).

.pkg <- tryCatch(getNamespace("mouseExperiment"), error = function(e) NULL)
skip_if(is.null(.pkg), "mouseExperiment namespace not loadable")
g <- function(nm) get(nm, envir = .pkg)
html_of <- function(x) paste(as.character(x), collapse = " ")

test_that("link-preview tags come from MOUSEEXPERIMENT_PUBLIC_URL, and only then", {
  skip_if_not_installed("withr")
  withr::with_envvar(c(MOUSEEXPERIMENT_PUBLIC_URL = ""), {
    expect_null(g("dashboard_preview_tags")())
  })
  withr::with_envvar(c(MOUSEEXPERIMENT_PUBLIC_URL = "https://dashboard.example.org/"), {
    h <- html_of(g("dashboard_preview_tags")())
    expect_match(h, 'property="og:url" content="https://dashboard.example.org/"', fixed = TRUE)
    expect_match(h, 'content="https://dashboard.example.org/images/og_preview.png"', fixed = TRUE)
    expect_match(h, 'name="twitter:card"', fixed = TRUE)
  })
})

test_that("the help text describes the hosted dashboard without naming a site", {
  txt <- paste(html_of(g("helpUI")()), html_of(g("citationUI")()))
  expect_false(grepl("mouseexperiment.com", txt, fixed = TRUE))
  # R25.7 (0.69.0): the usage note is part of About's Privacy section.
  expect_match(txt, "nothing is recorded or sent anywhere", fixed = TRUE)
})
