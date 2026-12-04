# R25.45, the dashboard's minor items: wording, robustness messages and
# hardening (review 5, 6.6, 9, 10.5, 12.2).

.pkg <- tryCatch(getNamespace("mouseExperiment"), error = function(e) NULL)
skip_if(is.null(.pkg), "mouseExperiment namespace not loadable")
g <- function(nm) get(nm, envir = .pkg)
html_of <- function(x) paste(as.character(x), collapse = " ")

test_that("no review IDs or old version numbers in what a user reads", {
  pages <- c(html_of(g("helpUI")()), html_of(g("tumorGrowthUI")("tg")),
             html_of(g("toxicityUI")("tox")), html_of(g("citationUI")()))
  for (h in pages) {
    expect_false(grepl("R14\\.[0-9]+:", h))
    expect_false(grepl("26\\.09\\.005", h))
  }
})

test_that("summaries say the cage design and the comparison family in words", {
  expect_identical(g("pretty_cage_structure")("nested_replicated"),
                   "each cage holds one arm, and each arm has two or more cages")
  expect_identical(g("pretty_family")("vs_reference", "Vehicle"), "each arm against Vehicle")
  expect_identical(g("pretty_family")("all_pairs"), "every pair of arms")
  src <- paste(deparse(g("tumor_growth_server")), collapse = "\n")
  expect_match(src, "pretty_cage_structure(cage_struct)", fixed = TRUE)
})

test_that("Synergy's first guess takes the single agents named in the combination", {
  arms <- sort(unique(paste(master_synthetic_data$Treatment, master_synthetic_data$Dose)))
  r <- g("syn_default_roles")(arms, "Vehicle 0")
  expect_identical(r[c("drug_a", "drug_b", "combo")],
                   list(drug_a = "Drug_A Mid 15", drug_b = "Drug_B 10", combo = "Drug_A Mid + Drug_B 15"))
  r <- g("syn_default_roles")(c("Vehicle", "X", "Y", "Z"), "Vehicle")
  expect_identical(unlist(r), c(drug_a = "X", drug_b = "Y", combo = "Z"))
})

test_that("a growth-delay summary says not reached, not Inf", {
  r <- suppressWarnings(growth_delay(master_synthetic_data, volume = 1500,
                                     reference_group = "Vehicle", n_boot = 0))
  txt <- paste(g("delay_summary_text")(r), collapse = "\n")
  expect_match(txt, "not reached", fixed = TRUE)
  expect_false(grepl("\\bInf\\b", txt))
  expect_false(grepl("$delay_table", txt, fixed = TRUE))
})

test_that("extrapolated curves are off until asked for", {
  h <- html_of(g("tumorGrowthUI")("tg"))
  box <- regmatches(h, regexpr('<input id="tg-tg_opt_show_extrap"[^>]*>', h))
  expect_length(box, 1L)
  expect_false(grepl("checked", box))
})

test_that("internal errors read as instructions", {
  te <- g("translate_error")
  expect_match(te("NAs are not allowed in subscripted assignments"), "empty treatment")
  expect_match(te("contrasts can be applied only to factors with 2 or more levels"), "only one arm")
  expect_match(te("There is only 1 group"), "only one arm")
  expect_match(te("variable '`Treatment Group`' is not a factor"), "rename it")
  expect_match(te("No rows with dose 0 to serve as the control."), "write 30, not", fixed = TRUE)
  expect_match(g("translate_warning")('x; consider transform = "sqrt".'), "Square Root", fixed = TRUE)
  expect_error(g("me_resolve_reference")(character(0), "Vehicle", fn = "f"),
               "there are no rows to analyse")
})

test_that("exported tables: no formula cells, and intervals with their level", {
  df <- data.frame(arm = c("+aPD1", "=1+1", "Vehicle", "-x", "@a"), d = c(-0.5, 1, 2, 3, 4),
                   txt = c("-0.5", "ok", "a", "b", "c"), lower.CL = 1:5, stringsAsFactors = FALSE)
  safe <- g("csv_safe")(df)
  expect_identical(safe$arm, c("'+aPD1", "'=1+1", "Vehicle", "'-x", "'@a"))
  expect_identical(safe$d, df$d)          # numbers untouched
  expect_identical(safe$txt, df$txt)      # "-0.5" is a number written as text
  dir <- tempfile("csv_")
  dir.create(dir)
  item <- list(kind = "table", file = "t", value = function() df, row_names = FALSE)
  f <- g("dl_write")(item, dir, "png", list())
  back <- utils::read.csv(file.path(dir, f), check.names = FALSE)
  expect_true("Lower 95% CI" %in% names(back))
  expect_identical(back$arm[1], "'+aPD1")
  expect_match(g("report_table")(df), "Lower 95% CI", fixed = TRUE)
})

test_that("the comparisons table on screen has no repeated columns", {
  tg <- suppressWarnings(suppressMessages(tumor_growth_statistics(
    master_synthetic_data, reference_group = "Vehicle", plots = FALSE)))
  x <- g("compact_comparisons")(as.data.frame(tg$pairwise_comparisons))
  expect_false(any(c("p.value", "CI_Adjusted_Lower", "Adjust_Scope", "P_Adjust_Method") %in% names(x$table)))
  expect_true(all(c("P_Value_Raw", "P_Value_Adjusted", "lower.CL") %in% names(x$table)))
  expect_match(x$note, "emtrends", fixed = TRUE)
})

test_that("Help has a table of contents whose links all land", {
  h <- html_of(g("helpUI")())
  links <- sub('href="#', "", regmatches(h, gregexpr('href="#help-[^"]+', h))[[1]])
  expect_gte(length(links), 6L)
  for (id in links) expect_match(h, paste0('id="', id, '"'), fixed = TRUE)
})

test_that("links that open a new tab do not hand it the dashboard (rel=noopener)", {
  pages <- c(html_of(g("helpUI")()), html_of(g("citationUI")()), html_of(g("tumorGrowthUI")("tg")),
             html_of(g("dataUploadUI")("data")))
  for (h in pages) {
    tags <- regmatches(h, gregexpr('<a [^>]*target="_blank"[^>]*>', h))[[1]]
    # Shiny's own download buttons open the same site; the check is for links out.
    tags <- tags[!grepl("shiny-download-link", tags, fixed = TRUE)]
    for (t in tags) expect_match(t, 'rel="noopener', fixed = TRUE, info = t)
  }
})
