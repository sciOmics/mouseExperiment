# =============================================================================
# Tests for new dashboard helper functions added in 4.x enhancement pass
# =============================================================================

# ---------------------------------------------------------------------------
# Source internal helpers (not exported from the namespace)
# ---------------------------------------------------------------------------
source_new_helpers <- function() {
  tryCatch({
    pkg_env <- getNamespace("mouseExperiment")
    list(
      palette_colors       = get("palette_colors",       envir = pkg_env),
      default_group_colors = get("default_group_colors", envir = pkg_env)
    )
  }, error = function(e) NULL)
}

new_helpers <- source_new_helpers()
skip_if_no_new <- function() {
  skip_if(is.null(new_helpers), "New dashboard helper functions not accessible")
}

# ===========================================================================
# palette_colors()
# ===========================================================================

test_that("palette_colors returns correct number of colours for default palette", {
  skip_if_no_new()
  pc <- new_helpers$palette_colors
  cols <- pc("default", 5)
  expect_equal(length(cols), 5)
  expect_true(all(grepl("^#", cols)))
})

test_that("palette_colors returns viridis colours", {
  skip_if_no_new()
  pc <- new_helpers$palette_colors
  cols <- pc("viridis", 4)
  expect_equal(length(cols), 4)
  expect_true(all(grepl("^#", cols)))
})

test_that("palette_colors returns Okabe-Ito colours", {
  skip_if_no_new()
  pc <- new_helpers$palette_colors
  cols <- pc("okabe_ito", 6)
  expect_equal(length(cols), 6)
  # Okabe-Ito, in the dashboard's order (R25.37: blue first, yellow last)
  expect_equal(cols[1], "#0072B2")
  expect_true(all(cols %in% c("#E69F00", "#56B4E9", "#009E73", "#F0E442",
                              "#0072B2", "#D55E00", "#CC79A7", "#000000")))
})

test_that("palette_colors returns Set2 colours", {
  skip_if_no_new()
  pc <- new_helpers$palette_colors
  cols <- pc("set2", 3)
  expect_equal(length(cols), 3)
})

test_that("palette_colors handles n > palette length via recycling", {
  skip_if_no_new()
  pc <- new_helpers$palette_colors
  cols <- pc("okabe_ito", 12)
  # Okabe-Ito has 8 base + recycled
  expect_equal(length(cols), 12)
})

test_that("palette_colors returns empty vector for n=0", {
  skip_if_no_new()
  pc <- new_helpers$palette_colors
  expect_equal(length(pc("viridis", 0)), 0)
})

# ===========================================================================
# default_group_colors()
# ===========================================================================

test_that("default_group_colors returns n hex colours", {
  skip_if_no_new()
  dgc <- new_helpers$default_group_colors
  cols <- dgc(5)
  expect_equal(length(cols), 5)
  expect_true(all(grepl("^#", cols)))
})

test_that("default_group_colors returns empty vector for n <= 0", {
  skip_if_no_new()
  dgc <- new_helpers$default_group_colors
  expect_equal(length(dgc(0)), 0)
  expect_equal(length(dgc(-1)), 0)
})

# The log buffer (and its tests) went with R20.D25: nothing read it.

