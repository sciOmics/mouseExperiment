# Copyright (c) 2026 mouseExperiment Contributors
# Licensed under the MIT License - see LICENSE file

# Global permutation test of the treatment x time interaction.
#
# CODE_REVIEW.md H.3. This was deliberately held open through Round 3 because a
# permutation test is a *randomisation* test: it is only valid if what you permute
# matches how the experiment actually randomised. Getting that wrong produces
# something that looks rigorous and is calibrated for the wrong design, which is
# worse than not having it.
#
# The maintainer's answer (2026-07-29) is that mice are most often randomised to
# treatment groups, though it varies. So the unit is an explicit argument rather
# than an assumption, `perm_spec(unit = "mouse")` is the default, and the
# cage-level alternative is available and validated against the design.
#
# Why this test is worth having at all: the lme4 path's p-values rest on the
# Kenward-Roger / Satterthwaite denominator-df approximation, which is known to be
# anti-conservative at the group sizes these studies use, and on normality of the
# random effects. A randomisation test assumes neither. It tests exactly the null
# the randomisation created.

#' Permutation-test configuration
#'
#' Bundles the settings for [trajectory_permutation_test()], following the same
#' config-helper pattern as [tg_priors()] and [tg_mcmc()] so entry-point
#' signatures stay readable (CODE_REVIEW.md Round 2 D.2).
#'
#' @param unit The unit of randomisation — **what was actually randomised to
#'   treatment**, not what is convenient to permute.
#'   \describe{
#'     \item{`"mouse"`}{(default) Individual animals were assigned to treatment.
#'       Whole mouse trajectories are relabelled. This is the common case.}
#'     \item{`"cage"`}{Cages were assigned to treatment, so every animal in a cage
#'       shares its label and moves with it. Requires cage to be nested within
#'       treatment; a crossed design cannot be permuted at cage level and is
#'       rejected.}
#'   }
#'   Getting this wrong invalidates the test. If mice were individually
#'   randomised and then re-housed by group, the unit is `"mouse"` and cage is a
#'   post-randomisation variable.
#' @param n_perm Number of label permutations. Each one refits the mixed model, so
#'   cost scales linearly; 999 is a reasonable default and 199 is enough for a
#'   quick look.
#' @param seed Optional integer seed. The caller's RNG state is restored on exit.
#' @param by_arm With a reference arm and more than two arms, also test each
#'   arm against the reference (CODE_REVIEW.md R24.2; see
#'   [trajectory_permutation_test()]). `FALSE` runs the overall test only,
#'   which saves the per-arm tests' refits (R24.14).
#' @return An object of class `perm_spec`.
#' @seealso [trajectory_permutation_test()], [tg_priors()], [tg_mcmc()]
#' @examples
#' perm_spec()
#' perm_spec(unit = "cage", n_perm = 199, seed = 42)
#' perm_spec(by_arm = FALSE)   # the overall test only
#' @export
perm_spec <- function(unit = c("mouse", "cage"), n_perm = 999L, seed = NULL,
                      by_arm = TRUE) {
  unit <- match.arg(unit)
  n_perm <- as.integer(n_perm)
  if (is.na(n_perm) || n_perm < 1L) {
    stop("`n_perm` must be a positive integer.", call. = FALSE)
  }
  if (!is.logical(by_arm) || length(by_arm) != 1L || is.na(by_arm)) {
    stop("`by_arm` must be TRUE or FALSE.", call. = FALSE)
  }
  structure(list(unit = unit, n_perm = n_perm, seed = seed, by_arm = by_arm),
            class = "perm_spec")
}

#' @export
print.perm_spec <- function(x, ...) {
  cat("<perm_spec>\n")
  cat("  randomisation unit:", x$unit, "\n")
  cat("  permutations      :", x$n_perm, "\n")
  cat("  seed              :", if (is.null(x$seed)) "(caller's RNG)" else x$seed, "\n")
  cat("  each arm vs ref.  :", if (isFALSE(x$by_arm)) "no" else "yes", "\n")
  invisible(x)
}

#' Enumerate all distinct permutations of a label multiset
#'
#' For a design small enough to enumerate, exhaustive enumeration is both exact
#' and cheaper than sampling: 6 cages in 3 arms of 2 has only 90 distinct
#' assignments, fewer than a typical `n_perm`. It also guarantees the reported
#' p-value respects the design's resolution floor, which a Monte-Carlo estimate
#' does not — a sampled p-value can land *below* the exact minimum simply because
#' too few of the sampled relabellings happened to tie with the observed one.
#'
#' @param labels Character vector of group labels (with repeats).
#' @return A list of character vectors, each a distinct permutation.
#' @noRd
#' @keywords internal
#' One assignment per partition of the units -- CODE_REVIEW.md R20.82
#'
#' The interaction statistic does not change when the labels of two arms of
#' equal size are swapped: the model sees the same partition of units. Among
#' arms of equal size, keep only assignments whose labels first appear in
#' sorted order, one representative per partition. Each partition stands for
#' the same number of assignments, so the exact p-value is unchanged, and the
#' refits drop from the assignments to the distinct statistics (90 to 15 for
#' six cages in three arms of two).
#'
#' @param assignments List of label vectors from `enumerate_label_perms()`.
#' @return The subset that represents each partition once.
#' @noRd
#' @keywords internal
me_partition_representatives <- function(assignments) {
  if (!length(assignments)) return(assignments)
  sizes <- table(assignments[[1]])
  classes <- split(names(sizes), as.integer(sizes))
  classes <- classes[lengths(classes) > 1L]
  if (!length(classes)) return(assignments)
  keep <- vapply(assignments, function(a) {
    all(vapply(classes, function(lv) {
      first <- match(lv, a)
      !is.unsorted(first[order(lv)])
    }, logical(1)))
  }, logical(1))
  assignments[keep]
}

enumerate_label_perms <- function(labels) {
  out <- list()
  rec <- function(remaining, acc) {
    if (!length(remaining)) {
      out[[length(out) + 1L]] <<- acc
      return(invisible(NULL))
    }
    for (lv in sort(unique(remaining))) {
      i <- match(lv, remaining)
      rec(remaining[-i], c(acc, lv))
    }
    invisible(NULL)
  }
  rec(labels, character(0))
  out
}

#' Randomisation test for a treatment x time interaction
#'
#' Tests the global null that treatment has no effect on the growth trajectory, by
#' re-randomising treatment labels the way the experiment did and recomputing the
#' interaction statistic each time.
#'
#' @section Why use this:
#' The `lme4` path reports p-values that depend on the Kenward-Roger /
#' Satterthwaite denominator-df approximation and on normally-distributed random
#' effects. Both are approximations, and the df approximation is known to be
#' anti-conservative at the group sizes typical of these studies (8-10 animals per
#' arm). This test relies on neither: under the null created by the actual
#' randomisation, every relabelling is equally likely, so the reference
#' distribution is exact up to Monte-Carlo error in `n_perm`.
#'
#' @section What is permuted, and why it matters:
#' A permutation test is only valid if the permuted labels are exchangeable under
#' the null, which means the permutation has to mirror the randomisation. With
#' `unit = "mouse"` the treatment labels are shuffled across animals, holding each
#' animal's whole trajectory together. With `unit = "cage"` whole cages are
#' relabelled, so co-housed animals stay together.
#'
#' The choice is consequential. If cages were the unit of assignment, the number of
#' exchangeable units is the number of *cages*, not animals — a 6-arm study with 2
#' cages per arm has 12 units, not 48, and the test's resolution reflects that. The
#' returned `min_attainable_p` makes this explicit rather than leaving it to be
#' discovered.
#'
#' @section Test statistic:
#' Each animal's growth rate is the least-squares slope of its (transformed)
#' volume on day. The statistic is the one-way analysis-of-variance F of those
#' rates between the arms, so every animal counts equally, however long it was
#' followed. Large values mean the arms grow at different rates. The statistic
#' is only used to rank permutations, so its own distributional properties do
#' not matter: that is the point of the approach. An animal measured on fewer
#' than two days has no rate and is left out of the statistic (a warning says
#' how many); with `unit = "cage"` its cage is still permuted.
#'
#' Before 0.72.0 the statistic was the likelihood ratio of two random-intercept
#' models, with and without the treatment x time interaction. That weighted
#' each animal by the spread of its measurement days, so animals removed early
#' at the volume limit, usually the fast growers, counted less. The review's
#' simulations (8 animals per arm, a 25 % difference in rate, with removals)
#' measured power 0.525 for it and 0.575 to 0.58 for statistics that weight
#' animals equally; without removals they were equal. The rates are computed
#' once, so a permutation costs no model fit.
#'
#' @param df Long data frame, one row per observation.
#' @param time_column,volume_column,treatment_column,id_column Column names.
#' @param cage_column Cage column. Required when `spec$unit == "cage"`.
#' @param transform Applied to the response before modelling: `"log"` (default),
#'   `"sqrt"`, or `"none"`. Should match what the primary analysis used.
#' @param spec A [perm_spec()] object.
#' @param verbose Print progress.
#' @param zero_floor With `transform = "log"`, the volume a zero takes before
#'   the log (CODE_REVIEW.md R20.32): 2 for mm3 (the default), 0.002 for cm3.
#'   [tumor_growth_statistics()] passes its own floor, so both test the same
#'   response.
#' @param reference_group Optional: the reference arm. With more than two
#'   arms, each other arm is also tested against it (CODE_REVIEW.md R24.2).
#'   The overall test asks whether the arms' trajectories differ at all; it
#'   does not say which arms differ. Each arm's test is the same test on only
#'   that arm's and the reference's units, so it asks whether that arm's
#'   growth differs from the reference's. Its p-values are corrected over the
#'   arms by Holm's method. [tumor_growth_statistics()] passes its own
#'   reference. Each arm's test refits the models as often as the overall
#'   test, on fewer animals; `perm_spec(by_arm = FALSE)` skips them.
#' @return A list with:
#'   \item{p_value}{Two-sided permutation p-value, `(1 + #{T* >= T}) / (1 + n_perm)`
#'     so it is never exactly zero.}
#'   \item{observed_statistic}{The F statistic on the real labels.}
#'   \item{perm_statistics}{The `n_perm` null-distribution values.}
#'   \item{unit, n_units, n_perm}{What was permuted and how many of them.}
#'   \item{exhaustive}{`TRUE` when every distinct assignment was enumerated, so
#'     the p-value is exact rather than a Monte-Carlo estimate. Enumeration kicks
#'     in automatically for small designs, where it is both exact and usually
#'     cheaper than sampling.}
#'   \item{min_attainable_p}{The smallest p-value the design can produce
#'     regardless of effect size. This is **not** `1 / n_distinct_assignments`:
#'     the statistic is invariant to relabelling the groups, so with `g`
#'     equal-sized groups `g!` assignments tie with the observed one and the floor
#'     is `g! / n_distinct_assignments`. With 6 cages in 3 arms of 2 that is
#'     `6/90 = 0.067`, so p < 0.05 is unattainable — worth knowing before
#'     interpreting a null result as evidence of no effect.}
#'   \item{n_distinct_assignments}{Multinomial count of distinct labellings.}
#'   \item{n_distinct_statistics}{Distinct statistic values, i.e.
#'     `n_distinct_assignments` divided by the label symmetry.}
#'   \item{cage_caveat}{With `unit = "mouse"` and each cage in one arm: the
#'     statement that the test then assumes cages do not differ in growth rate
#'     (R25.17; under cage-level rate differences it rejected a true null in
#'     12-19 % of simulated studies). NULL otherwise.}
#'   \item{n_animals_without_rate}{Animals measured on fewer than two days,
#'     left out of the statistic. (`lrt_p_asymptotic`, the old statistic's
#'     chi-square p-value, was removed in 0.72.0: it was not a valid p-value,
#'     CODE_REVIEW.md R25.28.)}
#'   \item{by_arm}{With `reference_group` and more than two arms, one row per
#'     other arm (R24.2): `Treatment`, `Reference`, `N_Arm` and `N_Reference`
#'     (the units permuted), `Statistic`, `P_Value` (that arm against the
#'     reference), `P_Adjusted` (Holm, over the arms), `Min_Attainable_P`,
#'     `Min_Attainable_P_Adjusted` (the smallest p-value after Holm's
#'     correction, R25.23), `Exact` and `Note` (why a row has no p-value, or
#'     that p < 0.05 cannot be reached). Otherwise NULL.}
#'   \item{reference_group, p_adjust_method}{The reference (NULL without one)
#'     and `"holm"`.}
#' @seealso [perm_spec()], [tumor_growth_statistics()]
#' @examples
#' trajectory_permutation_test(
#'   master_synthetic_data,
#'   spec = perm_spec(unit = "mouse", n_perm = 199, seed = 1)
#' )
#' \donttest{
#' # Each arm against the vehicle as well (R24.2).
#' pt <- trajectory_permutation_test(
#'   master_synthetic_data, reference_group = "Vehicle",
#'   spec = perm_spec(unit = "mouse", n_perm = 99, seed = 1)
#' )
#' pt$by_arm
#' }
#' @export
trajectory_permutation_test <- function(df,
                                        time_column      = "Day",
                                        volume_column    = "Volume",
                                        treatment_column = "Treatment",
                                        id_column        = "ID",
                                        cage_column      = "Cage",
                                        transform        = c("log", "sqrt", "none"),
                                        spec             = perm_spec(),
                                        verbose          = FALSE,
                                        zero_floor       = 2,
                                        reference_group  = NULL) {
  # R25.9: a numeric column with text in it says so, instead of losing values.
  df <- me_numeric_columns(df, list(time_column, volume_column), "trajectory_permutation_test")
  df <- me_resolve_cages(df, treatment_column, id_column, cage_column, time_column, "trajectory_permutation_test")
  transform <- match.arg(transform)
  if (!inherits(spec, "perm_spec")) {
    stop("`spec` must come from perm_spec(). ",
         "See ?perm_spec for the randomisation-unit choice, which determines ",
         "whether this test is valid for your design.", call. = FALSE)
  }

  req <- c(time_column, volume_column, treatment_column, id_column)
  missing_cols <- setdiff(req, names(df))
  if (length(missing_cols)) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "),
         call. = FALSE)
  }

  has_cage <- !is.null(cage_column) && cage_column %in% names(df)
  if (spec$unit == "cage" && !has_cage) {
    stop("spec$unit = 'cage' needs a cage column, but '", cage_column,
         "' is not in the data.", call. = FALSE)
  }

  d <- data.frame(
    .y    = as.numeric(df[[volume_column]]),
    .t    = as.numeric(df[[time_column]]),
    .trt  = as.character(df[[treatment_column]]),
    .id   = as.character(df[[id_column]]),
    .cage = if (has_cage) as.character(df[[cage_column]]) else NA_character_,
    stringsAsFactors = FALSE
  )
  d <- d[is.finite(d$.y) & is.finite(d$.t), , drop = FALSE]
  if (nrow(d) < 6L) stop("Too few usable observations.", call. = FALSE)

  if (transform == "log") {
    pos <- d$.y[d$.y > 0]
    if (!length(pos)) {
      stop("No positive values; cannot apply the log transform.", call. = FALSE)
    }
    # R20.32: a fixed floor; half the smallest positive volume moved with the
    # data.
    d$.y[d$.y <= 0] <- zero_floor
    d$.y <- log(d$.y)
  } else if (transform == "sqrt") {
    d$.y <- sqrt(pmax(d$.y, 0))
  }

  # Composite animal key so mice sharing an ID across arms/cages stay distinct.
  d$.mouse <- if (has_cage) {
    make_mouse_key(d$.trt, d$.id, d$.cage)
  } else {
    make_mouse_key(d$.trt, d$.id)
  }

  # ── Exchangeable units and their fixed labels ───────────────────────────────
  if (spec$unit == "cage") {
    cage_info <- classify_cage_structure(df, cage_column, id_column,
                                         treatment_column)
    if (identical(cage_info$structure, "crossed")) {
      stop("spec$unit = 'cage' but the design is crossed: ",
           cage_info$description,
           "\nA cage holding more than one treatment has no single label to ",
           "permute. If animals were randomised individually and then re-housed, ",
           "the randomisation unit is the mouse \u2014 use perm_spec(unit = 'mouse').",
           if (!is.null(m <- reused_cage_message(df, cage_column, treatment_column)))
             paste0("\n", m),
           call. = FALSE)
    }
    unit_of <- d$.cage
  } else {
    unit_of <- d$.mouse
  }

  unit_tbl <- unique(data.frame(unit = unit_of, trt = d$.trt,
                                stringsAsFactors = FALSE))
  dup <- unit_tbl$unit[duplicated(unit_tbl$unit)]
  if (length(dup)) {
    stop("Unit '", dup[1], "' carries more than one treatment label, so it ",
         "cannot be relabelled as a block. ", call. = FALSE)
  }
  unit_labels <- stats::setNames(unit_tbl$trt, unit_tbl$unit)
  n_units <- length(unit_labels)
  arms <- sort(unique(unit_tbl$trt))
  if (!is.null(reference_group)) {
    reference_group <- as.character(reference_group)
    if (length(reference_group) != 1L || !reference_group %in% arms) {
      stop("`reference_group` must be one of the arms: ",
           paste(arms, collapse = ", "), ".", call. = FALSE)
    }
  }
  if (n_units < 3L) {
    stop("Only ", n_units, " exchangeable ", spec$unit,
         "(s) \u2014 too few to permute.", call. = FALSE)
  }

  # Resolution ceiling. Two steps, and the second is easy to get wrong.
  #
  # (1) Distinct labellings = multinomial coefficient over the group sizes.
  # (2) The interaction statistic depends only on the *partition* of units into
  #     groups, not on which label each group receives. So any relabelling that
  #     maps the multiset of group sizes onto itself yields an IDENTICAL
  #     statistic, and those permutations tie with the observed one. With g
  #     equal-sized groups that is g! ties, so the floor is g! / n_assign, not
  #     1 / n_assign.
  #
  # Getting this wrong understates the floor by a factor of g!. It was caught by
  # a null-calibration run: at cage level with 6 cages in 3 arms of 2 the test
  # never produced p < 0.05 in 60 null datasets, because the true floor is
  # 6/90 = 0.067 while the naive 1/90 = 0.011 suggested p < 0.05 was reachable.
  grp_sizes <- as.integer(table(unit_labels))
  log_n_assign <- lgamma(n_units + 1) - sum(lgamma(grp_sizes + 1))
  n_assign <- exp(log_n_assign)
  # Label permutations that preserve the partition: product of factorials of the
  # counts of equal group sizes.
  n_sym <- prod(factorial(as.integer(table(grp_sizes))))
  n_distinct_stats <- n_assign / n_sym
  min_p <- n_sym / n_assign

  if (min_p > 0.01) {
    warning(sprintf(paste0(
      "Only %.0f distinct label assignments across %d %s(s), and the statistic ",
      "is invariant to relabelling the %d groups, leaving %.0f distinct ",
      "statistic values. The smallest attainable p-value is therefore %.3f -- ",
      "a result at that floor reflects the design's resolution, not the ",
      "strength of evidence.%s"),
      n_assign, n_units, spec$unit, length(grp_sizes), n_distinct_stats, min_p,
      if (min_p > 0.05) paste0(" Note p < 0.05 is UNATTAINABLE with ",
                               n_units, " ", spec$unit, "s at these group sizes.")
      else ""), call. = FALSE)
  }

  # ── Test statistic: the F of the animals' growth rates ──────────────────────
  # 0.72.0 (Round 25 proposal, decided 2026-12-04): each animal counts equally.
  # The likelihood ratio of two random-intercept models it replaces weighted
  # animals by the spread of their days (see Test statistic above).
  rates <- me_animal_rates(d)
  n_no_rate <- sum(!is.finite(rates))
  rate_unit <- unit_of[match(names(rates), d$.mouse)]
  rate_unit <- rate_unit[is.finite(rates)]
  rates <- rates[is.finite(rates)]
  if (n_no_rate > 0L) {
    warning(n_no_rate, " animal(s) measured on fewer than two days have no growth rate ",
            "and are left out of the randomisation test's statistic.", call. = FALSE)
  }
  rate_stat <- function(labels) me_rate_f(rates, unname(labels[rate_unit]))

  observed <- rate_stat(unit_labels)
  if (!is.finite(observed)) {
    stop("The arms' growth rates could not be compared on the observed data (an arm ",
         "has no animal measured on two or more days, or every animal in each arm ",
         "grows at the same rate), so there is no statistic to permute.", call. = FALSE)
  }

  # ── Permute ────────────────────────────────────────────────────────────────
  me_local_seed(spec$seed)   # R22.1; R25.45: the caller's state comes back

  unit_names <- names(unit_labels)
  base_labels <- unname(unit_labels)

  # Enumerate exhaustively when the design is small enough. Besides being exact,
  # this is often *cheaper* than sampling (90 assignments < a 999-permutation
  # run) and it guarantees the p-value cannot fall below `min_p` — a Monte-Carlo
  # estimate can, purely because too few sampled relabellings happened to tie
  # with the observed one, which is how the floor bug above was found.
  ENUM_LIMIT <- 2000
  exhaustive <- n_assign <= max(ENUM_LIMIT, spec$n_perm)

  assignments <- if (exhaustive) {
    me_partition_representatives(enumerate_label_perms(base_labels))   # R20.82
  } else {
    lapply(seq_len(spec$n_perm), function(b) sample(base_labels))
  }
  n_draw <- length(assignments)

  if (isTRUE(verbose)) {
    message(if (exhaustive) "Enumerating all " else "Sampling ", n_draw,
            if (exhaustive) " distinct assignments" else " permutations",
            " at the ", spec$unit, " level (", n_units, " units)...")
  }

  perm_stats <- vapply(assignments, function(a) rate_stat(stats::setNames(a, unit_names)),
                       numeric(1L))

  ok <- is.finite(perm_stats)
  n_ok <- sum(ok)
  # R20.82: an exhaustive run over a single partition (one unit per arm) is
  # exact, p = 1; the resolution warning above says why.
  if (n_ok < 2L && !(exhaustive && n_ok == n_draw)) {
    stop("Almost no permutation refits converged (", n_ok, " of ", n_draw,
         "), so no null distribution could be built.", call. = FALSE)
  }
  if (n_ok < n_draw) {
    warning(n_draw - n_ok, " of ", n_draw,
            " permutation refits failed to converge and were dropped.",
            call. = FALSE)
  }

  p_value <- if (exhaustive) {
    # Exact: the observed labelling is itself one of the enumerated assignments,
    # so it is counted and p >= min_p holds by construction.
    sum(perm_stats[ok] >= observed - 1e-9) / n_ok
  } else {
    # (1 + count) / (1 + n) so a sampled p-value is never exactly zero.
    (1 + sum(perm_stats[ok] >= observed - 1e-9)) / (1 + n_ok)
  }

  # R24.2: each arm against the reference.
  by_arm <- NULL
  # R24.14: perm_spec(by_arm = FALSE) skips them (a spec made before 0.65.0
  # has no by_arm, and runs them).
  if (!is.null(reference_group) && length(arms) > 2L && !isFALSE(spec$by_arm)) {
    trt <- df[[treatment_column]]
    order_of <- if (is.factor(trt)) intersect(levels(trt), arms) else arms
    by_arm <- me_perm_by_arm(
      df, treatment_column, reference_group, setdiff(order_of, reference_group),
      unit = spec$unit,
      args = list(time_column = time_column, volume_column = volume_column,
                  treatment_column = treatment_column, id_column = id_column,
                  cage_column = cage_column, transform = transform, spec = spec,
                  verbose = verbose, zero_floor = zero_floor))
  }

  me_result(list(
    p_value                = p_value,
    observed_statistic     = observed,
    perm_statistics        = perm_stats[ok],
    unit                   = spec$unit,
    n_units                = n_units,
    group_sizes            = stats::setNames(grp_sizes, names(table(unit_labels))),
    n_perm                 = n_draw,
    n_perm_requested       = spec$n_perm,
    n_perm_converged       = n_ok,
    exhaustive             = exhaustive,
    n_distinct_assignments = n_assign,
    n_distinct_statistics  = n_distinct_stats,
    min_attainable_p       = min_p,
    n_animals_without_rate = n_no_rate,
    cage_caveat            = if (spec$unit == "mouse" && has_cage &&
                                 me_cages_nested_replicated(tryCatch(
                                   classify_cage_structure(df, cage_column, id_column,
                                                           treatment_column),
                                   error = function(e) NULL)))
                               me_cage_rate_caveat("permutation"),
    by_arm                 = by_arm,
    reference_group        = reference_group,
    p_adjust_method        = "holm",
    transform_used         = transform,
    method = paste0(
      "Randomisation test of the treatment x time interaction; F statistic of the ",
      "animals' growth rates (each animal's least-squares slope, weighted equally), ",
      if (exhaustive) paste0("exhaustive enumeration of all ", n_draw,
                             " distinct partitions of the units (relabelling ",
                             "arms of equal size gives the same statistic)")
      else paste0(n_draw, " sampled permutations"),
      " of treatment labels at the ", spec$unit, " level")
  ), "me_permutation")
}

#' Each animal's growth rate: the least-squares slope of `.y` on `.t`
#' @param d The test's data, with `.mouse`, `.t` and `.y`.
#' @return A named numeric vector, NA for an animal measured on fewer than two
#'   days.
#' @noRd
#' @keywords internal
me_animal_rates <- function(d) {
  vapply(split(d[c(".t", ".y")], d$.mouse), function(s) {
    tc <- s$.t - mean(s$.t)
    sxx <- sum(tc^2)
    if (!is.finite(sxx) || sxx <= 0) return(NA_real_)
    sum(tc * (s$.y - mean(s$.y))) / sxx
  }, numeric(1L))
}

#' The one-way ANOVA F of growth rates between arms
#' @param rates The animals' rates.
#' @param labels Each animal's arm.
#' @return The F statistic, or NA when it is not defined.
#' @noRd
#' @keywords internal
me_rate_f <- function(rates, labels) {
  g <- factor(labels)
  k <- nlevels(g)
  n <- length(rates)
  if (k < 2L || n - k < 1L) return(NA_real_)
  m_g <- vapply(split(rates, g), mean, numeric(1L))
  ssb <- sum(tabulate(g, k) * (m_g - mean(rates))^2)
  ssw <- sum((rates - m_g[as.integer(g)])^2)
  if (!is.finite(ssw) || ssw <= 0) return(NA_real_)
  (ssb / (k - 1L)) / (ssw / (n - k))
}

#' Each arm against the reference -- CODE_REVIEW.md R24.2
#'
#' The overall test says whether the arms' trajectories differ at all, not
#' which arms differ. Each row here is the same test on only one arm's and the
#' reference's units: relabelling them is valid under the null that the two
#' arms grow alike, whatever the other arms do. The p-values are corrected
#' over the arms by Holm's method, which holds whatever the dependence between
#' them (they share the reference's animals).
#'
#' @param df The data the overall test was given.
#' @param treatment_column Its treatment column.
#' @param reference_group The reference arm.
#' @param others The other arms, in the order to report them.
#' @param unit "mouse" or "cage", for the notes.
#' @param args The other arguments of [trajectory_permutation_test()].
#' @return A data frame, one row per arm (see `by_arm` there).
#' @noRd
#' @keywords internal
me_perm_by_arm <- function(df, treatment_column, reference_group, others, unit, args) {
  trt <- as.character(df[[treatment_column]])
  failed <- character(0)
  rows <- lapply(others, function(a) {
    if (isTRUE(args$verbose)) message("Randomisation test: ", a, " against ", reference_group)
    other_warnings <- character(0)
    r <- tryCatch(withCallingHandlers(
      do.call(trajectory_permutation_test,
              c(list(df = df[trt %in% c(reference_group, a), , drop = FALSE]), args)),
      warning = function(w) {
        # The resolution warning is the row's Min_Attainable_P and Note.
        msg <- conditionMessage(w)
        if (!grepl("distinct label assignments", msg, fixed = TRUE))
          other_warnings <<- c(other_warnings, msg)
        invokeRestart("muffleWarning")
      }), error = function(e) e)
    if (inherits(r, "error")) {
      failed <<- c(failed, sprintf("%s: %s", a, conditionMessage(r)))
      return(data.frame(Treatment = a, Reference = reference_group,
                        N_Arm = NA_integer_, N_Reference = NA_integer_,
                        Statistic = NA_real_, P_Value = NA_real_, P_Adjusted = NA_real_,
                        Min_Attainable_P = NA_real_, Exact = NA,
                        Note = paste("Not run:", conditionMessage(r)),
                        stringsAsFactors = FALSE))
    }
    sizes <- r$group_sizes
    note <- c(if (r$min_attainable_p > 0.05)
                sprintf("p < 0.05 cannot be reached with these %ss", unit),
              other_warnings)
    data.frame(Treatment = a, Reference = reference_group,
               N_Arm = as.integer(sizes[[a]]), N_Reference = as.integer(sizes[[reference_group]]),
               Statistic = r$observed_statistic, P_Value = r$p_value, P_Adjusted = NA_real_,
               Min_Attainable_P = r$min_attainable_p,
               Exact = isTRUE(r$exhaustive), Note = paste(note, collapse = "; "),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  ok <- !is.na(out$P_Value)
  if (any(ok)) out$P_Adjusted[ok] <- stats::p.adjust(out$P_Value[ok], method = "holm")
  # R25.23: the smallest p-value each arm can reach after Holm's correction,
  # every arm at its floor. With 4 cages per arm the per-arm tests could never
  # reject (0 of 300 studies), and only the unadjusted floor was checked.
  out$Min_Attainable_P_Adjusted <- NA_real_
  if (any(ok)) {
    out$Min_Attainable_P_Adjusted[ok] <- stats::p.adjust(out$Min_Attainable_P[ok], method = "holm")
  }
  out <- out[c(setdiff(names(out), c("Exact", "Note")), "Exact", "Note")]
  rownames(out) <- NULL

  if (length(failed)) {
    warning("The randomisation test of an arm against ", reference_group,
            " could not be run (", paste(failed, collapse = "; "), ").", call. = FALSE)
  }
  floor_arms <- out$Treatment[ok & out$Min_Attainable_P > 0.05]
  if (length(floor_arms)) {
    warning(sprintf(paste0(
      "Against %s, %s cannot reach p < 0.05 at the %s level: two arms of these sizes ",
      "allow too few distinct relabellings. See Min_Attainable_P in $by_arm."),
      reference_group, paste(floor_arms, collapse = ", "), unit), call. = FALSE)
  }
  adj_floor <- ok & out$Min_Attainable_P <= 0.05 & out$Min_Attainable_P_Adjusted > 0.05
  if (any(adj_floor)) {
    out$Note[adj_floor] <- ifelse(nzchar(out$Note[adj_floor]),
      paste0(out$Note[adj_floor], "; "), "")
    out$Note[adj_floor] <- paste0(out$Note[adj_floor],
      "p < 0.05 cannot be reached after Holm's correction")
    warning(sprintf(paste0(
      "Against %s, %s cannot reach p < 0.05 after Holm's correction over the %d arms ",
      "(smallest adjusted p %s): each arm against the reference needs more %ss. At the ",
      "cage level, 5 or more cages per arm. See Min_Attainable_P_Adjusted in $by_arm."),
      reference_group, paste(out$Treatment[adj_floor], collapse = ", "), sum(ok),
      format(signif(min(out$Min_Attainable_P_Adjusted[adj_floor]), 2)), unit), call. = FALSE)
  }
  out
}

#' The randomisation test as one table -- CODE_REVIEW.md R24.2
#'
#' The overall test, then each arm against the reference: the dashboard's
#' download and report.
#'
#' @param pt A [trajectory_permutation_test()] result.
#' @return A data frame, or NULL without a result.
#' @noRd
#' @keywords internal
me_perm_table <- function(pt) {
  if (is.null(pt) || !is.numeric(pt$p_value)) return(NULL)
  out <- data.frame(
    Comparison = "All arms: does any arm grow differently?",
    Unit = pt$unit %||% NA_character_, N_Units = as.integer(pt$n_units %||% NA),
    Statistic = pt$observed_statistic %||% NA_real_, P_Value = pt$p_value,
    P_Adjusted = NA_real_,
    Min_Attainable_P = pt$min_attainable_p %||% NA_real_,
    Min_Attainable_P_Adjusted = NA_real_, Exact = isTRUE(pt$exhaustive),
    Note = "", stringsAsFactors = FALSE)
  ba <- pt$by_arm
  if (is.data.frame(ba) && nrow(ba)) {
    out <- rbind(out, data.frame(
      Comparison = paste(ba$Treatment, "vs", ba$Reference),
      Unit = out$Unit, N_Units = ba$N_Arm + ba$N_Reference, Statistic = ba$Statistic,
      P_Value = ba$P_Value, P_Adjusted = ba$P_Adjusted,
      Min_Attainable_P = ba$Min_Attainable_P,
      Min_Attainable_P_Adjusted = ba$Min_Attainable_P_Adjusted %||% NA_real_,
      Exact = ba$Exact, Note = ba$Note,
      stringsAsFactors = FALSE))
  }
  out
}


#' Set a seed for the rest of the calling function, then put the RNG back
#'
#' CODE_REVIEW.md R25.45 (review 3.3): three seeded paths saved the caller's
#' `.Random.seed` and put it back only when there had been one, so a session
#' that had not used random numbers yet was left with the fixed state, and its
#' next `runif(1)` was the same in every session. Here a state that did not
#' exist is removed again, as `me_with_seed()` does for one expression.
#' @param seed An integer seed, or NULL for no change.
#' @param frame The function whose exit restores the state.
#' @noRd
#' @keywords internal
me_local_seed <- function(seed, frame = parent.frame()) {
  if (is.null(seed)) return(invisible(NULL))
  had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  restore <- function() {
    if (had) {
      assign(".Random.seed", old, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }
  do.call(base::on.exit, list(as.call(list(restore)), TRUE, FALSE), envir = frame)
  me_set_seed(seed)
  invisible(NULL)
}
