# Copyright (c) 2026 mouseExperiment Contributors
# Licensed under the MIT License - see LICENSE file

# Comparison family + multiplicity adjustment, shared by every model path.
#
# CODE_REVIEW.md R3.1 / G.1 — `p_adjust_method` was documented with
# "bonferroni" as the default but reached only the AUC path. The lme4 path
# passed a custom contrast list to emmeans::contrast(), for which emmeans
# defaults to adjust = "none"; the GAM path hardcoded trt.vs.ctrl with by-day
# Dunnett. So the default model path reported unadjusted p-values while the
# signature promised Bonferroni, and the three paths adjusted over three
# different families.
#
# The maintainer's decision (G.1) is that users define the comparison of
# interest. These helpers make the family an explicit argument, tie the
# adjustment to exactly the set of comparisons returned, and record both in the
# result so the output is self-describing.

#' Valid comparison families
#' @noRd
#' @keywords internal
ME_COMPARISON_FAMILIES <- c("vs_reference", "all_pairs", "custom")

#' Valid multiplicity adjustments
#' @noRd
#' @keywords internal
ME_P_ADJUST_METHODS <- c("bonferroni", "holm", "fdr", "dunnett", "tukey", "none")

#' The default multiplicity adjustment
#'
#' One rule for every analysis (decided 2026-12-04, Round 25 proposals). The
#' defaults were Dunnett (Tumor Growth in the dashboard), Bonferroni
#' (`tumor_growth_statistics()`, Cox, body weight) and Holm (growth delay,
#' AFT). Comparisons from one fitted model use the adjustment that allows for
#' their correlation: Dunnett for each arm against the reference, Tukey for all
#' pairs. Everything else uses Holm. Bonferroni is never the default: Holm
#' rejects everything it rejects, and more.
#' @param comparison_family The comparison family.
#' @param joint TRUE when the comparisons come from one fitted model whose
#'   joint covariance the adjustment can use.
#' @return An adjustment code.
#' @noRd
#' @keywords internal
me_default_p_adjust <- function(comparison_family, joint = TRUE) {
  if (isTRUE(joint) && identical(comparison_family, "vs_reference")) return("dunnett")
  if (isTRUE(joint) && identical(comparison_family, "all_pairs")) return("tukey")
  "holm"
}

#' Validate a comparison family / adjustment pairing and resolve the emmeans code
#'
#' Some adjustments are only meaningful for a particular family: Dunnett's
#' procedure is defined for many-to-one comparisons against a control, and
#' Tukey's HSD for the complete set of pairwise comparisons. Applying either to
#' the other family gives a correction calibrated for the wrong number of
#' comparisons and the wrong correlation structure, so mismatches are rejected
#' rather than silently substituted.
#'
#' Note on Dunnett: emmeans does not recognise `adjust = "dunnett"` and silently
#' downgrades it to `"dunnettx"`, its fast approximation. The exact procedure is
#' `"mvt"` (multivariate-t), which is affordable at the group counts used in
#' these studies, so `"dunnett"` maps to `"mvt"` here.
#'
#' @param comparison_family One of `ME_COMPARISON_FAMILIES`.
#' @param p_adjust_method One of `ME_P_ADJUST_METHODS`.
#' @param custom_contrasts Named list of coefficient vectors, or NULL.
#' @param supports_joint Logical. TRUE for paths where the comparisons come from
#'   a single fitted model (lme4) and so admit Tukey / Dunnett. FALSE for
#'   the AUC path, whose comparisons are independent Welch t-tests with no
#'   common error term or joint covariance — Tukey and Dunnett are undefined
#'   there.
#' @return A list with `family`, `p_adjust_method`, `emmeans_adjust` (the code
#'   to hand emmeans), and `padjust_method` (the code for `stats::p.adjust`,
#'   NA when the adjustment is applied by emmeans itself).
#' @noRd
#' @keywords internal
resolve_comparison_spec <- function(comparison_family,
                                    p_adjust_method,
                                    custom_contrasts = NULL,
                                    supports_joint = TRUE) {
  comparison_family <- match.arg(comparison_family, ME_COMPARISON_FAMILIES)
  p_adjust_method   <- match.arg(p_adjust_method,   ME_P_ADJUST_METHODS)

  if (comparison_family == "custom") {
    if (is.null(custom_contrasts) || !is.list(custom_contrasts) ||
        length(custom_contrasts) == 0L) {
      stop("comparison_family = 'custom' requires `custom_contrasts`: a named ",
           "list of contrast coefficient vectors, one per comparison.",
           call. = FALSE)
    }
    if (is.null(names(custom_contrasts)) || any(!nzchar(names(custom_contrasts)))) {
      stop("`custom_contrasts` must be a *named* list; the names label the ",
           "comparisons in the output.", call. = FALSE)
    }
  }

  if (p_adjust_method == "dunnett" && comparison_family != "vs_reference") {
    stop("p_adjust_method = 'dunnett' is only defined for ",
         "comparison_family = 'vs_reference' (many-to-one against a control). ",
         "Got comparison_family = '", comparison_family, "'.", call. = FALSE)
  }
  if (p_adjust_method == "tukey" && comparison_family != "all_pairs") {
    stop("p_adjust_method = 'tukey' is only defined for ",
         "comparison_family = 'all_pairs' (Tukey's HSD covers the complete ",
         "set of pairwise comparisons). Got comparison_family = '",
         comparison_family, "'.", call. = FALSE)
  }

  if (!supports_joint && p_adjust_method %in% c("dunnett", "tukey")) {
    # R25.45 (review 9): the AUC path has not used Welch t-tests since R20.4.
    stop("p_adjust_method = '", p_adjust_method, "' is not available for the AUC ",
         "path, which compares arms by the ratio of their areas, from draws of the ",
         "endpoint model; Tukey and Dunnett are not implemented there. Use ",
         "'bonferroni', 'holm', 'fdr', or 'none'.", call. = FALSE)
  }

  # emmeans applies tukey / mvt itself using the joint covariance; the p-value
  # family methods can be handed to it directly too, so let emmeans own all of
  # them on the model paths for a single code path.
  emmeans_adjust <- switch(p_adjust_method,
    dunnett = "mvt",       # exact; emmeans silently downgrades "dunnett"
    tukey   = "tukey",
    fdr     = "fdr",
    p_adjust_method
  )

  list(
    family          = comparison_family,
    p_adjust_method = p_adjust_method,
    emmeans_adjust  = emmeans_adjust,
    padjust_method  = if (p_adjust_method %in% c("dunnett", "tukey")) {
      NA_character_
    } else {
      p_adjust_method
    }
  )
}

#' Build the requested contrasts from an emmeans object
#'
#' @param emm An `emmGrid`.
#' @param spec Output of `resolve_comparison_spec()`.
#' @param reference_group Reference level name (used by `vs_reference`).
#' @param custom_contrasts Named list of coefficient vectors (used by `custom`).
#' @return An emmeans contrast object, or NULL if it could not be built.
#' @noRd
#' @keywords internal
build_requested_contrasts <- function(emm, spec, reference_group = NULL,
                                      custom_contrasts = NULL) {
  lv <- tryCatch(levels(emm)[[1]], error = function(e) NULL)

  tryCatch(
    switch(spec$family,
      vs_reference = {
        ref_idx <- if (!is.null(reference_group) && !is.null(lv)) {
          which(lv == reference_group)
        } else 1L
        if (length(ref_idx) != 1L) ref_idx <- 1L
        emmeans::contrast(emm, method = "trt.vs.ctrl", ref = ref_idx,
                          adjust = spec$emmeans_adjust)
      },
      all_pairs = emmeans::contrast(emm, method = "pairwise",
                                    adjust = spec$emmeans_adjust),
      custom    = emmeans::contrast(emm, method = custom_contrasts,
                                    adjust = spec$emmeans_adjust)
    ),
    error = function(e) {
      warning("Could not build '", spec$family, "' contrasts: ",
              conditionMessage(e), call. = FALSE)
      NULL
    }
  )
}

#' Contrast summaries under a fixed seed -- CODE_REVIEW.md R20.59
#'
#' Dunnett, the dashboard's default, is emmeans' "mvt" adjustment, which
#' integrates the multivariate t by Monte Carlo (mvtnorm). Every summary() gave
#' slightly different p-values (0.000413, 0.000402, 0.000337 on three calls of
#' the same contrast), an adjusted p could fall below the raw one, and each
#' call advanced the caller's random number stream. Summaries now run under a
#' fixed seed, and the caller's stream is restored afterwards.
#'
#' @param x An emmGrid of contrasts.
#' @param ... Passed to `summary()`.
#' @noRd
#' @keywords internal
me_contrast_summary <- function(x, ...) me_with_seed(20260930L, summary(x, ...))

# me_with_seed() is in utils_endpoint.R (R22.10: it was defined in both files).

#' Pairwise contrast table for the body-weight models
#'
#' CODE_REVIEW.md R3.12 — `analyze_body_weight()` returned group marginal means
#' and nothing inferential. Produces the same shape as the tumour-growth
#' pairwise table so downstream renderers are shared.
#'
#' @param emm_obj An `emmGrid` over Treatment.
#' @param spec Output of `resolve_comparison_spec()`.
#' @param reference_group Reference level name.
#' @param custom_contrasts Named list of coefficient vectors, or NULL.
#' @return A data frame, or NULL when contrasts could not be built.
#' @noRd
#' @keywords internal
bw_pairwise_table <- function(emm_obj, spec, reference_group = NULL,
                              custom_contrasts = NULL) {
  pc <- build_requested_contrasts(emm_obj, spec,
                                  reference_group  = reference_group,
                                  custom_contrasts = custom_contrasts)
  if (is.null(pc)) return(NULL)

  df <- tryCatch(as.data.frame(me_contrast_summary(pc, infer = c(TRUE, TRUE))),
                 error = function(e) as.data.frame(me_contrast_summary(pc)))
  if ("p.value" %in% names(df)) names(df)[names(df) == "p.value"] <- "p_value"
  df$P_Adjust_Method   <- spec$p_adjust_method
  df$Comparison_Family <- spec$family
  df
}

#' Normalise a pairwise-comparison table to a common contract
#'
#' CODE_REVIEW.md R14.4 / R14.6. The three frequentist model paths returned
#' `pairwise_comparisons` in three different shapes:
#'
#' \itemize{
#'   \item `lme4` returned a raw `emmGrid` — not a data frame at all;
#'   \item `gam` returned `summary_emm`/`data.frame` with `p_value`;
#'   \item `auc` returned a plain `data.frame` with `comparison` rather than
#'     `contrast`, and both `p_value` and `p_adjusted`.
#' }
#'
#' Two consequences were live rather than theoretical. `comparisons_title()`
#' guards with `is.data.frame()` before reading `Adjust_Scope`, so on the default
#' `lme4` path the adjustment scope was silently dropped from the table header.
#' And worse (R14.6): the same name `p_value` held the **adjusted** p-value on the
#' GAM path and the **raw** one on the AUC path, so a consumer sniffing for it got
#' different quantities depending on which model the user had picked.
#'
#' Rather than rename columns and break existing consumers, this adds an explicit
#' pair — `P_Value_Adjusted` and `P_Value_Raw` — so a consumer never has to infer
#' which it is holding. Same approach as B7.1: declare, do not rename.
#'
#' @param x An `emmGrid` or data frame of contrasts.
#' @param comparison_spec Result of `resolve_comparison_spec()`, for provenance.
#' @param adjusted_col Name of the column holding multiplicity-adjusted p-values.
#' @param raw_col Name of the column holding unadjusted p-values, if the path
#'   reports one separately.
#' @param adjust_scope Human-readable description of the set the correction was
#'   applied over.
#' @return A data frame. Original columns are preserved.
#' @noRd
#' @keywords internal
me_pairwise_frame <- function(x, comparison_spec = NULL,
                              adjusted_col = NULL, raw_col = NULL,
                              adjust_scope = NULL) {
  if (is.null(x)) return(NULL)
  ci_msg <- NULL
  df <- tryCatch(
    if (is.data.frame(x)) {
      as.data.frame(x)
    } else {
      # R20.85: with intervals, which emmeans adjusts to match the p-values
      # (Dunnett/mvt, Tukey, Bonferroni; Bonferroni-level for Holm and BH).
      s <- tryCatch(me_contrast_summary(x, infer = c(TRUE, TRUE)),
                    error = function(e) me_contrast_summary(x))
      ci_msg <- attr(s, "mesg")
      out <- as.data.frame(s)
      # R20.59: the unadjusted p alongside, and an adjusted p never below it
      # (Monte Carlo error in the mvt integration could put it there).
      raw <- tryCatch(as.data.frame(me_contrast_summary(x, adjust = "none"))$p.value,
                      error = function(e) NULL)
      if (length(raw) == nrow(out) && "p.value" %in% names(out)) {
        out$P_Value_Raw <- raw
        out$p.value <- pmax(out$p.value, raw)
      }
      out
    },
    error = function(e) NULL)
  if (is.null(df) || !nrow(df)) return(df)

  if (!is.data.frame(x) && !"CI_Adjusted_Lower" %in% names(df)) {
    lim <- me_emm_limits(df)
    if (!all(is.na(lim$lower))) {
      df$CI_Adjusted_Lower <- lim$lower
      df$CI_Adjusted_Upper <- lim$upper
      adj <- grep("^Conf-level adjustment: ", ci_msg, value = TRUE)
      df$CI_Adjustment <- if (length(adj)) {
        sub("^Conf-level adjustment: ", "", adj[1])
      } else "none (95% per comparison)"
    }
  }

  # Canonical contrast label. The AUC path calls it `comparison`.
  if (!"contrast" %in% names(df)) {
    src <- intersect(c("comparison", "Comparison", "Contrast"), names(df))[1]
    if (!is.na(src)) df$contrast <- as.character(df[[src]])
  }

  # Canonical p-values, each unambiguous about what it is.
  if (!is.null(adjusted_col) && adjusted_col %in% names(df)) {
    df$P_Value_Adjusted <- suppressWarnings(as.numeric(df[[adjusted_col]]))
  }
  if (!is.null(raw_col) && raw_col %in% names(df)) {
    df$P_Value_Raw <- suppressWarnings(as.numeric(df[[raw_col]]))
  }

  if (!is.null(comparison_spec)) {
    if (!"Comparison_Family" %in% names(df)) {
      df$Comparison_Family <- comparison_spec$family
    }
    if (!"P_Adjust_Method" %in% names(df)) {
      df$P_Adjust_Method <- comparison_spec$p_adjust_method
    }
  }
  if (!"Adjust_Scope" %in% names(df) && !is.null(adjust_scope)) {
    df$Adjust_Scope <- adjust_scope
  }
  df
}

#' The interval level that matches a p-value adjustment -- CODE_REVIEW.md R20.85
#'
#' For the AUC path's draws-based comparisons. Bonferroni and Holm get
#' Bonferroni-level intervals, as emmeans gives on the model paths; BH and
#' none have no simultaneous interval.
#'
#' @param padjust_method A `stats::p.adjust` method.
#' @param m Number of comparisons.
#' @return `list(level, label)`.
#' @noRd
#' @keywords internal
me_auc_ci_adjustment <- function(padjust_method, m) {
  m <- max(1L, as.integer(m))
  if (identical(padjust_method, "bonferroni") || identical(padjust_method, "holm")) {
    list(level = 1 - 0.05 / m,
         label = sprintf("bonferroni method for %d estimates", m))
  } else {
    list(level = 0.95,
         label = if (identical(padjust_method, "none") || is.na(padjust_method)) {
           "none (95% per comparison)"
         } else {
           sprintf("none: %s has no simultaneous interval (95%% per comparison)",
                   padjust_method)
         })
  }
}

# emmeans names its interval columns lower.CL/upper.CL with finite degrees of
# freedom, asymp.LCL/asymp.UCL once the data pass lmerTest.limit (3,000 rows)
# and asymptotic df are used, and lower.HPD/upper.HPD for Bayesian fits.
# Reading only lower.CL made the default path fail above 3,000 rows (R20.25).
me_emm_limits <- function(s) {
  s  <- as.data.frame(s)
  lo <- intersect(c("lower.CL", "asymp.LCL", "lower.HPD"), names(s))[1]
  hi <- intersect(c("upper.CL", "asymp.UCL", "upper.HPD"), names(s))[1]
  na <- rep(NA_real_, nrow(s))
  list(lower = if (is.na(lo)) na else s[[lo]], upper = if (is.na(hi)) na else s[[hi]],
       columns = c(lo, hi))
}
