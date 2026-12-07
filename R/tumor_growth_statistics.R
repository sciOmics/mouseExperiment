# Copyright (c) 2026 mouseExperiment Contributors
# Licensed under the MIT License - see LICENSE file

#' Compute per-subject growth rates
#'
#' @param auc_df Untransformed data frame
#' @param treatment_column Column name for treatment groups
#' @param id_column Column name for subject IDs
#' @param cage_column Column name for cage identifiers
#' @param time_column Column name for time points
#' @param volume_column Column name for tumor volume
#' @return Data frame of growth rates or NULL on error
#' @noRd
#' @keywords internal
tgs_compute_growth_rates <- function(auc_df, treatment_column, id_column,
                                     cage_column, time_column, volume_column,
                                     zero_floor = 2) {
  tryCatch({
    # Calculate growth rates for each subject
    # Use auc_df (untransformed volumes) so growth rates are not double-transformed
    # CODE_REVIEW.md R3.24 — split() on a list of factors allocates one element
    # per *combination of levels*, not per observed combination: 6 treatments x
    # 60 IDs x 12 cages is 4,320 elements of which ~60 are non-empty. Split on
    # the composite key instead.
    split_auc <- split(
      auc_df,
      make_mouse_key(auc_df[[treatment_column]],
                     auc_df[[id_column]],
                     auc_df[[cage_column]]),
      drop = TRUE
    )
    growth_rates_list <- lapply(split_auc, function(subject_data) {
      if (nrow(subject_data) >= 3) {
        # Sort by time
        subject_data <- subject_data[order(subject_data[[time_column]]), ]
        
        # Calculate log volume from original (untransformed) data.
        # CODE_REVIEW.md R3.20 — same all-non-positive guard as the main path;
        # a subject with no positive volumes is skipped rather than producing
        # log(Inf).
        raw_vol       <- subject_data[[volume_column]]
        positive_vals <- raw_vol[is.finite(raw_vol) & raw_vol > 0]
        if (length(positive_vals) == 0L) return(NULL)
        # R20.32: the fixed zero floor, not half this animal's smallest volume.
        raw_vol[is.finite(raw_vol) & raw_vol <= 0] <- zero_floor
        log_volume <- log(raw_vol)
        
        # Fit linear model
        model <- stats::lm(log_volume ~ subject_data[[time_column]])
        growth_rate <- unname(stats::coef(model)[2])
        ci <- tryCatch(unname(stats::confint(model, level = 0.95)[2, ]), error = function(e) c(NA_real_, NA_real_))

        # Return data frame with results including cage information
        data.frame(
          Treatment          = unique(subject_data[[treatment_column]]),
          ID                 = unique(subject_data[[id_column]]),
          Cage               = unique(subject_data[[cage_column]]),
          growth_rate        = growth_rate,
          growth_rate_lower  = ci[1],
          growth_rate_upper  = ci[2],
          R_squared          = round(summary(model)$r.squared, 4)
        )
      } else {
        NULL
      }
    })
    
    # Combine results. The rows are named by split()'s animal keys
    # ("Vehicle|||3|||C1"), which the dashboard showed; the animal is in the
    # Treatment, ID and Cage columns.
    out <- do.call(rbind, growth_rates_list)
    if (!is.null(out)) rownames(out) <- NULL
    out
  }, error = function(e) {
    warning("Error calculating growth rates: ", e$message)
    NULL
  })
}

#' Analyse cage effects and collinearity with treatment
#'
#' @param analysis_df Transformed analysis data frame
#' @param cage_column Column name for cage identifiers
#' @param treatment_column Column name for treatment groups
#' @param volume_column Column name for tumor volume
#' @return List with an effects component
#' @noRd
#' @keywords internal
tgs_compute_cage_effects <- function(analysis_df, cage_column, treatment_column,
                                     volume_column) {
  # Cage effect analysis
  cage_analysis <- list()

  # A chi-square "collinearity test" of cage against treatment stood here.
  # It counted measurement rows as independent, so its p-value meant nothing,
  # and nothing had read it since R3.17 made classify_cage_structure() decide
  # the cage handling. Its "Chi-squared approximation may be incorrect" warning
  # reached dashboard users on every run once warnings were surfaced
  # (dashboard R20.D34). The design structure is cage_analysis$structure.
  
  # Calculate cage-level effects
  cage_effects <- tryCatch({
    # Split data by cage and treatment
    split_data <- split(analysis_df, list(analysis_df[[cage_column]], analysis_df[[treatment_column]]))
    
    # Calculate statistics for each group
    cage_effects_list <- lapply(split_data, function(group_data) {
      if (nrow(group_data) > 0) {
        # Only create entries for non-empty groups
        data.frame(
          Cage = unique(group_data[[cage_column]]),
          Treatment = unique(group_data[[treatment_column]]),
          mean_volume = mean(group_data[[volume_column]], na.rm = TRUE),
          sd_volume = stats::sd(group_data[[volume_column]], na.rm = TRUE),
          n = sum(is.finite(as.numeric(group_data[[volume_column]])))  # R20.57
        )
      } else {
        # Skip empty groups
        NULL
      }
    })
    
    # Filter out NULL results and combine
    cage_effects_list <- cage_effects_list[!sapply(cage_effects_list, is.null)]
    if (length(cage_effects_list) > 0) {
      out <- do.call(rbind, cage_effects_list)
      rownames(out) <- NULL   # "C07.Drug_A High": the Cage and Treatment columns say it
      out
    } else {
      NULL
    }
  }, error = function(e) {
    warning("Error calculating cage effects: ", e$message)
    NULL
  })
  
  cage_analysis$effects <- cage_effects
  cage_analysis
}

#' The tumour-growth ANOVA, growth rate first -- CODE_REVIEW.md R20.31
#'
#' With `Volume ~ Day * Treatment`, treatment coding and an uncentred Day, the
#' Type III "Treatment" row tested the arms' difference at day 0, so its
#' p-value depended on where time was counted from (0.970 from randomisation,
#' 0.138 from implantation, same data). Decided 2026-10-09: the growth-rate
#' test (Treatment x Day) is the headline; "Treatment" compares the arms at the
#' mean study day, the day the adjusted means are reported at; "Day" is the
#' average growth rate across arms. Each is a linear hypothesis on the fitted
#' model, so the result does not depend on the parameterisation or on the
#' random-effects structure. Other terms (cage, necrosis) keep their rows.
#'
#' @return A data frame with `NumDF`, `DenDF` (NA for Wald tests), `F value`
#'   (or `Chisq`), `Pr(>F)` (or `Pr(>Chisq)`) and a `Tests` column, or NULL.
#' @noRd
#' @keywords internal
tgs_growth_first_anova <- function(model, time_column, treatment_column, centre_day,
                                   other_rows = NULL, satterthwaite = TRUE) {
  beta <- if (inherits(model, "merMod")) lme4::fixef(model) else stats::coef(model)
  mm <- stats::model.matrix(model)
  labels <- attr(stats::terms(model), "term.labels")
  asg <- attr(mm, "assign")
  term_cols <- function(lab) which(asg == match(lab, labels))
  tx_lab  <- labels[labels %in% c(treatment_column, paste0("`", treatment_column, "`"))]
  int_lab <- labels[grepl(":", labels, fixed = TRUE) &
                      vapply(strsplit(labels, ":", fixed = TRUE), function(p)
                        setequal(gsub("`", "", p), c(time_column, treatment_column)), logical(1))]
  day_lab <- labels[gsub("`", "", labels) == time_column]
  if (length(tx_lab) != 1L || length(int_lab) != 1L || length(day_lab) != 1L) return(NULL)
  tx  <- term_cols(tx_lab); int <- term_cols(int_lab); day <- term_cols(day_lab)
  if (length(tx) != length(int) || !length(tx)) return(NULL)
  k <- length(tx) + 1L
  L_of <- function(rows) {
    L <- matrix(0, nrow = length(rows), ncol = length(beta), dimnames = list(NULL, names(beta)))
    for (i in seq_along(rows)) L[i, names(rows[[i]])] <- rows[[i]]
    L
  }
  nm <- names(beta)
  hyp <- list(
    interaction = L_of(lapply(seq_along(int), function(j) stats::setNames(1, nm[int[j]]))),
    treatment   = L_of(lapply(seq_along(tx), function(j)
                    stats::setNames(c(1, centre_day), nm[c(tx[j], int[j])]))),
    day         = L_of(list(stats::setNames(c(1, rep(1 / k, length(int))), nm[c(day, int)])))
  )
  test <- function(L) {
    if (satterthwaite && inherits(model, "lmerMod")) {
      r <- tryCatch(lmerTest::contest(lmerTest::as_lmerModLmerTest(model), L,
                                      joint = TRUE, ddf = "Satterthwaite"),
                    error = function(e) NULL)
      if (!is.null(r)) return(data.frame(NumDF = r$NumDF, DenDF = r$DenDF,
                                         `F value` = r$`F value`, `Pr(>F)` = r$`Pr(>F)`,
                                         check.names = FALSE))
    }
    V <- as.matrix(stats::vcov(model)); b <- L %*% beta
    chi <- as.numeric(t(b) %*% solve(L %*% V %*% t(L), b))
    if (inherits(model, "lm") && !inherits(model, "merMod")) {
      q <- nrow(L); dfr <- stats::df.residual(model)
      return(data.frame(NumDF = q, DenDF = dfr, `F value` = chi / q,
                        `Pr(>F)` = stats::pf(chi / q, q, dfr, lower.tail = FALSE),
                        check.names = FALSE))
    }
    data.frame(NumDF = nrow(L), DenDF = NA_real_, `F value` = chi / nrow(L),
               `Pr(>F)` = stats::pchisq(chi, nrow(L), lower.tail = FALSE), check.names = FALSE)
  }
  day_txt <- format(round(centre_day, 1), nsmall = 0)
  out <- rbind(test(hyp$interaction), test(hyp$treatment), test(hyp$day))
  rownames(out) <- c(paste0(treatment_column, ":", time_column),
                     paste0(treatment_column, " (at day ", day_txt, ")"),
                     paste0(time_column, " (average over arms)"))
  out$Tests <- c("Do growth rates differ between arms?",
                 paste0("Do the arms differ at the mean study day (day ", day_txt, ")?"),
                 "Is there growth, on average across arms?")
  if (!is.null(other_rows) && nrow(other_rows)) {
    keep <- setdiff(rownames(other_rows),
                    c(gsub("`", "", c(tx_lab, int_lab, day_lab)), tx_lab, int_lab, day_lab,
                      paste0(time_column, ":", treatment_column), "(Intercept)"))
    if (length(keep)) {
      extra <- as.data.frame(other_rows)[keep, intersect(names(out), names(other_rows)), drop = FALSE]
      for (cn in setdiff(names(out), names(extra))) extra[[cn]] <- NA
      extra$Tests <- "Adjustment term"
      out <- rbind(out, extra[, names(out)])
    }
  }
  attr(out, "centre_day") <- centre_day
  out
}

#' Fit lme4 mixed-effects model using caller-specified structure
#'
#' @param analysis_df Transformed analysis data frame
#' @param volume_column Column name for tumor volume
#' @param time_column Column name for time points
#' @param treatment_column Column name for treatment groups
#' @param id_column Column name for subject IDs
#' @param cage_column Column name for cage identifiers
#' @param random_effects_specification One of "intercept_only", "slope", "none"
#' @param cage_handling Output of \code{resolve_cage_handling()}: a list with
#'   \code{fixed} / \code{random} logicals and a \code{reason} string.
#' @param verbose Print progress messages
#' @return List with model, model_selection, and best_model
#' @noRd
#' @keywords internal
tgs_fit_lme4_models <- function(analysis_df, volume_column, time_column,
                                treatment_column, id_column, cage_column,
                                random_effects_specification,
                                cage_handling,
                                verbose,
                                include_necrotic_covariate = FALSE) {
  bt <- function(x) paste0("`", x, "`")

  # Linear time term: (transformed) volume is linear in time within each arm.
  time_term <- bt(time_column)

  # CODE_REVIEW.md R3.17 — cage placement is decided by resolve_cage_handling()
  # from the design structure, not by a chi-square p-value here.
  include_cage_fixed  <- isTRUE(cage_handling$fixed)
  include_cage_random <- isTRUE(cage_handling$random)

  # Build fixed-effects string
  fixed_part <- paste(
    bt(volume_column), "~", time_term, "*", bt(treatment_column)
  )
  if (include_cage_fixed) {
    fixed_part <- paste(fixed_part, "+", bt(cage_column))
  }
  if (isTRUE(include_necrotic_covariate)) {
    fixed_part <- paste(fixed_part, "+ necrotic_cov_flag")
  }

  if (isTRUE(verbose)) {
    message("Random effects specification: ", random_effects_specification)
    message("Cage in fixed effects: ", include_cage_fixed)
    message("Cage as random effect: ", include_cage_random)
  }

  # No random effects — use lm()
  if (random_effects_specification == "none") {
    if (include_cage_random) {
      warning(
        "A cage random intercept was selected (", cage_handling$reason,
        ") but random_effects_specification = 'none' removes all random ",
        "effects; the cage term is dropped. Standard errors will not account ",
        "for cage-level clustering.", call. = FALSE
      )
    }
    model <- tryCatch(
      stats::lm(stats::as.formula(fixed_part), data = analysis_df),
      error = function(e) {
        warning("lm() failed (", e$message, "). Falling back to intercept-only lmer.")
        lme4::lmer(
          stats::as.formula(
            paste(fixed_part, "+ (1|", bt(id_column), ")")
          ),
          data = analysis_df,
          control = lme4::lmerControl(
            check.nobs.vs.nlev = "ignore",
            check.nobs.vs.nRE  = "ignore"
          )
        )
      }
    )
    model_selection <- list(
      aic = stats::AIC(model),
      bic = stats::BIC(model),
      selected_model = "none"
    )
    return(list(model = model, model_selection = model_selection,
                best_model = "none"))
  }

  # CODE_REVIEW.md R20.5 / R20-K -- random slopes by default. With a random
  # intercept only, between-animal differences in growth rate land in the
  # residual and the Treatment x Day test rejected a true null in 73 % of
  # studies. The requested structure is tried first; a fit that errors or
  # fails to converge falls back to uncorrelated slopes and then to a random
  # intercept, with a warning. Singular fits are kept: a slope variance
  # estimated near zero is benign.
  re_terms <- c(
    slope              = paste0("(", bt(time_column), " | ", bt(id_column), ")"),
    slope_uncorrelated = paste0("(", bt(time_column), " || ", bt(id_column), ")"),
    intercept_only     = paste0("(1 | ", bt(id_column), ")")
  )
  tries <- names(re_terms)[match(random_effects_specification, names(re_terms)):
                             length(re_terms)]
  cage_re <- if (include_cage_random) paste0(" + (1 | ", bt(cage_column), ")") else ""
  # R25.17: the cage's own growth rate, uncorrelated with its intercept.
  if (include_cage_random && isTRUE(cage_handling$growth_rates))
    cage_re <- paste0(cage_re, " + (0 + ", time_term, " | ", bt(cage_column), ")")
  ctrl <- lme4::lmerControl(check.nobs.vs.nlev = "ignore",
                            check.nobs.vs.nRE  = "ignore")

  model <- NULL; used <- NA_character_; failures <- character(0)
  for (nm in tries) {
    msgs <- character(0)
    f_nm <- stats::as.formula(paste(fixed_part, "+", re_terms[[nm]], cage_re))
    # R20-W: correlated slopes start from a fit on time centred at the mean
    # day, mapped back; the model and its estimates are those of f_nm.
    start_theta <- if (nm == "slope") {
      me_centred_start(f_nm, analysis_df, time_column, id_column,
                       shift = mean(analysis_df[[time_column]], na.rm = TRUE), control = ctrl)
    }
    fit <- tryCatch(
      withCallingHandlers(
        lme4::lmer(f_nm, data = analysis_df, control = ctrl,
                   start = if (!is.null(start_theta)) list(theta = start_theta)),
        warning = function(w) {
          msgs <<- c(msgs, conditionMessage(w))
          invokeRestart("muffleWarning")
        },
        message = function(m) {
          if (grepl("boundary|singular", conditionMessage(m)) && isTRUE(verbose)) {
            message("Note: model has singular fit (random-effect variance near zero)")
          }
          invokeRestart("muffleMessage")
        }),
      error = function(e) {
        msgs <<- c(msgs, conditionMessage(e))
        NULL
      })
    # R20-T: a failed gradient check is retried from the estimates before
    # the structure is given up.
    rs <- me_lmer_restart(fit, msgs)
    fit <- rs$fit; msgs <- rs$msgs
    if (!is.null(rs$note) && isTRUE(verbose)) message(rs$note)
    converged <- !is.null(fit) &&
      !any(grepl("failed to converge|unable to evaluate|unidentifiable|degenerate",
                 msgs, ignore.case = TRUE))
    if (converged) {
      model <- fit; used <- nm
      break
    }
    failures <- c(failures, sprintf("%s: %s", nm,
                                    if (length(msgs)) msgs[1L] else "failed"))
  }
  if (is.null(model)) {
    stop("The mixed model could not be fitted with any random-effects ",
         "structure (", paste(failures, collapse = "; "), ").", call. = FALSE)
  }
  labels <- c(slope = "correlated random slopes",
              slope_uncorrelated = "uncorrelated random slopes",
              intercept_only = "a random intercept only")
  if (used != random_effects_specification) {
    warning("The ", labels[[random_effects_specification]], " model could not be ",
            "fitted (", failures[1L], "); the analysis uses ", labels[[used]],
            " instead.",
            if (used == "intercept_only") paste(
              " This assumes all animals in an arm grow at the same rate, which",
              "makes the Treatment x Day test anti-conservative when they do not.")
            else "",
            call. = FALSE)
  }

  model_selection <- list(
    aic = stats::AIC(model),
    bic = stats::BIC(model),
    selected_model = used
  )

  list(model = model, model_selection = model_selection,
       best_model = used, requested = random_effects_specification,
       fallback = failures)
}

#' Compute descriptive summary statistics by treatment and time
#'
#' @param analysis_df The data before any transform (R20.57)
#' @param treatment_column Column name for treatment groups
#' @param time_column Column name for time points
#' @param volume_column Column name for tumor volume
#' @param zero_floor With a log transform, the zero floor; adds the geometric
#'   mean. `NULL` otherwise.
#' @return Data frame of summary statistics or NULL on error
#' @noRd
#' @keywords internal
tgs_compute_summary <- function(analysis_df, treatment_column, time_column,
                                volume_column, zero_floor = NULL) {
  # CODE_REVIEW.md R20.57: callers pass the data before any transform, so the
  # summary is on the volume scale. It was the log scale labelled as volume
  # (6.97 shown for 1,456 mm3), and n counted rows with no volume, which
  # shrank the SEM. With a log transform the geometric mean, the model's
  # scale back-transformed, is added, zeros taken at the floor.
  tryCatch({
    split_data <- split(analysis_df, list(analysis_df[[treatment_column]],
                                          analysis_df[[time_column]]), drop = TRUE)
    summary_list <- lapply(split_data, function(group_data) {
      v <- as.numeric(group_data[[volume_column]])
      v <- v[is.finite(v)]
      if (!length(v)) return(NULL)
      out <- data.frame(
        Treatment   = unique(group_data[[treatment_column]]),
        Day         = unique(group_data[[time_column]]),
        mean_volume = mean(v),
        sd_volume   = if (length(v) > 1L) stats::sd(v) else NA_real_,
        n           = length(v)
      )
      if (!is.null(zero_floor)) {
        out$geometric_mean_volume <- exp(mean(log(pmax(v, zero_floor))))
      }
      out
    })
    summary_list <- summary_list[!vapply(summary_list, is.null, logical(1))]
    if (length(summary_list) > 0) {
      summary_df <- do.call(rbind, summary_list)
      rownames(summary_df) <- NULL
      summary_df$sem_volume <- summary_df$sd_volume / sqrt(summary_df$n)
      summary_df
    } else {
      NULL
    }
  }, error = function(e) {
    warning("Error calculating data summary: ", e$message)
    NULL
  })
}


tgs_compute_auc <- function(auc_df, id_column, treatment_column, cage_column,
                            time_column, volume_column, verbose) {
  # Calculate AUC for each subject
  if (isTRUE(verbose)) message("Calculating AUC for each subject")
  
  # Uses exported calculate_auc() utility from utils_auc.R
  
  # Distinguish mice that share an ID across cages / treatments via the
  # composite key.
  # CODE_REVIEW.md R3.23 — a sequential `unique_id` column was previously built
  # and merged on, then never used (the loop keys on `composite_id`). The merge
  # also silently reordered rows and would have duplicated them had the
  # combination table not been unique. Removed.
  auc_df_with_id <- auc_df
  composite_id <- make_mouse_key(
    auc_df_with_id[[id_column]],
    auc_df_with_id[[treatment_column]],
    auc_df_with_id[[cage_column]]
  )
  auc_rows <- vector("list", length(unique(composite_id)))
  auc_row_idx <- 0L
  
  for (unique_id in unique(composite_id)) {
    # Extract data for this unique ID
    id_parts <- split_mouse_key(unique_id)
    actual_id <- id_parts[1]
    treatment <- id_parts[2]
    cage <- id_parts[3]
    
    subject_data <- auc_df_with_id[composite_id == unique_id, ]
    subject_data <- subject_data[order(subject_data[[time_column]]), ]
    
    # Calculate AUC using trapezoidal method
    auc_value <- calculate_auc(subject_data[[time_column]], subject_data[[volume_column]])
    
    # Check if this subject's data contains any extrapolated points
    has_extrapolated <- FALSE
    if ("Extrapolated" %in% colnames(subject_data)) {
      has_extrapolated <- any(subject_data$Extrapolated, na.rm = TRUE)
    }
    
    # Get the true last observation time (excluding extrapolated points)
    if (has_extrapolated && any(subject_data$Extrapolated, na.rm = TRUE)) {
      # If there are extrapolated points, get the max day from non-extrapolated points
      non_extrapolated_data <- subject_data[!subject_data$Extrapolated, ]
      true_last_observation <- max(non_extrapolated_data[[time_column]])
    } else {
      # If no extrapolated points, just use the max day
      true_last_observation <- max(subject_data[[time_column]])
    }
    
    # Make sure we have NumPoints data
    if (!"Extrapolated" %in% colnames(subject_data)) {
      n_points <- nrow(subject_data)
    } else {
      n_points <- nrow(subject_data[!subject_data$Extrapolated, ])
    }
    
    # Add to results
    auc_row_idx <- auc_row_idx + 1L
    auc_rows[[auc_row_idx]] <- data.frame(
      ID = actual_id,
      Treatment = treatment,
      Cage = cage,
      Group = treatment, # Added Group column for compatibility with plot_auc
      AUC = auc_value,
      Last_Day = true_last_observation,
      First_Day = min(subject_data[[time_column]]),
      Extrapolated = has_extrapolated,
      NumPoints = n_points # Count only non-extrapolated points
    )
  }
  
  # Bind all rows at once
  auc_data <- do.call(rbind, auc_rows[seq_len(auc_row_idx)])
  
  # Calculate summary statistics
  auc_summary <- stats::aggregate(AUC ~ Treatment, data = auc_data, 
                                FUN = function(x) c(Mean = mean(x), 
                                                  SD = stats::sd(x), 
                                                  N = length(x),
                                                  SEM = stats::sd(x)/sqrt(length(x))))
  auc_summary <- do.call(data.frame, auc_summary)
  
  list(individual = auc_data, summary = auc_summary)
}


#' Analyze Tumor Growth Using Various Statistical Methods
#'
#' @importFrom utils head tail
#' @importFrom stats coef
#' @importFrom dplyr group_by summarize mutate arrange filter
#'
#' @description
#' This function provides a comprehensive statistical analysis for tumor growth data using
#' different statistical approaches. It supports multiple methods including linear mixed-effects
#' models, generalized additive mixed models, and area under the curve analysis.
#'
#' @param df A data frame containing tumor growth data. Must include columns for time, volume,
#'        treatment group, cage identifier, and individual subject ID. Additional columns can be included.
#' @param time_column A character string specifying the column name for time points (e.g., "Day"). 
#'        This column should contain numeric values representing time since treatment started. Default is "Day".
#' @param volume_column A character string specifying the column name for tumor volume measurements (e.g., "Volume").
#'        This column should contain numeric tumor volume measurements. Default is "Volume".
#' @param treatment_column A character string specifying the column name for treatment groups (e.g., "Treatment").
#'        This column should contain categorical treatment identifiers. Default is "Treatment".
#' @param cage_column A character string specifying the column name for the cage identifier (e.g., "Cage").
#'        This column should contain cage identifiers. The function automatically tests for collinearity with treatment.
#'        Default is "Cage".
#' @param id_column A character string specifying the column name for individual subject identifiers (e.g., "ID").
#'        This column should contain unique identifiers for each animal/subject. Default is "ID".
#' @param dose_column Optional. A character string specifying the column name for dose levels, if available.
#'        This allows for dose-response analysis. Default is NULL.
#' @param transform A character string specifying the transformation to apply to volume data.
#'        Options are "log", "sqrt", "none". Default is "log", which is recommended for exponential growth.
#' @param model_type A character string specifying the type of model to fit. Options are:
#'        "lme4" (linear mixed-effects model using lme4 — linear time × treatment),
#'        "auc"  (area under each arm's fitted curve over the window in which
#'        every arm is evaluable; see Details).
#'        Default is "lme4". The GAMM option was removed in v0.23.0.
#' @param random_effects_specification The per-animal random effects:
#'   \describe{
#'     \item{"slope"}{(default since v0.26.0) correlated random intercepts and
#'       slopes, \code{(Day | animal)}.}
#'     \item{"slope_uncorrelated"}{uncorrelated intercepts and slopes,
#'       \code{(Day || animal)}.}
#'     \item{"intercept_only"}{\code{(1 | animal)}. Assumes all animals in an
#'       arm grow at the same rate; when they do not, the Treatment x Day test
#'       rejects a true null far too often: in 73 of every 100 simulated
#'       null studies.}
#'     \item{"none"}{no random effects (\code{lm}).}
#'   }
#'   A model that errors or fails to converge falls back along
#'   slope -> slope_uncorrelated -> intercept_only, with a warning; the structure
#'   used is returned in \code{random_effects}.
#' @param handle_cage_effects How cage enters the model. Default \code{"auto"}
#'   picks the correct treatment for the detected design structure:
#'   \itemize{
#'     \item \strong{crossed} (cages hold more than one treatment) — cage as a
#'       fixed effect;
#'     \item \strong{nested with replication} (one treatment per cage, >= 2
#'       cages per arm — the usual preclinical design) — cage as a random
#'       intercept \code{(1|cage)}. A fixed effect is not estimable here
#'       because cage is perfectly aliased with treatment, but the random
#'       intercept is, and omitting it understates every standard error by the
#'       design effect \eqn{1 + (m - 1)\rho} for \eqn{m} mice per cage and
#'       cage-level ICC \eqn{\rho};
#'     \item \strong{completely confounded} (one cage per arm) — cage omitted,
#'       with a warning that any cage effect is inseparable from the treatment
#'       effect.
#'   }
#'   The explicit options \code{"always_include"} (fixed), \code{"never_include"},
#'   and \code{"as_random_effect"} are honored where estimable and rejected
#'   where not. \code{"include_if_not_collinear"} is retained for backward
#'   compatibility: it reproduces the pre-0.6.0 behavior of dropping cage
#'   whenever it is nested, which discards estimable cage variance.
#'   The detected structure, the placement chosen, and the reason are returned
#'   in \code{summary$model_specification}; the cage ICC is in
#'   \code{cage_analysis$icc}.
#' @param cage_growth_rates Logical, default \code{FALSE}. With cage as a
#'   random intercept (each cage in one arm, two or more cages per arm), also
#'   give each cage its own growth rate, \code{(0 + time | cage)}, on the
#'   \code{"lme4"} path. Use it when cages may differ in how fast their tumors
#'   grow, for example with dosing or bedding by cage. Without it, the
#'   growth-rate test assumes they do not, and \code{cage_rate_caveat} says
#'   so. In simulations with 2 to 4 cages per arm, the
#'   cage growth rate held the false-positive rate at 5 % when cages
#'   differed, where the default model reached 9 to 28 %, but cost 11 to 27
#'   points of power when they did not. Ignored, with a warning, where cage is
#'   not a random intercept.
#' @param comparison_family Which set of comparisons to report and adjust over:
#'   "vs_reference" (default; each treatment against \code{reference_group}),
#'   "all_pairs" (every pairwise comparison), or "custom" (supply
#'   \code{custom_contrasts}). The multiplicity adjustment is applied over
#'   exactly this family, so the family and the correction always agree.
#' @param custom_contrasts Named list of contrast coefficient vectors over the
#'   treatment levels, required when \code{comparison_family = "custom"}. The
#'   names label the comparisons in the output. Not supported for
#'   \code{model_type = "auc"}, which runs independent Welch t-tests rather
#'   than fitting a joint model.
#' @param p_adjust_method Multiplicity adjustment applied across the comparison
#'   family: "auto" (default; see below), "bonferroni", "holm" (step-down,
#'   never more conservative than Bonferroni), "fdr" (Benjamini-Hochberg),
#'   "dunnett" (exact many-to-one via the multivariate-t; requires
#'   \code{comparison_family = "vs_reference"}), "tukey" (HSD; requires
#'   \code{comparison_family = "all_pairs"}), or "none". "auto" is Dunnett for
#'   \code{"vs_reference"} and Tukey for \code{"all_pairs"} on the
#'   \code{"lme4"} path, and Holm otherwise (the AUC path, custom contrasts);
#'   it was "bonferroni" before 0.72.0.
#'   "dunnett" and "tukey" need comparisons from a single fitted model and are
#'   therefore rejected for \code{model_type = "auc"}. The family and method
#'   actually applied are returned in \code{comparison_family} and
#'   \code{p_adjust_method_used}.
#' @param reference_group Optional. A character string specifying which treatment group should be used as the reference
#'        for statistical comparisons. If NULL, the first treatment group alphabetically will be used.
#' @param return_model Boolean. Should the full fitted model be returned? Default is TRUE.
#' @param include_diagnostics Boolean. Should model diagnostic information be included? Default is TRUE.
#' @param influence_max_animals With `include_diagnostics`, the most animals
#'   for which the per-animal influence measures (Cook's distance, DFBETAS)
#'   are computed: each needs a refit. Above it they are left out, and
#'   `influence_note` says so. Default `Inf`; the dashboard uses 60.
#' @param plots Boolean. Should standard plots be generated and returned? Default is TRUE.
#' @param verbose Boolean. Should detailed information be printed during analysis? Default is FALSE.
#' @param necrotic_column Optional. Name of a column flagging necrotic
#'   observations (Y/N, yes/no, 1/0, TRUE/FALSE, case-insensitive). Defaults
#'   to \code{NULL}, in which case every observation is used.
#' @param necrotic_handling How flagged observations enter the model when
#'   \code{necrotic_column} is given: \code{"exclude"} (default) drops
#'   them, \code{"covariate"} adds a 0/1 necrotic fixed effect, and
#'   \code{"none"} uses them as they are.
#' @param seed Seed for the AUC path's model draws (its intervals and
#'   p-values). \code{NULL} (default) uses a fixed seed, so the result is
#'   reproducible either way; the caller's RNG state is left as it was.
#' @param volume_units Units of the volume column, \code{"mm3"} (default) or
#'   \code{"cm3"}. Used for the zero floor, and to warn when the volumes do not
#'   look like the declared units.
#' @param zero_floor On the log scale, the value that replaces a zero (or
#'   negative) volume, in the volume column's units. Default \code{NULL}: 2 mm3
#'   (half a just-palpable 2 x 2 mm tumor, about 4 mm3), i.e. 0.002 cm3. It is
#'   reported as \code{zero_floor} in the result. Until v0.30.0 zeros became
#'   half the smallest positive volume in the data, so one small reading in one
#'   arm changed another arm's estimate.
#' @param permutation_test Optional \code{\link{perm_spec}} object. When supplied
#'   (and \code{model_type = "lme4"}), a randomization test of the treatment x
#'   time interaction is run and returned as \code{permutation_test}. Unlike the
#'   model's own p-values it assumes neither the Kenward-Roger / Satterthwaite
#'   denominator-df approximation nor normal random effects — but it is only valid
#'   if \code{unit} matches how the study actually randomized, so the unit is an
#'   explicit choice rather than a default. See \code{\link{perm_spec}}.
#'   With more than two arms each arm is also tested against
#'   \code{reference_group}, Holm-adjusted, in \code{permutation_test$by_arm}
#'   (see \code{\link{trajectory_permutation_test}}).
#'
#' @return A list containing the following components:
#' \describe{
#'   \item{model}{The fitted statistical model (lme4 or auc object)}
#'   \item{anova}{Type III tests of the fixed effects: F-tests with
#'     Satterthwaite degrees of freedom (lmerTest) on the lme4 path (method in
#'     \code{anova_method}); on the AUC path, a Wald test that every arm has
#'     the same model-based AUC.}
#'   \item{random_effects}{The random-effects structure requested and used,
#'     and why any fallback happened.}
#'   \item{summary}{Detailed model summary with parameter estimates}
#'   \item{pairwise_comparisons}{Comparisons between treatment groups with the
#'     requested family and correction. For \code{model_type = "lme4"}, the
#'     differences in growth rate (each arm's Treatment x Day slope, from
#'     \code{emmeans::emtrends}, per day on the analysis scale), with
#'     \code{Growth_Inhibition_Pct} against the reference on each row that
#'     compares an arm with the reference (\code{NA} on rows that compare two
#'     other arms); for \code{"auc"}, ratios of AUCs.}
#'   \item{growth_rate_estimates}{(lme4) Each arm's growth rate with its 95 %
#'     interval.}
#'   \item{level_comparisons}{(lme4) Each arm's volume at the mean study day
#'     against the reference, the table \code{pairwise_comparisons} held
#'     before 0.68.0, with the ratio of geometric means under the log
#'     transform.}
#'   \item{treatment_effects}{Estimated treatment effects on tumor growth, showing adjusted means for each treatment group}
#'   \item{growth_rates}{Data frame containing growth rates for each subject, calculated as the slope of log-volume over time. Higher values indicate faster tumor growth.}
#'   \item{cage_analysis}{Analysis of cage effects, including:
#'     \describe{
#'       \item{structure}{The cage design structure from \code{classify_cage_structure()}, which decides how cage enters the model}
#'       \item{handling}{The cage handling applied}
#'       \item{effects}{Data frame of cage-level statistics (mean and SD of volume by cage and treatment)}
#'     }
#'   }
#'   \item{model_selection}{Results of model selection process, including:
#'     \describe{
#'       \item{aic}{AIC values for each model specification}
#'       \item{bic}{BIC values for each model specification}
#'       \item{selected_model}{The random-effects structure used: the one requested,
#'         or the fallback when it could not be fitted (see \code{random_effects}).
#'         Nothing is selected by BIC.}
#'     }
#'   }
#'   \item{diagnostics}{Model diagnostic information including residuals, random effects, and variance components}
#'   \item{auc_data}{Area under the curve data and statistics (when model_type="auc")}
#'   \item{plots}{List of standard plots for visualizing results}
#'   \item{data_summary}{Descriptive statistics by treatment and time point, on the volume scale whatever the transform: mean, SD, SEM and n (measured volumes only), plus the geometric mean (zeros at the floor) with `transform = "log"`}
#'   \item{permutation_test}{(lme4) With \code{permutation_test} given, the
#'     randomization test of the treatment-by-time interaction, as
#'     \code{\link{trajectory_permutation_test}} returns it (with
#'     \code{by_arm}, each arm against the reference); NULL otherwise.}
#'   \item{cage_rate_caveat}{(lme4) When each cage holds one arm and the model
#'     has no cage growth rates (\code{cage_growth_rates = FALSE}): the
#'     statement that the growth-rate test assumes cages do not differ in
#'     growth rate, and what to do if they may. Also in
#'     \code{summary$notes}. NULL otherwise.}
#' }
#'
#' @details
#' This function offers several statistical approaches for analyzing tumor growth data. The choice of model
#' depends on the experimental design, growth patterns, and research questions:
#'
#' 1. Linear mixed-effects models (model_type="lme4") are suitable for most tumor growth experiments and
#'    account for the correlation structure of repeated measurements on the same subjects. 
#'    The default formula is log(Volume) ~ Day * Treatment + (Day | ID): per-animal random
#'    slopes, falling back to uncorrelated slopes and then to a random intercept only when a
#'    fit fails.
#'
#' 2. Area under the curve analysis (model_type="auc") compares arms by the area under each arm's
#'    fitted curve (a mixed model of log volume with a natural spline in time per arm and random
#'    slopes) from the first study day to the last day on which every arm is evaluable. Arms are
#'    compared by the ratio of their AUCs, with 95% intervals and Wald p-values from draws of the
#'    model. Each animal's own trapezoidal AUC is kept in auc_analysis$individual for description
#'    only: it covers that animal's follow-up, so it is not comparable across arms with different
#'    attrition.
#'
#' The function automatically handles:
#' - Missing data patterns using appropriate methods
#' - Checking for and addressing cage effects
#' - Transformations to normalize growth curves
#' - Polynomial terms for non-linear growth patterns
#' - Diagnostic checks of model assumptions
#' - Growth rate analysis for each treatment group
#' - Cage effect analysis and collinearity testing
#' - A fallback to simpler random effects when the requested structure cannot be fitted
#' - Treatment effect estimation with proper reference group handling
#'
#' @examples
#' three_arms <- subset(master_synthetic_data,
#'                      Treatment %in% c("Vehicle", "Drug_A High", "Drug_B"))
#' # include_diagnostics = FALSE skips the per-animal influence refits.
#' tg <- tumor_growth_statistics(three_arms, reference_group = "Vehicle",
#'                               plots = FALSE, include_diagnostics = FALSE)
#' tg$anova
#' tg$pairwise_comparisons
#' tg$random_effects
#' @export
tumor_growth_statistics <- function(df,
                                  time_column = "Day",
                                  volume_column = "Volume",
                                  treatment_column = "Treatment",
                                  cage_column = "Cage",
                                  id_column = "ID",
                                  dose_column = NULL,
                                  transform = c("log", "sqrt", "none"),
                                  model_type = c("lme4", "auc"),
                                  random_effects_specification = c("slope", "slope_uncorrelated",
                                                                   "intercept_only", "none"),
                                  handle_cage_effects = c("auto", "include_if_not_collinear",
                                                          "always_include", "never_include",
                                                          "as_random_effect"),
                                  cage_growth_rates = FALSE,
                                  comparison_family = c("vs_reference", "all_pairs", "custom"),
                                  custom_contrasts = NULL,
                                  p_adjust_method = c("auto", "bonferroni", "holm", "fdr",
                                                      "dunnett", "tukey", "none"),
                                  reference_group = NULL,
                                  return_model = TRUE,
                                  include_diagnostics = TRUE,
                                  plots = TRUE,
                                  verbose = FALSE,
                                  necrotic_column  = NULL,
                                  necrotic_handling = c("exclude", "covariate", "none"),
                                  seed = NULL,
                                  permutation_test = NULL,
                                  volume_units = c("mm3", "cm3"),
                                  zero_floor = NULL,
                                  influence_max_animals = Inf) {
  # Check for required packages
  
  # Match arguments
  transform <- match.arg(transform)
  model_type <- match.arg(model_type, c("lme4", "auc"))
  random_effects_specification <- match.arg(random_effects_specification)
  handle_cage_effects <- match.arg(handle_cage_effects)
  comparison_family <- match.arg(comparison_family)
  p_adjust_method <- match.arg(p_adjust_method)
  if (p_adjust_method == "auto")   # 0.72.0: one rule (me_default_p_adjust())
    p_adjust_method <- me_default_p_adjust(comparison_family, joint = model_type == "lme4")
  necrotic_handling <- match.arg(necrotic_handling)
  volume_units <- match.arg(volume_units)
  floor_value  <- me_zero_floor(volume_units, zero_floor)     # R20.32

  # CODE_REVIEW.md R3.1 / G.1 — resolve the comparison family and adjustment
  # once, up front, so both model paths use the same validated spec and
  # the same set of comparisons that the adjustment is calibrated for.
  # The AUC path's Welch t-tests are not from a joint model, so Tukey/Dunnett
  # are rejected there.
  comparison_spec <- resolve_comparison_spec(
    comparison_family, p_adjust_method, custom_contrasts,
    supports_joint = model_type == "lme4"
  )
  
  if (isTRUE(verbose)) {
    message("Analyzing tumor growth data...")
    message("Model type: ", model_type)
    message("Transform: ", transform)
  }
  
  # Check if required columns exist (cage_column is optional — NULL means no cage data)
  required_cols <- c(time_column, volume_column, treatment_column, id_column)
  missing_cols <- required_cols[!required_cols %in% colnames(df)]
  if (length(missing_cols) > 0) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
  }
  # R25.9: a day or volume column with text in it says so; R25.1: rows
  # without a day are left out before anything uses the day.
  df <- me_numeric_columns(df, list(time_column, volume_column), "tumor_growth_statistics")
  df <- me_resolve_cages(df, treatment_column, id_column, cage_column, time_column, "tumor_growth_statistics")
  df <- me_drop_dayless(df, time_column, volume_column, "tumor_growth_statistics")

  # When cage_column is NULL or not present in the data, create a synthetic
  # single-value placeholder so all downstream [[cage_column]] references work
  # without modification.  This also suppresses spurious cage-effect analysis.
  no_cage_mode <- is.null(cage_column) || !cage_column %in% colnames(df)
  if (no_cage_mode) {
    cage_column <- ".cage_placeholder"
    df[[cage_column]] <- "1"
    if (isTRUE(verbose)) message("No cage column provided: cage effects will not be analyzed.")
  }
  
  # R20.30: dose_column changed nothing, and a treatment given at three doses
  # was analysed as one pooled arm.
  if (!is.null(dose_column)) {
    df[[treatment_column]] <- me_arms_with_dose(df[[treatment_column]], df, dose_column,
                                                "tumor_growth_statistics")
  }

  # R20.46: a named reference must be an arm; without one, the control is
  # recognised by name, and the call stops if none is. (It used to be the
  # alphabetically first arm, which depends on the locale.) Numeric arm codes
  # crashed lme4, so arms are labels from here on.
  df[[treatment_column]] <- as.character(df[[treatment_column]])
  # R25.45: a comparison needs two arms, and an arm needs two animals. One
  # arm stopped inside the contrasts; an arm of one animal gave a p of 1 from
  # a model with no denominator degrees of freedom.
  me_check_arm_sizes(df, treatment_column, id_column, cage_column, volume_column,
                     "tumor_growth_statistics")
  reference_group <- me_resolve_reference(df[[treatment_column]], reference_group,
                                          "tumor_growth_statistics")
  
  # CODE_REVIEW.md R3.9 / G.4: statistical extrapolation (tgs_extrapolate(),
  # single imputation of a final-day row per animal, fed to the model as
  # measured data) was deprecated in v0.8.0, and its extrapolation_points
  # argument removed in 0.42.0 (R22.11). endpoint_method = "model" extrapolates
  # inside the model, with its uncertainty; plot_tumor_growth() keeps its own
  # extrapolation for plotting.

  # R25.45: a negative volume is a recording error. It was floored silently
  # on the log scale, gave NaN on the square-root scale and entered the AUC
  # as measured; it is now 0 everywhere, with a warning.
  neg <- is.finite(df[[volume_column]]) & df[[volume_column]] < 0
  if (any(neg)) {
    warning("tumor_growth_statistics(): ", sum(neg), " volume(s) are negative (for example ",
            format(df[[volume_column]][neg][1]), "); they are analyzed as 0. Check them in the file.",
            call. = FALSE)
    df[[volume_column]][neg] <- 0
  }
  if (model_type == "auc" && necrotic_handling == "covariate" && has_col(df, necrotic_column)) {
    warning("tumor_growth_statistics(): necrotic_handling = \"covariate\" applies to the ",
            "mixed model; the AUC uses every measurement as it is. Use \"exclude\" to leave ",
            "necrotic measurements out of the AUC.", call. = FALSE)
  }

  # Create a copy of the data for analysis
  analysis_df <- df
  
  # Create a copy for AUC calculation before transformation
  auc_df <- df

  # Handle necrotic observations (before transformation, after extrapolation)
  necrosis_summary <- NULL
  include_necrotic_covariate <- FALSE
  if (!is.null(necrotic_column) && necrotic_column %in% colnames(analysis_df)) {
    nec <- tgs_handle_necrosis(analysis_df, necrotic_column, necrotic_handling,
                               treatment_column, id_column, time_column)
    analysis_df      <- nec$data
    necrosis_summary <- nec$necrosis_summary
    include_necrotic_covariate <- necrotic_handling == "covariate"
    if (isTRUE(verbose)) {
      n_excl <- attr(analysis_df, ".n_necrotic_excluded")
      if (is.null(n_excl)) n_excl <- 0L
      message("Necrosis handling: '", necrotic_handling, "'. Excluded: ", n_excl, " observations.")
    }
    # R20.30: "exclude" changed only the mixed model; AUC, growth rates and
    # the permutation statistic still used every row, while necrosis_summary
    # reported the rows as handled.
    if (necrotic_handling == "exclude") auc_df <- analysis_df
  }

  # Apply transformations if needed
  n_zero_floored <- 0L
  if (transform == "log") {
    # R20.32: zeros take the fixed floor (default 2 mm3), not half the
    # smallest positive volume in the data.
    vol <- me_floor_zeros(analysis_df[[volume_column]], floor_value, volume_units,
                          "tumor_growth_statistics")
    n_zero_floored <- attr(vol, "n_floored")
    analysis_df[[volume_column]] <- log(as.numeric(vol))
    if (isTRUE(verbose)) message("Applied log transformation to volume data")
  } else if (transform == "sqrt") {
    analysis_df[[volume_column]] <- sqrt(analysis_df[[volume_column]])
    if (isTRUE(verbose)) message("Applied square root transformation to volume data")
  }
  
  # Growth rate analysis
  zero_floor_info <- list(value = floor_value, units = volume_units,
                          n_floored = n_zero_floored)
  growth_rates <- tgs_compute_growth_rates(auc_df, treatment_column, id_column,
                                           cage_column, time_column, volume_column,
                                           zero_floor = floor_value)
  # R24.3: without a cage column the placeholder's "1" is not a cage.
  if (no_cage_mode && !is.null(growth_rates)) growth_rates$Cage <- NULL

  # CODE_REVIEW.md T1 / R20.3 -- the model's random effects grouped on the raw
  # ID, so mouse "1" in Control and mouse "1" in DrugA were one animal. With IDs
  # restarting in each arm the Treatment x Day SE fell from 0.097 to 0.030 and
  # the null false-positive rate per contrast rose to 0.52. From here on the
  # model data carries the composite animal key in the ID column, so the random
  # effects, the cage-structure classification and the diagnostics all group by
  # animal. The per-animal display tables (growth rates, AUC) are built from
  # auc_df and keep the original ID.
  analysis_df[[id_column]] <- make_mouse_key(
    as.character(analysis_df[[treatment_column]]),
    as.character(analysis_df[[id_column]]),
    as.character(analysis_df[[cage_column]]))

  # R20.69: two volumes for one animal on one day were analysed as two
  # independent observations, without a word.
  dup <- duplicated(paste(analysis_df[[id_column]], analysis_df[[time_column]], sep = "\r")) &
    !is.na(analysis_df[[volume_column]])
  if (any(dup)) {
    warning("tumor_growth_statistics(): ", sum(dup), " row(s) repeat an animal ",
            "and day already in the data (same treatment, ID and cage). They are ",
            "analyzed as separate measurements; average or remove them if they ",
            "are duplicates.", call. = FALSE)
  }

  # Cage effect analysis
  # R20.57: the cage means are descriptive, so on the volume scale.
  cage_analysis <- tgs_compute_cage_effects(auc_df, cage_column, treatment_column, volume_column)
  cage_effects <- cage_analysis$effects

  # Model fitting and selection.
  #
  # CODE_REVIEW.md R3.17 / G.2 — cage inclusion is now decided by the design's
  # STRUCTURE (does any cage hold more than one treatment; are there >= 2 cages
  # per arm), not by a chi-square p-value on observation counts. The old test
  # dropped cage entirely in the maintainer's standard design (one arm per
  # cage, >= 2 cages per arm) even though (1|cage) is estimable and needed
  # there — understating every standard error by the design effect.
  cage_structure <- classify_cage_structure(
    analysis_df, cage_column, id_column, treatment_column
  )
  # R22.3. R24.3: not on the placeholder, which gives every arm the cage "1"
  # and so warned on every study without a cage column.
  if (!no_cage_mode) warn_reused_cage_labels(analysis_df, cage_column, treatment_column)
  cage_analysis$structure <- cage_structure
  cage_handling <- resolve_cage_handling(cage_structure, handle_cage_effects,
                                         verbose = verbose)
  # R25.17 (R25-G): a growth rate per cage, on request, where cage is a
  # random intercept.
  cage_handling$growth_rates <- isTRUE(cage_growth_rates) && isTRUE(cage_handling$random) &&
    model_type == "lme4"
  if (isTRUE(cage_growth_rates) && !cage_handling$growth_rates) {
    warning("tumor_growth_statistics(): cage_growth_rates = TRUE was not used: it needs the ",
            "lme4 model with cage as a random intercept (each cage in one arm, two or more ",
            "cages per arm). ", cage_handling$reason, call. = FALSE)
  }
  cage_analysis$handling <- cage_handling
  cage_rate_caveat <- if (model_type == "lme4" && !cage_handling$growth_rates &&
                          me_cages_nested_replicated(cage_structure)) me_cage_rate_caveat("model")

  # R25.45: the AUC path does not use the mixed model, and fitting it first
  # showed that model's fallback warnings, and stopped the AUC when it failed.
  model <- NULL
  model_selection <- NULL
  best_model <- NULL
  if (model_type != "auc") {
    lme4_result <- tgs_fit_lme4_models(
      analysis_df, volume_column, time_column,
      treatment_column, id_column, cage_column,
      random_effects_specification, cage_handling, verbose,
      include_necrotic_covariate = include_necrotic_covariate
    )
    model <- lme4_result$model
    model_selection <- lme4_result$model_selection
    best_model <- lme4_result$best_model
  }

  # R20.58: rows the model dropped for a missing cage, day or covariate were
  # left out without a word.
  n_usable <- sum(is.finite(analysis_df[[volume_column]]))
  n_used   <- if (is.null(model)) n_usable else tryCatch(stats::nobs(model), error = function(e) n_usable)
  if (n_used < n_usable) {
    warning("tumor_growth_statistics(): ", n_usable - n_used, " of ", n_usable,
            " measurements were left out of the model because another column it ",
            "uses (cage, day or a covariate) is missing on those rows.", call. = FALSE)
  }

  # Diagnostic plots
  diagnostics <- list()
  
  if (include_diagnostics && !is.null(model)) {
    # Residual plots
    diagnostics$residuals <- list(
      fitted = stats::fitted(model),
      residuals = stats::residuals(model),
      qq_plot = stats::qqnorm(stats::residuals(model), plot.it = FALSE)
    )
    
    # Random effects plots (only available for lmer models)
    if (inherits(model, "lmerMod")) {
      # Each animal's random effects, with its arm, ID and cage as columns:
      # the rows were named only by the internal animal key.
      re <- me_key_columns(lme4::ranef(model)[[id_column]])
      diagnostics$random_effects <- list(
        intercepts = re,
        slopes = if (best_model %in% c("slope", "slope_uncorrelated")) re[[ncol(re)]] else NULL
      )
      diagnostics$variance_components <- lme4::VarCorr(model)
    } else {
      diagnostics$random_effects <- NULL
      diagnostics$variance_components <- NULL
    }
  }

  # Create a basic summary of the data
  # R20.57: from the untransformed rows the model used.
  data_summary <- tgs_compute_summary(auc_df, treatment_column, time_column, volume_column,
                                      zero_floor = if (transform == "log") floor_value)

  # R20.69: the per-animal AUC table is the AUC path's (descriptive). The lme4
  # path computed it with diagnostics on and discarded it, and it failed ("no
  # rows to aggregate") when every animal had a single time point.
  auc_analysis <- NULL
  if (model_type == "auc") {
    auc_analysis <- tryCatch(
      tgs_compute_auc(auc_df, id_column, treatment_column, cage_column,
                      time_column, volume_column, verbose),
      error = function(e) {
        warning("Per-animal AUCs could not be computed: ", conditionMessage(e),
                call. = FALSE)
        NULL
      })
    if (no_cage_mode && !is.null(auc_analysis$individual))   # R24.3
      auc_analysis$individual$Cage <- NULL
  }

  # Return the results for AUC model
  if (model_type == "auc") {
    # CODE_REVIEW.md D.1 — the AUC path body lives in R/tgs_path_auc.R
    auc_out <- tgs_path_auc(
      auc_analysis        = auc_analysis,
      growth_rates        = growth_rates,
      auc_df              = auc_df,
      transform           = transform,
      comparison_spec     = comparison_spec,
      reference_group     = reference_group,
      return_model        = return_model,
      include_diagnostics = include_diagnostics,
      seed                = seed,
      cage_analysis       = cage_analysis,
      data_summary        = data_summary,
      necrosis_summary    = necrosis_summary,
      id_column           = id_column,
      treatment_column    = treatment_column,
      cage_column         = cage_column,
      time_column         = time_column,
      volume_column       = volume_column,
      zero_floor_info     = zero_floor_info
    )
    auc_out$zero_floor <- zero_floor_info        # R20.32
    return(me_result(auc_out, "me_tumor_growth"))
  } else {
    # Create ANOVA table
    # car is a hard Import (and always was). The dead fallback ran
    # stats::anova(), which for a merMod is a *different test* from
    # car::Anova(type = "III") -- so a missing car would silently have changed
    # which hypothesis was tested, not merely the formatting.
    # CODE_REVIEW.md R20.5 / R20-K -- F-tests with Satterthwaite denominator
    # degrees of freedom (lmerTest) in place of car's Wald chi-square, which
    # treats the variance components as known and is anti-conservative at
    # these sample sizes.
    anova_table <- NULL
    if (inherits(model, "lmerMod")) {
      anova_table <- tryCatch({
        stats::anova(lmerTest::as_lmerModLmerTest(model), type = "III",
                     ddf = "Satterthwaite")
      }, error = function(e) {
        warning("Satterthwaite F-tests unavailable (", conditionMessage(e),
                "); reporting Wald chi-square tests.", call. = FALSE)
        NULL
      })
    }
    anova_type <- if (!is.null(anova_table)) {
      "Type III F-tests, Satterthwaite degrees of freedom (lmerTest)"
    } else "Type III Wald chi-square tests (car)"
    if (is.null(anova_table)) anova_table <- car::Anova(model, type = "III")
    # R20.31: growth rate first, and "Treatment" at the mean study day (not day 0).
    growth_first <- tgs_growth_first_anova(
      model, time_column, treatment_column,
      centre_day = me_model_mean_day(model, analysis_df, time_column),   # R25.1
      other_rows = anova_table,
      satterthwaite = grepl("Satterthwaite", anova_type))
    if (!is.null(growth_first)) {
      anova_table <- growth_first
      anova_type <- paste0(anova_type, "; Treatment x Day first; Treatment compares ",
                           "the arms at the mean study day (day ",
                           format(round(attr(growth_first, "centre_day"), 1)), ")")
    }
    
    # Create pairwise comparisons
    if (requireNamespace("emmeans", quietly = TRUE)) {
      # Marginalise at the mean time point for the primary treatment_effects
      # summary (backward-compatible). Additionally compute EMMs at the five
      # study-day quantiles (min, Q1, median, Q3, max) to capture how the
      # treatment × time interaction unfolds — marginalising at a single point
      # discards the interaction structure that is the primary analysis target.
      mean_day <- me_model_mean_day(model, analysis_df, time_column)   # R25.1
      day_range <- unique(sort(analysis_df[[time_column]]))
      quant_days <- unique(round(stats::quantile(
        day_range,
        probs = c(0, 0.25, 0.5, 0.75, 1),
        type  = 1
      )))

      lsmeans_obj <- emmeans::emmeans(
        model, specs = treatment_column,
        at = stats::setNames(list(mean_day), time_column)
      )

      # EMMs over time: one row per (Treatment, Day) combination
      lsmeans_time <- emmeans::emmeans(
        model,
        specs = c(treatment_column, time_column),
        at    = stats::setNames(list(quant_days), time_column)
      )
      emm_time_df <- as.data.frame(summary(lsmeans_time))
      names(emm_time_df)[names(emm_time_df) == "emmean"]   <- "Adjusted_Mean"
      lim_time <- me_emm_limits(emm_time_df)                     # R20.25
      emm_time_df <- emm_time_df[, setdiff(names(emm_time_df), lim_time$columns), drop = FALSE]
      emm_time_df$Lower_CL <- lim_time$lower
      emm_time_df$Upper_CL <- lim_time$upper

      # Extract treatment effects
      emm_summary <- summary(lsmeans_obj)
      treatment_effects <- data.frame(
        Group = emm_summary[[treatment_column]],
        Adjusted_Mean = emm_summary$emmean,
        SE = emm_summary$SE,
        DF = emm_summary$df,
        Lower_CL = me_emm_limits(emm_summary)$lower,               # R20.25
        Upper_CL = me_emm_limits(emm_summary)$upper
      )

      # Add reference group note
      treatment_effects$Note <- ifelse(treatment_effects$Group == reference_group, "Reference group", "")

      # Reorder treatment effects to put reference group first
      ref_idx <- which(treatment_effects$Group == reference_group)
      if (ref_idx > 1) {
        treatment_effects <- rbind(
          treatment_effects[ref_idx, ],
          treatment_effects[-ref_idx, ]
        )
        rownames(treatment_effects) <- NULL   # not 6, 1, 2, ...
      }

      # Format numeric columns
      treatment_effects$Adjusted_Mean <- round(treatment_effects$Adjusted_Mean, 3)
      treatment_effects$SE <- round(treatment_effects$SE, 3)
      treatment_effects$Lower_CL <- round(treatment_effects$Lower_CL, 3)
      treatment_effects$Upper_CL <- round(treatment_effects$Upper_CL, 3)

      # Calculate the requested comparisons WITH the requested adjustment.
      #
      # CODE_REVIEW.md R3.1 — this previously built a custom contrast list and
      # passed it to emmeans::contrast() with no `adjust`. emmeans defaults to
      # adjust = "none" for a user-supplied coefficient list (it only defaults
      # to tukey/dunnettx for the named "pairwise"/"trt.vs.ctrl" methods), so
      # the default model path reported completely unadjusted p-values while
      # `p_adjust_method` documented "bonferroni" as the default. The argument
      # was never referenced anywhere in this path.
      #
      # R25.19 (decided 2026-12-03): the primary comparison is each arm's
      # growth rate (the Treatment x Day slope, emtrends) against the
      # reference's, the question the headline test answers. The comparison
      # of log volume at the mean day answered a weaker one: with a true
      # slope difference the F test rejected in 78 % of studies and that
      # table in 41 % (df about cages - arms once (1 | cage) is in), so a
      # biologist saw "growth rates differ, p = 0.002" above a table in which
      # no arm differed. It is kept as level_comparisons, with the ratio of
      # geometric means at that day.
      trend_obj <- emmeans::emtrends(model, specs = treatment_column, var = time_column)
      pairwise_comp <- build_requested_contrasts(
        trend_obj, comparison_spec,
        reference_group  = reference_group,
        custom_contrasts = custom_contrasts
      )
      level_comp <- build_requested_contrasts(
        lsmeans_obj, comparison_spec,
        reference_group  = reference_group,
        custom_contrasts = custom_contrasts
      )
      growth_rate_estimates <- tgs_trend_table(trend_obj, treatment_column, reference_group)

      family_txt <- switch(comparison_spec$family,
        vs_reference = paste0("each group vs ", reference_group),
        all_pairs    = "all pairwise comparisons",
        custom       = "user-supplied contrasts")
      posthoc_method <- paste0(
        "Growth-rate differences (each arm's Treatment x Day slope, emtrends); ",
        family_txt, " with ", comparison_spec$p_adjust_method, " adjustment"
      )
      level_method <- paste0(
        "Estimated marginal means at the mean study day (day ", format(round(mean_day, 1)),
        "); ", family_txt, " with ", comparison_spec$p_adjust_method, " adjustment"
      )

    } else {
      pairwise_comp <- NULL
      level_comp    <- NULL
      growth_rate_estimates <- NULL
      level_method  <- NA
      trend_obj     <- NULL
      treatment_effects    <- NULL
      emm_time_df          <- NULL
      posthoc_method <- NA
      warning("Package 'emmeans' not available. Pairwise comparisons and treatment effects not calculated.")
    }
    
    # Create plots
    if (plots) {
      plot_data <- data_summary
      plots_list <- list(
        data_summary = plot_data,
        growth_rates = growth_rates,
        cage_effects = cage_effects,
        diagnostics = diagnostics
      )
      
      # Add adjusted means plot if available
      if (!is.null(treatment_effects)) {
        plots_list$adjusted_means <- treatment_effects
      }
    } else {
      plots_list <- NULL
    }
    
    # Create a descriptive summary
    analysis_summary <- list(
      analysis_type = "Linear Mixed Effects Model Analysis",
      data_description = list(
        # R20.58: the animals in the fitted model. Rows with no cage were
        # dropped by lmer while this still counted their animals (24 for 3).
        subjects = if (inherits(model, "merMod")) {
          as.integer(lme4::ngrps(model)[[id_column]])
        } else length(unique(analysis_df[[id_column]])),
        treatment_groups = length(unique(analysis_df[[treatment_column]])),
        time_points = length(unique(analysis_df[[time_column]])),
        reference_group = reference_group
      ),
      model_specification = list(
        fixed_effects = paste(volume_column, "~", time_column, "*", treatment_column),
        # R20.58: the whole random part, cage included when it is in the model.
        random_effects = paste0(
          switch(best_model,
                 "intercept_only" = paste0("(1 | ", id_column, ")"),
                 "slope" = paste0("(", time_column, " | ", id_column, ")"),
                 "slope_uncorrelated" = paste0("(", time_column, " || ", id_column, ")"),
                 "none" = "None"),
          if (isTRUE(cage_handling$random)) paste0(" + (1 | ", cage_column, ")") else "",
          if (isTRUE(cage_handling$growth_rates))
            paste0(" + (0 + ", time_column, " | ", cage_column, ")") else ""),
        cage_effects   = handle_cage_effects,
        cage_structure = cage_structure$structure,
        cage_placement = if (isTRUE(cage_handling$fixed)) "fixed effect"
                         else if (isTRUE(cage_handling$growth_rates)) "random intercept and growth rate"
                         else if (isTRUE(cage_handling$random)) "random intercept"
                         else "omitted",
        cage_reason    = cage_handling$reason
      ),
      model_selection = list(
        criteria = paste("Random effects requested:", random_effects_specification,
                         "; used:", best_model),
        selected_model = if (!is.null(model_selection$selected_model)) {
          model_selection$selected_model
        } else random_effects_specification
      ),
      methods = list(
        volume_transformation = transform,
        anova_method = anova_type,
        posthoc_method = posthoc_method,
        growth_rate_calculation = paste0(
          "Growth rates are calculated by fitting a linear regression model to log-transformed volume data over time for each subject ",
          "(zero volumes take the fixed floor, ", floor_value, " ", volume_units, ", before the log). ",
          "The slope coefficient from this model represents the exponential growth rate. ",
          "A value of 0.1 indicates approximately 10% tumor volume increase per day. ",
          "Only subjects with 3 or more time points are included in growth rate calculations."
        )
      ),
      notes = c(
        if(transform != "none") paste("Volume data was", transform, "transformed prior to analysis") else "No transformation applied to volume data",
        paste("Cage design:", cage_structure$description),
        paste("Cage handling:", cage_handling$reason),
        if (isTRUE(cage_handling$growth_rates))
          "Each cage also has its own growth rate (cage_growth_rates = TRUE).",
        cage_rate_caveat
      )
    )
    
    # CODE_REVIEW.md DIAGNOSTICS bug (1) — build the ggplots the dashboard's
    # TG Diagnostics tab expects (diag_qq_plot, diag_resid_fitted_plot,
    # diag_scale_location_plot, diag_re_qq_plot). Previously the function
    # only stored qqnorm() *data* under diagnostics$residuals; the dashboard
    # looked for rendered ggplots on the top-level result list and always
    # showed "not available". Mirrors the analyze_body_weight pattern.
    rd <- if (include_diagnostics)
      build_residual_diagnostic_plots(model,
                                      title_prefix = "Tumor growth LMM")
    else
      list(diag_qq_plot = NULL,
           diag_resid_fitted_plot = NULL,
           diag_scale_location_plot = NULL)
    diag_re_qq_plot <- if (include_diagnostics)
      build_random_effects_qq_plot(model, id_column,
                                   title_prefix = "Tumor growth LMM")
    else NULL
    # CODE_REVIEW.md DIAGNOSTICS gap (13) — LMM influence diagnostics
    # (Cook's distance + DFBETAS). Refits the model leaving each observation
    # out; can be slow on large designs, so gated on include_diagnostics.
    # R25.32: one refit per animal: 46 s at 300 animals and 11 min at 1,200 in
    # the dashboard's Shiny process. Above `influence_max_animals` it is left out
    # with a note.
    n_animals_fit <- tryCatch(as.integer(lme4::ngrps(model)[[id_column]]),
                              error = function(e) NA_integer_)
    skip_influence <- isTRUE(n_animals_fit > influence_max_animals)
    lmm_infl <- if (include_diagnostics && !skip_influence) {
      build_lmm_influence(model, groups = id_column)
    } else NULL
    influence_note <- if (include_diagnostics && skip_influence) sprintf(paste0(
      "Influence (Cook's distance, DFBETAS) was not computed: it refits the model once ",
      "per animal, and this study has %d animals (the limit is %s). Run ",
      "tumor_growth_statistics() in R for it."), n_animals_fit, format(influence_max_animals))

    # CODE_REVIEW.md R3.17 / G.2 — report the cage-level intraclass correlation
    # so the reader can see how much the clustering mattered. The design effect
    # on the effective sample size is 1 + (mice_per_cage - 1) * ICC.
    cage_analysis$icc <- if (isTRUE(cage_handling$random)) {
      # R20.68: at the mean study day, like the Treatment test.
      cage_icc(model, cage_column, time_column,
               at = me_model_mean_day(model, analysis_df, time_column))
    } else NULL

    # CODE_REVIEW.md H.3 — randomisation test of the interaction, run only when
    # the caller has told us what the unit of randomisation was.
    perm_result <- NULL
    if (!is.null(permutation_test)) {
      perm_result <- tryCatch(
        trajectory_permutation_test(
          df               = auc_df,   # after any necrotic exclusion (R20.30)
          time_column      = time_column,
          volume_column    = volume_column,
          treatment_column = treatment_column,
          id_column        = id_column,
          cage_column      = if (no_cage_mode) NULL else cage_column,
          transform        = transform,
          spec             = permutation_test,
          verbose          = verbose,
          zero_floor       = floor_value,
          reference_group  = reference_group   # R24.2: each arm against it
        ),
        error = function(e) {
          warning("Permutation test skipped: ", conditionMessage(e),
                  call. = FALSE)
          NULL
        }
      )
    }

    # Return the results
    results <- list(
      model = if (return_model) model else NULL,
      # CODE_REVIEW.md R3.29 — report the modelling scale and model type so a
      # downstream consumer can back-transform correctly without having to know
      # what was requested.
      model_type_used = "lme4",
      transform_used  = transform,
      zero_floor      = zero_floor_info,                # R20.32
      # CODE_REVIEW.md B7.1 / B7.2 -- canonical provenance so consumers can
      # interrogate the object instead of sniffing column names.
      meta = me_result_meta(
        analysis_type     = "Linear mixed-effects model",
        model_type_used   = "lme4",
        inference         = "frequentist",
        interval_type     = "confidence",
        transform_used    = transform,
        estimate_scale    = switch(transform, log = "log volume",
                                   sqrt = "sqrt volume", "volume"),
        comparison_family = comparison_spec$family,
        p_adjust_method   = comparison_spec$p_adjust_method
      ),
      comparison_family     = comparison_spec$family,
      p_adjust_method_used  = comparison_spec$p_adjust_method,
      # The random-effects structure requested and used, and why any fallback
      # happened (R20.5 / R20-K).
      random_effects = list(requested = random_effects_specification,
                            used      = best_model,
                            fallback  = if (is.null(lme4_result$fallback)) character(0)
                                        else lme4_result$fallback),
      anova = anova_table,
      anova_method = anova_type,
      summary = analysis_summary,
      # R14.4: was the raw emmGrid. Consumers guarding with is.data.frame()
      # silently skipped it, which is how the adjustment scope went missing
      # from the table header on the default path.
      pairwise_comparisons = tgs_rate_inhibition(me_pairwise_frame(
        pairwise_comp, comparison_spec,
        adjusted_col = "p.value",
        adjust_scope = posthoc_method), trend_obj, treatment_column, reference_group),
      # R25.19: each arm's growth rate, and the comparison of volume at the
      # mean day as the ratio of geometric means there.
      growth_rate_estimates = growth_rate_estimates,
      level_comparisons = tgs_level_ratio(me_pairwise_frame(
        level_comp, comparison_spec,
        adjusted_col = "p.value",
        adjust_scope = level_method), transform, mean_day),
      posthoc = list(
        method = posthoc_method,
        level_method = level_method,
        # R20.59: the same seeded summary as pairwise_comparisons, so the
        # two tables agree.
        pairwise = if (!is.null(pairwise_comp)) as.data.frame(me_contrast_summary(pairwise_comp)) else NULL
      ),
      treatment_effects          = treatment_effects,
      treatment_effects_over_time = emm_time_df,
      growth_rates = growth_rates,
      cage_analysis = cage_analysis,
      model_selection = model_selection,
      diagnostics = if (include_diagnostics) diagnostics else NULL,
      diag_qq_plot             = rd$diag_qq_plot,
      diag_resid_fitted_plot   = rd$diag_resid_fitted_plot,
      diag_scale_location_plot = rd$diag_scale_location_plot,
      diag_re_qq_plot          = diag_re_qq_plot,
      diag_cooks_distance      = if (!is.null(lmm_infl)) lmm_infl$cooks_distance,
      diag_dfbetas             = if (!is.null(lmm_infl)) lmm_infl$dfbetas,
      influence_note           = influence_note,   # R25.32
      cage_rate_caveat         = cage_rate_caveat, # R25.17
      data_summary = data_summary,
      plots = plots_list,
      permutation_test = perm_result,
      necrosis_summary = necrosis_summary
    )

    return(me_result(results, "me_tumor_growth"))
  }
}

#' Each arm's growth rate from emtrends -- CODE_REVIEW.md R25.19
#' @param trend_obj An emtrends grid over the treatment.
#' @return Treatment, Growth_Rate (per day, on the analysis scale), SE, df,
#'   Lower_CL, Upper_CL; NULL without a grid.
#' @noRd
tgs_trend_table <- function(trend_obj, treatment_column, reference_group = NULL) {
  if (is.null(trend_obj)) return(NULL)
  s <- as.data.frame(summary(trend_obj))
  rate_col <- grep("\\.trend$", names(s), value = TRUE)[1]
  lim <- me_emm_limits(s)
  out <- data.frame(Treatment = as.character(s[[treatment_column]]),
                    Growth_Rate = s[[rate_col]], SE = s$SE, df = s$df,
                    Lower_CL = lim$lower, Upper_CL = lim$upper,
                    stringsAsFactors = FALSE)
  if (!is.null(reference_group) && reference_group %in% out$Treatment) {
    out <- out[order(out$Treatment != reference_group), , drop = FALSE]
  }
  rownames(out) <- NULL
  out
}

#' Growth-rate inhibition against the reference -- CODE_REVIEW.md R25.19
#'
#' For each row of the growth-rate comparisons that has the reference on
#' either side ("arm - reference", or "reference - arm" when the all-pairs
#' comparisons put the reference's level first), `Growth_Inhibition_Pct` =
#' 100 x (1 - arm rate / reference rate), with a delta-method 95 % interval
#' (unadjusted): how much slower the arm grows, on the scale of a TGI. It
#' describes the arm whichever side it is on. Rows that compare two other
#' arms, or a reference that does not grow, have NA. Labels are matched
#' whole, with or without emmeans' parentheses, so an arm whose name has
#' " - " in it is found too.
#' @noRd
tgs_rate_inhibition <- function(pw, trend_obj, treatment_column, reference_group) {
  if (!is.data.frame(pw) || !nrow(pw) || is.null(trend_obj) || is.null(reference_group)) return(pw)
  s <- as.data.frame(summary(trend_obj))
  rate_col <- grep("\\.trend$", names(s), value = TRUE)[1]
  arms <- as.character(s[[treatment_column]])
  b <- stats::setNames(s[[rate_col]], arms)
  V <- tryCatch(stats::vcov(trend_obj), error = function(e) NULL)
  if (is.null(V)) return(pw)
  dimnames(V) <- list(arms, arms)
  lab <- as.character(pw[[intersect(c("contrast", "Contrast"), names(pw))[1]]])
  pw$Growth_Inhibition_Pct <- NA_real_
  pw$Growth_Inhibition_Lower <- NA_real_
  pw$Growth_Inhibition_Upper <- NA_real_
  ref <- reference_group
  # A label as emmeans may print it: bare or in parentheses.
  forms <- function(x) unique(c(x, paste0("(", x, ")")))
  arm_of <- character(0)
  if (ref %in% arms && is.finite(b[[ref]]) && b[[ref]] > 0) {
    for (a in setdiff(arms, ref)) {
      both <- c(outer(forms(a), forms(ref), paste, sep = " - "),
                outer(forms(ref), forms(a), paste, sep = " - "))
      arm_of[both] <- a
    }
  }
  for (i in seq_along(lab)) {
    a <- unname(arm_of[trimws(lab[i])])
    if (is.na(a)) next
    r <- b[[a]] / b[[ref]]
    g <- c(1 / b[[ref]], -b[[a]] / b[[ref]]^2)
    se <- sqrt(as.numeric(t(g) %*% V[c(a, ref), c(a, ref)] %*% g))
    pw$Growth_Inhibition_Pct[i]   <- 100 * (1 - r)
    pw$Growth_Inhibition_Lower[i] <- 100 * (1 - (r + 1.959964 * se))
    pw$Growth_Inhibition_Upper[i] <- 100 * (1 - (r - 1.959964 * se))
  }
  pw$Estimand <- "growth-rate difference (per day, on the analysis scale)"
  pw
}

#' The comparison at the mean day, with the ratio of geometric means
#' @noRd
tgs_level_ratio <- function(pw, transform, mean_day) {
  if (!is.data.frame(pw) || !nrow(pw)) return(pw)
  pw$Day <- mean_day
  if (identical(transform, "log")) {
    lo <- intersect(c("lower.CL", "asymp.LCL"), names(pw))[1]
    hi <- intersect(c("upper.CL", "asymp.UCL"), names(pw))[1]
    pw$Ratio <- exp(pw$estimate)
    if (!is.na(lo)) pw$Ratio_Lower <- exp(pw[[lo]])
    if (!is.na(hi)) pw$Ratio_Upper <- exp(pw[[hi]])
  }
  pw$Estimand <- if (identical(transform, "log")) {
    "ratio of geometric means at the mean study day"
  } else "difference of means at the mean study day (analysis scale)"
  pw
}
