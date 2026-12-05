# Copyright (c) 2026 mouseExperiment Contributors
# Licensed under the MIT License - see LICENSE file

# Shared helper utilities used internally by the Bayesian analysis functions,
# bayesian_tumor_growth() and bayesian_survival().


# ── MCMC diagnostics ───────────────────────────────────────────────────────────

#' Build a standardised MCMC diagnostics data frame from a posterior summary
#'
#' Expects a data frame with columns \code{Parameter}, \code{Rhat},
#' \code{Bulk_ESS}, and \code{Tail_ESS} as produced by the
#' \code{summary(brmsfit)$fixed} workflow used throughout this package.
#' Adds an \code{ESS_per_draw} column (Bulk_ESS / total_draws) when the total
#' number of draws is supplied; ratios < 0.1 indicate an inefficient
#' parameterisation per Stan recommendations.
#' @noRd
make_mcmc_diagnostics <- function(posterior_summary_df, total_draws = NULL) {
  d <- data.frame(
    Parameter = posterior_summary_df$Parameter,
    Rhat      = round(posterior_summary_df$Rhat,     4),
    Bulk_ESS  = round(posterior_summary_df$Bulk_ESS, 0),
    Tail_ESS  = round(posterior_summary_df$Tail_ESS, 0),
    Converged = posterior_summary_df$Rhat <= 1.01,
    # CODE_REVIEW.md DIAGNOSTICS gap (9) — ESS adequacy flag mirrors the
    # Converged flag for ESS. 400 is the de-facto minimum from the Stan
    # team's guidance; below it the posterior is noisier than the chain
    # length suggests.
    ESS_Adequate = (posterior_summary_df$Bulk_ESS >= 400) &
                   (posterior_summary_df$Tail_ESS >= 400),
    stringsAsFactors = FALSE
  )
  if (!is.null(total_draws) && is.numeric(total_draws) && total_draws > 0) {
    d$ESS_per_draw <- round(d$Bulk_ESS / total_draws, 3)
  }
  d
}


#' Extract NUTS sampler-level diagnostics from a brmsfit
#'
#' Surfaces the three first-line Stan/NUTS sampler diagnostics that Rhat /
#' ESS alone cannot detect:
#' \itemize{
#'   \item \code{n_divergent} — number of divergent transitions across all
#'     post-warmup iterations. Any non-zero count signals untrustworthy
#'     posterior near the divergent points. \code{> 0} \emph{should} be
#'     investigated even when Rhat = 1.00.
#'   \item \code{n_max_treedepth} — number of iterations that hit
#'     \code{max_treedepth}. Indicates inefficient exploration (not
#'     incorrect, but slow); reparameterise or raise treedepth.
#'   \item \code{ebfmi_min} — minimum per-chain E-BFMI (energy Bayesian
#'     fraction of missing information). Values < 0.3 indicate the sampler
#'     is struggling to explore the typical set.
#' }
#'
#' \code{clean = TRUE} iff there are no divergences, E-BFMI \eqn{\ge} 0.3, and
#' at most 10 % of iterations hit the maximum treedepth. A few hits make
#' sampling slow, not wrong; saturation (1,210 and 1,998 of 2,000 iterations
#' in CODE_REVIEW.md R25.6, with Rhat 1.57 and an effective sample size of 7
#' in the second) means the sampler did not explore the posterior.
#'
#' Returns a one-row data frame so it can be displayed in a dashboard table
#' alongside the per-parameter diagnostics.
#' @noRd
# Configured max_treedepth for a fitted brms model. Stan's default is 10; brms
# passes it through `control`. Read defensively across backends and fall back to
# the Stan default rather than guessing from the observed draws (R16.1).
.me_max_treedepth <- function(model) {
  if (is.null(model)) return(10)
  cand <- list(
    tryCatch(model$stan_args$control$max_treedepth, error = function(e) NULL),
    tryCatch(model$fit@stan_args[[1]]$control$max_depth, error = function(e) NULL),
    tryCatch(model$fit@stan_args[[1]]$control$max_treedepth, error = function(e) NULL),
    tryCatch(attr(model$fit@sim$samples[[1]], "args")$control$max_depth,
             error = function(e) NULL)
  )
  for (v in cand) {
    if (!is.null(v) && length(v) == 1L && is.finite(as.numeric(v))) {
      return(as.numeric(v))
    }
  }
  10  # Stan default
}

make_nuts_diagnostics <- function(model) {
  default <- data.frame(
    n_divergent     = NA_integer_,
    n_max_treedepth = NA_integer_,
    ebfmi_min       = NA_real_,
    clean           = NA,
    stringsAsFactors = FALSE
  )
  if (is.null(model)) return(default)

  np <- tryCatch(brms::nuts_params(model), error = function(e) NULL)
  if (is.null(np) || !is.data.frame(np) || !"Parameter" %in% colnames(np)) {
    return(default)
  }

  div <- np$Value[np$Parameter == "divergent__"]
  td  <- np$Value[np$Parameter == "treedepth__"]
  n_div <- if (length(div) > 0) as.integer(sum(div > 0, na.rm = TRUE)) else NA_integer_

  # R16.1: this compared each draw against max(td) -- the maximum treedepth the
  # sampler HAPPENED to reach -- rather than against the configured max_treedepth
  # limit. When sampling is healthy and never approaches the limit, that counts
  # every draw at the modal depth as a "hit". A worked case: a two-parameter
  # Weibull AFT whose treedepths were 1, 2 and 3 against a limit of 10 reported
  # 1425 of 1500 draws hitting max treedepth. The true count was zero.
  #
  # The direction of this error is unusual for this review -- it cries wolf
  # rather than staying silent -- but the cost is the same. A number that is
  # always alarming is one nobody can act on, and it hides the genuine
  # saturation it exists to detect.
  max_td_limit <- .me_max_treedepth(model)
  n_maxtd <- if (length(td) > 0 && is.finite(max_td_limit)) {
    as.integer(sum(td >= max_td_limit, na.rm = TRUE))
  } else NA_integer_

  ebfmi <- tryCatch({
    if (utils::packageVersion("brms") >= "2.20.0" &&
        exists("ebfmi", where = asNamespace("brms"))) {
      # R18.1: `ebfmi` is not exported by brms even in versions that have it,
      # so `brms::ebfmi` throws. The exists() guard above has already proved it
      # is present; fetch it from the namespace directly.
      vals <- get("ebfmi", envir = asNamespace("brms"))(model)
      if (length(vals) > 0) min(vals, na.rm = TRUE) else NA_real_
    } else {
      # Fall back to rstan if available
      if (requireNamespace("rstan", quietly = TRUE) && !is.null(model$fit)) {
        vals <- rstan::get_bfmi(model$fit)
        if (length(vals) > 0) min(vals, na.rm = TRUE) else NA_real_
      } else NA_real_
    }
  }, error = function(e) NA_real_)

  saturated <- is.finite(n_maxtd) && length(td) > 0 && n_maxtd > 0.1 * length(td)   # R25.6
  clean_flag <- isTRUE(n_div == 0L) &&
                isTRUE(is.finite(ebfmi) && ebfmi >= 0.3) && !saturated

  data.frame(
    n_divergent     = n_div,
    n_max_treedepth = n_maxtd,
    ebfmi_min       = if (is.finite(ebfmi)) round(ebfmi, 3) else NA_real_,
    clean           = clean_flag,
    stringsAsFactors = FALSE
  )
}


# ── Prior presets ──────────────────────────────────────────────────────────────

#' Return prior hyperparameters for a named prior-strength preset
#'
#' Returns a list with \code{b_sd} (normal SD for fixed-effect coefficients)
#' and \code{exp_rate} (rate for Exponential priors on SD and sigma parameters).
#' Used by bayesian_tumor_growth and bayesian_survival.
#' @noRd
bayes_prior_params <- function(prior_strength) {
  switch(prior_strength,
    skeptical          = list(b_sd = 0.25, exp_rate = 2),
    weakly_informative = list(b_sd = 1.0,  exp_rate = 1),
    informative        = list(b_sd = 0.5,  exp_rate = 2),
    diffuse            = list(b_sd = 2.5,  exp_rate = 0.5),
    stop("Unknown prior_strength: '", prior_strength,
         "'. Expected one of skeptical, weakly_informative, ",
         "informative, diffuse, or manual (manual is handled by the ",
         "caller).")
  )
}


# ── Cage column setup ──────────────────────────────────────────────────────────

#' Validate and resolve a brms backend choice
#'
#' Returns the validated backend choice. \code{"rstan"} (default) is always
#' available because brms imports rstan. \code{"cmdstanr"} requires the
#' cmdstanr package plus a working CmdStan installation; if either is
#' missing we \code{stop()} with a pointer to install instructions rather
#' than silently fall back, so users who chose cmdstanr know why their
#' choice didn't apply.
#'
#' \code{cmdstanr} is the actively-maintained Stan interface (3–10× faster
#' compilation, better diagnostic reporting) and is the recommended backend
#' for a server.
#' @noRd
resolve_brms_backend <- function(backend = c("rstan", "cmdstanr")) {
  backend <- match.arg(backend)
  if (backend == "cmdstanr") {
    if (!requireNamespace("cmdstanr", quietly = TRUE)) {
      stop(
        "backend = 'cmdstanr' requires the cmdstanr package. ",
        "Install it with: ",
        "install.packages('cmdstanr', repos = c('https://mc-stan.org/r-packages/', getOption('repos'))) ",
        "and then a CmdStan toolchain via cmdstanr::install_cmdstan()."
      )
    }
    cmdstan_path <- tryCatch(cmdstanr::cmdstan_path(),
                             error = function(e) NULL)
    if (is.null(cmdstan_path) || !nzchar(cmdstan_path)) {
      stop(
        "backend = 'cmdstanr' is installed but no CmdStan toolchain was ",
        "found. Run cmdstanr::install_cmdstan() once to install it."
      )
    }
  }
  backend
}


#' Empirical coverage of posterior predictive intervals
#'
#' For a fitted brmsfit, simulates from the posterior predictive
#' distribution at the training data points and computes the empirical
#' coverage of nominal 50%, 80%, and 95% intervals against the observed
#' response. Good coverage means \code{empirical / nominal ~ 1}; large
#' deviations indicate model mis-specification.
#'
#' Returns a one-row data frame:
#' \code{cov_50}, \code{cov_80}, \code{cov_95} (empirical coverage as a
#' proportion of training observations falling within the interval), and
#' an \code{n_obs} count. Returns \code{NULL} on failure so the analysis
#' still completes.
#'
#' CODE_REVIEW.md R20.35 / R20.74: a warning no longer discards the result,
#' the draws come from `seed` rather than the global RNG, and `observed`
#' restricts the check to uncensored survival times (a censored time is a
#' lower bound, not an observation to cover).
#'
#' Limitation: this is \emph{in-sample} coverage. It catches obvious
#' mis-specification (e.g. residuals far heavier-tailed than the assumed
#' family) but does not substitute for out-of-sample validation
#' (\code{\link{bayes_loo}} for that).
#' @noRd
bayes_ppc_coverage <- function(model, response_var = NULL, seed = NULL,
                               observed = NULL) {
  if (is.null(model)) return(NULL)
  yrep <- me_keep_warnings(me_with_seed(seed, brms::posterior_predict(model)))$value
  if (is.null(yrep) || !is.matrix(yrep)) return(NULL)

  y_obs <- tryCatch({
    if (is.null(response_var)) {
      brms::standata(model)$Y
    } else {
      model$data[[response_var]]
    }
  }, error = function(e) NULL)
  if (is.null(y_obs) || length(y_obs) != ncol(yrep)) return(NULL)
  if (!is.null(observed) && length(observed) == length(y_obs)) {
    keep  <- !is.na(observed) & observed
    if (!any(keep)) return(NULL)
    y_obs <- y_obs[keep]
    yrep  <- yrep[, keep, drop = FALSE]
  }

  # Per-observation predictive quantile bounds
  q_bounds <- apply(yrep, 2L, function(col) {
    stats::quantile(col, c(0.025, 0.10, 0.25, 0.75, 0.90, 0.975),
                    names = FALSE, na.rm = TRUE)
  })
  # q_bounds is 6 x n_obs (rows: q025, q10, q25, q75, q90, q975)
  cov50 <- mean(y_obs >= q_bounds[3L, ] & y_obs <= q_bounds[4L, ], na.rm = TRUE)
  cov80 <- mean(y_obs >= q_bounds[2L, ] & y_obs <= q_bounds[5L, ], na.rm = TRUE)
  cov95 <- mean(y_obs >= q_bounds[1L, ] & y_obs <= q_bounds[6L, ], na.rm = TRUE)

  data.frame(
    cov_50  = round(cov50, 4),
    cov_80  = round(cov80, 4),
    cov_95  = round(cov95, 4),
    n_obs   = as.integer(length(y_obs)),
    stringsAsFactors = FALSE
  )
}


#' Posterior probability of direction for emmeans contrasts on a brmsfit
#'
#' Returns a numeric vector of length \code{ncol(contrast_draws)} with the
#' probability that each contrast's effect is in its dominant direction.
#' Reports \code{max(P(effect > 0), P(effect < 0))} — the directional
#' posterior probability that replaces the awkward "does the 95% CrI exclude
#' zero?" interpretation with a quantitative posterior statement.
#'
#' Implementation pulls posterior draws via \code{emmeans::as.mcmc.emmGrid}
#' (which works for brms emmGrid objects). Falls back to \code{NA_real_}
#' when draws can't be extracted.
#' @noRd
emm_p_direction <- function(emm_or_contrast, n_contrasts = NULL) {
  default <- if (is.null(n_contrasts)) NA_real_ else rep(NA_real_, n_contrasts)
  if (is.null(emm_or_contrast)) return(default)
  draws_mat <- tryCatch({
    mc <- emmeans::as.mcmc.emmGrid(emm_or_contrast)
    as.matrix(mc)
  }, error = function(e) NULL)
  if (is.null(draws_mat) || !is.matrix(draws_mat)) return(default)
  vapply(seq_len(ncol(draws_mat)), function(j) {
    x <- draws_mat[, j]
    p_pos <- mean(x > 0, na.rm = TRUE)
    round(max(p_pos, 1 - p_pos), 4)
  }, numeric(1L))
}


#' Posterior Bayesian R^2 summary for a brmsfit
#'
#' Returns the Estimate, Est.Error, and 95% CrI of \code{brms::bayes_R2}
#' as a one-row data frame. The Bayesian analogue of OLS R^2: a posterior
#' distribution of variance explained, not a point estimate. Returns
#' \code{NULL} when the model can't be evaluated.
#' @noRd
bayes_r2_summary <- function(model) {
  if (is.null(model)) return(NULL)
  # R20.35: a warning used to discard the result.
  r2 <- me_keep_warnings(brms::bayes_R2(model, summary = TRUE))$value
  if (is.null(r2) || !is.matrix(r2)) return(NULL)
  data.frame(
    Estimate     = round(unname(r2["R2", "Estimate"]),  4),
    Est_Error    = round(unname(r2["R2", "Est.Error"]), 4),
    Lower_95_CrI = round(unname(r2["R2", "Q2.5"]),      4),
    Upper_95_CrI = round(unname(r2["R2", "Q97.5"]),     4),
    stringsAsFactors = FALSE
  )
}


#' PSIS-LOO cross-validation + Pareto-k diagnostics for a brmsfit
#'
#' Returns a one-row data frame with the standard summary plus a per-mouse
#' \code{pareto_k} vector. The Bayesian counterparts of AIC (\code{elpd_loo})
#' and Cook's distance (a high \code{pareto_k} flags an influential
#' observation). Returns \code{NULL} on an error so the analysis still
#' returns a result list.
#'
#' CODE_REVIEW.md R20.35: brms and loo warn whenever an observation is
#' influential, and the warning used to discard the whole result, so
#' \code{n_high_k} could only ever be 0: the influence tables came up empty
#' exactly when they should have shown something. Warnings are now kept in
#' \code{warnings}. The threshold for a high k depends on the number of
#' draws S, \eqn{\min(1 - 1/\log_{10} S, 0.7)} (0.667 at S = 1,000), as in
#' loo 2.6.
#'
#' \itemize{
#'   \item \code{elpd_loo} — expected log pointwise predictive density.
#'         Use for model comparison via \code{loo::loo_compare()}.
#'   \item \code{p_loo} — effective number of parameters; if larger than the
#'         actual parameter count, the model may be mis-specified.
#'   \item \code{looic} — \code{-2 * elpd_loo}; on the AIC/BIC scale.
#'   \item \code{k_threshold} — the Pareto-k threshold used.
#'   \item \code{n_high_k} — count of observations with Pareto-k above it.
#'         These are the mice / data points the LOO approximation can't
#'         reliably estimate; investigate them individually.
#'   \item \code{pareto_k} — list-column with the full per-observation
#'         Pareto-k vector.
#'   \item \code{warnings} — the warnings raised, or "".
#'   \item \code{observations} — when given, a list-column with one row per
#'         observation, in the order of \code{pareto_k}, naming the animal and
#'         the measurement (R23.6).
#' }
#'
#' @param observations Optional data frame, one row per observation in the
#'   model's data, e.g. Treatment, ID, Cage, Day and Volume.
#' @noRd
bayes_loo <- function(model, observations = NULL) {
  if (is.null(model)) return(NULL)
  res     <- me_keep_warnings(brms::loo(model, save_psis = TRUE))
  loo_obj <- res$value
  if (is.null(loo_obj) || !is.list(loo_obj)) return(NULL)

  ests <- tryCatch(loo_obj$estimates, error = function(e) NULL)
  pk   <- tryCatch(loo_obj$diagnostics$pareto_k, error = function(e) NULL)
  if (is.null(ests) || is.null(pk)) return(NULL)
  n_draws <- tryCatch(brms::ndraws(model), error = function(e) NA_integer_)
  k_thr   <- me_pareto_k_threshold(n_draws)

  data.frame(
    elpd_loo    = round(unname(ests["elpd_loo", "Estimate"]), 3),
    se_elpd     = round(unname(ests["elpd_loo", "SE"]),       3),
    p_loo       = round(unname(ests["p_loo",    "Estimate"]), 3),
    looic       = round(unname(ests["looic",    "Estimate"]), 3),
    k_threshold = round(k_thr, 3),
    n_high_k    = as.integer(sum(pk > k_thr, na.rm = TRUE)),
    pareto_k    = I(list(pk)),
    warnings    = paste(res$warnings, collapse = " | "),
    # R23.6: which animal and measurement each Pareto-k belongs to, so a
    # flagged observation can be found in the data (it was an index only).
    observations = I(list(if (is.data.frame(observations) && nrow(observations) == length(pk))
                            observations)),
    stringsAsFactors = FALSE
  )
}

#' The Pareto-k threshold for S posterior draws (loo >= 2.6)
#' @noRd
#' @keywords internal
me_pareto_k_threshold <- function(n_draws) {
  if (!is.finite(n_draws) || n_draws < 11) return(0.7)
  min(1 - 1 / log10(n_draws), 0.7)
}

#' Evaluate an expression, keeping its value and its warnings
#'
#' CODE_REVIEW.md R20.35: `tryCatch(..., warning = function(w) NULL)` turned
#' every warning into a missing result. Here a warning is recorded and
#' muffled, and only an error gives `NULL`.
#' @return `list(value, warnings)`.
#' @noRd
#' @keywords internal
me_keep_warnings <- function(expr) {
  warnings <- character(0)
  value <- withCallingHandlers(
    tryCatch(expr, error = function(e) NULL),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  list(value = value, warnings = unique(warnings))
}


#' Resolve cage column, inserting a placeholder when none is supplied
#'
#' Returns a named list with elements \code{df} (possibly modified data frame),
#' \code{cage_column} (resolved column name), and \code{no_cage_mode} (logical).
#' When \code{cage_column} is \code{NULL} or absent from \code{df}, a column
#' named \code{".cage_placeholder"} with all values \code{"1"} is added so that
#' make_mouse_key() and RE formulas always have a valid cage column.
#' @noRd
setup_cage_column <- function(df, cage_column) {
  no_cage_mode <- is.null(cage_column) || !cage_column %in% colnames(df)
  if (no_cage_mode) {
    cage_column       <- ".cage_placeholder"
    df[[cage_column]] <- "1"
  }
  list(df = df, cage_column = cage_column, no_cage_mode = no_cage_mode)
}


# ── Prior vs posterior plot ────────────────────────────────────────────────────

#' Prior and posterior draws of the treatment-effect coefficients
#'
#' Requires \code{sample_prior = "yes"} at fit time. CODE_REVIEW.md R20.40:
#' with per-coefficient priors brms names the prior draws
#' \code{prior_b_<coef>}, and the plot looked only for \code{prior_b}, so
#' "Prior vs. Posterior" showed the posterior alone. Each coefficient now
#' takes its own prior draws, falling back to the class-level ones.
#' @return A long data frame (Parameter, Value, Source), or NULL.
#' @noRd
#' @keywords internal
bayes_prior_posterior_data <- function(model, treatment_column) {
  post <- tryCatch(brms::as_draws_df(model), error = function(e) NULL)
  if (is.null(post)) return(NULL)

  safe_tx <- gsub("([.^$*+?()\\[\\]{}|])", "\\\\\\1", treatment_column,
                  perl = TRUE)
  tx_cols <- grep(paste0("^b_", safe_tx), names(post), value = TRUE)
  if (length(tx_cols) == 0) return(NULL)

  # R23.12: the arms as labelled ("Drug_A Mid + Drug_B x Day"), not brms's
  # names ("Drug_AMidPDrug_B:Day").
  arms <- tryCatch(levels(factor(model$data[[treatment_column]])), error = function(e) character(0))
  clean <- function(x) {
    lab <- bayes_term_labels(sub("^b_", "", x), arms, treatment_column)
    sub(paste0("^", treatment_column, ": "), "", sub(paste0("^b_", treatment_column), "", lab))
  }
  do.call(rbind, lapply(tx_cols, function(col) {
    coef  <- sub("^b_", "", col)
    prior <- if (paste0("prior_b_", coef) %in% names(post)) post[[paste0("prior_b_", coef)]]
             else if ("prior_b" %in% names(post)) post[["prior_b"]]
    rbind(
      data.frame(Parameter = clean(col), Value = post[[col]],
                 Source = "Posterior", stringsAsFactors = FALSE),
      if (!is.null(prior))
        data.frame(Parameter = clean(col), Value = as.numeric(prior),
                   Source = "Prior", stringsAsFactors = FALSE))
  }))
}

#' Prior vs posterior density overlay for treatment-effect coefficients
#'
#' Used by bayesian_tumor_growth() and bayesian_survival(). Built from a data
#' frame, so the plot does not hold the fitted model (R20.80).
#' @noRd
bayes_prior_posterior_plot <- function(model, treatment_column) {
  me_prior_posterior_plot(bayes_prior_posterior_data(model, treatment_column))
}

#' @noRd
#' @keywords internal
me_prior_posterior_plot <- function(plot_df) {
  if (is.null(plot_df) || !nrow(plot_df)) return(NULL)
  plot_df$Source <- factor(plot_df$Source, levels = c("Prior", "Posterior"))

  ggplot2::ggplot(
    plot_df,
    ggplot2::aes(
      x      = .data[["Value"]],
      fill   = .data[["Source"]],
      colour = .data[["Source"]]
    )
  ) +
    ggplot2::geom_density(alpha = 0.35, linewidth = 0.6) +
    ggplot2::geom_vline(
      xintercept = 0, linetype = "dashed",
      colour = "grey30", linewidth = 0.5
    ) +
    ggplot2::facet_wrap(~ Parameter, scales = "free") +
    ggplot2::scale_fill_manual(
      values = c(Prior = "grey60", Posterior = "steelblue"), drop = FALSE
    ) +
    ggplot2::scale_colour_manual(
      values = c(Prior = "grey40", Posterior = "steelblue4"), drop = FALSE
    ) +
    ggplot2::labs(
      title    = "Prior vs. Posterior Distributions",
      subtitle = paste0(
        "Treatment-effect coefficients; dashed line = no effect (0)"
      ),
      x      = "Coefficient value",
      y      = "Density",
      fill   = NULL,
      colour = NULL
    ) +
    ggplot2::theme_classic(base_size = 14) +
    ggplot2::theme(legend.position = "top")
}

# ── Plots that do not hold the model (CODE_REVIEW.md R20.80) ──────────────────
#
# A ggplot keeps the environment it was built in. Built inside the fitting
# function, every plot held the brmsfit, so a result with `model = NULL` still
# serialised to 30.8 MB. These builders receive only the data they draw.

#' The headline posterior draws: fixed effects, group-level SDs and
#' correlations, and the family's auxiliary parameters
#'
#' Small (a few hundred kB), so a caller can draw trace, rank and density plots
#' without keeping the fitted model.
#' @return A `draws_array`, or NULL.
#' @noRd
#' @keywords internal
me_headline_draws <- function(model) {
  d <- tryCatch(posterior::as_draws_array(model), error = function(e) NULL)
  if (is.null(d)) return(NULL)
  v <- posterior::variables(d)
  keep <- v[grepl("^(b_|sd_|cor_|sigma$|shape$)", v)]
  if (!length(keep)) return(NULL)
  posterior::subset_draws(d, variable = keep)
}

#' @noRd
#' @keywords internal
me_draws_area_plot <- function(draws) {
  if (is.null(draws)) return(NULL)
  tryCatch(bayesplot::mcmc_areas(draws, prob = 0.95), error = function(e) NULL)
}

#' @noRd
#' @keywords internal
me_draws_trace_plot <- function(draws) {
  if (is.null(draws)) return(NULL)
  tryCatch(bayesplot::mcmc_trace(draws), error = function(e) NULL)
}

#' Posterior predictive density overlay from a seeded sample of draws
#'
#' @param observed Optional logical: the observations to show (uncensored
#'   survival times).
#' @noRd
#' @keywords internal
me_ppc_plot <- function(model, seed = NULL, ndraws = 50L, observed = NULL) {
  if (is.null(model)) return(NULL)
  yrep <- me_keep_warnings(me_with_seed(seed, brms::posterior_predict(
    model, ndraws = min(ndraws, brms::ndraws(model)))))$value
  y <- tryCatch(brms::standata(model)$Y, error = function(e) NULL)
  if (is.null(yrep) || is.null(y) || ncol(yrep) != length(y)) return(NULL)
  if (!is.null(observed) && length(observed) == length(y)) {
    keep <- !is.na(observed) & observed
    y <- y[keep]; yrep <- yrep[, keep, drop = FALSE]
  }
  me_ppc_plot_from(as.numeric(y), yrep)
}

#' @noRd
#' @keywords internal
me_ppc_plot_from <- function(y, yrep) {
  tryCatch(bayesplot::ppc_dens_overlay(y, yrep), error = function(e) NULL)
}


# ── Data-scaled, per-coefficient priors ───────────────────────────────────────
#
# CODE_REVIEW.md R3.8 / G.5 — the prior block was
#
#   prior_string(paste0("normal(0, ", b_sd, ")"),       class = "b")
#   prior_string(paste0("normal(0, ", b_sd * 2.5, ")"), class = "Intercept")
#
# which has two problems.
#
# (a) One prior for coefficients on incommensurable scales. `class = "b"`
#     applied a single normal(0, b_sd) to every fixed effect in
#     `Volume ~ Treatment * Day`: the Treatment main effects (differences in log
#     volume, plausibly +/-0.5), the Day slope (log growth per day, ~0.10-0.25)
#     and the Treatment:Day interactions (differences in growth rate,
#     ~0.01-0.08). Under the default prior_strength = "skeptical" (b_sd = 0.25)
#     the prior was meaningfully informative on the main effect but effectively
#     flat on the interaction — the parameter the whole analysis exists to
#     estimate. The prior-strength ladder did not do what its name promised:
#     "skeptical" was not skeptical about the treatment effect.
#
# (b) The Intercept prior ignored the response scale. The maintainer confirms
#     mm3 is the common input unit; for the package's own master_synthetic_data
#     that is log-volume 2.26-8.35, centred near 5.5, so the "skeptical"
#     Intercept prior normal(0, 0.625) sat about nine prior SDs from the data.
#     brms's own default is data-scaled (student_t(3, median(y), 2.5*mad(y)))
#     for exactly this reason. With a few hundred observations the likelihood
#     dominates the point estimate, but the prior predictive is nonsense
#     (tumours of ~1 mm3) and prior_posterior_plot — the package's own
#     prior-sensitivity tool — showed extreme conflict on every real dataset.
#
# The fix reinterprets `b_sd` as the prior SD on the *total log-fold change over
# the study duration*, which is unit-free and interpretable, then divides by the
# observed time span to get the per-day slope and interaction scales. That makes
# the ladder invariant to whether time is recorded in days, weeks or hours, and
# gives "skeptical" a concrete meaning: a total treatment-vs-control difference
# of exp(0.25) ~ 1.3x is already a large effect under it.

#' Prior scale constants derived from the data
#'
#' Split out from \code{bayes_scaled_priors()} so the arithmetic is unit-testable
#' without brms installed (the Bayesian paths skip when brms is absent, which
#' would otherwise leave this logic unexercised).
#'
#' @param y Numeric response on the modelling scale.
#' @param tt Numeric time covariate.
#' @param prior_strength Non-manual preset name.
#' @param log_scale FALSE when the response is raw or square-root volume:
#'   the main-effect width is then multiplied by the response's MAD (R20.41).
#' @return List with `response_median`, `response_mad`, `time_span`,
#'   `b_sd_total`, `b_sd_per_time`, `intercept_sd`, `aux_rate`.
#' @noRd
#' @keywords internal
bayes_prior_scales <- function(y, tt, prior_strength, log_scale = TRUE) {
  pp   <- bayes_prior_params(prior_strength)
  b_sd <- pp$b_sd

  y <- as.numeric(y); y <- y[is.finite(y)]
  if (length(y) == 0L) stop("Response has no finite values.", call. = FALSE)

  y_med <- stats::median(y)
  # mad() can be 0 with heavily tied data; fall back to sd, then to 1.
  y_mad <- stats::mad(y)
  if (!is.finite(y_mad) || y_mad <= 0) y_mad <- stats::sd(y)
  if (!is.finite(y_mad) || y_mad <= 0) y_mad <- 1

  tt <- as.numeric(tt); tt <- tt[is.finite(tt)]
  time_span <- if (length(tt) > 1L) diff(range(tt)) else 1
  if (!is.finite(time_span) || time_span <= 0) time_span <- 1

  # Scale unit for slope / interaction coefficients: the slope that would
  # traverse the entire observed response range over the study. No real slope can
  # much exceed it, so a prior at ~1x this is weakly informative — it rules out
  # the absurd without fighting the plausible.
  #
  # This must NOT reuse the `b_sd` ladder. `b_sd` is a width for coefficients on
  # the response's own scale (log-ratios, group-mean differences), where 0.25
  # for "skeptical" is sensible. Applying 0.25 to a per-time slope scale makes
  # the prior 5-20x too tight: on the package's own body-weight fixture the true
  # interaction is 0.14 g/day, and 0.25 * mad(y) / span put the prior 21 SDs
  # away from it — the same defect as the original fixed Intercept prior, in the
  # opposite direction. Verified empirically across both the gram scale and the
  # log-volume scale: only a multiplier near 1x this unit keeps "skeptical"
  # within ~1-2 SDs of a real effect on both.
  y_range   <- diff(range(y))
  if (!is.finite(y_range) || y_range <= 0) y_range <- y_mad
  rate_unit <- y_range / time_span
  rate_mult <- switch(prior_strength,
    skeptical          = 1.0,
    informative        = 1.5,
    weakly_informative = 2.0,
    diffuse            = 5.0,
    2.0
  )

  list(
    response_median = y_med,
    response_mad    = y_mad,
    response_range  = y_range,
    time_span       = time_span,
    # Width for coefficients on the response scale (group-mean differences).
    # CODE_REVIEW.md R20.41: the ladder's widths are log-fold changes, so on
    # a raw or square-root scale they are multiplied by the response's spread.
    # In raw mm3, normal(0, 0.25) pinned the treatment main effect at 0.003
    # against 323 from lmer; the log scale (the dashboard's) is unchanged.
    b_sd_total      = if (isTRUE(log_scale)) b_sd else b_sd * y_mad,
    # Width for per-time-unit coefficients (the Day slope and the
    # Treatment:Day interactions). Scales with the response range and inversely
    # with the study duration, so it is invariant to both the response units and
    # the time units.
    b_sd_per_time   = rate_mult * rate_unit,
    rate_unit       = rate_unit,
    rate_multiplier = rate_mult,
    intercept_sd    = 2.5 * y_mad,
    aux_rate        = pp$exp_rate / max(y_mad, 1e-6)
  )
}

#' Build data-scaled, per-coefficient priors for a brms LMM
#'
#' @param formula The brms formula.
#' @param data The modelling data frame (post-transform).
#' @param response Name of the response column on the modelling scale.
#' @param prior_strength One of the non-manual presets.
#' @param time_column Name of the time covariate, used to identify slope and
#'   interaction coefficients and to scale them by the study span.
#' @param include_sd Logical; add a `class = "sd"` prior (random effects present).
#' @param log_scale Logical; FALSE when the response is raw or square-root
#'   volume (R20.41).
#' @return A `brmsprior` object, with the Stan data it names in attribute
#'   `me_stanvars` and the scale constants in `me_prior_scaling`.
#' @noRd
#' @keywords internal
bayes_scaled_priors <- function(formula, data, response, prior_strength,
                                time_column = "Day", include_sd = TRUE,
                                log_scale = TRUE) {
  sc <- bayes_prior_scales(data[[response]], data[[time_column]],
                           prior_strength, log_scale = log_scale)

  # Discover the actual coefficient names rather than guessing at them.
  gp <- tryCatch(brms::get_prior(formula, data = data),
                 error = function(e) NULL)
  b_coefs <- if (!is.null(gp)) {
    unique(gp$coef[gp$class == "b" & nzchar(gp$coef)])
  } else character(0)

  # CODE_REVIEW.md R20.78 -- the data-scaled values used to be pasted into the
  # Stan code as literals, so no two datasets shared a compiled model and
  # every fit spent about 20 s compiling. The priors now name Stan data
  # variables, declared with `stanvars`, so the code depends only on the
  # model's structure and `me_brm()` can reuse a compiled model.
  priors <- c(
    # Intercept on the response scale, as brms does by default.
    brms::prior_string("normal(me_int_mu, me_int_sd)", class = "Intercept"),
    # Blanket fallback for any coefficient not matched below.
    brms::prior_string("normal(0, me_b_sd)", class = "b")
  )

  # Slope and interaction coefficients get the per-day scale.
  rate_coefs <- b_coefs[b_coefs == time_column |
                          grepl(paste0("(^|:)", time_column, "($|:)"), b_coefs)]
  for (cf in rate_coefs) {
    priors <- c(priors, brms::prior_string("normal(0, me_rate_sd)",
                                           class = "b", coef = cf))
  }

  # Residual and random-effect SDs scaled to the response's spread.
  priors <- c(priors, brms::prior_string("exponential(me_aux_rate)",
                                         class = "sigma"))
  if (isTRUE(include_sd)) {
    priors <- c(priors, brms::prior_string("exponential(me_aux_rate)",
                                           class = "sd"))
  }

  sc$rate_coefficients <- rate_coefs
  attr(priors, "me_stanvars") <- me_prior_stanvars(c(
    me_int_mu   = sc$response_median,
    me_int_sd   = sc$intercept_sd,
    me_b_sd     = sc$b_sd_total,
    me_rate_sd  = sc$b_sd_per_time,
    me_aux_rate = sc$aux_rate))
  attr(priors, "me_prior_scaling") <- sc
  priors
}

#' Prior hyperparameters as Stan data
#' @param values Named numeric vector.
#' @return A `stanvars` object declaring each value in the data block.
#' @noRd
#' @keywords internal
me_prior_stanvars <- function(values) {
  sv <- NULL
  for (nm in names(values)) {
    one <- brms::stanvar(as.numeric(values[[nm]]), name = nm)
    sv  <- if (is.null(sv)) one else sv + one
  }
  sv
}

#' Prior strings with their Stan data values filled in, for reporting
#' @noRd
#' @keywords internal
me_fill_prior_values <- function(x, stanvars) {
  if (is.null(stanvars) || !length(x)) return(x)
  for (sv in stanvars) {
    if (is.null(sv$name) || is.null(sv$sdata)) next
    x <- gsub(paste0("\\b", sv$name, "\\b"), format(signif(sv$sdata, 4)), x,
              perl = TRUE)
  }
  x
}


# ── Compiled-model cache (CODE_REVIEW.md R20.78) ───────────────────────────────
#
# brms compiles a Stan model on every brm() call, about 20 s, while sampling a
# study of this size takes about a second per chain. With the prior values
# passed as data, two fits whose models have the same structure share their
# Stan code, and the second reuses the first's compiled model through
# update(recompile = FALSE). The draws are identical to a fresh fit's with the
# same seed (tested). The cache lives in the R process (in the dashboard, the
# background worker), keyed by the Stan code and backend, and keeps a copy of
# each fit without its draws.
#
# R23.29: it can also live on disk, so a compiled model outlives the process.
# The dashboard's worker restarts when a fit is cancelled, and the server's
# container on every deploy; each then compiled again, about two minutes and
# 3 GB on the server. Off unless a directory is given, by
# options(mouseExperiment.model_cache_dir =) or the environment variable
# MOUSEEXPERIMENT_MODEL_CACHE (the server image sets it). The key adds what a
# compiled model depends on beyond its Stan code: the versions of the packages
# that compiled it, R, the platform and the compiler flags, so a model built
# under another version is never loaded (it could crash the process rather
# than fail). rstan only: a cmdstanr model points to an executable in a
# temporary folder that does not outlive the process. Use a directory only the
# app can write: a cached model is an R object and is loaded as one.

.me_model_cache <- new.env(parent = emptyenv())

#' The disk cache's directory, or NULL when it is off (R23.29)
#' @noRd
me_model_cache_dir <- function() {
  d <- getOption("mouseExperiment.model_cache_dir", Sys.getenv("MOUSEEXPERIMENT_MODEL_CACHE", ""))
  if (!is.character(d) || length(d) != 1L || !nzchar(d)) return(NULL)
  if (!dir.exists(d) && !dir.create(d, recursive = TRUE, showWarnings = FALSE)) return(NULL)
  if (file.access(d, 2L) != 0L) return(NULL)
  d
}

#' What a compiled model depends on beyond its Stan code (R23.29)
#' @noRd
me_model_build_env <- function() {
  ver <- function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_)
  flags <- function(f) if (nzchar(f) && file.exists(f)) readLines(f, warn = FALSE) else character(0)
  list(r = R.version.string, platform = R.version$platform,
       packages = vapply(c("brms", "rstan", "StanHeaders", "Rcpp", "RcppEigen", "RcppParallel", "BH"),
                         ver, ""),
       makevars = c(flags(Sys.getenv("R_MAKEVARS_USER")),
                    flags(file.path(Sys.getenv("HOME"), ".R", "Makevars"))))
}

#' A compiled model from the disk cache, into the session's cache, or NULL
#' @noRd
me_model_cache_read <- function(key) {
  d <- me_model_cache_dir()
  if (is.null(d)) return(NULL)
  f <- file.path(d, paste0(key, ".rds"))
  if (!file.exists(f)) return(NULL)
  entry <- tryCatch(readRDS(f), error = function(e) NULL)
  if (!is.list(entry) || !inherits(entry$template, "brmsfit")) {
    unlink(f)
    return(NULL)
  }
  Sys.setFileTime(f, Sys.time())   # recently used: kept when the cache is pruned
  assign(key, list(template = entry$template, cached_at = Sys.time(), from_disk = TRUE),
         envir = .me_model_cache)
  .me_model_cache[[key]]
}

#' Write a compiled model to the disk cache; keep the most recently used
#' @noRd
me_model_cache_write <- function(key, template) {
  d <- me_model_cache_dir()
  if (is.null(d)) return(invisible(FALSE))
  f <- file.path(d, paste0(key, ".rds"))
  tmp <- tempfile("model_", tmpdir = d, fileext = ".tmp")
  ok <- tryCatch({
    saveRDS(list(template = template, cached_at = Sys.time()), tmp)
    file.rename(tmp, f)   # another process reads a whole file or none
  }, error = function(e) FALSE)
  unlink(tmp)
  files <- list.files(d, pattern = "[.]rds$", full.names = TRUE)
  n_max <- getOption("mouseExperiment.model_cache_disk_size", 40L)
  if (length(files) > n_max) {
    old <- files[order(file.mtime(files))][seq_len(length(files) - n_max)]
    unlink(old)
  }
  invisible(isTRUE(ok))
}

#' How many processes a brms fit's chains run in (R25.45)
#'
#' One per chain, as before, unless fewer are set: the option
#' `mouseExperiment.cores`, the environment variable `MOUSEEXPERIMENT_CORES`,
#' or the option `mc.cores` (which brms itself reads). A shared server sets
#' one of them so that each fit takes no more than its share; `cores = chains`
#' was fixed.
#' @param chains Number of chains.
#' @noRd
#' @keywords internal
me_brm_cores <- function(chains) {
  pick <- function(x) {
    x <- suppressWarnings(as.integer(x))
    if (length(x) == 1L && !is.na(x) && x >= 1L) x
  }
  n <- pick(getOption("mouseExperiment.cores")) %||%
       pick(Sys.getenv("MOUSEEXPERIMENT_CORES", "")) %||%
       pick(getOption("mc.cores")) %||% as.integer(chains)
  as.integer(max(1L, min(as.integer(chains), n)))
}

#' Fit a brms model, reusing a compiled model with the same Stan code
#'
#' Options: `mouseExperiment.cache_compiled_models` (default TRUE),
#' `mouseExperiment.model_cache_size` (default 6 models in the session), and
#' for the disk cache (R23.29) `mouseExperiment.model_cache_dir` (or the
#' environment variable `MOUSEEXPERIMENT_MODEL_CACHE`; default off) and
#' `mouseExperiment.model_cache_disk_size` (default 40 models).
#' @return The brmsfit, with attribute `me_model_reused` (TRUE when a
#'   compiled model was reused).
#' @noRd
#' @keywords internal
me_brm <- function(formula, data, prior, stanvars = NULL, family = NULL,
                   chains = 4L, iter = 1500L, warmup = 1000L, seed = 42L,
                   backend = "rstan", silent = 2L, refresh = 0L,
                   control = list(adapt_delta = 0.95)) {
  family  <- if (is.null(family)) stats::gaussian() else family
  caching <- isTRUE(getOption("mouseExperiment.cache_compiled_models", TRUE))
  key <- if (caching) tryCatch({
    code <- brms::make_stancode(formula, data = data, family = family,
                                prior = prior, stanvars = stanvars,
                                sample_prior = "yes")
    rlang::hash(list(backend, as.character(code), me_model_build_env()))
  }, error = function(e) NULL)

  entry    <- if (!is.null(key)) .me_model_cache[[key]]
  # R23.29: not in this session: on disk, from an earlier one?
  if (is.null(entry) && !is.null(key) && identical(backend, "rstan"))
    entry <- me_model_cache_read(key)
  template <- if (!is.null(entry)) entry$template
  if (!is.null(template)) {
    fit <- tryCatch(suppressMessages(stats::update(
      template, newdata = data, prior = prior, stanvars = stanvars,
      recompile = FALSE, chains = chains, cores = me_brm_cores(chains), iter = iter,
      warmup = warmup, seed = seed, silent = silent, refresh = refresh,
      control = control)),
      error = function(e) NULL)
    if (inherits(fit, "brmsfit")) {
      attr(fit, "me_model_reused") <- TRUE
      return(fit)
    }
    # A cached model that cannot be reused is dropped, and compiled again.
    rm(list = key, envir = .me_model_cache)
    if (isTRUE(entry$from_disk)) unlink(file.path(me_model_cache_dir(), paste0(key, ".rds")))
  }

  fit <- tryCatch(
    brms::brm(formula = formula, data = data, family = family,
              prior = prior, stanvars = stanvars, sample_prior = "yes",
              chains = chains, cores = me_brm_cores(chains), iter = iter,
              warmup = warmup, seed = seed, backend = backend,
              silent = silent, refresh = refresh, control = control),
    error = function(e) {
      # A compile that fails for a known clash of versions says what to do,
      # not "invalid connection" or a page of compiler output.
      if (identical(backend, "rstan") && is_stan_compile_error(e) && stan_eigen_clash())
        stop(stan_eigen_clash_condition(e))
      stop(e)
    })
  if (!is.null(key)) me_model_cache_put(key, fit, disk = identical(backend, "rstan"))
  attr(fit, "me_model_reused") <- FALSE
  fit
}

#' Do the installed RcppEigen and StanHeaders break every rstan compile?
#'
#' RcppEigen 0.5.0.1-1 (CRAN, 2026-12-03) brings Eigen 5. With StanHeaders
#' 2.32.10, no rstan model compiles: its Eigen plugins use the macro
#' `EIGEN_EMPTY_STRUCT_CTOR`, which Eigen 5 removed. StanHeaders 2.39.1.1
#' defines the macro. On Linux (x86_64, gcc: CI on 2026-12-04) it still fails,
#' in Stan's sampler code (`dense_e_metric.hpp`); on an Apple silicon Mac it
#' compiles. The check runs only after a compile has failed, so where the pair
#' works it never fires. cmdstanr is not affected: CmdStan has its own Eigen.
#'
#' The upper bound is the newest StanHeaders known to fail, so a StanHeaders
#' release turns the check off. If that release still fails, the compiler's
#' error comes through as before; the bound is raised then.
#' @param rcppeigen,stanheaders The installed versions, or NULL.
#' @return TRUE when the two installed versions clash.
#' @noRd
#' @keywords internal
stan_eigen_clash <- function(
    rcppeigen = tryCatch(utils::packageVersion("RcppEigen"), error = function(e) NULL),
    stanheaders = tryCatch(utils::packageVersion("StanHeaders"), error = function(e) NULL)) {
  if (is.null(rcppeigen) || is.null(stanheaders)) return(FALSE)
  package_version(rcppeigen) >= "0.5.0" && package_version(stanheaders) <= "2.39.1.1"
}

#' Did a brms fit fail while rstan compiled its model?
#'
#' rstan reports a failed compile in one of two ways: `compileCode()` with the
#' compiler's output, or, when its output sink is closed while unwinding,
#' `sink()`'s "invalid connection".
#' @param e A condition.
#' @noRd
#' @keywords internal
is_stan_compile_error <- function(e) {
  txt <- paste(c(conditionMessage(e), deparse(conditionCall(e))), collapse = " ")
  grepl("compil|invalid connection|EIGEN_", txt, ignore.case = TRUE)
}

#' The repository snapshot that has RcppEigen 0.3.4.0.2 for every platform
#' (binaries for Windows and macOS, the source for Linux): the day before
#' 0.5.0.1-1 was published.
#' @noRd
STAN_EIGEN_FIX_REPO <- "https://packagemanager.posit.co/cran/2026-12-02"

#' What to do about the RcppEigen and StanHeaders clash, in plain words
#'
#' The package's form names the cmdstanr backend; the dashboard's form does not
#' (the dashboard always uses rstan) and has no line breaks.
#' @param dashboard TRUE for the dashboard's form.
#' @noRd
#' @keywords internal
stan_eigen_clash_message <- function(dashboard = FALSE) {
  ver <- function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) "?")
  install <- sprintf('install.packages("RcppEigen", repos = "%s")', STAN_EIGEN_FIX_REPO)
  cause <- paste0(
    "Your data are not the cause: on this computer, RcppEigen ", ver("RcppEigen"),
    " does not work with StanHeaders ", ver("StanHeaders"),
    ", which rstan uses to compile every model.")
  if (isTRUE(dashboard))
    return(paste0(
      "The Bayesian model could not be compiled. ", cause,
      " To fix it, install RcppEigen 0.3.4.0.2 (the release before 0.5): run ",
      install, " in R, then restart R and the dashboard. ",
      "The frequentist models are not affected."))
  paste0(
    "The Bayesian model could not be compiled. ", cause, "\n",
    "To fix it, install RcppEigen 0.3.4.0.2 (the release before 0.5), then restart R:\n",
    "  ", install, "\n",
    "Or fit with backend = \"cmdstanr\", which has its own copy of Eigen. ",
    "Frequentist analyses are not affected. Until a StanHeaders release fixes this, ",
    "keep RcppEigen at 0.3.4.0.2 when you update packages.")
}

#' The error a failed compile becomes when the versions clash
#' @param parent The original error.
#' @noRd
#' @keywords internal
stan_eigen_clash_condition <- function(parent) {
  structure(
    class = c("mouseExperiment_stan_eigen_clash", "error", "condition"),
    list(message = stan_eigen_clash_message(), call = NULL, parent = parent))
}

#' @noRd
#' @keywords internal
me_model_cache_put <- function(key, fit, disk = FALSE) {
  template <- me_model_template(fit)
  assign(key, list(template = template, cached_at = Sys.time()),
         envir = .me_model_cache)
  if (isTRUE(disk)) me_model_cache_write(key, template)   # R23.29
  n_max <- getOption("mouseExperiment.model_cache_size", 6L)
  keys  <- ls(.me_model_cache, all.names = TRUE)
  if (length(keys) > n_max) {
    when <- vapply(keys, function(k) as.numeric(.me_model_cache[[k]]$cached_at),
                   numeric(1L))
    rm(list = keys[order(when)][seq_len(length(keys) - n_max)],
       envir = .me_model_cache)
  }
  invisible(NULL)
}

#' A cached model without the study it was fitted to
#'
#' CODE_REVIEW.md R25.7: the cached fit dropped only the draws. It kept the
#' data (every row: volume, arm, day, animal key, cage), the animal and cage
#' names again in `ranef`, `basis` and the parameter names, and the fitting
#' function's frame in the formula's environment. On the server the cache is a
#' volume that outlives deploys, so users' studies stayed on disk. A later fit
#' needs only the compiled model and the model's structure: `update(newdata =)`
#' rebuilds everything else from the new data, with identical draws.
#'
#' @param fit A brmsfit.
#' @return The brmsfit, with two placeholder rows for data, no draws, no
#'   parameter names, levels, basis or stanvars, and formula environments set to
#'   the base environment.
#' @noRd
me_model_template <- function(fit) {
  t <- fit
  t$fit@sim$samples <- NULL
  t$fit@sim$fnames_oi <- character(0)
  t$fit@inits <- list()
  # Two placeholder rows of the same column types: no value, label or level
  # from the study.
  d <- fit$data
  t$data <- as.data.frame(lapply(d, function(x) {
    if (is.factor(x)) factor(c("a", "b"))
    else if (is.character(x)) c("a", "b")
    else if (is.logical(x)) c(FALSE, TRUE)
    else if (is.numeric(x)) c(0, 1)
    else x[1:2]
  }), stringsAsFactors = FALSE, optional = TRUE)
  t$basis <- NULL
  t$stanvars <- NULL
  if (!is.null(t$ranef)) {
    attr(t$ranef, "levels") <- NULL
    t$ranef <- me_strip_env(t$ranef)
  }
  # The priors name the arms in their coefficients ("b_TreatmentDrug A"); a
  # later fit passes its own priors.
  if (is.data.frame(t$prior) && "coef" %in% names(t$prior)) {
    t$prior$coef <- ""
    t$prior <- t$prior[!duplicated(t$prior[setdiff(names(t$prior), "prior")]), , drop = FALSE]
  }
  t$formula <- me_strip_env(t$formula)
  t
}

#' Formulas without their environments, recursively
#' @noRd
me_strip_env <- function(x) {
  if (inherits(x, "formula")) {
    environment(x) <- baseenv()
    return(x)
  }
  if (is.list(x)) {
    a <- attributes(x)
    x <- lapply(x, me_strip_env)
    attributes(x) <- a
  }
  x
}

#' Empty the compiled-model cache
#'
#' Fits of the Bayesian models reuse a compiled Stan model when one with the
#' same Stan code was compiled earlier in the R session, which saves the
#' compile (about 20 s on a fast computer, about two minutes on a small
#' server). This empties that cache; set
#' \code{options(mouseExperiment.cache_compiled_models = FALSE)} to turn it off.
#'
#' The cache can also be kept on disk, so that a compiled model outlives the R
#' session: set \code{options(mouseExperiment.model_cache_dir = <a directory>)}
#' or the environment variable \code{MOUSEEXPERIMENT_MODEL_CACHE}, for example
#' to \code{tools::R_user_dir("mouseExperiment", "cache")}. It is off by
#' default. A model compiled under other versions of brms, rstan, StanHeaders,
#' Rcpp or R, on another platform or with other compiler flags is not reused.
#' The rstan backend only. Use a directory only you can write to: the cached
#' models are R objects and are loaded as such.
#' @param disk Also delete the models in the disk cache.
#' @return The number of cached models removed, invisibly.
#' @examples
#' clear_compiled_model_cache()
#' @export
clear_compiled_model_cache <- function(disk = FALSE) {
  keys <- ls(.me_model_cache, all.names = TRUE)
  rm(list = keys, envir = .me_model_cache)
  n <- length(keys)
  d <- if (isTRUE(disk)) me_model_cache_dir()
  if (!is.null(d)) {
    files <- list.files(d, pattern = "[.]rds$", full.names = TRUE)
    unlink(files)
    n <- n + length(files)
  }
  invisible(n)
}

#' Describe the priors actually used, for the methods metadata
#'
#' CODE_REVIEW.md R3.8 — the metadata blocks used to *reconstruct* prior strings
#' from `b_sd` rather than reading the priors that were passed to brms. Once the
#' priors became data-scaled and per-coefficient, reconstruction would have
#' reported something the model never saw — the same reporting-lie class as
#' R3.16 (AUC claiming a transform it did not apply) and R3.19 (log1p vs log).
#' Read the real thing.
#'
#' @param priors A `brmsprior` object.
#' @return A list with one character entry per prior class, plus `all` (the full
#'   table as a data frame) and `scaling` (the derived scale constants when the
#'   priors came from `bayes_scaled_priors()`).
#' @noRd
#' @keywords internal
describe_priors <- function(priors, stanvars = attr(priors, "me_stanvars")) {
  if (is.null(priors)) return(list(all = NULL, scaling = NULL))
  pdf <- tryCatch(as.data.frame(priors), error = function(e) NULL)
  if (is.null(pdf) || !all(c("prior", "class") %in% names(pdf))) {
    return(list(all = NULL, scaling = attr(priors, "me_prior_scaling")))
  }
  # Priors that name Stan data (R20.78) are reported with their values.
  pdf$prior <- me_fill_prior_values(pdf$prior, stanvars)

  fmt <- function(cls) {
    rows <- pdf[pdf$class == cls & nzchar(pdf$prior), , drop = FALSE]
    if (nrow(rows) == 0L) return(NA_character_)
    paste(ifelse(nzchar(rows$coef), paste0(rows$coef, ": "), ""),
          rows$prior, sep = "", collapse = "; ")
  }

  list(
    prior_b         = fmt("b"),
    prior_intercept = fmt("Intercept"),
    prior_sd        = fmt("sd"),
    prior_sigma     = fmt("sigma"),
    prior_shape     = fmt("shape"),
    all             = pdf[nzchar(pdf$prior), c("prior", "class", "coef")],
    scaling         = attr(priors, "me_prior_scaling")
  )
}

#' brms's name for each arm, from brms's own renaming of factor levels
#'
#' brms drops spaces, brackets and quotes from a level and spells out
#' operators: "Drug A + Drug B 10" becomes "DrugAPDrugB10". These are brms's
#' default replacements (its internal `rename()`).
#' @noRd
brms_level_names <- function(x) {
  from <- c(" ", "(", ")", "[", "]", ",", "\"", "'", "?", "+", "-", "*", "/", "^", "=", "$")
  to   <- c(rep("", 9), "P", "M", "MU", "D", "E", "EQ", "USD")
  for (i in seq_along(from)) x <- gsub(from[i], to[i], x, fixed = TRUE)
  x
}

#' Readable names for a brms fit's fixed effects (R22.13)
#'
#' The posterior summary listed brms's names, such as
#' `TreatmentDrugAPDrugB10:Day`; this gives "Treatment: Drug A + Drug B 10 x
#' Day", with the arm as labelled. Terms that are not an arm are unchanged.
#' @param par brms parameter names.
#' @param arms The arm labels.
#' @param factor_name The treatment variable's name in the formula.
#' @noRd
bayes_term_labels <- function(par, arms, factor_name = "Treatment") {
  arms <- unique(as.character(arms))
  lab <- stats::setNames(paste0(factor_name, ": ", arms),
                         paste0(factor_name, brms_level_names(arms)))
  vapply(strsplit(as.character(par), ":", fixed = TRUE), function(p) {
    hit <- p %in% names(lab)
    p[hit] <- lab[p[hit]]
    paste(p, collapse = " \u00d7 ")
  }, character(1L))
}

#' Every parameter a convergence check should cover (R25.45)
#'
#' The fixed effects (`bayes_fixed_summary()`), then each group-level SD and
#' correlation ("Cage: sd(Intercept)") and the family's own parameters
#' (sigma, shape). "Converged" covered the fixed effects only, while the
#' lowest ESS of a fit was often the cage SD (review 2.7.4).
#' @param model A brmsfit.
#' @param arms The arm labels.
#' @return The columns make_mcmc_diagnostics() reads.
#' @noRd
bayes_diagnostic_summary <- function(model, arms) {
  keep <- c("Parameter", "Rhat", "Bulk_ESS", "Tail_ESS")
  fx <- bayes_fixed_summary(model, arms)[, keep, drop = FALSE]
  s <- tryCatch(summary(model), error = function(e) NULL)
  part <- function(df, prefix = "") {
    if (is.null(df) || !nrow(df) || !all(keep[-1] %in% names(df))) return(NULL)
    data.frame(Parameter = paste0(prefix, rownames(df)), df[, keep[-1], drop = FALSE],
               stringsAsFactors = FALSE, row.names = NULL)
  }
  re <- if (!is.null(s$random)) do.call(rbind, lapply(names(s$random), function(g)
    part(as.data.frame(s$random[[g]]), paste0(g, ": "))))
  sp <- if (!is.null(s$spec_pars)) part(as.data.frame(s$spec_pars))
  rbind(fx, re, sp)
}

#' A brms fit's fixed-effects summary, with readable terms
#' @param model A brmsfit.
#' @param arms The arm labels.
#' @noRd
bayes_fixed_summary <- function(model, arms) {
  fixed_df <- as.data.frame(summary(model)$fixed)
  out <- data.frame(Parameter = rownames(fixed_df),
                    Term = bayes_term_labels(rownames(fixed_df), arms),
                    fixed_df, stringsAsFactors = FALSE, check.names = FALSE)
  rownames(out) <- NULL
  names(out)[names(out) == "l-95% CI"] <- "Lower_95_CrI"
  names(out)[names(out) == "u-95% CI"] <- "Upper_95_CrI"
  out
}

