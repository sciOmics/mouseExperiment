# Copyright (c) 2026 mouseExperiment Contributors
# Licensed under the MIT License - see LICENSE file

#' Bayesian Parametric Survival Analysis for Mouse Tumor Experiments
#'
#' Fits a Bayesian parametric survival model via \pkg{brms} / Stan.
#' Complements the frequentist \code{\link{survival_statistics}} with full
#' posterior distributions, 95 % equal-tailed credible intervals (the 2.5th and
#' 97.5th percentiles of the draws), optional cage-level
#' frailty, and survival-curve plots. Four parametric families cover the most
#' common preclinical endpoint distributions.
#'
#' @param df Data frame with one row per animal: its event or censoring
#'   time and event indicator. A longitudinal frame (several rows per animal)
#'   is an error, as in \code{\link{survival_statistics}}; it used to be
#'   fitted with every measurement as a censored "animal" (CODE_REVIEW.md
#'   R20.39).
#' @param time_column Column name for time-to-event (days). Default
#'   \code{"Day"}.
#' @param event_column Column name for event indicator: \code{1} = event
#'   observed, \code{0} = right-censored. Default \code{"Survival_Censor"}.
#'   Matches the convention used by \code{\link{survival_statistics}}.
#' @param treatment_column Column name for treatment group. Default
#'   \code{"Treatment"}.
#' @param id_column Column name for animal ID. Default \code{"ID"}.
#' @param cage_column Column name for cage ID, or \code{NULL} (default).
#'   When supplied and \code{include_cage_effect = TRUE}, a cage-level
#'   frailty (\code{(1 | cage)}) is added to account for between-cage
#'   heterogeneity.
#' @param dose_column Optional dose column. A treatment given at more than one
#'   dose is analysed as one arm per dose (CODE_REVIEW.md R20.30).
#' @param family Parametric distribution for event times:
#'   \describe{
#'     \item{\code{"weibull"}}{(default) Flexible — handles increasing,
#'       decreasing, and constant hazards. Interpretable as both AFT (time
#'       ratio) and PH (hazard ratio).}
#'     \item{\code{"lognormal"}}{Log-normal AFT. Hazard rises then falls —
#'       biologically plausible for treated tumours.}
#'   }
#'   The exponential and gamma families were removed in v0.23.0
#'   (CODE_REVIEW.md R20-K): exponential is Weibull with shape fixed at 1, and
#'   gamma was the family most distorted by the shape prior (R20.38).
#' @param include_cage_effect Logical. When \code{TRUE} (default) and
#'   \code{cage_column} is supplied, a cage-level random intercept (frailty)
#'   is added: \code{(1 | cage)}.
#' @param reference_group Treatment group used as the reference level.
#'   Auto-detected alphabetically if \code{NULL}.
#' @param prior_strength Prior preset for the treatment coefficients (log time
#'   ratios) and the cage frailty SD. The Weibull shape and the log-normal
#'   sigma get the same weakly informative prior under every preset,
#'   \code{lognormal(1, 1)} and \code{exponential(1)}: they describe how
#'   event times are spread, not the treatment effect. Before v0.28.0 the
#'   ladder's \code{exponential(2)} shrank the shape toward 0.5 and pulled
#'   the hazard ratio toward 1 (true shape 6, HR 0.088: shape 3.86, HR 0.246;
#'   CODE_REVIEW.md R20.38).
#'   \describe{
#'     \item{\code{"skeptical"}}{(default) \eqn{b \sim N(0, 0.25)}.
#'       Requires strong data to support large time-ratio differences.}
#'     \item{\code{"weakly_informative"}}{\eqn{b \sim N(0, 1)}.}
#'     \item{\code{"informative"}}{\eqn{b \sim N(0, 0.5)}.}
#'     \item{\code{"diffuse"}}{\eqn{b \sim N(0, 2.5)}.}
#'     \item{\code{"manual"}}{Specify all four \code{prior_*} arguments
#'       directly.}
#'   }
#' @param prior_b brms prior string for fixed-effect coefficients (class
#'   \code{"b"}). Only used when \code{prior_strength = "manual"}.
#' @param prior_intercept brms prior string for the model intercept. Only used
#'   when \code{prior_strength = "manual"}.
#' @param prior_sd brms prior string for the frailty standard deviation (class
#'   \code{"sd"}). Only used when \code{prior_strength = "manual"}.
#' @param prior_aux brms prior string for the auxiliary parameter: \code{shape}
#'   for Weibull; \code{sigma} for log-normal. Only used when
#'   \code{prior_strength = "manual"}.
#' @param n_chains Number of MCMC chains. Default \code{4}.
#' @param n_warmup Warm-up (burn-in) iterations per chain. Default \code{1000}.
#' @param n_iter Post-warmup draws per chain. Default \code{500}.
#' @param seed Integer random seed for reproducibility. Default \code{42}.
#' @param return_model Logical. Return the \code{brmsfit} object? Default
#'   \code{TRUE}.
#' @param plots Logical. Pre-compute diagnostic and survival-curve plots?
#'   Default \code{TRUE}.
#' @param verbose Logical. Show Stan compilation and sampling messages? Default
#'   \code{FALSE}.
#' @param backend brms backend: \code{"rstan"} (default) or \code{"cmdstanr"}.
#'   See \code{\link{bayesian_tumor_growth}} for details.
#' @param control Passed to Stan's sampler; see [bayesian_tumor_growth()].
#'
#' @param priors Optional \code{\link{tg_priors}()} object; its fields
#'   override \code{prior_strength} and the \code{prior_*} arguments
#'   (\code{sigma} sets \code{prior_aux}). It was documented as a list of
#'   \code{brms::prior()} objects, which was never accepted (R20.74).
#' @param mcmc Optional \code{\link{tg_mcmc}()} object overriding
#'   \code{n_chains}, \code{n_warmup}, \code{n_iter}, \code{seed} and
#'   \code{backend}.
#' @return A named list:
#' \describe{
#'   \item{\code{model}}{\code{brmsfit} object, or \code{NULL} when
#'     \code{return_model = FALSE}.}
#'   \item{\code{model_type_used}}{Character \code{"bayes_survival"}.}
#'   \item{\code{family_used}}{The parametric family fitted.}
#'   \item{\code{frailty_used}}{Logical — whether cage frailty was modelled.}
#'   \item{\code{summary}}{Named list of analysis metadata.}
#'   \item{\code{treatment_effects}}{Data frame with columns \code{Group},
#'     \code{Time_Ratio}, \code{Lower_CrI}, \code{Upper_CrI}, \code{HR}
#'     with its credible interval \code{HR_Lower}, \code{HR_Upper} (the
#'     2.5th and 97.5th percentiles of its draws)
#'     (hazard ratio; Weibull only, \code{NA} for log-normal),
#'     \code{Median_Survival}, \code{Events}, \code{Total}, \code{Event_Rate},
#'     \code{Note}. Output schema mirrors \code{\link{survival_statistics}}.}
#'   \item{\code{posterior_summary}}{Data frame of fixed-effect posterior
#'     medians, 2.5 %–97.5 % CrI, Rhat, Bulk_ESS, Tail_ESS.}
#'   \item{\code{mcmc_diagnostics}}{Per-parameter Rhat, ESS, and convergence
#'     flags (Rhat > 1.01 flagged as not converged), for the fixed effects,
#'     the cage SD when a frailty is fitted, and the family's shape or sigma.}
#'   \item{\code{bayes_R2}, \code{ppc_coverage}}{Bayes R-squared and the
#'     posterior predictive coverage; \code{NULL} when any time is censored,
#'     where neither measures the fit (\code{fit_checks_note} says so).}
#'   \item{\code{survival_data}}{Data frame with \code{Time}, \code{Event},
#'     \code{Treatment} — mirrors \code{\link{survival_statistics}}.}
#'   \item{\code{pp_check_plot}}{Posterior predictive density overlay, or
#'     \code{NULL} when \code{plots = FALSE}.}
#'   \item{\code{posterior_dist_plot}}{Treatment-parameter posterior density
#'     areas (bayesplot), or \code{NULL} when \code{plots = FALSE}.}
#'   \item{\code{prior_posterior_plot}}{Density overlay of prior (grey) and
#'     posterior (blue) for each treatment-effect coefficient. A vertical
#'     dashed line marks zero (no effect). \code{NULL} when
#'     \code{plots = FALSE}.}
#'   \item{\code{prior_posterior_data}}{The treatment coefficients' prior and
#'     posterior draws (\code{Parameter}, \code{Value}, \code{Source}), for
#'     [plot_posterior()] and [posterior_hdi()] (R23.12); kept with
#'     \code{plots = FALSE} too.}
#'   \item{\code{mcmc_trace_plot}}{MCMC trace plot, or \code{NULL} when
#'     \code{plots = FALSE}.}
#'   \item{\code{survival_curve_plot}}{Parametric survival curves with 95 %
#'     posterior credible bands overlaid on Kaplan-Meier step functions, or
#'     \code{NULL} when \code{plots = FALSE}.}
#'   \item{\code{posterior_draws}}{The headline posterior draws (fixed
#'     effects, frailty SD, shape or sigma) as a \code{draws_array}, for trace
#'     and rank plots without the model.}
#'   \item{\code{model_reused}}{TRUE when a compiled model from an earlier
#'     fit with the same structure was reused (no compilation).}
#' }
#'
#' @section Effect interpretation:
#' All families are fitted in the AFT (accelerated failure time)
#' parameterisation via \pkg{brms}. Treatment coefficients are on the
#' log(mean survival time)
#' scale; exponentiating gives \strong{time ratios} (TR): TR > 1 means the
#' treated group survives longer. For the Weibull family the \strong{hazard
#' ratio} is also reported: HR = TR\eqn{^{-\kappa}}, computed on each
#' posterior draw with that draw's Weibull shape \eqn{\kappa}, so its median
#' and 95% credible interval (\code{HR_Lower}, \code{HR_Upper}) come from
#' the same draws as the time ratio's. HR < 1 indicates a protective treatment
#' effect. Log-normal is not a proportional-hazards model, so its \code{HR}
#' columns are \code{NA}.
#'
#' @section Frailty:
#' Cage-level frailty \code{(1 | cage)} models unobserved between-cage
#' heterogeneity (e.g., microbiome, handling, cohort). The frailty variance is
#' reported in the \code{posterior_summary} random-effects block.
#'
#' @references
#' Bürkner, P.-C. (2017). brms: An R package for Bayesian multilevel models
#' using Stan. \emph{Journal of Statistical Software}, 80(1), 1–28.
#' \doi{10.18637/jss.v080.i01}
#'
#' @seealso \code{\link{survival_statistics}},
#'   \code{\link{bayesian_tumor_growth}}
#'
#' @importFrom stats as.formula relevel median quantile pnorm
#'   setNames
#' @importFrom ggplot2 ggplot aes geom_density geom_line geom_ribbon geom_step
#'   scale_fill_manual scale_colour_manual scale_y_continuous
#'   facet_wrap labs theme theme_classic
#' @importFrom survival Surv survfit
#' @examples
#' # Fitting compiles a Stan model the first time (about 30 s), so the example
#' # runs only in an interactive session.
#' if (interactive()) {
#' # One row per animal: its last record carries the event indicator.
#' m <- master_synthetic_data[order(master_synthetic_data$ID, master_synthetic_data$Day), ]
#' per_animal <- m[!duplicated(m$ID, fromLast = TRUE), ]
#' fit <- bayesian_survival(per_animal, reference_group = "Vehicle", n_chains = 2,
#'                          n_warmup = 500, n_iter = 250, plots = FALSE)
#' fit$treatment_effects
#' }
#' @export
bayesian_survival <- function(
  df,
  time_column      = "Day",
  event_column     = "Survival_Censor",
  treatment_column = "Treatment",
  id_column        = "ID",
  cage_column      = NULL,
  dose_column      = NULL,
  family              = c("weibull", "lognormal"),
  include_cage_effect = TRUE,
  reference_group  = NULL,
  prior_strength   = c("skeptical", "weakly_informative", "informative",
                       "diffuse", "manual"),
  prior_b          = NULL,
  prior_intercept  = NULL,
  prior_sd         = NULL,
  prior_aux        = NULL,
  n_chains         = 4L,
  n_warmup         = 1000L,
  n_iter           = 500L,
  seed             = 42L,
  return_model     = TRUE,
  plots            = TRUE,
  verbose          = FALSE,
  backend          = c("rstan", "cmdstanr"),
  priors           = NULL,
  mcmc             = NULL,
  control          = list(adapt_delta = 0.95)
) {

  # ── Dependency check ───────────────────────────────────────────────────────

  family         <- match.arg(family)
  prior_strength <- match.arg(prior_strength)
  backend        <- resolve_brms_backend(backend)

  # CODE_REVIEW.md Round 2 D.2 — accept `priors = tg_priors()` /
  # `mcmc = tg_mcmc()` override objects. Note: `priors$sigma` is mapped
  # to `prior_aux` for survival families that use an auxiliary parameter
  # (shape for weibull, etc.); the user can also still set `prior_aux`
  # directly.
  .p <- .resolve_priors(priors, prior_strength, prior_b, prior_intercept,
                        prior_sd, prior_aux)
  prior_strength  <- .p$strength
  prior_b         <- .p$b
  prior_intercept <- .p$intercept
  prior_sd        <- .p$sd
  prior_aux       <- .p$sigma
  .m <- .resolve_mcmc(mcmc, n_chains, n_warmup, n_iter, seed, backend)
  n_chains <- .m$chains
  n_warmup <- .m$warmup
  n_iter   <- .m$iter
  seed     <- .m$seed
  # R20.74: a backend from `mcmc` bypassed the check above.
  backend  <- resolve_brms_backend(.m$backend)

  # ── Column validation ──────────────────────────────────────────────────────
  required_cols <- c(time_column, event_column, treatment_column, id_column)
  missing_cols  <- required_cols[!required_cols %in% colnames(df)]
  if (length(missing_cols) > 0) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
  }

  # R20.30: one arm per dose when a treatment has several (dose_column was ignored).
  if (!is.null(dose_column)) {
    df[[treatment_column]] <- me_arms_with_dose(df[[treatment_column]], df, dose_column,
                                                "bayesian_survival")
  }

  # ── Internal column names (CODE_REVIEW.md R20.43, dashboard R20.D8) ────────
  # brms rejects non-syntactic names and double underscores, which is why every
  # fit on the dashboard's volume-derived events (".__DerivedTime") failed.
  # Copy the columns the model uses into fixed names once, here. The event is
  # read through as.character() so a factor is coded by its labels, not its level
  # codes: 1L - as.integer(factor(c("0", "1"))) turned events into -1 and
  # censored animals into events (R20.62).
  user_event_column <- event_column
  work <- data.frame(
    Time      = as.numeric(df[[time_column]]),
    Event     = suppressWarnings(as.integer(as.character(df[[event_column]]))),
    Treatment = as.character(df[[treatment_column]]),
    ID        = as.character(df[[id_column]]),
    stringsAsFactors = FALSE
  )
  if (!is.null(cage_column) && cage_column %in% names(df)) {
    work$Cage <- as.character(df[[cage_column]])
    if (isTRUE(include_cage_effect)) warn_reused_cage_labels(df, cage_column, treatment_column)   # R22.3
  }
  if (!all(work$Event %in% c(0L, 1L, NA))) {
    stop("'", user_event_column,
         "' must contain only 0 (censored) and 1 (event).")
  }
  # CODE_REVIEW.md R20.39 -- one row per animal, as survival_statistics()
  # requires (R3.14). On master_synthetic_data 619 rows for 48 animals went to
  # brms, 600 of them as censored "animals".
  validate_one_row_per_subject(work, "ID", "Treatment",
                               if ("Cage" %in% names(work)) "Cage",
                               caller = "bayesian_survival()")
  # R25.26: with no event at all, every number would come from the prior.
  if (!any(work$Event %in% 1L)) {
    stop("bayesian_survival(): no animal has an event, so the times say nothing ",
         "beyond the prior. Check the event column, or the volume limit.", call. = FALSE)
  }
  df               <- work
  time_column      <- "Time"
  event_column     <- "Event"
  treatment_column <- "Treatment"
  id_column        <- "ID"
  cage_column      <- if ("Cage" %in% names(df)) "Cage" else NULL

  # ── Cage setup ─────────────────────────────────────────────────────────────
  cage_setup   <- setup_cage_column(df, cage_column)
  df           <- cage_setup$df
  cage_column  <- cage_setup$cage_column
  no_cage_mode <- cage_setup$no_cage_mode
  use_cage_re  <- isTRUE(include_cage_effect) && !no_cage_mode

  # ── Reference group ────────────────────────────────────────────────────────
  # R20.46: shared reference rule (see me_resolve_reference()).
  treatment_groups <- unique(as.character(df[[treatment_column]]))
  reference_group <- me_resolve_reference(treatment_groups, reference_group,
                                          "bayesian_survival")

  df[[treatment_column]] <- stats::relevel(
    factor(df[[treatment_column]]), ref = reference_group
  )
  treatment_levels <- levels(df[[treatment_column]])

  # ── Analysis data frame ────────────────────────────────────────────────────
  # brms cens() convention: 0 = observed event, 1 = right-censored
  # Input convention (matching survival package): 1 = event, 0 = censored
  analysis_df <- df
  analysis_df$.brms_cens <- 1L - as.integer(analysis_df[[event_column]])

  # ── Formula ────────────────────────────────────────────────────────────────
  re_term  <- if (use_cage_re) paste0(" + (1 | ", cage_column, ")") else ""
  brms_lhs <- paste0(time_column, " | cens(.brms_cens)")
  brms_formula <- stats::as.formula(
    paste(brms_lhs, "~", treatment_column, re_term)
  )

  # ── brms family object ─────────────────────────────────────────────────────
  brms_family <- switch(family,
    weibull     = brms::weibull(),
    lognormal   = brms::lognormal()
  )

  # ── Prior specification ────────────────────────────────────────────────────
  prior_stanvars <- NULL
  aux_class <- if (family == "lognormal") "sigma" else "shape"
  if (prior_strength == "manual") {
    # R20.74: is.null(c(...)) was TRUE only when every argument was NULL.
    missing_p <- c("prior_b", "prior_intercept", "prior_sd")[
      vapply(list(prior_b, prior_intercept, prior_sd), is.null, logical(1L))]
    if (length(missing_p)) {
      stop("When prior_strength = 'manual', prior_b, prior_intercept and ",
           "prior_sd must be supplied; missing: ",
           paste(missing_p, collapse = ", "), ".", call. = FALSE)
    }
    # CODE_REVIEW.md R3.32 — only declare a class = "sd" prior when the model
    # actually HAS a random effect. brms rejects a prior that matches no model
    # parameter ("The following priors do not correspond to any model
    # parameter: sd ~ ..."), so with include_cage_effect = FALSE every fit
    # errored. Masked until now because these tests skipped whenever brms was
    # absent from the dev environment.
    selected_priors <- c(
      brms::prior_string(prior_b,         class = "b"),
      brms::prior_string(prior_intercept, class = "Intercept")
    )
    if (use_cage_re) {
      selected_priors <- c(selected_priors,
                           brms::prior_string(prior_sd, class = "sd"))
    }
    if (!is.null(prior_aux)) {
      selected_priors <- c(
        selected_priors,
        brms::prior_string(prior_aux, class = aux_class)
      )
    }
  } else {
    pp       <- bayes_prior_params(prior_strength)
    b_sd     <- pp$b_sd
    exp_rate <- pp$exp_rate
    # CODE_REVIEW.md R3.8 / G.5 — the Intercept here is on the log-time scale
    # (an AFT model), so for a study running to day 35 it centres near
    # log(35) ~ 3.6. A fixed normal(0, b_sd * 2.5) prior put almost no mass
    # there. Scale it to the observed event times. The `b` coefficients are
    # log-time ratios, which are unit-free, so the ladder applies directly and
    # there is no time covariate to divide by.
    t_obs <- as.numeric(analysis_df[[time_column]])
    t_obs <- t_obs[is.finite(t_obs) & t_obs > 0]
    log_t_med <- if (length(t_obs)) stats::median(log(t_obs)) else 0
    log_t_mad <- if (length(t_obs)) stats::mad(log(t_obs)) else 1
    if (!is.finite(log_t_mad) || log_t_mad <= 0) log_t_mad <- 1

    # R20.78: the values are Stan data, so fits of the same structure share
    # one compiled model.
    selected_priors <- c(
      brms::prior_string("normal(0, me_b_sd)", class = "b"),
      brms::prior_string("normal(me_int_mu, me_int_sd)", class = "Intercept")
    )
    sv_values <- c(me_b_sd = b_sd, me_int_mu = log_t_med,
                   me_int_sd = 2.5 * log_t_mad)
    # See R3.32 above — a "sd" prior with no random effect makes brms error.
    if (use_cage_re) {
      selected_priors <- c(selected_priors,
                           brms::prior_string("exponential(me_sd_rate)", class = "sd"))
      sv_values <- c(sv_values, me_sd_rate = exp_rate)
    }
    # CODE_REVIEW.md R20.38 / open question 11 -- the shape (Weibull) and sigma
    # (log-normal) describe how event times are spread, not the treatment
    # effect, so the ladder does not apply to them. exponential(2), the
    # "skeptical" rate, put the prior mean of the shape at 0.5 where
    # time-to-endpoint data usually have shapes well above 1, and the hazard
    # ratio, exp(-shape * b), was pulled toward 1 with it (true shape 6:
    # posterior 3.86 [2.44, 5.89], HR 0.246 against 0.088). lognormal(1, 1)
    # has median e and 95 % of its mass between 0.38 and 19.
    selected_priors <- c(selected_priors, brms::prior_string(
      if (family == "lognormal") "exponential(1)" else "lognormal(1, 1)",
      class = aux_class))
    prior_stanvars <- me_prior_stanvars(sv_values)
  }

  # ── Fit model ──────────────────────────────────────────────────────────────
  if (isTRUE(verbose)) {
    message("Fitting Bayesian parametric survival model (",
            family, ") via brms (",
            n_chains, " chains \u00d7 ", n_iter, " post-warmup draws, ",
            n_warmup, " warmup)...")
  }

  # R20.78: me_brm() reuses a compiled model with the same Stan code.
  model <- me_brm(
    formula  = brms_formula,
    data     = analysis_df,
    family   = brms_family,
    prior    = selected_priors,
    stanvars = prior_stanvars,
    chains   = as.integer(n_chains),
    iter     = as.integer(n_warmup + n_iter),
    warmup   = as.integer(n_warmup),
    seed     = as.integer(seed),
    backend  = backend,
    silent   = if (isTRUE(verbose)) 0L else 2L,
    refresh  = if (isTRUE(verbose)) 100L else 0L,
    control  = control   # R25.27
  )
  model_reused <- isTRUE(attr(model, "me_model_reused"))

  # ── Posterior summary (fixed effects) ──────────────────────────────────────
  # R22.13: with a Term column giving each arm as labelled, not brms's name.
  posterior_summary <- bayes_fixed_summary(model, treatment_levels)

  # ── MCMC diagnostics ───────────────────────────────────────────────────────
  # R25.45: the group-level SDs and the shape are checked too.
  mcmc_diagnostics <- make_mcmc_diagnostics(bayes_diagnostic_summary(model, treatment_levels),
                                            total_draws = n_chains * n_iter)
  nuts_diagnostics <- make_nuts_diagnostics(model)
  # R23.6: each observation (one per animal) named, for the influential-
  # observation table; brms fits the complete rows, in order.
  loo_obs <- tryCatch({
    used <- stats::complete.cases(analysis_df[, intersect(c(time_column, ".brms_cens",
                                                           treatment_column, cage_column),
                                                         names(analysis_df)), drop = FALSE])
    obs <- data.frame(Treatment = as.character(analysis_df[[treatment_column]][used]),
                      ID = analysis_df[[id_column]][used],
                      Cage = if (!no_cage_mode) analysis_df[[cage_column]][used],
                      Time = analysis_df[[time_column]][used],
                      Event = analysis_df[[event_column]][used], stringsAsFactors = FALSE)
    if (nrow(obs) == nrow(model$data)) obs
  }, error = function(e) NULL)
  loo_diagnostics  <- bayes_loo(model, observations = loo_obs)
  # R20.74: a censored time is a lower bound, not an observation to cover.
  # model$data holds the rows brms used, in its order.
  uncensored       <- tryCatch(model$data$.brms_cens == 0L,
                               error = function(e) NULL)
  # R25.45 (review 2.7.4): with censoring, neither check means what it says.
  # Coverage of the uncensored times alone read 18/66/91 % at the 50/80/95 %
  # levels for a correctly specified Weibull with 27 % events (the uncensored
  # times are the short ones), and Bayes R-squared rises with censoring. They
  # are left out, with a note, when any time is censored.
  any_censored     <- isTRUE(any(!uncensored))
  bayes_r2         <- if (!any_censored) bayes_r2_summary(model)
  ppc_coverage     <- if (!any_censored) bayes_ppc_coverage(model, seed = seed, observed = uncensored)
  fit_checks_note  <- if (any_censored) paste(
    "Posterior predictive coverage and Bayes R-squared are not shown: with censored times",
    "neither measures the fit (coverage of the observed times alone is biased low, and",
    "R-squared rises with censoring). Use the posterior predictive plot and LOO instead.")

  # ── Treatment effects table ────────────────────────────────────────────────
  treatment_effects <- bs_build_treatment_table(
    model, analysis_df, treatment_column, treatment_levels, reference_group,
    event_column, time_column, id_column, cage_column, family
  )

  # ── Plots ──────────────────────────────────────────────────────────────────
  pp_check_plot        <- NULL
  posterior_dist_plot  <- NULL
  prior_posterior_plot <- NULL
  mcmc_trace_plot      <- NULL
  survival_curve_plot  <- NULL

  # The headline draws travel with the result (R20.80).
  posterior_draws <- me_headline_draws(model)
  # R23.12: the treatment coefficients' prior and posterior draws.
  prior_posterior_data <- tryCatch(bayes_prior_posterior_data(model, treatment_column),
                                   error = function(e) NULL)

  if (isTRUE(plots)) {
    # R20.80: built from data, so no plot holds the model. The predictive
    # check shows the uncensored times only, like the coverage above.
    pp_check_plot <- me_ppc_plot(model, seed = seed, observed = uncensored)

    tx_draws <- if (!is.null(posterior_draws)) {
      v <- posterior::variables(posterior_draws)
      v <- v[startsWith(v, paste0("b_", treatment_column))]
      if (length(v)) posterior::subset_draws(posterior_draws, variable = v)
    }
    posterior_dist_plot <- me_draws_area_plot(tx_draws)
    mcmc_trace_plot     <- me_draws_trace_plot(tx_draws)

    prior_posterior_plot <- tryCatch(
      bayes_prior_posterior_plot(model, treatment_column),
      error = function(e) NULL
    )

    survival_curve_plot <- tryCatch(
      bs_survival_curves_plot(
        model, analysis_df, treatment_column, treatment_levels, reference_group,
        time_column, event_column, family, seed = seed
      ),
      error = function(e) NULL
    )
  }

  # ── Analysis summary metadata ──────────────────────────────────────────────
  frailty_term_str <- if (use_cage_re) paste0("(1 | ", cage_column, ")") else
    "none"
  # R20.74: the priors handed to brms, not a reconstruction. The intercept was
  # reported as normal(0, 2.5 * b_sd) while the model used a data-scaled one,
  # and the shape prior was omitted.
  .prior_desc <- describe_priors(selected_priors, prior_stanvars)
  analysis_summary <- list(
    analysis_type = paste0("Bayesian Parametric Survival (", family, ", brms)"),
    data_description = list(
      # Count animals, not ID labels: an ID reused in several arms is several
      # animals (T1).
      subjects         = length(unique(make_mouse_key(
        as.character(df[[treatment_column]]), df[[id_column]],
        as.character(df[[cage_column]])))),
      treatment_groups = length(treatment_levels),
      total_events     = sum(df[[event_column]] == 1L, na.rm = TRUE),
      reference_group  = reference_group
    ),
    model_specification = list(
      formula        = deparse(brms_formula),
      family         = family,
      frailty        = use_cage_re,
      frailty_term   = frailty_term_str,
      prior_strength = prior_strength
    ),
    methods = list(
      engine          = paste0("brms (", n_chains, " chains \u00d7 ",
                               n_iter, " draws + ", n_warmup,
                               " warmup, seed = ", seed, ")"),
      effect_type     = "Time_Ratio (AFT parameterisation)",
      prior_b         = .prior_desc$prior_b,
      prior_intercept = .prior_desc$prior_intercept,
      prior_sd        = .prior_desc$prior_sd,
      prior_aux       = if (family == "lognormal") .prior_desc$prior_sigma
                        else .prior_desc$prior_shape,
      prior_table     = .prior_desc$all,
      compiled_model  = if (model_reused) "reused from an earlier fit" else "compiled for this fit"
    )
  )

  # ── Return ─────────────────────────────────────────────────────────────────
  me_result(list(
    model               = if (isTRUE(return_model)) model else NULL,
    model_type_used     = "bayes_survival",
    # B7.2 -- an AFT model applies no volume transform. Report "none"
    # explicitly so a consumer can distinguish that from a missing field.
    transform_used      = "none",
    meta = me_result_meta(
      analysis_type   = "Bayesian accelerated failure time model (brms)",
      model_type_used = "bayes_survival",
      inference       = "bayesian",
      interval_type   = "credible",
      transform_used  = "none",
      estimate_scale  = "log time ratio"
    ),
    family_used         = family,
    frailty_used        = use_cage_re,
    summary             = analysis_summary,
    treatment_effects   = treatment_effects,
    posterior_summary   = posterior_summary,
    mcmc_diagnostics    = mcmc_diagnostics,
    nuts_diagnostics    = nuts_diagnostics,
    loo_diagnostics     = loo_diagnostics,
    bayes_R2            = bayes_r2,
    ppc_coverage        = ppc_coverage,
    fit_checks_note     = fit_checks_note,   # R25.45
    survival_data       = data.frame(
      Time      = df[[time_column]],
      Event     = df[[event_column]],
      Treatment = df[[treatment_column]]
    ),
    pp_check_plot        = pp_check_plot,
    posterior_dist_plot  = posterior_dist_plot,
    prior_posterior_plot = prior_posterior_plot,
    prior_posterior_data = prior_posterior_data,
    mcmc_trace_plot      = mcmc_trace_plot,
    survival_curve_plot  = survival_curve_plot,
    posterior_draws      = posterior_draws,
    model_reused         = model_reused
  ), "me_bayes_survival")
}


# ── Internal helpers ──────────────────────────────────────────────────────────

#' Build treatment effects table from brms posterior
#' @noRd
bs_build_treatment_table <- function(
  model, analysis_df, treatment_column, treatment_levels, reference_group,
  event_column, time_column, id_column, cage_column, family
) {
  post <- tryCatch(brms::as_draws_df(model), error = function(e) NULL)
  if (is.null(post)) return(NULL)

  intercept_draws <- if ("b_Intercept" %in% names(post))
    post$b_Intercept else NULL
  shape_draws <- if ("shape" %in% names(post)) post$shape else NULL
  sigma_draws <- if ("sigma" %in% names(post)) post$sigma else NULL

  # Map non-reference treatment levels → posterior draw column names
  # Uses positional matching: factor level order matches coefficient order
  fixef_names  <- rownames(brms::fixef(model))
  tx_coef_names <- fixef_names[startsWith(fixef_names, treatment_column)]
  non_ref_levels <- treatment_levels[treatment_levels != reference_group]

  # Positional map (safe because both share the same factor level ordering)
  if (length(tx_coef_names) == length(non_ref_levels)) {
    level_to_coef <- stats::setNames(tx_coef_names, non_ref_levels)
  } else {
    # Fallback: name-based matching via make.names sanitisation
    level_to_coef <- stats::setNames(
      vapply(non_ref_levels, function(lvl) {
        expected <- paste0(treatment_column, make.names(lvl))  # R18.1: base, not stats
        if (expected %in% tx_coef_names) expected else NA_character_
      }, character(1)),
      non_ref_levels
    )
  }

  # Initialise results table
  results <- data.frame(
    Group           = treatment_levels,
    Time_Ratio      = NA_real_,
    Lower_CrI       = NA_real_,
    Upper_CrI       = NA_real_,
    HR              = NA_real_,
    HR_Lower        = NA_real_,   # R25.45: the HR's own interval
    HR_Upper        = NA_real_,
    Median_Survival = NA_real_,
    Events          = NA_integer_,
    Total           = NA_integer_,
    Event_Rate      = NA_real_,
    Note            = "",
    stringsAsFactors = FALSE
  )

  # Reference group
  ref_idx <- which(results$Group == reference_group)
  results$Time_Ratio[ref_idx] <- 1
  results$Lower_CrI[ref_idx]  <- 1
  results$Upper_CrI[ref_idx]  <- 1
  results$HR[ref_idx]          <- 1
  if (family == "weibull") results$HR_Lower[ref_idx] <- results$HR_Upper[ref_idx] <- 1
  results$Note[ref_idx]        <- "Reference group"
  if (!is.null(intercept_draws)) {
    results$Median_Survival[ref_idx] <- bs_median_from_draws(
      intercept_draws, shape_draws, sigma_draws, family
    )
  }

  # Non-reference groups
  for (grp in non_ref_levels) {
    idx      <- which(results$Group == grp)
    coef_col <- paste0("b_", level_to_coef[[grp]])

    if (!is.na(level_to_coef[[grp]]) && coef_col %in% names(post)) {
      coef_draws <- post[[coef_col]]
      tr_draws   <- exp(coef_draws)

      results$Time_Ratio[idx] <- round(stats::median(tr_draws), 4)
      results$Lower_CrI[idx]  <- round(stats::quantile(tr_draws, 0.025), 4)
      results$Upper_CrI[idx]  <- round(stats::quantile(tr_draws, 0.975), 4)

      # Hazard ratio: only meaningful for PH-compatible families
      if (family == "weibull" && !is.null(shape_draws)) {
        hr_draws <- exp(-shape_draws * coef_draws)
        results$HR[idx] <- round(stats::median(hr_draws), 4)
        results$HR_Lower[idx] <- round(stats::quantile(hr_draws, 0.025, names = FALSE), 4)
        results$HR_Upper[idx] <- round(stats::quantile(hr_draws, 0.975, names = FALSE), 4)
      }

      if (!is.null(intercept_draws)) {
        results$Median_Survival[idx] <- bs_median_from_draws(
          intercept_draws + coef_draws, shape_draws, sigma_draws, family
        )
      }
    }
  }

  # Event counts (mirrors survival_statistics approach)
  for (grp in treatment_levels) {
    grp_mask <- as.character(analysis_df[[treatment_column]]) == grp
    grp_data <- analysis_df[grp_mask, , drop = FALSE]
    idx      <- which(results$Group == grp)
    subjects <- unique(grp_data[, c(id_column, cage_column)])
    events   <- sum(grp_data[[event_column]] == 1L, na.rm = TRUE)
    total    <- nrow(subjects)
    results$Events[idx]     <- events
    results$Total[idx]      <- total
    results$Event_Rate[idx] <- if (total > 0)
      round(events / total, 3) else NA_real_
  }

  # R25.26: an arm with no events has no time ratio, hazard ratio or median
  # the data support: its numbers came from the prior (a median of 32 to 144
  # days in a 26-day study, depending on the prior). They are blanked, with a
  # note, as aft_survival() does.
  none <- results$Events %in% 0L
  if (any(none)) {
    # The reference keeps its ratio of 1 by definition; its median goes.
    results$Median_Survival[none] <- NA_real_
    arm <- none & results$Group != reference_group
    results$Time_Ratio[arm] <- NA_real_
    results$Lower_CrI[arm]  <- NA_real_
    results$Upper_CrI[arm]  <- NA_real_
    results$HR[arm]         <- NA_real_
    results$HR_Lower[arm]   <- NA_real_
    results$HR_Upper[arm]   <- NA_real_
    results$Note[arm] <- ifelse(nzchar(results$Note[arm]), paste0(results$Note[arm], "; "), "")
    results$Note[arm] <- paste0(results$Note[arm],
      "no events: every time is censored, so the estimates would come from the prior")
    if (none[results$Group == reference_group][1]) {
      warning("bayesian_survival(): the reference arm (", reference_group, ") has no ",
              "events, so every time ratio against it leans on the prior.", call. = FALSE)
    }
  }

  # Reference group row first
  ref_row <- which(results$Group == reference_group)
  if (length(ref_row) > 0 && ref_row[1] > 1L) {
    results <- rbind(results[ref_row[1], ], results[-ref_row[1], ])
    rownames(results) <- NULL
  }

  results
}


#' Compute posterior-median survival time from linear-predictor draws
#' @noRd
bs_median_from_draws <- function(linpred_draws, shape_draws,
                                 sigma_draws, family) {
  tryCatch({
    med_draws <- switch(family,
      lognormal = {
        # Identity link: linpred = mu (log-scale mean); median = exp(mu)
        exp(linpred_draws)
      },
      weibull = {
        # log link: linpred = log(mean); convert via Weibull scale parameter
        if (is.null(shape_draws)) return(NA_real_)
        mu    <- exp(linpred_draws)
        scale <- mu / gamma(1 + 1 / shape_draws)
        scale * log(2)^(1 / shape_draws)
      }
    )
    round(stats::median(med_draws, na.rm = TRUE), 2)
  }, error = function(e) NA_real_)
}


#' Build survival-curve plot with posterior credible bands + KM overlay
#' @noRd
bs_survival_curves_plot <- function(
  model, analysis_df, treatment_column, treatment_levels, reference_group,
  time_column, event_column, family, seed = NULL
) {
  post <- tryCatch(brms::as_draws_df(model), error = function(e) NULL)
  if (is.null(post)) return(NULL)

  t_max  <- max(analysis_df[[time_column]], na.rm = TRUE) * 1.05
  t_grid <- seq(0.01, t_max, length.out = 200)

  n_draws  <- min(200L, nrow(post))
  # R20.74: drawn from `seed`, not the caller's RNG stream.
  draw_idx <- me_with_seed(seed, sample.int(nrow(post), n_draws))
  post_sub <- post[draw_idx, ]

  intercept_d <- if ("b_Intercept" %in% names(post_sub))
    post_sub$b_Intercept else rep(0, n_draws)
  shape_d <- if ("shape" %in% names(post_sub)) post_sub$shape else NULL
  sigma_d <- if ("sigma" %in% names(post_sub)) post_sub$sigma else NULL

  # Map non-reference levels → draw columns (positional)
  fixef_names   <- rownames(brms::fixef(model))
  tx_coef_names <- fixef_names[startsWith(fixef_names, treatment_column)]
  non_ref_levels <- treatment_levels[treatment_levels != reference_group]

  if (length(tx_coef_names) == length(non_ref_levels)) {
    level_to_coef <- stats::setNames(tx_coef_names, non_ref_levels)
  } else {
    level_to_coef <- stats::setNames(
      vapply(non_ref_levels, function(lvl) {
        expected <- paste0(treatment_column, make.names(lvl))  # R18.1: base, not stats
        if (expected %in% tx_coef_names) expected else NA_character_
      }, character(1)),
      non_ref_levels
    )
  }

  # Compute survival curves per group
  curve_list <- lapply(treatment_levels, function(grp) {
    if (grp == reference_group) {
      lp_d <- intercept_d
    } else {
      coef_col <- paste0("b_", level_to_coef[[grp]])
      if (!is.na(level_to_coef[[grp]]) && coef_col %in% names(post_sub)) {
        lp_d <- intercept_d + post_sub[[coef_col]]
      } else {
        lp_d <- intercept_d
      }
    }

    surv_mat <- bs_survival_matrix(t_grid, lp_d, shape_d, sigma_d, family)

    data.frame(
      t         = t_grid,
      median    = apply(surv_mat, 2, stats::median, na.rm = TRUE),
      lower     = apply(surv_mat, 2, stats::quantile,
                        probs = 0.025, na.rm = TRUE),
      upper     = apply(surv_mat, 2, stats::quantile,
                        probs = 0.975, na.rm = TRUE),
      Treatment = grp,
      stringsAsFactors = FALSE
    )
  })
  curves_df <- do.call(rbind, curve_list)

  # Kaplan-Meier data for overlay
  km_df <- tryCatch({
    km_formula <- stats::as.formula(
      paste0("survival::Surv(", time_column, ", ", event_column, ") ~ ",
             treatment_column)
    )
    km_fit  <- survival::survfit(km_formula, data = analysis_df)
    km_smry <- summary(km_fit)
    data.frame(
      t         = km_smry$time,
      surv      = km_smry$surv,
      Treatment = gsub(paste0(treatment_column, "="), "",
                       as.character(km_smry$strata)),
      stringsAsFactors = FALSE
    )
  }, error = function(e) NULL)

  bs_survival_curves_plot_from(curves_df, km_df, family, time_column,
                               treatment_column)
}

#' The survival-curve plot from its data (model-free; R20.80)
#' @noRd
#' @keywords internal
bs_survival_curves_plot_from <- function(curves_df, km_df, family, time_label,
                                         treatment_label) {
  p <- ggplot2::ggplot(
    curves_df,
    ggplot2::aes(colour = .data[["Treatment"]], fill = .data[["Treatment"]])
  ) +
    ggplot2::geom_ribbon(
      ggplot2::aes(x = .data[["t"]], ymin = .data[["lower"]],
                   ymax = .data[["upper"]]),
      alpha = 0.15, colour = NA
    ) +
    ggplot2::geom_line(
      ggplot2::aes(x = .data[["t"]], y = .data[["median"]]),
      linewidth = 0.9
    )

  if (!is.null(km_df)) {
    p <- p + ggplot2::geom_step(
      data    = km_df,
      mapping = ggplot2::aes(x = .data[["t"]], y = .data[["surv"]],
                             colour = .data[["Treatment"]]),
      linetype = "dashed", linewidth = 0.5
    )
  }

  p +
    ggplot2::scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    ggplot2::labs(
      title    = "Bayesian Parametric Survival Curves",
      subtitle = paste0(
        tools::toTitleCase(family),
        " model \u2014 solid = posterior median, band = 95\u202f% CrI,",
        " dashed = Kaplan\u2013Meier"
      ),
      x      = time_label,
      y      = "Survival Probability",
      colour = treatment_label,
      fill   = treatment_label
    ) +
    ggplot2::theme_classic(base_size = 14)
}


#' Compute survival probability matrix from posterior draws
#'
#' Returns a matrix with rows = draws and columns = time points.
#' @noRd
bs_survival_matrix <- function(t_grid, linpred_draws, shape_draws,
                               sigma_draws, family) {
  n_draws <- length(linpred_draws)

  switch(family,
    lognormal = {
      # identity link: linpred = mu (log-scale mean)
      if (is.null(sigma_draws)) sigma_draws <- rep(1, n_draws)
      t(mapply(function(mu, sig) {
        stats::pnorm((log(t_grid) - mu) / sig, lower.tail = FALSE)
      }, linpred_draws, sigma_draws))
    },
    weibull = {
      if (is.null(shape_draws)) shape_draws <- rep(1, n_draws)
      t(mapply(function(lp, sh) {
        mu    <- exp(lp)
        scale <- mu / gamma(1 + 1 / sh)
        exp(-(t_grid / scale)^sh)
      }, linpred_draws, shape_draws))
    }
  )
}
