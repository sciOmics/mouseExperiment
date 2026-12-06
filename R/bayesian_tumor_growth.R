# Copyright (c) 2026 mouseExperiment Contributors
# Licensed under the MIT License - see LICENSE file

#' Bayesian Linear Mixed-Effects Model for Tumor Growth
#'
#' Fits a Bayesian linear mixed-effects model to longitudinal tumor volume data
#' using \pkg{brms} (Bürkner, 2017). Provides full posterior distributions,
#' 95 % highest-posterior-density (HPD) credible intervals, and posterior
#' predictive checks as complements to the frequentist
#' \code{\link{tumor_growth_statistics}} function.
#'
#' @param df Data frame containing tumor growth data.
#' @param time_column Column name for study day (numeric). Default \code{"Day"}.
#' @param volume_column Column name for tumor volume. Default \code{"Volume"}.
#' @param treatment_column Column name for treatment group. Default \code{"Treatment"}.
#' @param id_column Column name for individual animal ID. Default \code{"ID"}.
#' @param cage_column Column name for cage ID, or \code{NULL} (default).
#'   When supplied and \code{include_cage_effect = TRUE}, a cage-level random
#'   intercept is added to the model (\code{(1|cage/ID)} for intercept-only
#'   random effects, \code{(Day|ID) + (1|cage)} for random slopes).
#'   The column is also used for composite mouse-key construction.
#' @param include_cage_effect Logical. When \code{TRUE} (default) and
#'   \code{cage_column} is supplied, a cage random intercept is included in the
#'   random-effects structure. Set \code{FALSE} to use cage only for key
#'   construction without modelling it.
#' @param dose_column Optional dose column. A treatment given at more than one
#'   dose is analysed as one arm per dose, labelled "<treatment> <dose>"
#'   (CODE_REVIEW.md R20.30).
#' @param volume_units,zero_floor As in [tumor_growth_statistics()]: the units of
#'   the volume column (\code{"mm3"} or \code{"cm3"}) and the value that replaces
#'   a zero volume on the log scale (default 2 mm3).
#' @param transform Volume transformation applied before modelling:
#'   \code{"log"} (default, recommended for exponential growth),
#'   \code{"sqrt"}, or \code{"none"}.
#' @param random_effects_specification Random effects structure:
#'   \code{"slope"} (default since v0.26.0, \code{(Day | animal)}, as in
#'   \code{\link{tumor_growth_statistics}}: per-animal random slopes, so the
#'   Treatment x Day effect is not judged against a residual that holds the
#'   animals' differing growth rates; CODE_REVIEW.md R20.5) or
#'   \code{"intercept_only"} (\code{(1 | animal)}), which assumes every
#'   animal in an arm grows at the same rate.
#' @param reference_group Treatment group used as the reference (Intercept)
#'   level. Auto-detected if \code{NULL}: checks for common control-group
#'   names (\code{Control}, \code{Vehicle}, \code{control}, \code{vehicle},
#'   \code{CTRL}, \code{ctrl}) before falling back to the first level
#'   alphabetically.
#' @param prior_strength Prior preset, scaled to the data (see
#'   \code{docs/BAYESIAN.md}):
#'   \describe{
#'     \item{\code{"skeptical"}}{(default) treatment main effects
#'       \eqn{N(0, 0.25)} on log volume; slope and Treatment x Day terms
#'       \eqn{N(0, \text{range}(y) / \text{span})}; SDs and \eqn{\sigma}
#'       \eqn{\text{Exponential}(2 / \text{MAD}(y))}. Requires stronger
#'       data to support large estimated differences.}
#'     \item{\code{"informative"}}{main effects \eqn{N(0, 0.5)}, rate terms
#'       1.5 times the range per span, SD rate 2 / MAD.}
#'     \item{\code{"weakly_informative"}}{main effects \eqn{N(0, 1)}, rate
#'       terms twice the range per span, SD rate 1 / MAD.}
#'     \item{\code{"diffuse"}}{main effects \eqn{N(0, 2.5)}, rate terms five
#'       times the range per span, SD rate 0.5 / MAD.}
#'     \item{\code{"manual"}}{Use the \code{prior_b}, \code{prior_intercept},
#'       \code{prior_sd}, and \code{prior_sigma} arguments to specify brms
#'       prior strings directly; all four are required.}
#'   }
#'   The intercept prior is \eqn{N(\text{median}(y), 2.5\,\text{MAD}(y))}.
#'   With \code{transform = "sqrt"} or \code{"none"} the main-effect width is
#'   multiplied by MAD(y) (v0.28.0, CODE_REVIEW.md R20.41).
#' @param prior_b brms prior string for fixed-effect coefficients (class
#'   \code{"b"}), e.g. \code{"normal(0, 0.25)"} or \code{"student_t(3, 0, 0.5)"}.
#'   Only used when \code{prior_strength = "manual"}.
#' @param prior_intercept brms prior string for the model intercept, e.g.
#'   \code{"normal(0, 2.5)"}. Only used when \code{prior_strength = "manual"}.
#' @param prior_sd brms prior string for random-effect standard deviations
#'   (class \code{"sd"}), e.g. \code{"exponential(2)"}.
#'   Only used when \code{prior_strength = "manual"}.
#' @param prior_sigma brms prior string for the residual standard deviation
#'   (class \code{"sigma"}), e.g. \code{"exponential(2)"}.
#'   Only used when \code{prior_strength = "manual"}.
#' @param n_chains Number of MCMC chains. Default \code{4}.
#' @param n_warmup Warm-up (burn-in) iterations per chain. Default \code{1000}.
#' @param n_iter Post-warmup draws per chain. Default \code{500}.
#' @param seed Integer random seed for reproducibility. Default \code{42}.
#' @param return_model Logical. Return the \code{brmsfit} object? Default
#'   \code{TRUE}. Set \code{FALSE} to reduce memory when only summaries are
#'   needed.
#' @param plots Logical. Pre-compute and return \pkg{ggplot2} / \pkg{bayesplot}
#'   objects? Default \code{TRUE}. Set \code{FALSE} when plots are generated
#'   reactively from the stored model object (e.g. in Shiny).
#' @param verbose Logical. Show Stan compilation and sampling messages? Default
#'   \code{FALSE}.
#' @param control Passed to Stan's sampler through brms (CODE_REVIEW.md
#'   R25.27). The default raises \code{adapt_delta} from 0.8 to 0.95, which
#'   removes most divergent transitions in these small hierarchical models at
#'   the cost of slower sampling; \code{list(adapt_delta = 0.99,
#'   max_treedepth = 12)} goes further.
#' @param backend brms backend: \code{"rstan"} (default) or \code{"cmdstanr"}.
#'   \code{"cmdstanr"} is 3-10x faster to compile and produces better
#'   diagnostic reporting but requires the \pkg{cmdstanr} package plus a
#'   working CmdStan toolchain (install via
#'   \code{cmdstanr::install_cmdstan()}). Recommended for a server; the
#'   default keeps \pkg{rstan} so the function works out-of-the-box.
#' @param priors Optional \code{\link{tg_priors}()} configuration object.
#'   When supplied, its fields override the individual \code{prior_*}
#'   arguments. CODE_REVIEW.md Round 2 D.2 — lets callers bundle the
#'   five prior arguments into a single value.
#' @param mcmc Optional \code{\link{tg_mcmc}()} configuration object. When
#'   supplied, its fields override the individual \code{n_chains},
#'   \code{n_warmup}, \code{n_iter}, \code{seed}, and \code{backend}
#'   arguments.
#'
#' @param necrotic_column Optional column holding a 0/1 necrosis flag.
#' @param necrotic_handling How flagged observations are treated:
#'   `"exclude"`, `"covariate"`, or `"none"`.
#' @return A named list:
#' \describe{
#'   \item{\code{model}}{\code{brmsfit} object, or \code{NULL} when
#'     \code{return_model = FALSE}. It is fitted on days from the first study
#'     day (CODE_REVIEW.md R25.6): subtract \code{day_offset} from a study
#'     day before predicting from it.}
#'   \item{\code{day_offset}}{The first study day, subtracted from the days
#'     before fitting, so the treatment main effects (and their prior) refer to
#'     the first study day, when the arms were randomised alike.}
#'   \item{\code{model_type_used}}{Character \code{"bayes_tg"}.}
#'   \item{\code{transform_used}}{Transformation applied.}
#'   \item{\code{cage_rate_caveat}}{When each cage holds one arm: the statement
#'     that the model assumes cages do not differ in growth rate (it has no
#'     cage growth rates; CODE_REVIEW.md R25.17), and what to do if they may.
#'     NULL otherwise.}
#'   \item{\code{summary}}{Named list of analysis metadata (analysis_type,
#'     data_description, model_specification, methods).}
#'   \item{\code{posterior_summary}}{Data frame of fixed-effect posterior
#'     medians, 2.5 %–97.5 % CrI, Rhat, Bulk_ESS, Tail_ESS for all
#'     parameters.}
#'   \item{\code{treatment_effects}}{Data frame with columns
#'     \code{Group}, \code{Adjusted_Mean}, \code{SE}, \code{DF},
#'     \code{Lower_CrI}, \code{Upper_CrI}, \code{Note} — compatible with the
#'     \code{lme4} path. Values are posterior medians and 95 % HPD CrI of
#'     group-level EMMs at the mean study day.}
#'   \item{\code{pairwise_comparisons}}{Data frame of posterior contrasts vs
#'     the reference group (columns: \code{contrast}, \code{estimate},
#'     \code{Lower_CrI}, \code{Upper_CrI}).}
#'   \item{\code{mcmc_diagnostics}}{Data frame with \code{Parameter},
#'     \code{Rhat}, \code{Bulk_ESS}, \code{Tail_ESS}, \code{Converged}
#'     per fixed-effect parameter. Rhat > 1.01 is flagged as not converged.}
#'   \item{\code{pp_check_plot}}{Posterior predictive density overlay ggplot,
#'     or \code{NULL} when \code{plots = FALSE}.}
#'   \item{\code{posterior_dist_plot}}{Posterior density areas for treatment
#'     parameters (bayesplot), or \code{NULL} when \code{plots = FALSE}.}
#'   \item{\code{prior_posterior_plot}}{Density overlay of prior (grey) and
#'     posterior (blue) for each treatment-effect coefficient. A vertical
#'     dashed line marks zero (no effect). Useful for assessing how much the
#'     data updated the prior. \code{NULL} when \code{plots = FALSE}.}
#'   \item{\code{prior_posterior_data}}{The treatment coefficients' prior and
#'     posterior draws (\code{Parameter}, \code{Value}, \code{Source}), for
#'     [plot_posterior()] and [posterior_hdi()] (R23.12); kept with
#'     \code{plots = FALSE} too.}
#'   \item{\code{credible_intervals_plot}}{Forest plot of group EMMs with
#'     95 % CrI, or \code{NULL} when \code{plots = FALSE}.}
#'   \item{\code{mcmc_trace_plot}}{MCMC trace plot for treatment parameters,
#'     or \code{NULL} when \code{plots = FALSE}.}
#'   \item{\code{residuals_plot}}{Posterior mean residuals vs. study day,
#'     faceted by treatment group with a loess smoother. Systematic curvature
#'     indicates that the log-linear time assumption is violated. \code{NULL}
#'     when \code{plots = FALSE}.}
#'   \item{\code{growth_rates}}{Per-animal exponential growth rates. When the
#'     LMM was fit with \code{random_effects_specification = "slope"}, these
#'     are derived directly from the brms posterior — each row carries
#'     \code{growth_rate} (posterior median) plus \code{growth_rate_lower}
#'     and \code{growth_rate_upper} (2.5% / 97.5% credible intervals). For
#'     the intercept-only path, falls back to log-linear OLS per
#'     animal and the credible-interval columns reflect OLS confidence
#'     intervals (Round 2 E.3).}
#'   \item{\code{data_summary}}{Descriptive statistics by treatment group and
#'     day, on the volume scale: mean, SD, SEM and n (measured volumes only),
#'     plus the geometric mean with \code{transform = "log"}.}
#'   \item{\code{loo_diagnostics}}{PSIS-LOO summary with \code{k_threshold},
#'     \code{n_high_k}, the per-observation \code{pareto_k} and any
#'     \code{warnings}; kept when loo warns (R20.35).}
#'   \item{\code{posterior_draws}}{The headline posterior draws (fixed
#'     effects, SDs and correlations, sigma) as a \code{draws_array}, for trace
#'     and rank plots without the model. No plot in the result holds the model
#'     any more, so dropping \code{model} frees it (R20.80).}
#'   \item{\code{model_reused}}{TRUE when a compiled model from an earlier fit
#'     with the same structure was reused (R20.78).}
#' }
#'
#' @section Model:
#' The model fitted (intercept-only random effects, log transform, linear time):
#' \deqn{
#'   \log V_{ij} = \mu + \beta_T T_i + \beta_t t_{ij} + \beta_{Tt} T_i t_{ij}
#'                 + u_{0i} + \varepsilon_{ij}
#' }
#' where \eqn{u_{0i} \sim N(0, \sigma_u^2)} and
#' \eqn{\varepsilon_{ij} \sim N(0, \sigma^2)}.
#'
#' @section Convergence:
#' Rhat values > 1.01 in \code{mcmc_diagnostics} indicate potential
#' non-convergence. Increasing \code{n_iter} or inspecting trace plots usually
#' resolves this.
#'
#' @section Assumptions and Limitations:
#' \itemize{
#'   \item Compiling the Stan model takes about 20 s with rstan. The prior
#'     values are passed to Stan as data, so a later fit in the same R session
#'     whose model has the same structure (formula, number of arms, random
#'     effects) reuses the compiled model and starts sampling at once
#'     (CODE_REVIEW.md R20.78); see \code{\link{clear_compiled_model_cache}}.
#'   \item Credible intervals have a direct probability interpretation
#'     ("there is 95 % posterior probability the parameter lies in this
#'     interval"), unlike frequentist confidence intervals.
#'   \item Treatment effects and pairwise comparisons use estimated marginal
#'     means from \pkg{emmeans}, which draws from the posterior to marginalise.
#'     Results may differ slightly across calls due to MCMC variability.
#' }
#'
#' @section Separating analysis from visualization (CODE_REVIEW.md D.3):
#' Every \code{bayesian_*} function in this package returns the underlying
#' analysis data as data frames (\code{treatment_effects},
#' \code{posterior_summary}, \code{pairwise_comparisons},
#' \code{mcmc_diagnostics}, \code{growth_rates}, …) and — separately — a
#' set of pre-rendered \pkg{ggplot2} plot objects (\code{pp_check_plot},
#' \code{posterior_dist_plot}, \code{credible_intervals_plot},
#' \code{mcmc_trace_plot}, …). Pass \code{plots = FALSE} to skip plot
#' generation and receive only the data; the plot fields are then
#' \code{NULL} and the returned list is suitable for headless / CI
#' pipelines or for callers that prefer to render plots from the data
#' using the package's \code{plot_*()} helpers (\code{\link{plot_auc}},
#' \code{\link{plot_growth_rate}}, etc.) or their own renderers. The Shiny
#' dashboard uses this pattern: it passes \code{plots = FALSE} and rebuilds
#' every plot reactively from the data frames so user UI changes (colour,
#' group order, …) take effect without re-running the analysis.
#'
#' @references
#' Bürkner, P.-C. (2017). brms: An R package for Bayesian multilevel models
#' using Stan. \emph{Journal of Statistical Software}, 80(1), 1–28.
#' \doi{10.18637/jss.v080.i01}
#'
#' @importFrom stats as.formula relevel
#' @importFrom ggplot2 ggplot aes geom_density geom_point geom_pointrange
#'   geom_smooth geom_vline geom_hline scale_colour_manual scale_fill_manual
#'   facet_wrap labs theme theme_classic
#' @examples
#' # Fitting compiles a Stan model the first time (about 30 s), so the example
#' # runs only in an interactive session.
#' if (interactive()) {
#' two_arms <- subset(master_synthetic_data, Treatment %in% c("Vehicle", "Drug_A High"))
#' fit <- bayesian_tumor_growth(two_arms, cage_column = "Cage", n_chains = 2,
#'                              n_warmup = 500, n_iter = 250, plots = FALSE)
#' fit$treatment_effects
#' }
#' @export
bayesian_tumor_growth <- function(
  df,
  time_column                  = "Day",
  volume_column                = "Volume",
  treatment_column             = "Treatment",
  id_column                    = "ID",
  cage_column                  = NULL,
  dose_column                  = NULL,
  transform                    = c("log", "sqrt", "none"),
  random_effects_specification = c("slope", "intercept_only"),
  reference_group              = NULL,
  prior_strength               = c("skeptical", "weakly_informative", "informative", "diffuse", "manual"),
  prior_b                      = NULL,
  prior_intercept              = NULL,
  prior_sd                     = NULL,
  prior_sigma                  = NULL,
  n_chains                     = 4L,
  n_warmup                     = 1000L,
  n_iter                       = 500L,
  seed                         = 42L,
  include_cage_effect          = TRUE,
  return_model                 = TRUE,
  plots                        = TRUE,
  verbose                      = FALSE,
  necrotic_column              = NULL,
  necrotic_handling            = c("exclude", "covariate", "none"),
  backend                      = c("rstan", "cmdstanr"),
  control                      = list(adapt_delta = 0.95),
  priors                       = NULL,
  mcmc                         = NULL,
  volume_units                 = c("mm3", "cm3"),
  zero_floor                   = NULL
) {

  # ── Dependency checks ──────────────────────────────────────────────────────

  transform                    <- match.arg(transform)
  volume_units <- match.arg(volume_units)
  floor_value  <- me_zero_floor(volume_units, zero_floor)     # R20.32
  random_effects_specification <- match.arg(random_effects_specification)
  prior_strength               <- match.arg(prior_strength)
  necrotic_handling            <- match.arg(necrotic_handling)
  backend                      <- resolve_brms_backend(backend)

  # CODE_REVIEW.md Round 2 D.2 — when callers supply `priors = tg_priors()`
  # or `mcmc = tg_mcmc()`, their fields override the legacy individual
  # arguments so the signature stays usable both ways.
  .p <- .resolve_priors(priors, prior_strength, prior_b, prior_intercept,
                        prior_sd, prior_sigma)
  prior_strength  <- .p$strength
  prior_b         <- .p$b
  prior_intercept <- .p$intercept
  prior_sd        <- .p$sd
  prior_sigma     <- .p$sigma
  .m <- .resolve_mcmc(mcmc, n_chains, n_warmup, n_iter, seed, backend)
  n_chains <- .m$chains
  n_warmup <- .m$warmup
  n_iter   <- .m$iter
  seed     <- .m$seed
  # R20.74: a backend from `mcmc` bypassed the check above.
  backend  <- resolve_brms_backend(.m$backend)

  # ── Column validation ──────────────────────────────────────────────────────
  required_cols <- c(time_column, volume_column, treatment_column, id_column)
  missing_cols  <- required_cols[!required_cols %in% colnames(df)]
  if (length(missing_cols) > 0) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
  }
  # R25.9, R25.1: numbers checked; rows without a day left out.
  df <- me_numeric_columns(df, list(time_column, volume_column), "bayesian_tumor_growth")
  df <- me_resolve_cages(df, treatment_column, id_column, cage_column, time_column, "bayesian_tumor_growth")
  df <- me_drop_dayless(df, time_column, volume_column, "bayesian_tumor_growth")

  # R20.30: one arm per dose when a treatment has several (dose_column was
  # ignored). Done on the caller's data, before the internal copy below.
  if (!is.null(dose_column)) {
    df[[treatment_column]] <- me_arms_with_dose(df[[treatment_column]], df, dose_column,
                                                "bayesian_tumor_growth")
  }

  # ── Internal column names (CODE_REVIEW.md R20.43) ───────────────────────────
  # brms needs syntactic variable names without double underscores, and the
  # formula below is built by pasting names. Copy the columns the model uses into
  # fixed names once, here, and work with those from now on.
  work <- data.frame(
    Day       = as.numeric(df[[time_column]]),
    Volume    = as.numeric(df[[volume_column]]),
    Treatment = as.character(df[[treatment_column]]),
    ID        = as.character(df[[id_column]]),
    stringsAsFactors = FALSE
  )
  if (!is.null(cage_column) && cage_column %in% names(df)) {
    work$Cage <- as.character(df[[cage_column]])
    if (isTRUE(include_cage_effect)) warn_reused_cage_labels(df, cage_column, treatment_column)   # R22.3
  }
  if (!is.null(necrotic_column) && necrotic_column %in% names(df)) {
    work$Necrotic <- df[[necrotic_column]]
  }
  df               <- work
  time_column      <- "Day"
  volume_column    <- "Volume"
  treatment_column <- "Treatment"
  id_column        <- "ID"
  cage_column      <- if ("Cage" %in% names(df)) "Cage" else NULL
  necrotic_column  <- if ("Necrotic" %in% names(df)) "Necrotic" else NULL

  # Cage placeholder — mirrors lme4 path so make_mouse_key() always works
  cage_setup   <- setup_cage_column(df, cage_column)
  df           <- cage_setup$df
  cage_column  <- cage_setup$cage_column
  no_cage_mode <- cage_setup$no_cage_mode

  # CODE_REVIEW.md T1 / R20.3 -- the random effects grouped on the raw ID, so
  # mouse "1" in every arm was one animal: credible intervals 0.18 wide against
  # 0.64 with unique IDs. Group by the composite animal key instead.
  df$Animal <- make_mouse_key(df$Treatment, df$ID, as.character(df[[cage_column]]))

  # ── Reference group resolution ─────────────────────────────────────────────
  # R20.46: shared reference rule (see me_resolve_reference()).
  treatment_groups <- unique(as.character(df[[treatment_column]]))
  reference_group <- me_resolve_reference(treatment_groups, reference_group,
                                          "bayesian_tumor_growth")

  # Relevel so reference group is first (controls contrast coding in brms)
  df[[treatment_column]] <- stats::relevel(
    factor(df[[treatment_column]]), ref = reference_group
  )

  # ── Data preparation ───────────────────────────────────────────────────────
  auc_df      <- df          # untransformed copy for growth rates
  analysis_df <- df

  # Handle necrotic observations (before transformation)
  necrosis_summary <- NULL
  include_necrotic_covariate <- FALSE
  if (!is.null(necrotic_column) && necrotic_column %in% colnames(analysis_df)) {
    nec <- tgs_handle_necrosis(analysis_df, necrotic_column, necrotic_handling,
                               treatment_column, id_column, time_column)
    analysis_df      <- nec$data
    necrosis_summary <- nec$necrosis_summary
    include_necrotic_covariate <- necrotic_handling == "covariate"
  }

  untransformed_df <- analysis_df   # for the volume-scale summary (R20.57)
  if (transform == "log") {
    vol           <- analysis_df[[volume_column]]
    positive_vals <- vol[is.finite(vol) & vol > 0]
    if (length(positive_vals) == 0L) {
      stop(
        "No positive values in '", volume_column,
        "' after filtering. Cannot apply log transform."
      )
    }
    # R20.32: the fixed zero floor (default 2 mm3), as in tumor_growth_statistics().
    vol <- me_floor_zeros(vol, floor_value, volume_units, "bayesian_tumor_growth")
    analysis_df[[volume_column]] <- log(as.numeric(vol))
  } else if (transform == "sqrt") {
    analysis_df[[volume_column]] <- sqrt(analysis_df[[volume_column]])
  }

  # R25.6: time from the first study day. The treatment main effects are the
  # arms' differences at time 0, under a normal(0, sd) prior; on raw days that
  # was Day 0, before the first measurement when days count from
  # implantation, and the prior pulled the arms together there: the effect
  # moved from -2.41 to -3.68 (first day 7) and -5.16 (day 14), where lmer
  # gives -2.40 throughout. At the first study day the arms are alike (they
  # were randomised), so the prior holds there. Results are reported on study
  # days; `day_offset` in the result is the shift.
  day_offset <- min(analysis_df[[time_column]], na.rm = TRUE)
  analysis_df[[time_column]] <- analysis_df[[time_column]] - day_offset

  # ── Formula ────────────────────────────────────────────────────────────────
  use_cage_re <- isTRUE(include_cage_effect) && !no_cage_mode
  # R25.17 (R25-G): the model has no cage growth rates; where each cage holds
  # one arm, the result says what that assumes.
  cage_rate_caveat <- if (!no_cage_mode && me_cages_nested_replicated(tryCatch(
    classify_cage_structure(df, cage_column, id_column, treatment_column),
    error = function(e) NULL))) me_cage_rate_caveat("bayes")

  # The animal key already includes the cage, so a plain (1 | Cage) term plus a
  # per-animal term is the nested structure the former (1 | cage/ID) aimed at,
  # without merging animals that share an ID across arms.
  re_term <- if (use_cage_re) {
    if (random_effects_specification == "slope") {
      paste0("(", time_column, " | Animal) + (1 | ", cage_column, ")")
    } else {
      paste0("(1 | ", cage_column, ") + (1 | Animal)")
    }
  } else {
    if (random_effects_specification == "slope") {
      paste0("(", time_column, " | Animal)")
    } else {
      "(1 | Animal)"
    }
  }

  # Linear treatment x time interaction on the transformed scale.
  fixed_part <- paste(volume_column, "~", treatment_column, "*", time_column)
  if (isTRUE(include_necrotic_covariate)) {
    fixed_part <- paste(fixed_part, "+ necrotic_cov_flag")
  }
  brms_formula <- stats::as.formula(paste(fixed_part, "+", re_term))

  # ── Prior specification ────────────────────────────────────────────────────
  prior_stanvars <- NULL
  if (prior_strength == "manual") {
    # R20.74: is.null(c(...)) is TRUE only when every argument is NULL, so one
    # missing prior reached brms as an opaque set_prior() error.
    missing_p <- c("prior_b", "prior_intercept", "prior_sd", "prior_sigma")[
      vapply(list(prior_b, prior_intercept, prior_sd, prior_sigma), is.null,
             logical(1L))]
    if (length(missing_p)) {
      stop("When prior_strength = 'manual', all four prior_* arguments must ",
           "be supplied; missing: ", paste(missing_p, collapse = ", "), ".",
           call. = FALSE)
    }
    selected_priors <- c(
      brms::prior_string(prior_b,         class = "b"),
      brms::prior_string(prior_intercept, class = "Intercept"),
      brms::prior_string(prior_sd,        class = "sd"),
      brms::prior_string(prior_sigma,     class = "sigma")
    )
  } else {
    # CODE_REVIEW.md R3.8 / G.5 — data-scaled Intercept and per-coefficient
    # b priors. See R/utils_bayes.R for why the previous fixed
    # normal(0, b_sd * 2.5) Intercept prior sat ~9 SDs from the data on a
    # mm3-scale study, and why one blanket class = "b" prior left the
    # Treatment:Day interaction effectively unconstrained.
    selected_priors <- bayes_scaled_priors(
      brms_formula, analysis_df, volume_column, prior_strength,
      time_column = time_column, include_sd = TRUE,
      log_scale = transform == "log"
    )
    prior_stanvars <- attr(selected_priors, "me_stanvars")
  }

  # ── Fit model ──────────────────────────────────────────────────────────────
  if (isTRUE(verbose)) {
    message("Fitting Bayesian LMM via brms (",
            n_chains, " chains \u00d7 ", n_iter, " post-warmup draws, ",
            n_warmup, " warmup)...")
  }

  # R20.78: me_brm() reuses a compiled model with the same Stan code.
  model <- me_brm(
    formula  = brms_formula,
    data     = analysis_df,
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
  posterior_summary <- bayes_fixed_summary(model, levels(analysis_df[[treatment_column]]))

  # ── MCMC diagnostics ───────────────────────────────────────────────────────
  # R25.45: the group-level SDs and sigma are checked too.
  mcmc_diagnostics <- make_mcmc_diagnostics(
    bayes_diagnostic_summary(model, levels(analysis_df[[treatment_column]])),
    total_draws = n_chains * n_iter)
  nuts_diagnostics <- make_nuts_diagnostics(model)
  # R23.6: each observation's animal, day and volume, for the influential-
  # observation table. The model's data holds the rows it fitted, in order.
  loo_obs <- tryCatch({
    md  <- model$data
    key <- strsplit(as.character(md$Animal), "|||", fixed = TRUE)
    y   <- md[[volume_column]]
    obs <- data.frame(Treatment = vapply(key, `[`, "", 1L), ID = vapply(key, `[`, "", 2L),
                      Cage = vapply(key, `[`, "", 3L), Day = md[[time_column]] + day_offset,
                      Volume = switch(transform, log = exp(y), sqrt = y^2, y),
                      stringsAsFactors = FALSE)
    if (isTRUE(no_cage_mode)) obs$Cage <- NULL
    obs
  }, error = function(e) NULL)
  loo_diagnostics  <- bayes_loo(model, observations = loo_obs)
  bayes_r2         <- bayes_r2_summary(model)
  ppc_coverage     <- bayes_ppc_coverage(model, seed = seed)

  # ── Treatment effects and pairwise comparisons via emmeans ─────────────────
  treatment_effects    <- NULL
  pairwise_comparisons <- NULL

  if (requireNamespace("emmeans", quietly = TRUE)) {
    mean_day <- me_model_mean_day(model, analysis_df, time_column)   # R25.1

    emm <- tryCatch(
      emmeans::emmeans(
        model, specs = treatment_column,
        at = stats::setNames(list(mean_day), time_column)
      ),
      error = function(e) {
        warning("emmeans on brmsfit failed: ", conditionMessage(e),
                "\nTreatment effects not computed.")
        NULL
      }
    )

    if (!is.null(emm)) {
      emm_df <- as.data.frame(summary(emm, point.est = stats::median))

      # Column names differ between frequentist (lower.CL) and Bayesian (lower.HPD)
      lower_col <- if ("lower.HPD" %in% names(emm_df)) "lower.HPD" else "lower.CL"
      upper_col <- if ("upper.HPD" %in% names(emm_df)) "upper.HPD" else "upper.CL"

      treatment_effects <- data.frame(
        Group         = as.character(emm_df[[treatment_column]]),
        Adjusted_Mean = round(emm_df$emmean,          3),
        SE            = if ("SE" %in% names(emm_df))
                          round(emm_df$SE, 3) else NA_real_,
        DF            = NA_real_,
        Lower_CrI     = round(emm_df[[lower_col]],    3),
        Upper_CrI     = round(emm_df[[upper_col]],    3),
        Note          = ifelse(
          as.character(emm_df[[treatment_column]]) == reference_group,
          "Reference group", ""
        ),
        stringsAsFactors = FALSE
      )

      # Reference group row first
      ref_idx <- which(treatment_effects$Group == reference_group)
      if (length(ref_idx) > 0 && ref_idx[1] > 1L) {
        treatment_effects <- rbind(
          treatment_effects[ref_idx[1], ],
          treatment_effects[-ref_idx[1], ]
        )
        rownames(treatment_effects) <- NULL
      }

      # Pairwise contrasts vs reference
      pc <- tryCatch(
        emmeans::contrast(emm, method = "trt.vs.ctrl"),
        error = function(e) NULL
      )
      if (!is.null(pc)) {
        pc_df <- as.data.frame(summary(pc, point.est = stats::median))
        lower_pc <- if ("lower.HPD" %in% names(pc_df)) "lower.HPD" else "lower.CL"
        upper_pc <- if ("upper.HPD" %in% names(pc_df)) "upper.HPD" else "upper.CL"
        pairwise_comparisons <- data.frame(
          contrast    = as.character(pc_df$contrast),
          estimate    = round(pc_df$estimate,    4),
          SE          = if ("SE" %in% names(pc_df)) round(pc_df$SE, 4) else NA_real_,
          Lower_CrI   = round(pc_df[[lower_pc]], 4),
          Upper_CrI   = round(pc_df[[upper_pc]], 4),
          P_direction = emm_p_direction(pc, n_contrasts = nrow(pc_df)),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  # ── Growth rates ──────────────────────────────────────────────────────────
  # When the LMM was fit with random slopes, derive per-animal growth rates
  # from the brms model itself (treatment fixed slope + per-animal random
  # slope draw) rather than falling back to OLS on log-volumes. The brms
  # version gives posterior credible intervals; the OLS version does not.
  # The intercept-only path falls back to OLS.
  brms_growth_rates <- NULL
  if (random_effects_specification == "slope") {
    brms_growth_rates <- tryCatch(
      tg_brms_per_animal_growth_rates(model, treatment_column,
                                       "Animal", time_column,
                                       analysis_df),
      error = function(e) NULL
    )
  }
  growth_rates <- if (!is.null(brms_growth_rates)) {
    brms_growth_rates
  } else {
    tgs_compute_growth_rates(
      auc_df, treatment_column, id_column,
      cage_column, time_column, volume_column,
      zero_floor = floor_value
    )
  }
  # R24.3: without a cage column the placeholder's "1" is not a cage.
  if (no_cage_mode && !is.null(growth_rates)) growth_rates$Cage <- NULL

  # ── Data summary ───────────────────────────────────────────────────────────
  data_summary <- tgs_compute_summary(
    untransformed_df, treatment_column, time_column, volume_column,
    zero_floor = if (transform == "log") floor_value
  )

  # ── Plots ──────────────────────────────────────────────────────────────────
  pp_check_plot           <- NULL
  posterior_dist_plot     <- NULL
  prior_posterior_plot    <- NULL
  credible_intervals_plot <- NULL
  mcmc_trace_plot         <- NULL
  residuals_plot          <- NULL

  # The headline draws (fixed effects, SDs, sigma) travel with the result, so
  # a caller can draw trace and rank plots without keeping the model (R20.80).
  posterior_draws <- me_headline_draws(model)
  # R23.12: the treatment coefficients' prior and posterior draws, for
  # plot_posterior() and its HDI, whether or not the plots are built.
  prior_posterior_data <- tryCatch(bayes_prior_posterior_data(model, treatment_column),
                                   error = function(e) NULL)

  if (isTRUE(plots)) {
    # CODE_REVIEW.md R20.80 -- every plot is built by a helper that sees only
    # the data it draws. Built here, each plot held this function's frame and
    # with it the model, so a result without `model` still weighed 31 MB.
    pp_check_plot <- me_ppc_plot(model, seed = seed)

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

    credible_intervals_plot <- tg_bayes_ci_plot(treatment_effects,
                                                reference_group, transform)

    # Residuals vs day, on the rows brms used: rows with a missing volume are
    # dropped by brms, and pairing its residuals with the full data failed
    # whenever one was (R20.74).
    residuals_plot <- tryCatch({
      md <- model$data
      tg_bayes_residuals_plot(
        data.frame(study_day = md[[time_column]] + day_offset,
                   Residual  = stats::residuals(model, type = "ordinary")[, "Estimate"],
                   Treatment = md[[treatment_column]]),
        transform, time_column)
    }, error = function(e) NULL)
  }

  # ── Analysis summary metadata ──────────────────────────────────────────────
  .prior_desc <- describe_priors(selected_priors)
  analysis_summary <- list(
    analysis_type = "Bayesian Linear Mixed-Effects Model (brms)",
    data_description = list(
      subjects         = length(unique(make_mouse_key(
        auc_df[[id_column]],
        auc_df[[treatment_column]],
        auc_df[[cage_column]]
      ))),
      treatment_groups = length(unique(auc_df[[treatment_column]])),
      time_points      = length(unique(auc_df[[time_column]])),
      reference_group  = reference_group
    ),
    model_specification = list(
      fixed_effects      = paste(volume_column, "~",
                                 treatment_column, "*", time_column),
      random_effects     = re_term,
      cage_effect_modelled = use_cage_re,
      prior_strength     = prior_strength,
      transform          = transform
    ),
    methods = list(
      engine          = paste0("brms (", n_chains, " chains \u00d7 ",
                               n_iter, " draws + ", n_warmup,
                               " warmup, seed = ", seed, ")"),
      # CODE_REVIEW.md R3.8 — report the priors actually handed to brms rather
      # than reconstructing them from b_sd, which would now misreport the
      # data-scaled Intercept and the per-coefficient rate priors.
      prior_b         = .prior_desc$prior_b,
      prior_intercept = .prior_desc$prior_intercept,
      prior_sd        = .prior_desc$prior_sd,
      prior_sigma     = .prior_desc$prior_sigma,
      prior_table     = .prior_desc$all,
      prior_scaling   = .prior_desc$scaling,
      # R20.78: whether a compiled model was reused (no ~20 s compile).
      compiled_model  = if (model_reused) "reused from an earlier fit" else "compiled for this fit",
      treatment_effects_note = paste0(
        "Estimated marginal means and 95 % HPD credible intervals ",
        "at mean study day (day ",
        round(me_model_mean_day(model, analysis_df, time_column) + day_offset, 1),
        ") via emmeans."
      )
    )
  )

  # ── Return ─────────────────────────────────────────────────────────────────
  me_result(list(
    model                   = if (isTRUE(return_model)) model else NULL,
    day_offset              = day_offset,   # R25.6
    model_type_used         = "bayes_tg",
    transform_used          = transform,
    cage_rate_caveat        = cage_rate_caveat,   # R25.17
    meta = me_result_meta(
      analysis_type   = "Bayesian linear mixed-effects model (brms)",
      model_type_used = "bayes_tg",
      inference       = "bayesian",
      interval_type   = "credible",
      transform_used  = transform,
      estimate_scale  = switch(transform, log = "log volume", sqrt = "sqrt volume", "volume")
    ),
    summary                 = analysis_summary,
    posterior_summary       = posterior_summary,
    treatment_effects       = treatment_effects,
    pairwise_comparisons    = pairwise_comparisons,
    mcmc_diagnostics        = mcmc_diagnostics,
    nuts_diagnostics        = nuts_diagnostics,
    loo_diagnostics         = loo_diagnostics,
    bayes_R2                = bayes_r2,
    ppc_coverage            = ppc_coverage,
    pp_check_plot           = pp_check_plot,
    posterior_dist_plot     = posterior_dist_plot,
    prior_posterior_plot    = prior_posterior_plot,
    prior_posterior_data    = prior_posterior_data,
    credible_intervals_plot = credible_intervals_plot,
    mcmc_trace_plot         = mcmc_trace_plot,
    residuals_plot          = residuals_plot,
    growth_rates            = growth_rates,
    data_summary            = data_summary,
    necrosis_summary        = necrosis_summary,
    posterior_draws         = posterior_draws,
    model_reused            = model_reused
  ), "me_bayes_tumor_growth")
}

#' Forest plot of the Bayesian treatment effects (model-free; R20.80)
#' @noRd
#' @keywords internal
tg_bayes_ci_plot <- function(treatment_effects, reference_group, transform) {
  if (is.null(treatment_effects) || !nrow(treatment_effects)) return(NULL)
  te        <- treatment_effects
  te$is_ref <- as.character(te$Group) == reference_group
  te$Group  <- factor(te$Group, levels = rev(te$Group))
  ref_val   <- te$Adjusted_Mean[te$is_ref]
  ggplot2::ggplot(
      te,
      ggplot2::aes(
        x      = .data[["Adjusted_Mean"]],
        y      = .data[["Group"]],
        xmin   = .data[["Lower_CrI"]],
        xmax   = .data[["Upper_CrI"]],
        colour = .data[["is_ref"]]
      )
    ) +
    ggplot2::geom_pointrange(size = 0.8, linewidth = 0.8) +
    ggplot2::geom_vline(
      xintercept = if (length(ref_val) > 0) ref_val[1] else NA_real_,
      linetype = "dashed", colour = "grey50", linewidth = 0.5
    ) +
    ggplot2::scale_colour_manual(
      values = c("TRUE" = "grey40", "FALSE" = "steelblue"),
      guide  = "none"
    ) +
    ggplot2::labs(
      title    = "Treatment Effects \u2014 95 % Credible Intervals",
      subtitle = paste0("Posterior medians at mean study day (", transform, " scale)"),
      x        = paste0("Estimated marginal mean (", transform, " volume)"),
      y        = NULL
    ) +
    ggplot2::theme_classic(base_size = 14)
}

#' Residuals against study day, by arm (model-free; R20.80)
#' @noRd
#' @keywords internal
tg_bayes_residuals_plot <- function(resid_df, transform, time_label) {
  ggplot2::ggplot(
      resid_df,
      ggplot2::aes(x = .data[["study_day"]], y = .data[["Residual"]])
    ) +
    ggplot2::geom_point(alpha = 0.35, size = 1.5) +
    ggplot2::geom_smooth(
      method   = "loess", se = TRUE, formula = y ~ x,
      colour   = "steelblue", linewidth = 0.8,
      fill     = "steelblue", alpha = 0.15
    ) +
    ggplot2::geom_hline(
      yintercept = 0, linetype = "dashed",
      colour = "grey50", linewidth = 0.5
    ) +
    ggplot2::facet_wrap(~ Treatment) +
    ggplot2::labs(
      title    = "Residuals vs. Study Day",
      subtitle = "Curvature indicates growth that is not log-linear",
      x        = time_label,
      y        = paste0("Residual (", transform, " scale)")
    ) +
    ggplot2::theme_classic(base_size = 14)
}


#' Per-animal posterior growth rates from a brms LMM
#'
#' Combines treatment-level fixed slope draws (`Treatment[i]:Day`) with each
#' animal's random slope draw (ranef ID, Day) to produce a posterior
#' distribution of growth rates per mouse. Returns a data frame compatible
#' with the lme4 path's \code{growth_rates} shape plus credible-interval
#' columns.
#'
#' Columns: \code{Treatment}, \code{ID}, \code{Cage} (if available),
#' \code{growth_rate} (posterior median), \code{growth_rate_lower} /
#' \code{growth_rate_upper} (2.5% / 97.5% CrI), \code{R_squared} (NA —
#' the OLS R^2 has no Bayesian counterpart at the per-animal level).
#'
#' Requires \pkg{brms} >= 2.19 and \pkg{posterior}.
#' @noRd
tg_brms_per_animal_growth_rates <- function(model, treatment_column,
                                             id_column, time_column,
                                             analysis_df) {
  # Fixed-effect posterior draws (full matrix): rows = draws, cols = params
  fe <- brms::fixef(model, summary = FALSE)
  fe_names <- colnames(fe)

  # Slope column for the reference treatment level: "<time_column>" alone.
  if (!time_column %in% fe_names) return(NULL)
  ref_slope_draws <- fe[, time_column]

  # Treatment:Day interaction columns: one per non-reference treatment level.
  int_cols <- grep(
    paste0(treatment_column, ".*:", time_column, "|",
           time_column, ":", treatment_column),
    fe_names, value = TRUE
  )

  # CODE_REVIEW.md R20.37 -- the arm's column was found by pasting its label
  # into a regular expression, but brms sanitises labels ("DrugA 10" becomes
  # "DrugA10", "+" becomes "P"), so nothing matched and every arm silently got
  # the reference slope. Map levels to columns by position instead: the
  # columns follow the factor's level order, reference first (bs_build_
  # treatment_table() does the same). Dose-mapped labels always contain a
  # space, and random slopes are now the default (R20.5), so this was on the
  # default path.
  lev <- levels(analysis_df[[treatment_column]])
  if (is.null(lev) || length(int_cols) != length(lev) - 1L) return(NULL)
  slope_by_level <- c(list(ref_slope_draws),
                      lapply(int_cols, function(cn) ref_slope_draws + fe[, cn]))
  names(slope_by_level) <- lev

  # Per-animal random slope draws on Day. brms::ranef(summary = FALSE)
  # returns a list of 3D arrays (draws x animals x effects).
  re_all <- tryCatch(brms::ranef(model, summary = FALSE),
                     error = function(e) NULL)
  if (is.null(re_all) || !id_column %in% names(re_all)) return(NULL)
  re_arr <- re_all[[id_column]]
  if (length(dim(re_arr)) != 3L) return(NULL)
  re_dimnames <- dimnames(re_arr)
  if (length(re_dimnames) < 3L) return(NULL)

  # Identify which slice corresponds to the Day random slope
  slope_dim <- which(re_dimnames[[3L]] == time_column)
  if (length(slope_dim) == 0L) return(NULL)
  re_slope <- re_arr[, , slope_dim[[1L]], drop = TRUE]
  # re_slope is now n_draws x n_animals.

  animal_ids <- colnames(re_slope)

  # Build per-animal lookup of Treatment (and Cage if present)
  cage_col_present <- "Cage" %in% colnames(analysis_df)
  # id_column is the model's grouping column (the animal key); the table shows
  # the original ID when the data carry one.
  display_id <- if ("ID" %in% colnames(analysis_df)) "ID" else id_column
  id_lookup <- unique(analysis_df[, unique(c(treatment_column, id_column, display_id,
                                       intersect("Cage", colnames(analysis_df)))),
                                   drop = FALSE])
  id_lookup[[id_column]] <- as.character(id_lookup[[id_column]])

  rows <- lapply(animal_ids, function(aid) {
    meta <- id_lookup[id_lookup[[id_column]] == aid, , drop = FALSE]
    if (nrow(meta) == 0L) return(NULL)
    treat <- as.character(meta[[treatment_column]])[[1L]]
    cage  <- if (cage_col_present) as.character(meta[["Cage"]])[[1L]] else NA_character_

    # The arm's fixed slope: reference slope + its interaction (R20.37).
    treat_slope_draws <- slope_by_level[[treat]]
    if (is.null(treat_slope_draws)) return(NULL)
    animal_slope_draws <- treat_slope_draws + re_slope[, aid]

    qq <- stats::quantile(animal_slope_draws,
                          c(0.025, 0.5, 0.975), names = FALSE)
    data.frame(
      Treatment         = treat,
      ID                = as.character(meta[[display_id]])[[1L]],
      Cage              = cage,
      growth_rate       = round(qq[[2L]], 4),
      growth_rate_lower = round(qq[[1L]], 4),
      growth_rate_upper = round(qq[[3L]], 4),
      R_squared         = NA_real_,
      stringsAsFactors  = FALSE
    )
  })

  out <- do.call(rbind, Filter(Negate(is.null), rows))
  if (is.null(out) || nrow(out) == 0L) return(NULL)
  if (!cage_col_present) out$Cage <- NULL
  out
}
