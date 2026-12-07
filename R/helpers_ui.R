# UI chrome: modals, alerts, error translation and JS escaping
#
# Split out of the former `helpers.R` under CODE_REVIEW.md D.1.
#
# Presentation and error handling. `safe_analysis()` and `translate_error()` are
# the ones that matter: they decide what a user is told when an analysis fails,
# and a translation that swallows the cause turns a diagnosable error into a
# shrug. `js_string()` escapes values interpolated into `runjs()` calls.

# ---- Bayesian progress modal ------------------------------------------------

#' Show a modal dialog while a Bayesian fit is running
#'
#' Uses shiny::showModal() which flushes to the browser immediately, before
#' the future_promise() computation starts. Dismiss with shiny::removeModal().
#'
#' @param message Title line shown in the dialog.
#' @param detail  Subtitle / detail line.
#' @keywords internal
#' @noRd
show_analysis_modal <- function(
    message = "Analysis running\u2026",
    detail  = "Results will appear automatically when complete.",
    cancel_id = NULL) {
  shiny::showModal(shiny::modalDialog(
    title     = NULL,
    # R20.D7: a Bayesian fit can be cancelled from here; the banner only
    # lists fits when the page loads.
    footer    = if (!is.null(cancel_id))
                  shiny::actionButton(cancel_id, "Cancel", class = "btn-default btn-sm"),
    easyClose = FALSE,
    size      = "s",
    shiny::tags$div(
      style = "text-align:center; padding:24px 8px 16px;",
      shiny::tags$i(
        class = "fa fa-spinner fa-spin fa-2x",
        style = "color:var(--primary-color); margin-bottom:16px; display:block;"
      ),
      shiny::tags$h4(message, style = "font-weight:600; margin-bottom:16px;"),
      shiny::tags$div(
        class = "progress",
        style = "height:6px; border-radius:3px; margin-bottom:16px;",
        shiny::tags$div(
          class = "progress-bar progress-bar-striped active",
          role  = "progressbar",
          style = "width:100%;"
        )
      ),
      shiny::tags$p(detail, style = "color:#545b62; font-size:0.9em; margin-bottom:0;"),
      # Filled in by the Bayesian job poller: queue position or elapsed time.
      shiny::tags$p(id = "mE-job-status",
                    style = "color:#545b62; font-size:0.85em; margin:8px 0 0;")
    )
  ))
}

#' The analysis modal's status line for a queued or running job
#'
#' CODE_REVIEW.md R20.D7: fits run one at a time on the server's background
#' worker, so a fit can wait behind another user's. Say so, with the queue
#' position, instead of a spinner that looks like the fit itself.
#' @param job A registry job.
#' @param ahead Fits that will run before it (`jobs_ahead()`).
#' @keywords internal
#' @noRd
job_status_text <- function(job, ahead = 0L) {
  if (identical(job$status, "queued")) {
    return(sprintf(paste0("Waiting for the fitting worker: %d %s ahead. ",
                          "Bayesian fits run one at a time on this server."),
                   ahead, if (ahead == 1L) "fit" else "fits"))
  }
  secs <- as.integer(difftime(Sys.time(), job$started_at, units = "secs"))
  if (is.na(secs)) secs <- 0L
  sprintf("Fitting: %d:%02d elapsed. Bayesian fits run one at a time on this server.",
          secs %/% 60L, secs %% 60L)
}

# ---- Alert helpers (consolidated validate/need pattern) ----------------------

#' Create a Bootstrap alert div for module status messages
#'
#' @param msg  Character message to display.
#' @param type One of "danger", "warning", "info", "success".
#' @return A \code{shiny::div} tag.
#' @keywords internal
#' @noRd
status_alert <- function(msg, type = "danger") {
  icon_name <- switch(type,
    danger  = "exclamation-circle",
    warning = "exclamation-triangle",
    info    = "spinner",
    success = "check",
    "info-circle"
  )
  # R20.D21: "spinner fa-spin" as the icon *name* logged "does not correspond
  # to a known icon" on every info alert; the spin is a class.
  # R25.37: screen readers announce it (an error at once, the rest politely).
  shiny::div(class = paste0("alert alert-", type),
             role = if (identical(type, "danger")) "alert" else "status",
             shiny::icon(icon_name, class = if (type == "info") "fa-spin"), msg)
}

#' The "Beta" badge (CODE_REVIEW.md R24.8, issue #52)
#'
#' Shown beside the name in the navigation bar and in the start-up
#' Disclaimer's title.
#' @return A \code{span} tag.
#' @keywords internal
#' @noRd
beta_badge <- function() {
  shiny::tags$span(class = "beta-badge",
                   title = "mouseExperiment is in beta: features and results may still change",
                   "Beta")
}

#' Multiple-comparison corrections offered for a tumour-growth model
#'
#' CODE_REVIEW.md R20.D39 -- the AUC path compares arms with independent Welch
#' t-tests, which have no common error term or joint covariance, so Dunnett and
#' Tukey are undefined there and the backend rejects them. The dropdown's
#' default was Dunnett, so choosing AUC and clicking Run failed every time.
#'
#' @param model_type `"lme4"`, `"auc"` or `"bayes"`.
#' @return Named character vector for `selectInput(choices =)`.
#' @keywords internal
#' @noRd
tg_p_adjust_choices <- function(model_type = "lme4") {
  joint <- c("Dunnett (exact, vs reference)" = "dunnett",
             "Tukey HSD (all pairs)"         = "tukey")
  family <- c("Bonferroni"             = "bonferroni",
              "Holm"                   = "holm",
              "Benjamini-Hochberg FDR" = "fdr",
              "None (unadjusted)"      = "none")
  if (identical(model_type, "auc")) family else c(joint, family)
}

#' Translate an R error message into one a user can act on
#'
#' @param msg The error message.
#' @return A character string: the plain-language message, or `msg` itself
#'   when no translation applies.
#' @keywords internal
#' @noRd
translate_error <- function(msg) {
  # A Stan model's compile killed for lack of memory: users saw a page of
  # compiler output ending "Killed signal terminated program cc1plus"
  # (user report 2026-10-25). First, since that output matches other rules.
  if (grepl("Killed signal|cc1plus|virtual memory exhausted|Cannot allocate memory", msg))
    return(paste0(
      "The server ran out of memory while building the Bayesian model, so the fit could not ",
      "start. Try again in a few minutes. If it keeps happening, use the frequentist model, ",
      "or run the dashboard on your own computer with mouseExperiment::run_dashboard()."))
  # RcppEigen 0.5 and StanHeaders (me_brm()): the package's message names the
  # cmdstanr backend, which the dashboard does not offer.
  if (grepl("which rstan uses to compile every model", msg, fixed = TRUE))
    return(stan_eigen_clash_message(dashboard = TRUE))
  if (grepl("not found in|not found$|object .* not found", msg, perl = TRUE))
    return("A required column was not found. Check your column mappings in Data Upload.")
  # R25.45 (review 5): internal errors a biologist could not act on.
  if (grepl("NAs are not allowed in subscripted assignments", msg, fixed = TRUE))
    return(paste0(
      "Some rows have an empty treatment, animal or day. Fill them in, or remove those ",
      "rows, and run the analysis again."))
  if (grepl("contrasts can be applied only to factors with 2 or more levels|There is only 1 group",
            msg, perl = TRUE))
    return(paste0(
      "This analysis compares arms, and only one arm is left in the data. Check the ",
      "exclusions under Data Upload and the treatment column."))
  if (grepl("is not a factor", msg, fixed = TRUE))
    return(paste0(
      "A column was not read as a list of groups. If its name has spaces or symbols, ",
      "rename it (for example Treatment_Group) and upload the file again."))
  if (grepl("No rows with dose 0", msg, fixed = TRUE))
    return(paste0(
      msg, " The dose column must hold numbers: write 30, not \"30 mg/kg\" (the unit can go ",
      "in the column name)."))
  if (grepl("singular|singular fit", msg, ignore.case = TRUE))
    return(paste0(
      "Model fitting failed (singular fit). ",
      "Try increasing sample size or simplifying the random effects structure."
    ))
  if (grepl("subscript out of bounds", msg, fixed = TRUE))
    return(paste0(
      "An internal indexing error occurred. ",
      "Check that your data is complete and all required columns are mapped."
    ))
  if (grepl("non-conformable", msg, fixed = TRUE))
    return("Matrix dimension mismatch \u2014 check that all treatment groups have sufficient observations.")
  # R20.D61: whole words, case-sensitive; ignore.case matched any "na", as in
  # "name" or "analysis".
  if (grepl("\\bNaN\\b|\\bNA\\b|missing values", msg, perl = TRUE))
    return(paste0(
      "The model encountered missing or invalid values. ",
      "Check your data for NA values or zero-variance groups."
    ))
  msg
}

#' The package's warnings, in the dashboard's terms (R25.45, review 5)
#'
#' The package speaks in arguments ("consider transform = \"sqrt\""); the
#' dashboard user sees the control it means.
#' @param msg Character vector of warning messages.
#' @keywords internal
#' @noRd
translate_warning <- function(msg) {
  msg <- gsub("consider transform = \"sqrt\"",
              "consider the Square Root data transformation (in the options panel)", msg, fixed = TRUE)
  msg
}

toggle_downloads <- function(session, ids, enabled) {
  fn <- if (isTRUE(enabled)) shinyjs::enable else shinyjs::disable
  invisible(lapply(ids, function(id) fn(session$ns(id))))
}

#' Safely execute analysis function with error handling
#'
#' @param expr Expression to execute
#' @param module Optional module name for structured logging.
#'
#' @return Result or error message
#' @keywords internal
#' @noRd
safe_analysis <- function(expr, module = "unknown") {
  t0 <- proc.time()[["elapsed"]]
  # CODE_REVIEW.md R20.D34 -- there was no warning handler, so every backend
  # warning was dropped: a 1000x unit error ran to "Analysis completed
  # successfully!" while the package warned about it. Collect them, log them,
  # and attach them to the result for completion_status() to show.
  warns <- character(0)
  tryCatch(
    {
      result <- withCallingHandlers(expr, warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
      elapsed <- proc.time()[["elapsed"]] - t0
      log_info(sprintf("analysis_complete | module=%s | elapsed_s=%.2f", module, round(elapsed, 2)))
      warns <- unique(translate_warning(warns))
      # R25.7: warnings quote arm and column names; the log keeps a fingerprint.
      for (w in warns) log_warn(sprintf("analysis_warning | module=%s | id=%s", module, log_text_id(w)))
      if (length(warns) && is.list(result)) result$analysis_warnings <- warns
      result
    },
    error = function(e) {
      elapsed <- proc.time()[["elapsed"]] - t0
      raw_msg <- conditionMessage(e)
      log_error(sprintf("analysis_failed | module=%s | elapsed_s=%.2f | %s",
                        module, round(elapsed, 2), log_condition(e)))
      list(error = TRUE, message = translate_error(raw_msg))
    }
  )
}

js_string <- function(x) {
  jsonlite::toJSON(as.character(x %||% ""), auto_unbox = TRUE)
}

#' Completion message that carries the backend's warnings
#'
#' CODE_REVIEW.md R20.D34. A run that produced warnings is reported as
#' "completed with warnings", listing them (the first five), rather than as a
#' plain success.
#'
#' @param results A list of result lists (one element for most tabs; Toxicity
#'   runs several analyses).
#' @param success_msg Message for a clean run.
#' @return A status alert.
#' @keywords internal
#' @noRd
completion_status <- function(results, success_msg = "Analysis completed successfully!") {
  warns <- unique(unlist(lapply(results, function(r) {
    if (is.list(r)) r$analysis_warnings else NULL
  })))
  if (!length(warns)) return(status_alert(success_msg, "success"))
  shown <- utils::head(warns, 5L)
  shiny::div(class = "alert alert-warning",
    shiny::icon("exclamation-triangle"),
    " ", shiny::strong(sprintf("%s with %d warning(s):",
                               sub("\\s*successfully!?$", "", success_msg),
                               length(warns))),
    shiny::tags$ul(lapply(shown, shiny::tags$li)),
    if (length(warns) > 5L) shiny::tags$small(length(warns) - 5L, " more in the server log."))
}

#' The study's control group, in one analysis's labels
#'
#' The study-design panel on Data Upload records one control group, a value of
#' the treatment column, and every tab uses it (it replaced the per-tab
#' reference selectors). Tumour Growth and Survival label arms "Treatment Dose"
#' when a dose column is mapped, so the control maps to its matching label.
#'
#' @param rv Shared reactiveValues.
#' @param labels Group labels the analysis uses.
#' @return One label, or NULL when there are no labels.
#' @keywords internal
#' @noRd
study_reference <- function(rv, labels) {
  labels <- unique(as.character(stats::na.omit(labels)))
  if (!length(labels)) return(NULL)
  own <- control_labels(rv, labels)
  if (length(own)) return(own[1L])
  pick_reference_group(labels)
}

#' The labels that are the study's control group
#'
#' CODE_REVIEW.md R25.3: the control's "Treatment Dose" label was found by
#' prefix, so with arms "Vehicle" and "Vehicle + RT" and a dose column,
#' "Vehicle + RT 0" sorted first and became the reference of every comparison,
#' while the note confirmed it. The labels are now the control's own rows'
#' labels, built as the analysis builds them; without the data, a label is the
#' control's when what follows the name is a dose.
#'
#' @param rv Shared reactiveValues.
#' @param labels Group labels the analysis uses.
#' @return The matching labels, sorted (empty when there is no control group).
#' @keywords internal
#' @noRd
control_labels <- function(rv, labels) {
  ctrl <- rv$settings$control_group %||% ""
  if (!nzchar(ctrl)) return(character(0))
  if (ctrl %in% labels) return(ctrl)
  d    <- rv$processed_data %||% rv$uploaded_data
  tx   <- rv$settings$col_treatment %||% rv$tx_col
  dose <- rv$settings$col_dose
  own <- if (!is.null(d) && has_col(d, tx) && has_col(d, dose)) {
    unique(arm_labels(d[as.character(d[[tx]]) %in% ctrl, , drop = FALSE], tx, dose))
  } else character(0)
  hit <- labels[labels %in% own]
  if (!length(hit)) {
    rest <- substring(labels, nchar(ctrl) + 2L)
    hit <- labels[startsWith(labels, paste0(ctrl, " ")) & grepl("^([-+]?[0-9.,]|NA$)", rest)]
  }
  sort(hit)
}

#' Read-only note naming a tab's reference group
#'
#' The reference is no longer chosen per tab (R20-D.H). The note says which
#' group is used and, when the study's control group is not in the analysis
#' data (for example, excluded by the subset filter), that another group
#' stands in for it.
#'
#' @param rv Shared reactiveValues.
#' @param ref The reference label in use, from `study_reference()`.
#' @keywords internal
#' @noRd
reference_note <- function(rv, ref) {
  where <- "the control group under Study Design on Data Upload"
  if (is.null(ref) || !nzchar(ref)) {
    return(shiny::tags$p(class = "text-muted", style = "font-size:12px;",
                         "Reference group: set ", where, "."))
  }
  ctrl <- rv$settings$control_group %||% ""
  is_ctrl <- nzchar(ctrl) && ref %in% control_labels(rv, ref)   # R25.3
  shiny::tags$p(style = "font-size:12px;", "Reference group: ", shiny::strong(ref),
    if (is_ctrl) paste0(" (", where, ").")
    else if (nzchar(ctrl)) shiny::tags$span(class = "text-warning", paste0(
      ". The control group '", ctrl, "' is not in this analysis's data ",
      "(is it excluded by the subset filter?), so this group stands in for it."))
    else paste0(". Set ", where, "."))
}

#' The declared volume unit for labels
#'
#' @param rv Shared reactiveValues.
#' @return "mm³", "cm³", or "units not declared".
#' @keywords internal
#' @noRd
volume_unit_label <- function(rv) {
  switch(rv$settings$volume_units %||% "",
         mm3 = "mm\u00b3", cm3 = "cm\u00b3", "units not declared")
}

#' The declared volume unit, as the backend's `volume_units` argument
#'
#' Backend 0.30.0 (R20.32) floors zero volumes at 2 mm³ or 0.002 cm³ before
#' the log, so tumour growth needs the unit. Undeclared units are treated as
#' mm³, the backend's default; it warns when the volumes look like cm³.
#'
#' @param rv Shared reactiveValues.
#' @return "mm3" or "cm3".
#' @keywords internal
#' @noRd
backend_volume_units <- function(rv) {
  if (identical(rv$settings$volume_units, "cm3")) "cm3" else "mm3"
}

#' The evaluable-day rule, as the backend states it
#'
#' Maintainer decision R20-K (confirmed 2026-09-30): synergy, the therapeutic
#' window and dose-response report only days on which every arm compared is
#' evaluable. The wording matches `mouseExperiment::evaluable_days()$rule`; a
#' test keeps them in step.
#' @keywords internal
#' @noRd
evaluable_rule_text <- function() {
  paste0("An arm is evaluable on a day when at least 50% of its enrolled ",
         "animals, and at least 3 animals, are still on study (measured on ",
         "that day or later).")
}

#' Which day an endpoint result used, and which days the rule excluded
#'
#' Every result that uses an evaluable day names the day and lists the days
#' and arms the rule excluded (R20-K: the rule must be relayed to users).
#'
#' @param ev The `evaluability` element of a backend result.
#' @param day The day used; `NULL` for an over-time result (every evaluable
#'   day was analysed).
#' @param arms_label The arms compared, as a plural subject for "are
#'   evaluable", e.g. "all four arms".
#' @return A note, or `NULL` when `ev` is missing.
#' @keywords internal
#' @noRd
evaluability_note <- function(ev, day = NULL, arms_label = "all arms") {
  if (is.null(ev) || is.null(ev$table)) return(NULL)
  used <- if (!is.null(day)) {
    last <- isTRUE(all.equal(as.numeric(day), as.numeric(ev$last_day)))
    paste0("Evaluated on day ", format(day),
           if (last) paste0(", the last day on which ", arms_label, " are evaluable.")
           else paste0(", an evaluable day (the last is day ", format(ev$last_day), ")."))
  } else if (length(ev$days)) {
    paste0("Analyzed on every evaluable day: days ", format(min(ev$days)), "\u2013",
           format(max(ev$days)), ".")
  } else "No day is evaluable."
  excl <- ev$excluded
  shiny::div(class = "alert alert-info", style = "font-size:0.9em; padding:8px 12px;",
    shiny::icon("calendar-check"), " ", used, " ",
    shiny::tags$small(ev$rule %||% evaluable_rule_text()),
    if (!is.null(excl) && nrow(excl)) shiny::tags$div(style = "margin-top:4px;",
      shiny::strong("Not evaluated: "),
      paste(sprintf("day %s (%s)", format(excl$Day), excl$Arms), collapse = "; "),
      "."))
}

#' The study's random seed (F25.7)
#'
#' Set once on Data Upload (Study Design) and used by every analysis that
#' draws random numbers: bootstrap intervals, permutation tests, simulations
#' and Bayesian fits. The same seed gives the same results. It is written in
#' the R script and in the run's settings.
#' @param rv Shared reactiveValues.
#' @return An integer from 1 to 2147483647; 20260730 when none is set.
#' @keywords internal
#' @noRd
analysis_seed <- function(rv) {
  clamp_count(shiny::isolate(rv$settings$seed), 1, .Machine$integer.max, 20260730L)
}

#' A count from an input, within the input's own limits
#'
#' CODE_REVIEW.md R25.30: a numericInput's `min` and `max` are kept by the
#' browser only. A value sent past them (a synergy bootstrap ten times its
#' maximum, chains and iterations far above theirs) reached the analysis. Every
#' count the server uses goes through this, with the limits the input shows.
#'
#' @param x The input's value.
#' @param min,max The input's limits.
#' @param default Used when `x` is missing or not a number.
#' @return An integer in `[min, max]`.
#' @keywords internal
#' @noRd
clamp_count <- function(x, min, max, default) {
  x <- suppressWarnings(as.numeric(x))
  if (length(x) != 1L || !is.finite(x)) x <- default
  as.integer(round(base::min(base::max(x, min), max)))
}

# ---- R25.35: results whose settings have changed since the run ---------------

#' The input IDs in a module's options panel (R25.35)
#'
#' Read from the module's UI: every `id` and `name` inside its
#' `.sidebar-panel-col`, without the module's namespace. Labels and outputs
#' come along; they are not inputs, so they read as NULL and drop out.
#' @param ui The module's UI (e.g. `tumorGrowthUI("tg")`).
#' @param id The module's namespace.
#' @return Character vector.
#' @keywords internal
#' @noRd
sidebar_input_ids <- function(ui, id) {
  html <- tryCatch(paste(as.character(
    htmltools::tagQuery(ui)$find(".sidebar-panel-col")$selectedTags()), collapse = " "),
    error = function(e) "")
  pre <- paste0(id, "-")
  hits <- regmatches(html, gregexpr(paste0("(id|name)=\"", pre, "[^\"]+\""), html))[[1]]
  ids <- unique(sub("\"$", "", sub(paste0("^(id|name)=\"", pre), "", hits)))
  ids[!grepl("-label$", ids)]
}

#' Show a banner when a tab's settings have changed since its results were run
#'
#' CODE_REVIEW.md R25.35: after the control group, an exclusion, the column
#' mapping or a tab option was changed without running again, the old tables
#' stayed on screen under "Analysis completed successfully!" while the
#' options panel named the new settings. The settings are recorded when Run
#' is pressed (for a background job, the result arrives later) and compared
#' with the current ones; the banner names the difference in general terms.
#' @param input,output The module's input and output.
#' @param rv Shared reactiveValues.
#' @param result The name of the module's result in `rv`, e.g. "tg_results".
#' @param run_id The module's Run button.
#' @param ids The module's option inputs (`sidebar_input_ids()`).
#' @param uses_data Whether the tab analyses the uploaded data (FALSE for Power).
#' @keywords internal
#' @noRd
watch_stale_results <- function(input, output, rv, result, run_id, ids, uses_data = TRUE) {
  data_hash <- shiny::reactive(if (uses_data && !is.null(rv$uploaded_data)) rlang::hash(rv$uploaded_data))
  snapshot <- function() {
    vals <- lapply(stats::setNames(nm = ids), function(i) {
      v <- input[[i]]
      if (inherits(v, "shinyActionButtonValue")) NULL else v
    })
    list(inputs = vals[!vapply(vals, is.null, logical(1))],
         data = if (uses_data) list(settings = rv$settings, data = data_hash(),
                                    excluded = list(rv$exclude_ids, rv$exclude_treatments,
                                                    rv$exclude_cages)))
  }
  pending <- NULL
  ran <- shiny::reactiveVal(NULL)
  shiny::observeEvent(input[[run_id]], {
    pending <<- snapshot()
  }, priority = 100, ignoreInit = TRUE)
  # A result that changes without a new run (a background part joining it, a
  # resumed job) keeps the settings of the run it belongs to.
  shiny::observeEvent(rv[[result]], {
    if (is.null(rv[[result]])) {
      ran(NULL)
    } else if (!is.null(pending)) {
      ran(pending)
      pending <<- NULL
    } else if (is.null(ran())) {
      ran(snapshot())
    }
  }, ignoreNULL = FALSE, ignoreInit = TRUE)
  output$stale_banner <- shiny::renderUI({
    r <- ran()
    res <- rv[[result]]
    if (is.null(r) || is.null(res) || isTRUE(res$error)) return(NULL)
    if (identical(snapshot(), r)) return(NULL)
    shiny::div(class = "alert alert-warning stale-results-banner", role = "status",
               shiny::icon("triangle-exclamation"),
               " Settings changed since this run. The results below are from the earlier",
               " settings: press Run Analysis to update them.")
  })
  invisible(NULL)
}
