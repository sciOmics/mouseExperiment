# Tumor Growth's "Growth Delay" tab (CODE_REVIEW.md R22-E, F2; R23.1, R23.2;
# R24.5): the tumour growth delay to a volume, with its test and the specific
# growth delay, and each animal's time. Since 0.63.0 it is an analysis type,
# "Growth delay (time to volume)", run with Run Analysis like the models: its
# settings are in the sidebar and the tab shows the run's result. Before, the
# tab computed it from the data of whichever model run was shown and
# recomputed at every change of its settings. The mRECIST responses and their
# waterfall, which shared the tab, were removed (R23.1).

#' The Growth Delay tab
#' @param ns Namespace function.
#' @keywords internal
#' @noRd
tg_endpoints_tab <- function(ns) {
  tabPanel("Growth Delay",
    tab_info(
      strong("Growth delay (T \u2212 C), "),
      "from the measured volumes, without a model: the Kaplan-Meier median time for an arm's ",
      "tumours to reach the volume set in the sidebar, minus the reference arm's. Each animal's time ",
      "is interpolated on the log scale between measurements; an animal that never reached the volume ",
      "is censored at its last measurement. \"Not reached\" means fewer than half the arm's animals ",
      "reached it. The Kaplan-Meier curves are under Plots, \u201cTime to Volume\u201d.",
      tags$ul(
        tags$li(strong("Delay 95% interval"), " \u2014 a bootstrap over animals within each arm."),
        tags$li(strong("Specific growth delay"), " \u2014 T \u2212 C divided by the reference arm's ",
                "volume doubling time: the delay in doublings, comparable across tumour models that ",
                "grow at different rates."),
        tags$li(strong("p (log-rank)"), " \u2014 each arm's times against the reference arm's, ",
                "corrected over the arms by the method shown. It treats animals as independent, so it ",
                "overstates the evidence when whole cages were randomised.")
      )
    ),
    uiOutput(ns("tg_delay_note")),
    DT::DTOutput(ns("tg_delay_table")),
    br(),
    h5(strong("Each animal")),
    DT::DTOutput(ns("tg_delay_animals"))
  )
}

#' Whether a stored Tumor Growth result is a growth-delay run (R24.5)
#' @param res `rv$tg_results`.
#' @keywords internal
#' @noRd
tg_is_delay <- function(res) {
  is.list(res) && !isTRUE(res$error) && identical(res$model_type_used, "delay")
}

#' Which of Tumor Growth's result tabs show
#'
#' A Bayesian fit has no ANOVA, so its tab gives way to the posterior summary
#' (R23.4/R23.5); either the selected model or the run shown being Bayesian
#' counts. A growth-delay run has none of the models' tabs, and model runs
#' have no Growth Delay tab (R24.5): the run shown decides, or with none, the
#' selected type.
#' @param shown The run shown's `model_type_used`, or NULL.
#' @param selected The Statistical Model selected.
#' @return A named logical vector, by tab title.
#' @keywords internal
#' @noRd
tg_tab_visibility <- function(shown = NULL, selected = "lme4") {
  delay <- identical(shown %||% selected, "delay")
  bayes <- !delay && (identical(selected, "bayes") || identical(shown, "bayes"))
  c("Growth Delay" = delay, "ANOVA" = !delay && !bayes, "Posterior Summary" = bayes,
    "Comparisons" = !delay, "Treatment Effects" = !delay, "Growth Rates" = !delay,
    "Data Summary" = !delay, "Diagnostics" = !delay)
}

#' The Plots tab's plot types
#' @param delay Whether the run shown is a growth-delay run (R24.5): its plots
#'   are the growth curves and the time to the volume.
#' @keywords internal
#' @noRd
tg_plot_choices <- function(delay = FALSE) {
  if (isTRUE(delay)) {
    return(c("Tumor Growth Curves"           = "growth_curves",
             "Time to Volume (Kaplan-Meier)" = "delay_km"))
  }
  c("Tumor Growth Curves"                = "growth_curves",
    "Growth Rates Plot"                  = "growth_rate",
    "Area Under the Curve Plot"          = "auc",
    "Waterfall Plot"                     = "waterfall",
    "Effect Size Forest Plot"            = "effect_forest",
    "Posterior Distributions (Bayesian)" = "posterior")
}

#' Server side of the Growth Delay tab and its sidebar volume
#'
#' @param input,output,session Module arguments.
#' @param rv Shared reactiveValues.
#' @return NULL, invisibly.
#' @keywords internal
#' @noRd
add_tg_endpoints <- function(input, output, session, rv) {
  output$tg_delay_volume_ui <- renderUI({
    u <- if (identical(rv$settings$volume_units, "cm3")) "cm\u00b3" else "mm\u00b3"
    numericInput(session$ns("tg_delay_volume"),
                 tagList(paste0("Time to volume (", u, ")"), help_tip(paste(
                   "Each animal's time is the day its tumour reached this volume. Choose one",
                   "the reference arm's tumours reach while most animals are still on study."))),
                 value = isolate(input$tg_delay_volume) %||%
                   if (identical(rv$settings$volume_units, "cm3")) 1 else 1000,
                 min = 0)
  })

  # The run shown, when it is a growth-delay run.
  delay <- reactive({
    res <- rv$tg_results
    req(tg_is_delay(res))
    res
  })

  output$tg_delay_note <- renderUI({
    d <- delay()
    cage <- identical(d$run_settings$randomisation_unit %||% rv$settings$randomisation_unit, "cage")
    tags$p(class = "text-muted", style = "font-size:12px;",
           "Time to ", strong(format(d$volume)), " ", if (identical(d$run_settings$volume_units, "cm3"))
             "cm\u00b3" else "mm\u00b3", " against ", strong(d$reference_group), ". ",
           if (d$n_boot >= 2L) sprintf("Intervals: 95%%, from %d bootstrap resamples. ", d$n_boot)
           else "No intervals (0 resamples). ",
           if (identical(d$p_adjust_method, "none")) "p-values not corrected. "
           else sprintf("p-values corrected over the arms by %s. ", pretty_adjust(d$p_adjust_method)),
           if (is.finite(d$doubling_time_reference %||% NA))
             sprintf("The reference arm's doubling time: %.1f days. ", d$doubling_time_reference)
           else "The reference arm's doubling time could not be estimated, so there is no specific growth delay. ",
           if (cage) strong("Whole cages were randomised (Study Design): the log-rank test treats animals as independent, so its p-values are too small."))
  })

  output$tg_delay_table <- DT::renderDT({
    d <- delay()
    dt_table(delay_display_table(d$delay_table, d$reference_group), rownames = FALSE,
                  options = list(paging = FALSE, searching = FALSE, scrollX = TRUE))
  })

  output$tg_delay_animals <- DT::renderDT({
    d <- delay()
    dt_table(delay_animal_table(d$per_animal), rownames = FALSE,
             options = list(pageLength = 10, scrollX = TRUE))
  })

  invisible(NULL)
}

#' Run the growth delay from Run Analysis (R24.5)
#'
#' Called by the Tumor Growth run handler once the data are prepared and the
#' columns checked, in place of a model fit. It stores the result as the
#' tab's run, with its call for the R script and the run history.
#' @param input,output,session Module arguments.
#' @param rv Shared reactiveValues.
#' @param data The prepared data; `col_names` its columns; `ref` the
#'   reference arm; `prep_steps` the recorded preparation.
#' @return NULL, invisibly.
#' @keywords internal
#' @noRd
tg_run_delay <- function(input, output, session, rv, data, col_names, ref, prep_steps) {
  v <- input$tg_delay_volume
  if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v <= 0) {
    output$tg_status_msg <- renderUI(status_alert(
      "Set the volume to time the tumours to (Time to volume): a positive number.", "danger"))
    rv$tg_running <- FALSE
    return(invisible(NULL))
  }
  nb <- clamp_count(input$tg_delay_n_boot, 0, 10000, 1000)   # R25.30
  pm <- input$tg_delay_p_adjust %||% "holm"
  args <- c(list(df = data, volume = v),
            col_names[c("time_column", "volume_column", "treatment_column", "id_column",
                        "cage_column")],
            list(reference_group = ref, n_boot = nb, seed = analysis_seed(rv), p_adjust_method = pm))

  show_analysis_modal("Timing each tumour to the volume\u2026",
                      "Results will appear automatically when complete.")
  on.exit(shiny::removeModal(), add = TRUE)
  result <- safe_analysis(module = "tumor_growth", do.call(mouseExperiment::growth_delay, args))
  result <- with_provenance(result, record_call("growth_delay", args), prep_steps, rv$source_file)
  result$model_type_used <- "delay"
  result$run_settings <- list(model_type = "delay", volume = v, n_boot = nb, p_adjust = pm,
                              reference_group = ref, volume_units = backend_volume_units(rv),
                              randomisation_unit = rv$settings$randomisation_unit %||% "mouse",
                              n_rows = nrow(data))
  # A randomisation test still running for an earlier run must not join this one.
  result$run_token <- paste0(format(Sys.time(), "%H%M%OS6"), sample.int(1e6, 1))
  rv$tg_perm_status <- NULL
  rv$tg_results <- result
  rv$tg_plot_data <- data
  rv$tg_col_names <- col_names
  rv$tg_plot_groups <- tg_plot_groups_of(data, col_names, rv$settings$col_treatment, rv$dose_col)
  updateTabsetPanel(session, "tg_results_tabs",
                    selected = if (isTRUE(result$error)) "Summary" else "Growth Delay")
  rv$tg_running <- FALSE
  if (isTRUE(result$error)) {
    shinyjs::runjs(sprintf("window.trackAnalysisComplete('tumor_growth', false, %s);",
                           js_string(result$message)))
    output$tg_status_msg <- renderUI(status_alert(paste("Error:", result$message), "danger"))
  } else {
    shinyjs::runjs("window.trackAnalysisComplete('tumor_growth', true);")
    output$tg_status_msg <- renderUI(completion_status(list(result)))
  }
  invisible(NULL)
}

#' The arms' names as the plots' colour pickers use them
#'
#' plot_tumor_growth() labels a dose arm "Treatment - Dose: X", so with a dose
#' column the pickers are named that way; otherwise by the treatment column.
#' @param data The run's data; `col_names` its columns.
#' @param treatment_col The mapped treatment column; `dose_col` the dose
#'   column or NULL.
#' @keywords internal
#' @noRd
tg_plot_groups_of <- function(data, col_names, treatment_col, dose_col) {
  if (!is.null(dose_col) && dose_col %in% colnames(data) &&
      !is.null(treatment_col) && treatment_col %in% colnames(data)) {
    unique(paste(data[[treatment_col]], data[[dose_col]], sep = " - Dose: "))
  } else if (!is.null(data) && !is.null(col_names$treatment_column) &&
             col_names$treatment_column %in% colnames(data)) {
    unique(as.character(data[[col_names$treatment_column]]))
  } else NULL
}

#' The Summary tab's text for a growth-delay run (R24.5)
#' @param res The stored result.
#' @keywords internal
#' @noRd
delay_summary_text <- function(res) {
  rs <- res$run_settings %||% list()
  unit <- if (identical(rs$volume_units, "cm3")) "cm\u00b3" else "mm\u00b3"
  printed <- utils::capture.output(print(res, n = 50L))
  printed <- printed[!grepl("^Every field:", printed)]
  head_end <- grep("($delay_table)", printed, fixed = TRUE)[1]
  if (is.na(head_end)) head_end <- length(printed)
  c("=== TUMOUR GROWTH DELAY ===",
    "",
    "METHOD:",
    paste0("  Each animal's time to ", format(res$volume), " ", unit,
           ", interpolated on the log scale between measurements;"),
    "  an animal that never reached it is censored at its last measurement.",
    "  Each arm's median time: Kaplan-Meier. T - C: an arm's median minus the reference's.",
    if (res$n_boot >= 2L) sprintf("  Intervals: 95%%, from %d bootstrap resamples of the animals in each arm.",
                                  res$n_boot)
    else "  No intervals (0 resamples).",
    paste0("  p-values: log-rank, each arm against ", res$reference_group,
           if (identical(res$p_adjust_method, "none")) ", not corrected."
           else paste0(", corrected over the arms by ", pretty_adjust(res$p_adjust_method), ".")),
    "",
    "DATA DESCRIPTION:",
    paste("  Animals:", nrow(res$per_animal)),
    paste("  Treatment Groups:", nrow(res$delay_table)),
    paste("  Reference Group:", res$reference_group),
    paste("  Reached the volume:", sum(res$per_animal$Reached), "of", nrow(res$per_animal)),
    "",
    # R25.45 (review 6.6): the print method's header lines, then the table as
    # the Delay tab shows it ("not reached", not Inf; no "($delay_table)").
    sub("\\s+\\(\\$delay_table\\)$", ":", printed[seq_len(max(0L, head_end))]),
    tryCatch(utils::capture.output(print(delay_display_table(res$delay_table, res$reference_group),
                                         row.names = FALSE)),
             error = function(e) printed[-seq_len(max(0L, head_end))]))
}

#' The growth-delay table as shown: "not reached" for infinite medians
#' @param t `growth_delay()$delay_table`.
#' @param reference The reference arm.
#' @keywords internal
#' @noRd
delay_display_table <- function(t, reference) {
  dash <- "\u2014"
  days <- function(x) ifelse(is.infinite(x), "not reached", ifelse(is.na(x), dash, sprintf("%.1f", x)))
  num <- function(x, fmt) ifelse(is.infinite(x), "not reached", ifelse(is.na(x), dash, sprintf(fmt, x)))
  interval <- function(lo, hi, f) ifelse(is.na(lo) | is.infinite(lo), dash, paste0("[", f(lo), ", ", f(hi), "]"))
  pv <- function(x) ifelse(is.na(x), dash, format_pval(x))
  is_ref <- t$Treatment %in% reference
  # A result from before 0.52.0 has no test or specific growth delay.
  col <- function(nm) if (is.null(t[[nm]])) rep(NA_real_, nrow(t)) else t[[nm]]
  sgd <- col("SGD")
  out <- data.frame(
    t$Treatment, t$N, t$N_Reached, days(t$Median_Days),
    ifelse(is_ref, "reference", days(t$Delay_Days)),
    ifelse(is_ref, dash, interval(t$Delay_Lower, t$Delay_Upper, days)),
    ifelse(is_ref, dash, ifelse(is.infinite(t$Delay_Pct), "not reached",
                                ifelse(is.na(t$Delay_Pct), dash, sprintf("%.0f", t$Delay_Pct)))),
    ifelse(is_ref, dash, num(sgd, "%.2f")),
    ifelse(is_ref, dash, interval(col("SGD_Lower"), col("SGD_Upper"), function(x) num(x, "%.2f"))),
    ifelse(is_ref, dash, pv(col("P_Value"))),
    ifelse(is_ref, dash, pv(col("P_Adjusted"))),
    stringsAsFactors = FALSE)
  names(out) <- c("Treatment", "Animals", "Reached the volume", "Median days",
                  "Delay T \u2212 C (days)", "Delay 95% interval", "Delay (% of C)",
                  "Specific growth delay", "SGD 95% interval", "p (log-rank)", "p (adjusted)")
  out
}

#' Each animal's time to the volume, as shown (R23.2)
#' @param pa `growth_delay()$per_animal`.
#' @keywords internal
#' @noRd
delay_animal_table <- function(pa) {
  out <- pa
  out$Time <- round(out$Time, 1)
  out$Reached <- ifelse(out$Reached == 1L, "reached", "censored (never reached)")
  names(out)[names(out) == "Time"] <- "Day (reached or last measured)"
  names(out)[names(out) == "Reached"] <- "Outcome"
  out[order(out$Treatment, out[["Day (reached or last measured)"]]), , drop = FALSE]
}
