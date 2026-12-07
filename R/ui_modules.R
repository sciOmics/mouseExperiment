# Shared UI helpers for the dashboard: info boxes, help icons, plot notes and
# collapsible sections. The Data tab's UI is in ui_data.R, Tumor Growth's in
# ui_tumor_growth.R, Help and About in ui_help.R (CODE_REVIEW.md R22-K); the
# other tabs' are with their modules.

# Shared helper: creates a styled info box for tab descriptions
tab_info <- function(...) {
  div(
    class = "alert alert-info",
    style = "font-size:0.88em; margin:10px 0 8px 0; padding:8px 14px;",
    ...
  )
}

# Shared helper: inline help icon. It shows `text` in a tooltip on hover, on
# keyboard focus, and on a click or tap (www/js/help-tips.js). A bare title
# attribute showed nothing on a click or a tap. The icon sits inside input
# labels, and that script also keeps its clicks from reaching the label, which
# passed them on to the input: the Control group menu opened instead.
help_tip <- function(text) {
  tags$span(
    class = "help-tip text-muted",
    style = "cursor:help; margin-left:4px;",
    tabindex = "0", role = "button", `aria-label` = paste("Help:", text),
    title = text,
    icon("circle-question", class = "fa-sm")
  )
}

# Shared helper: a "How to read this plot" note under a plot's title, collapsed
# until clicked. It used to be a small grey line below each plot, often a
# screen further down, and was easy to miss (2026-10-22).
plot_help <- function(..., summary = "How to read this plot") {
  tags$details(
    class = "plot-help",
    tags$summary(icon("circle-info"), " ", summary),
    tags$div(class = "plot-help-body", ...)
  )
}

# R23.14: a plot that says why there is nothing to draw. It is flagged, so
# Download Results leaves it out instead of exporting the message.
message_plot <- function(text) {
  p <- ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0.5, y = 0.5, label = text, size = 5, colour = "grey30") +
    ggplot2::theme_void()
  attr(p, "plot_error") <- TRUE
  p
}

# A plot for Download Results: NULL for a message plot (see message_plot()).
shown_plot <- function(p) if (is.null(p) || isTRUE(attr(p, "plot_error"))) NULL else p

# R23.21: fixed and random effects, for the Info tabs of the mixed models.
# `unit` names what the repeated measurements belong to.
effects_help <- function(unit = "animal") {
  tagList(
    h5(strong("Fixed and random effects")),
    tags$dl(class = "dl-horizontal",
      tags$dt("Fixed effects"),
      tags$dd("What the study is about, estimated once for the whole study and reported as ",
              "results: the treatment, time, their interaction (whether the arms change at different ",
              "rates), and any covariate. The comparisons and their p-values or credible intervals ",
              "come from these."),
      tags$dt("Random effects"),
      tags$dd(paste0("How each ", unit, " departs from its arm's average: a random intercept for its ",
                     "own starting level, a random slope for its own rate. The model estimates how much ",
                     unit, "s vary (an SD) rather than reporting each one. A cage random effect does the ",
                     "same for cages, whose animals resemble each other.")),
      tags$dt("Why both"),
      tags$dd(paste0("Repeated measurements of one ", unit, " are not independent. Treating them as ",
                     "independent overstates the evidence and gives p-values that are too small; random ",
                     "effects account for it, so the treatment comparison uses the right amount of ",
                     "information. When ", unit, "s differ in their rates, leaving out the random slope ",
                     "finds treatment differences that are not there."))
    )
  )
}

#' "Y-axis from / to" for a plot with a continuous y axis (R24.6)
#'
#' Blank keeps the plot's own range; the data outside the range are kept,
#' only the view changes ([style_plot()]'s `y_limits`).
#' @param ns The module's namespace function.
#' @param id The inputs' stem: `<id>_from` and `<id>_to`.
#' @return A tag list.
#' @keywords internal
#' @noRd
y_range_inputs <- function(ns, id) {
  tip <- help_tip(paste(
    "The part of the y axis shown. Leave either end blank for the plot's own.",
    "Nothing is removed: data outside the range are kept, out of view."))
  # One label over both, so the two boxes line up in a narrow panel.
  tags$div(class = "form-group y-range-inputs",
    tags$label(class = "control-label", "Y-axis range", tip),
    fluidRow(
      column(6, numericInput(ns(paste0(id, "_from")), "from", value = NA)),
      column(6, numericInput(ns(paste0(id, "_to")), "to", value = NA))))
}

#' The range set by y_range_inputs(), for style_plot(y_limits =)
#'
#' @param input The module's input.
#' @param id The inputs' stem.
#' @param log Whether the y axis is log10, where an end of 0 or below is left
#'   open.
#' @return NULL when both ends are blank, or while they are the wrong way
#'   round (as while typing); otherwise two numbers, NA for an open end.
#' @keywords internal
#' @noRd
y_range_value <- function(input, id, log = FALSE) {
  num <- function(v) if (is.numeric(v) && length(v) == 1L && is.finite(v)) as.numeric(v) else NA_real_
  r <- c(num(input[[paste0(id, "_from")]]), num(input[[paste0(id, "_to")]]))
  if (isTRUE(log)) r[!is.na(r) & r <= 0] <- NA_real_
  if (all(is.na(r)) || (!anyNA(r) && r[1] >= r[2])) return(NULL)
  r
}

# Helper: collapsible section for the plot control panel.
# Starts collapsed; click the header to expand.
ctrl_section <- function(id, icon_nm, title, ...) {
  collapse_id <- paste0("ctrl-", id)
  tagList(
    tags$a(
      href = paste0("#", collapse_id),
      `data-toggle` = "collapse",
      class = "collapsed",
      style = paste0(
        "display:block; font-size:1.2rem; font-weight:700; ",
        "color:#333; text-decoration:none; ",
        "padding:5px 2px; margin-top:4px; user-select:none; ",
        "cursor:pointer;"
      ),
      icon(icon_nm, style = "margin-right:5px;"),
      title,
      tags$span(
        class = "pull-right text-muted",
        style = "font-size:0.75rem; padding-top:3px;",
        HTML("&#9660;")
      )
    ),
    tags$div(id = collapse_id, class = "collapse", ...),
    hr(style = "margin:5px 0;")
  )
}

