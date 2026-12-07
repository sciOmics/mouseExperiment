#' Structured logging for the mouseExperiment dashboard
#'
#' Provides a lightweight logging layer using the \pkg{logger} package.
#' In a Docker container, logs are emitted to \code{stdout} as JSON lines
#' and captured automatically by the container's log driver.
#'
#' @name logging
#' @keywords internal
#' @noRd
NULL

# ---------------------------------------------------------------------------
# Setup
# ---------------------------------------------------------------------------

#' Initialise the dashboard logger
#'
#' Called once from the server function to configure
#' the logger namespace, threshold, layout, and appender.
#'
#' @param level Log threshold (default \code{logger::INFO}).
#'   Use \code{logger::DEBUG} for verbose development output.
#' @keywords internal
#' @noRd
setup_logging <- function(level = logger::INFO) {
  # Use a dedicated namespace to avoid interfering with other packages
  logger::log_threshold(level, namespace = "dashboard")
  logger::log_layout(logger::layout_json(), namespace = "dashboard")
  logger::log_appender(logger::appender_stdout, namespace = "dashboard")
}

# ---------------------------------------------------------------------------
# Convenience wrappers — all write to the "dashboard" namespace
# ---------------------------------------------------------------------------

#' @keywords internal
#' @noRd
log_info <- function(msg, ...) {
  logger::log_info(logger::skip_formatter(msg), namespace = "dashboard")
}

#' @keywords internal
#' @noRd
log_warn <- function(msg, ...) {
  logger::log_warn(logger::skip_formatter(msg), namespace = "dashboard")
}

#' @keywords internal
#' @noRd
log_error <- function(msg, ...) {
  logger::log_error(logger::skip_formatter(msg), namespace = "dashboard")
}

#' @keywords internal
#' @noRd
log_debug <- function(msg, ...) {
  logger::log_debug(logger::skip_formatter(msg), namespace = "dashboard")
}

# ---------------------------------------------------------------------------
# Structured event helpers
# ---------------------------------------------------------------------------

#' Log a session lifecycle event (start / end)
#'
#' @param session Shiny session object.
#' @param event   One of \code{"start"} or \code{"end"}.
#' @keywords internal
#' @noRd
log_session <- function(session, event = "start") {
  ua <- tryCatch(session$request$HTTP_USER_AGENT, error = function(e) "unknown")
  log_info(sprintf("session_%s | session=%s | user_agent=%s",
                   event, session$token, ua %||% "unknown"))
}

#' A fingerprint of a user's text, for the logs
#'
#' CODE_REVIEW.md R25.7: the logs named the uploaded file and quoted error
#' and warning messages, which name arms and columns. A fingerprint lets an
#' operator match a user's report ("my upload of ... failed") to a log line
#' without the log holding the text.
#' @param x Text.
#' @return Twelve hex characters, or "none".
#' @keywords internal
#' @noRd
log_text_id <- function(x) {
  x <- paste(as.character(x %||% ""), collapse = "\n")
  if (!nzchar(x)) return("none")
  substr(rlang::hash(x), 1L, 12L)
}

#' A condition for the logs: its class and a fingerprint of its message
#' @param e A condition, or a message.
#' @keywords internal
#' @noRd
log_condition <- function(e) {
  msg <- if (inherits(e, "condition")) conditionMessage(e) else as.character(e %||% "")
  cls <- if (inherits(e, "condition")) class(e)[1L] else "message"
  sprintf("class=%s | id=%s", cls, log_text_id(msg))
}

#' Log a data-upload event
#'
#' @param session  Shiny session object.
#' @param filename Uploaded filename (logged as a fingerprint, R25.7), or a
#'   demo's label.
#' @param nrow     Number of rows.
#' @param ncol     Number of columns.
#' @param demo     TRUE when `filename` is a demo's label, logged as it is.
#' @keywords internal
#' @noRd
log_upload <- function(session, filename, nrow, ncol, demo = FALSE) {
  log_info(sprintf("data_upload | session=%s | %s | rows=%d | cols=%d",
                   session$token,
                   if (isTRUE(demo)) paste0("demo=", filename) else paste0("file_id=", log_text_id(filename)),
                   nrow, ncol))
}



#' Log an error caught by a tryCatch handler
#'
#' @param module  Module name or context label.
#' @param context Brief description of what was attempted.
#' @param error   Condition object or character message.
#' @keywords internal
#' @noRd
log_caught_error <- function(module, context, error) {
  # R25.7: the class and a fingerprint, not the message (it quotes names).
  log_error(sprintf("caught_error | module=%s | context=%s | %s",
                    module, context, log_condition(error)))
}



#' Log a tab navigation event
#'
#' @param session Shiny session object.
#' @param tab     Tab name.
#' @keywords internal
#' @noRd
log_navigation <- function(session, tab) {
  log_debug(sprintf("navigation | session=%s | tab=%s",
                    session$token, tab))
}

# R20.D25: every log line was also kept in a process-wide 500-line buffer for
# the Analysis Log panel, which was removed (I.4). Nothing read it; logging
# goes to stdout only (setup_logging()).

