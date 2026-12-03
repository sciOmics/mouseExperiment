#' Study days from dates in one known format
#'
#' Reads the dates with one format, or, without `date_format`, as
#' [study_days()] reads them (month-first where the column cannot say), and
#' counts calendar days from `reference_date`. For a column whose day/month order
#' is not known, use [study_days()], which decides it from the whole column
#' (a value such as 13/03/2025 settles day-first) and stops when the column
#' cannot say; it is what the dashboard uses.
#'
#' @param df A data frame containing longitudinal tumor measurements
#' @param reference_date Date the tumors were injected
#' @param date_column The name of the column with dates of measurements
#' @param date_format Optional format string for parsing dates (e.g., "%d-%b" for "24-Mar" format, "%m/%d/%Y" for "03/24/2025" format)
#' @param year Optional year to use when date format doesn't include year
#'
#' @return `df` with a Day column.
#' @seealso [study_days()]
#' @export
#'
#' @examples
#' # "MM/DD/YYYY" dates; the format is detected
#' d <- calculate_dates(combo_treatment_synthetic_data, reference_date = "03/24/2025")
#' range(d$Day)
#'
#' # "DD-Mon" dates carry no year, so supply it
#' d <- calculate_dates(dose_levels_synthetic_data, reference_date = "24-Mar", year = 2025)
#'
#' # An explicit format skips the detection
#' d <- calculate_dates(combo_treatment_synthetic_data, reference_date = "03/24/2025",
#'                      date_format = "%m/%d/%Y")
calculate_dates <- function(df, reference_date, date_column = "Date", 
                            date_format = NULL, year = NULL) {
  if (!date_column %in% colnames(df)) {
    stop(paste("Column", date_column, "not found in data frame"), call. = FALSE)
  }
  # R25.14: df[[ ]], so a tibble gives its dates rather than a one-column
  # tibble that every parser turned into NA.
  x <- as.character(df[[date_column]])
  ref <- as.character(reference_date)
  if (is.null(date_format)) {
    # R25.14: read as study_days() reads (in place of anytime, which gave Day 0
    # for Excel serial numbers and rounded times of day), with a year given
    # for year-less dates, and month-first where the column cannot say.
    if (!is.null(year) && !grepl("[0-9]{4}", ref)) ref <- paste(ref, year)
    info <- detect_date_format(df, date_column, ref, date_order = "mdy")
    if (length(info$notes)) warning(paste(info$notes, collapse = " "), call. = FALSE)
    dates <- info$dates
    start <- info$reference
  } else {
    fmt <- date_format
    if (!is.null(year) && !grepl("%Y", fmt, fixed = TRUE)) {
      x   <- paste(x, year, sep = "-")
      ref <- paste(ref, year, sep = "-")
      fmt <- paste(fmt, "%Y", sep = "-")
    } else if (!grepl("%Y|%y", fmt)) {
      warning("No year information in dates. Results may be incorrect.", call. = FALSE)
    }
    # Dates, not times: a time of day after the date is ignored, so days are
    # calendar days.
    dates <- as.Date(strptime(x, format = fmt, tz = "UTC"))
    start <- as.Date(strptime(ref, format = fmt, tz = "UTC"))
    # The dashboard gives the reference date as YYYY-MM-DD whatever the data's
    # format.
    if (is.na(start)) {
      for (f in c("%Y-%m-%d", "%m/%d/%Y", "%d/%m/%Y", "%d-%b-%Y", "%B %d %Y", "%B %d, %Y")) {
        start <- as.Date(strptime(as.character(reference_date), format = f, tz = "UTC"))
        if (!is.na(start)) break
      }
    }
    if (any(is.na(dates) & !is.na(df[[date_column]]))) {
      warning("Some dates could not be parsed. Check your date format.", call. = FALSE)
    }
  }
  if (is.na(start)) {
    stop("reference_date could not be parsed. Give it as YYYY-MM-DD, or give ",
         "date_format (e.g., date_format = '%d-%b', year = 2025).", call. = FALSE)
  }
  df_result <- df
  if ("Day" %in% colnames(df_result)) {
    df_result <- df_result[, !colnames(df_result) %in% "Day", drop = FALSE]
  }
  df_result$Day <- as.numeric(dates - start)
  df_result
}
