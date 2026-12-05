# Copyright (c) 2026 mouseExperiment Contributors
# Licensed under the MIT License - see LICENSE file

# Numbers in study files (CODE_REVIEW.md R25.9, R25.10).
#
# A spreadsheet column of volumes with one cell written "n/a", "<50" or
# "1.611,3" became text, and several analyses then used only the values that
# happened to parse, without a word: growth_delay() kept 4 of 8 animals per
# arm. And read_study_csv() set a decimal comma for a whole tab or semicolon
# file when any value looked like "1,234", so English thousands separators were
# read as decimals (1,234 became 1.234). Numbers are now read column by column,
# and the analyses say which values are not numbers.

# Values read as missing: what spreadsheets and people write for "no value".
.me_na_strings <- c("NA", "", "N/A", "n/a", "#N/A", "na", "NaN", "-", "NULL", "null")

# Number patterns, on trimmed text.
.me_num_int        <- "^[-+]?[0-9]+$"
.me_num_dot        <- "^[-+]?([0-9]+\\.[0-9]*|\\.[0-9]+)([eE][-+]?[0-9]+)?$|^[-+]?[0-9]+[eE][-+]?[0-9]+$"
.me_num_comma      <- "^[-+]?([0-9]+,[0-9]*|,[0-9]+)$"
.me_num_thou_comma <- "^[-+]?[0-9]{1,3}(,[0-9]{3})+(\\.[0-9]+)?$"   # 1,234 or 1,234.5
.me_num_thou_dot   <- "^[-+]?[0-9]{1,3}(\\.[0-9]{3})+(,[0-9]+)?$"   # 1.234 or 1.234,5

#' How a column of text writes its numbers
#'
#' @param s Trimmed, non-missing text values.
#' @return A list: `numeric` (every value is a number in one convention or
#'   another), `dot` and `comma` (values that can only be read with a decimal
#'   point or only with a decimal comma), and `ambiguous` (values such as
#'   "1,234" or "1.234", which are a thousand or a decimal depending on the
#'   convention).
#' @noRd
me_number_evidence <- function(s) {
  int   <- grepl(.me_num_int, s)
  dot   <- grepl(.me_num_dot, s)
  comma <- grepl(.me_num_comma, s)
  tc    <- grepl(.me_num_thou_comma, s)
  td    <- grepl(.me_num_thou_dot, s)
  # "1,234" is a thousand with a decimal point, or 1.234 with a decimal comma;
  # "1.234" the other way round. Anything else decides the convention.
  amb_c <- comma & tc & !grepl("\\.", s)
  amb_d <- dot & td & !grepl(",", s)
  list(numeric = length(s) > 0L && all(int | dot | comma | tc | td),
       dot   = sum((dot & !amb_d) | (tc & grepl("\\.", s))),
       comma = sum((comma & !amb_c) | (td & grepl(",", s))),
       ambiguous = sum(amb_c | amb_d))
}

#' Read text as numbers in one convention
#'
#' @param s Text values (NA allowed).
#' @param dec "." or ",": the decimal mark. The other mark is read as a
#'   thousands separator where it groups digits in threes.
#' @return Numbers, NA where a value is not a number in that convention.
#' @noRd
me_parse_numbers <- function(s, dec = ".") {
  s <- trimws(s)
  out <- rep(NA_real_, length(s))
  ok <- !is.na(s)
  if (dec == ".") {
    thou <- ok & grepl(.me_num_thou_comma, s)
    s[thou] <- gsub(",", "", s[thou], fixed = TRUE)
    plain <- ok & (grepl(.me_num_int, s) | grepl(.me_num_dot, s))
    out[plain] <- as.numeric(s[plain])
  } else {
    thou <- ok & grepl(.me_num_thou_dot, s)
    s[thou] <- gsub(".", "", s[thou], fixed = TRUE)
    plain <- ok & (grepl(.me_num_int, s) | grepl(.me_num_comma, s))
    out[plain] <- as.numeric(sub(",", ".", s[plain], fixed = TRUE))
  }
  out
}

#' Turn the columns of a file read as text into numbers, where they are
#'
#' Each column decides its own decimal mark from values that can only be read
#' one way ("101,5", "0.25", "1.234,5"). A column whose values are all
#' ambiguous ("1,234") follows the rest of the file, and, in a file with no
#' evidence either way, a decimal comma in a semicolon file and a decimal point
#' otherwise. Other columns go through [utils::type.convert()] as
#' [utils::read.table()] would, except that a column of whole numbers with
#' leading zeros ("007") stays text: those are labels.
#'
#' @param df A data frame of text columns.
#' @param sep The file's field separator.
#' @param keep_text Column names to leave as text.
#' @return `df` with its columns converted. The attribute `notes` describes
#'   what was decided where a choice was made, and what looked numeric but was
#'   not (R25.9).
#' @noRd
me_convert_columns <- function(df, sep = ",", keep_text = character(0)) {
  notes <- character(0)
  ev <- lapply(df, function(x) me_number_evidence(trimws(x[!is.na(x)])))
  file_dot   <- sum(vapply(ev, `[[`, 0, "dot"))
  file_comma <- sum(vapply(ev, `[[`, 0, "comma"))
  file_dec <- if (file_comma > file_dot) "," else if (file_dot > file_comma) "." else
    if (sep == ";") "," else "."
  for (nm in names(df)) {
    x <- df[[nm]]
    if (nm %in% keep_text) next
    if (all(is.na(x))) {                       # as read.table() types it
      df[[nm]] <- utils::type.convert(x, as.is = TRUE)
      next
    }
    e <- ev[[nm]]
    s <- trimws(x)
    if (e$numeric) {
      lead0 <- grepl("^[-+]?0[0-9]+$", s)
      if (any(lead0, na.rm = TRUE) && all(grepl(.me_num_int, s[!is.na(s)]))) next
      dec <- if (e$comma > e$dot) "," else if (e$dot > e$comma) "." else file_dec
      num <- me_parse_numbers(s, dec)
      if (all(!is.na(num) | is.na(s))) {
        if (e$ambiguous > 0L) {
          ex <- s[!is.na(s) & (grepl(.me_num_thou_comma, s) | grepl(.me_num_thou_dot, s))][1L]
          mark <- if (grepl(",", ex, fixed = TRUE)) "," else "."
          notes <- c(notes, sprintf(
            "Column '%s': '%s' was read as %s, taking '%s' as %s.", nm, ex,
            format(num[match(ex, s)], big.mark = "", scientific = FALSE, digits = 15),
            mark, if (mark == dec) "the decimal mark" else "a thousands separator"))
        }
        int <- all(grepl(.me_num_int, s[!is.na(s)])) && all(abs(num[!is.na(num)]) < .Machine$integer.max)
        df[[nm]] <- if (int) as.integer(num) else num
        next
      }
    }
    df[[nm]] <- utils::type.convert(x, as.is = TRUE, na.strings = .me_na_strings)
    # A column that is mostly numbers but has some text (R25.9).
    if (is.character(df[[nm]])) {
      nonmiss <- s[!is.na(s)]
      num <- me_parse_numbers(nonmiss, file_dec)
      bad <- is.na(num)
      if (length(nonmiss) >= 3L && mean(!bad) >= 0.5) {
        notes <- c(notes, sprintf(paste0(
          "Column '%s' looks numeric, but %d of %d values are not numbers (for example %s); ",
          "it was read as text. Correct those values, or leave the cells empty."),
          nm, sum(bad), length(nonmiss),
          paste0("'", utils::head(unique(nonmiss[bad]), 3L), "'", collapse = ", ")))
      }
    }
  }
  attr(df, "notes") <- notes
  df
}

#' Numbers from a column, saying which values are not
#'
#' The analyses' coercion of a numeric column (R25.9). A value that is not a
#' number used to become NA in silence; now the call warns with the count and
#' examples, and stops when most values are not numbers (usually a decimal
#' comma read as text).
#'
#' @param x The column.
#' @param column Its name, for the message.
#' @param fn The calling function's name, for the message.
#' @return A numeric vector.
#' @noRd
me_as_number <- function(x, column, fn) {
  if (is.numeric(x)) return(as.numeric(x))
  if (is.logical(x)) return(as.numeric(x))
  s <- trimws(as.character(x))
  s[s %in% .me_na_strings] <- NA_character_
  num <- suppressWarnings(as.numeric(s))
  bad <- !is.na(s) & is.na(num)
  if (any(bad)) {
    msg <- sprintf("%s(): %d of %d values in '%s' are not numbers (for example %s)",
                   fn, sum(bad), sum(!is.na(s)), column,
                   paste0("'", utils::head(unique(s[bad]), 3L), "'", collapse = ", "))
    if (sum(bad) > sum(!is.na(s)) / 2) {
      stop(msg, ". Correct them in the file; if they use a decimal comma, read the ",
           "file with read_study_csv().", call. = FALSE)
    }
    warning(msg, "; they are treated as missing.", call. = FALSE)
  }
  num
}

#' Make a data frame's numeric columns numbers
#'
#' @param df Study data.
#' @param cols Column names (NULL and names not in `df` are skipped).
#' @param fn The calling function's name, for messages.
#' @return `df` with those columns numeric.
#' @noRd
me_numeric_columns <- function(df, cols, fn) {
  for (col in unique(unlist(cols))) {
    if (has_col(df, col)) df[[col]] <- me_as_number(df[[col]], col, fn)
  }
  df
}

#' Drop the rows that have no day
#'
#' CODE_REVIEW.md R25.1: one row without a day (Excel's empty rows after the
#' data, or a date that could not be read) made the mean study day NA, and
#' every comparison was then made at Day = NA: p = 1 for every arm, without a
#' warning. Rows with no day cannot enter a model of growth over time.
#'
#' @param df Study data.
#' @param time_column The day column (numeric).
#' @param value_column The measured column, to count rows that carried a
#'   measurement; NULL counts every row.
#' @param fn The calling function's name, for the warning.
#' @return `df` without those rows. Rows that carried a measurement are
#'   counted in a warning; empty rows are dropped quietly.
#' @noRd
me_drop_dayless <- function(df, time_column, value_column = NULL, fn) {
  no_day <- !is.finite(suppressWarnings(as.numeric(df[[time_column]])))
  if (!any(no_day)) return(df)
  measured <- if (has_col(df, value_column)) !is.na(df[[value_column]]) else rep(TRUE, nrow(df))
  n <- sum(no_day & measured)
  if (n) {
    warning(sprintf("%s(): %d row(s) with a measurement but no day were left out.", fn, n),
            call. = FALSE)
  }
  df[!no_day, , drop = FALSE]
}

#' The mean study day of the rows a model used
#'
#' R25.1: comparisons are made at the mean study day. Over every row of the
#' data it was NA when one day was missing, and it moved with rows the model
#' never saw (a blank volume on a full animal-by-day grid).
#'
#' @param model A fitted model with a model frame (lmerMod) or `$data`
#'   (brmsfit).
#' @param data The data, as a fallback.
#' @param time_column The day column.
#' @return A number.
#' @noRd
me_model_mean_day <- function(model, data, time_column) {
  mf <- tryCatch(stats::model.frame(model), error = function(e) NULL)
  if (is.null(mf) || !time_column %in% names(mf)) {
    mf <- tryCatch(model$data, error = function(e) NULL)
  }
  d <- if (!is.null(mf) && time_column %in% names(mf)) mf[[time_column]] else data[[time_column]]
  mean(as.numeric(d), na.rm = TRUE)
}
