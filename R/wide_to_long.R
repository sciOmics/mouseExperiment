# Copyright (c) 2026 mouseExperiment Contributors
# Licensed under the MIT License - see LICENSE file

# Wide sheets (CODE_REVIEW.md F25.2). One row per animal with a column per
# measurement day is the commonest layout of a caliper sheet; the analyses read
# one row per animal per day, and reshaping was the largest barrier to a first
# upload.

#' Turn a sheet with a column per day into one row per measurement
#'
#' Caliper sheets often have one row per animal and a column per measurement
#' day. The analyses read one row per animal per day. `wide_to_long()` makes
#' one from the other: the columns that are not day columns (ID, treatment,
#' cage, ...) are repeated on each of the animal's rows, and each day column's
#' values go into one column. Cells without a measurement (an animal no longer
#' on study) give no row.
#'
#' A day column's name gives its day: a number, with or without "Day" or "D"
#' before it ("Day 0", "D7", "day_14", "21"), or a date ("2025-03-24",
#' "24/03/2025", "24-Mar", or a date cell in Excel, which a CSV file holds as
#' a number such as 45740). Whatever else the name says is the measure: "Day 0
#' L" and "Day 0 W" are a length and a width, "Vol D7" a volume; columns that
#' say nothing else hold `value_name`. Units in the name ("Day 0 (mm3)") are
#' ignored.
#'
#' @param df A data frame with one row per animal, as [read_study_csv()] or
#'   [read_study_excel()] reads it (their `header` attribute gives the column
#'   names as written).
#' @param day_columns The day columns. NULL finds them: three or more columns
#'   whose names give a day (or a date) and whose values are numbers.
#' @param value_name What day columns hold when their names say nothing else:
#'   "Volume" (the default), "Weight", "Length", "Width", or another name.
#' @return One row per animal per day with a measurement: the other columns,
#'   then `Day` (from day numbers) or `Date` (from dates, as YYYY-MM-DD where
#'   the name was an Excel date, otherwise as written, for [study_days()]), then
#'   one column per measure (`Volume`, `Length`, `Width`, `Height`, `Weight`,
#'   or the name's own word). The attribute `notes` says what was done, and
#'   `file_lines` gives each row's line in the file (its animal's row).
#' @seealso [read_study_csv()], [read_study_excel()]
#' @export
#' @examples
#' wide <- data.frame(ID = 1:4, Treatment = rep(c("Vehicle", "Drug"), each = 2),
#'                    "Day 0" = c(100, 110, 95, 105), "Day 3" = c(160, 170, 120, 125),
#'                    "Day 7" = c(300, 320, 150, NA), check.names = FALSE)
#' wide_to_long(wide)
#'
#' # A length and a width on each day
#' cal <- data.frame(ID = 1:2, Treatment = c("Vehicle", "Drug"),
#'                   "D0 L" = c(6, 6.2), "D0 W" = c(4, 4.1),
#'                   "D3 L" = c(8, 6.5), "D3 W" = c(5, 4.2), check.names = FALSE)
#' calculate_volume(wide_to_long(cal))
wide_to_long <- function(df, day_columns = NULL, value_name = "Volume") {
  if (!is.data.frame(df)) stop("df must be a data frame.", call. = FALSE)
  df <- as.data.frame(df, stringsAsFactors = FALSE, optional = TRUE)
  header <- wide_header(df)
  if (is.null(day_columns)) {
    day_columns <- wide_day_columns(df)
    if (!length(day_columns)) {
      stop("No day columns were found. Name each with its day (\"Day 0\", \"D7\") or ",
           "date, or give day_columns.", call. = FALSE)
    }
  } else {
    missing <- setdiff(day_columns, names(df))
    if (length(missing)) {
      stop("Not columns of the data: ", paste0("'", missing, "'", collapse = ", "), ".",
           call. = FALSE)
    }
  }
  if (!is.character(value_name) || length(value_name) != 1L || !nzchar(value_name)) {
    stop("value_name must be one column name, such as \"Volume\".", call. = FALSE)
  }
  idx <- match(day_columns, names(df))
  parsed <- wide_parse_names(header[idx])
  if (anyNA(parsed$time)) {
    stop("These columns' names give no day or date: ",
         paste0("'", header[idx][is.na(parsed$time)], "'", collapse = ", "), ".", call. = FALSE)
  }
  if (length(unique(parsed$kind)) > 1L) {
    stop("Some day columns are named by a day number and some by a date; give ",
         "day_columns of one kind.", call. = FALSE)
  }
  kind <- parsed$kind[1L]
  measure <- wide_measure_names(parsed$label, value_name)
  key <- paste(parsed$time, measure)
  if (anyDuplicated(key)) {
    d <- which(key == key[anyDuplicated(key)])
    stop(sprintf("Columns %s both hold %s on %s %s.",
                 paste0("'", header[idx][d], "'", collapse = " and "), measure[d[1L]],
                 if (kind == "date") "date" else "day", parsed$time[d[1L]]), call. = FALSE)
  }
  time_name <- if (kind == "date") "Date" else "Day"
  measures <- unique(measure)
  id_cols <- setdiff(names(df), day_columns)
  clash <- intersect(c(time_name, measures), id_cols)
  if (length(clash)) {
    stop("The data already have a column named ", paste0("'", clash, "'", collapse = ", "),
         ", which the long data would also have. Rename it, or give another value_name.",
         call. = FALSE)
  }

  # The values, as numbers; text in a day cell is said, not dropped in silence.
  bad <- character(0)
  vals <- lapply(day_columns, function(col) {
    x <- df[[col]]
    if (is.numeric(x)) return(as.numeric(x))
    s <- trimws(as.character(x))
    s[s %in% .me_na_strings] <- NA_character_
    v <- suppressWarnings(as.numeric(s))
    bad <<- c(bad, s[!is.na(s) & is.na(v)])
    v
  })
  names(vals) <- day_columns

  times <- unique(parsed$time)
  if (kind == "day") times <- times[order(as.numeric(times))]
  lines <- attr(df, "file_lines")
  if (length(lines) != nrow(df)) lines <- seq_len(nrow(df)) + 1L
  blocks <- lapply(times, function(t) {
    out <- df[id_cols]
    out[[time_name]] <- rep(if (kind == "day") as.numeric(t) else t, nrow(df))
    for (m in measures) {
      col <- day_columns[parsed$time == t & measure == m]
      out[[m]] <- if (length(col)) vals[[col]] else rep(NA_real_, nrow(df))
    }
    out$.me_line <- lines
    out$.me_row <- seq_len(nrow(df))
    out
  })
  long <- do.call(rbind, blocks)
  long <- long[order(long$.me_row, match(as.character(long[[time_name]]), times)), , drop = FALSE]
  long <- long[rowSums(!is.na(long[measures])) > 0L, , drop = FALSE]
  file_lines <- long$.me_line
  long$.me_line <- NULL
  long$.me_row <- NULL
  rownames(long) <- NULL

  notes <- sprintf(paste0(
    "One row per animal with a column per day: %d day column(s) (%s to %s) became %d ",
    "row(s), with the columns %s."),
    length(day_columns), header[idx][1L], header[idx][length(idx)], nrow(long),
    paste(c(time_name, measures), collapse = ", "))
  if (length(bad)) {
    msg <- sprintf("%d value(s) in the day columns are not numbers (for example %s); they were left out.",
                   length(bad), paste0("'", utils::head(unique(bad), 3L), "'", collapse = ", "))
    warning("wide_to_long(): ", msg, call. = FALSE)
    notes <- c(notes, msg)
  }
  attr(long, "notes") <- notes
  attr(long, "file_lines") <- file_lines
  long
}

#' The day columns of a wide sheet
#'
#' Three or more columns whose names give a day number or a date, and whose
#' values are numbers (or empty), all of one kind.
#'
#' @param df A data frame.
#' @return The column names, or `character(0)` when the data do not look wide.
#' @noRd
wide_day_columns <- function(df) {
  if (!is.data.frame(df) || !ncol(df)) return(character(0))
  parsed <- wide_parse_names(wide_header(df))
  numeric_like <- vapply(df, function(x) {
    if (is.numeric(x)) return(TRUE)
    s <- trimws(as.character(x))
    s <- s[!is.na(s) & !s %in% .me_na_strings]
    !length(s) || mean(!is.na(suppressWarnings(as.numeric(s)))) >= 0.5
  }, logical(1))
  cand <- !is.na(parsed$time) & numeric_like
  if (sum(cand) < 3L) return(character(0))
  kinds <- table(parsed$kind[cand])
  kind <- names(kinds)[which.max(kinds)]
  pick <- cand & parsed$kind %in% kind
  if (sum(pick) < 3L || length(unique(parsed$time[pick])) < 2L) return(character(0))
  names(df)[pick]
}

#' Column names as written
#'
#' read_study_csv() and read_study_excel() make names syntactic ("Day 0"
#' becomes Day.0, "0" becomes X0) and keep the names as written in the
#' attribute `header`.
#' @noRd
wide_header <- function(df) {
  h <- attr(df, "header")
  if (is.character(h) && length(h) == ncol(df) &&
      identical(make.names(h, unique = TRUE), names(df))) h else names(df)
}

.me_months <- "(?:jan|feb|mar|apr|may|jun|jul|aug|sep|oct|nov|dec)[a-z]*\\.?"

#' The day, or date, and the measure in a day column's name
#'
#' @param x Column names.
#' @return A data frame: `kind` ("day", "date" or NA), `time` (the day as
#'   text, or the date as text for [study_days()]) and `label` (the rest of
#'   the name).
#' @noRd
wide_parse_names <- function(x) {
  out <- data.frame(kind = rep(NA_character_, length(x)), time = NA_character_,
                    label = NA_character_, stringsAsFactors = FALSE)
  for (i in seq_along(x)) {
    s <- trimws(x[i])
    s <- sub("^X(?=-?[0-9])", "", s, perl = TRUE)        # read.csv's X0
    hit <- wide_name_token(s)
    if (is.null(hit)) next
    out$kind[i] <- hit$kind
    out$time[i] <- hit$time
    out$label[i] <- gsub("^[[:space:][:punct:]]+|[[:space:][:punct:]]+$", "", hit$rest)
  }
  out
}

#' Find the day or date in one name
#' @noRd
wide_name_token <- function(s) {
  low <- tolower(s)
  take <- function(m, kind, time) {
    rest <- paste0(substr(s, 1L, m - 1L), " ", substr(s, m + attr(m, "match.length"), nchar(s)))
    list(kind = kind, time = time, rest = rest)
  }
  # A bare number: a day, or Excel's serial number for a date cell.
  if (grepl("^-?[0-9]+(\\.[0-9]+)?$", s)) {
    n <- as.numeric(s)
    if (n == round(n) && n >= 20000 && n <= 80000) {
      return(list(kind = "date", time = format(as.Date(n, origin = "1899-12-30")), rest = ""))
    }
    return(list(kind = "day", time = format(n), rest = ""))
  }
  # Dates.
  pats <- c(ymd = "(?<![0-9])[0-9]{4}[-/.][0-9]{1,2}[-/.][0-9]{1,2}(?![0-9])",
            num = "(?<![0-9])[0-9]{1,2}[-/.][0-9]{1,2}[-/.][0-9]{2,4}(?![0-9])",
            d_mon = paste0("(?<![0-9a-z])[0-9]{1,2}[-. ]?", .me_months,
                           "(?:[-. ,]+[0-9]{4})?(?![a-z])"),
            mon_d = paste0("(?<![a-z])", .me_months, "[-. ]?[0-9]{1,2}(?:,?[-. ]?[0-9]{4})?(?![0-9])"))
  for (k in names(pats)) {
    m <- regexpr(pats[[k]], low, perl = TRUE)
    if (m > 0L) {
      tok <- substr(s, m, m + attr(m, "match.length") - 1L)
      if (k == "d_mon") {
        p <- regmatches(tok, regexec("^([0-9]{1,2})[-. ]?([A-Za-z]+)\\.?(?:[-. ,]+([0-9]{4}))?$", tok))[[1]]
        if (length(p)) tok <- paste(c(p[2], p[3], if (nzchar(p[4])) p[4]), collapse = "-")
      } else if (k == "mon_d") {
        p <- regmatches(tok, regexec("^([A-Za-z]+)\\.?[-. ]?([0-9]{1,2})(?:,?[-. ]?([0-9]{4}))?$", tok))[[1]]
        if (length(p)) tok <- paste0(p[2], " ", p[3], if (nzchar(p[4])) paste0(", ", p[4]))
      }
      return(take(m, "date", tok))
    }
  }
  # A day number after "Day" or "D".
  # A "-" just before the number is a minus sign ("D-1", the day before
  # dosing); other separators are not ("Day_7", "day.7").
  m <- regexpr("(?<![a-z])(?:day|d)[ ._]*-?[0-9]+(?:\\.[0-9]+)?(?![0-9])", low, perl = TRUE)
  if (m > 0L) {
    tok <- substr(low, m, m + attr(m, "match.length") - 1L)
    n <- as.numeric(sub("^(?:day|d)[ ._]*", "", tok, perl = TRUE))
    return(take(m, "day", format(n)))
  }
  NULL
}

#' Measure names from what a day column's name says besides the day
#' @noRd
wide_measure_names <- function(label, value_name) {
  units <- c("mm", "cm", "mm2", "mm3", "cm3", "g", "kg", "mg", "ml", "2", "3")
  words <- vapply(name_words(ifelse(is.na(label), "", label)), function(w) {
    paste(w[!w %in% units], collapse = " ")
  }, character(1))
  known <- list(Volume = c("v", "vol", "volume", "tv", "tumor volume", "tumour volume", "tumor vol"),
                Length = c("l", "len", "length", "tumor length"),
                Width  = c("w", "wid", "width", "tumor width"),
                Height = c("h", "height"),
                Weight = c("bw", "wt", "weight", "body weight", "mass", "body mass"))
  vapply(seq_along(words), function(i) {
    if (!nzchar(words[i])) return(value_name)
    for (nm in names(known)) if (words[i] %in% known[[nm]]) return(nm)
    make.names(label[i])
  }, character(1))
}
