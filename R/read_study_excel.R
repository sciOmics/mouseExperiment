# Copyright (c) 2026 mouseExperiment Contributors
# Licensed under the MIT License - see LICENSE file

# Excel workbooks (CODE_REVIEW.md F25.1). Most labs keep caliper data in
# Excel, and most problems with uploads came from saving it as CSV: decimal
# commas, dates written as numbers, title rows, empty rows. A sheet is now read
# directly, each cell as Excel stores it.

#' Read a study's data from an Excel workbook
#'
#' Reads one sheet of an `.xlsx` or `.xls` workbook as [read_study_csv()] reads
#' a CSV file. Numbers stay numbers, without a decimal mark to guess; date
#' cells become text as YYYY-MM-DD, which [study_days()] reads; a column of
#' numbers with some text in it is listed. Rows above the header (a title, a
#' blank line) are skipped: the header is the first row with at least half as
#' many filled cells as the fullest row. Empty rows, and unnamed empty
#' columns, are dropped. Column names are made syntactic, as
#' [utils::read.csv()] makes them ("Tumor Volume" becomes `Tumor.Volume`).
#'
#' Needs the \pkg{readxl} package.
#'
#' @param path Path to the workbook.
#' @param sheet The sheet to read: its name, or its number. The first by
#'   default.
#' @return A data frame. The attribute `notes` describes what was decided or
#'   dropped, and columns that look numeric but contain text (absent when
#'   there is nothing to say); `file_lines` gives each row's row number in the
#'   sheet; `header` gives the column names as written.
#' @seealso [read_study_csv()], [excel_sheet_names()], [wide_to_long()]
#' @export
#' @examples
#' if (requireNamespace("readxl", quietly = TRUE)) {
#'   path <- system.file("extdata", "study_workbook.xlsx", package = "mouseExperiment")
#'   excel_sheet_names(path)
#'   # A title row above the column names, and a column per day.
#'   d <- read_study_excel(path, sheet = "Volumes")
#'   attr(d, "notes")
#'   head(wide_to_long(d))
#' }
read_study_excel <- function(path, sheet = 1) {
  need_readxl()
  sheets <- excel_sheet_names(path)
  if (length(sheet) != 1L || is.na(sheet)) {
    stop("Give one sheet, by name or number.", call. = FALSE)
  }
  if (is.numeric(sheet)) {
    if (sheet < 1 || sheet > length(sheets) || sheet != round(sheet)) {
      stop(sprintf("The workbook has %d sheet(s); there is no sheet %s.",
                   length(sheets), format(sheet)), call. = FALSE)
    }
    sheet_name <- sheets[sheet]
  } else {
    sheet_name <- as.character(sheet)
    if (!sheet_name %in% sheets) {
      stop("There is no sheet '", sheet_name, "' in the workbook; its sheets are ",
           paste0("'", sheets, "'", collapse = ", "), ".", call. = FALSE)
    }
  }
  # Every cell as Excel stores it (number, text, date, logical), from the
  # sheet's first row, so row numbers are the sheet's.
  raw <- suppressMessages(readxl::read_excel(
    path, sheet = sheet_name, col_names = FALSE, col_types = "list",
    na = .me_na_strings, .name_repair = "minimal",
    range = cellranger::cell_limits(c(1L, 1L), c(NA, NA))))
  notes <- character(0)
  if (length(sheets) > 1L) {
    notes <- c(notes, sprintf("The workbook has %d sheets (%s); '%s' was read.",
                              length(sheets), paste0("'", sheets, "'", collapse = ", "),
                              sheet_name))
  }
  filled <- if (ncol(raw)) {
    do.call(cbind, lapply(raw, function(col) !vapply(col, xl_empty, logical(1))))
  } else matrix(FALSE, 0L, 0L)
  if (!length(filled) || !any(filled)) stop("The sheet '", sheet_name, "' is empty.", call. = FALSE)
  filled <- matrix(filled, nrow = nrow(raw))
  n_filled <- rowSums(filled)
  # The header: the first row at least half as full as the fullest row among
  # the first 30, and with two cells or more.
  top <- n_filled[seq_len(min(30L, length(n_filled)))]
  hdr <- which(top >= max(2L, ceiling(max(top) / 2)))[1L]
  if (is.na(hdr)) hdr <- which(n_filled > 0L)[1L]
  above <- sum(n_filled[seq_len(hdr - 1L)] > 0L)
  if (above) {
    notes <- c(notes, sprintf("%d row(s) above the header (row %d) were skipped.", above, hdr))
  }
  header <- unname(vapply(raw, function(col) xl_text(col[[hdr]]), character(1)))
  header[is.na(header)] <- ""
  rows <- seq_len(nrow(raw))[-seq_len(hdr)]
  # Unnamed columns with nothing in them, and empty rows.
  keep_col <- nzchar(trimws(header)) | colSums(filled[rows, , drop = FALSE]) > 0L
  raw <- raw[keep_col]
  header <- header[keep_col]
  filled <- filled[, keep_col, drop = FALSE]
  empty_row <- rowSums(filled[rows, , drop = FALSE]) == 0L
  # Empty rows after the last row with data are the sheet's end, not data.
  last <- if (any(!empty_row)) max(which(!empty_row)) else 0L
  n_interior <- sum(empty_row[seq_len(last)])
  rows <- rows[!empty_row]
  if (n_interior) notes <- c(notes, sprintf("%d empty row(s) were dropped.", n_interior))
  cols <- lapply(raw, function(col) xl_column(col[rows]))
  is_date <- vapply(cols, function(x) isTRUE(attr(x, "xl_dates")), logical(1))
  cols <- lapply(cols, function(x) { attr(x, "xl_dates") <- NULL; x })
  names(cols) <- make.names(header, unique = TRUE)
  df <- structure(cols, class = "data.frame", row.names = seq_along(rows))
  # Numbers typed as text, or text among numbers: as read_study_csv() reads a
  # CSV file's columns (R25.9). Date cells stay dates; the sex column stays text.
  text_cols <- names(df)[vapply(df, is.character, logical(1)) & !is_date]
  sex <- detect_columns(names(df))$sex
  if (length(text_cols)) {
    conv <- me_convert_columns(df[text_cols], ",", keep_text = sex %||% character(0))
    for (nm in text_cols) df[[nm]] <- conv[[nm]]
    notes <- c(notes, attr(conv, "notes"))
  }
  rownames(df) <- NULL
  attr(df, "header") <- header
  attr(df, "file_lines") <- rows
  attr(df, "notes") <- if (length(notes)) notes
  df
}

#' The sheets of an Excel workbook
#'
#' @param path Path to an `.xlsx` or `.xls` workbook.
#' @return The sheet names, in order.
#' @seealso [read_study_excel()]
#' @export
excel_sheet_names <- function(path) {
  need_readxl()
  tryCatch(readxl::excel_sheets(path), error = function(e) {
    stop("The file could not be read as an Excel workbook (", conditionMessage(e), ").",
         call. = FALSE)
  })
}

#' Stop unless readxl is installed
#' @noRd
need_readxl <- function() {
  if (!requireNamespace("readxl", quietly = TRUE) ||
      !requireNamespace("cellranger", quietly = TRUE)) {
    stop("Reading an Excel workbook needs the readxl package: install.packages(\"readxl\"). ",
         "Or, in Excel, use File > Save As and choose \"CSV UTF-8\".", call. = FALSE)
  }
  invisible(TRUE)
}

#' Is an Excel cell empty?
#' @noRd
xl_empty <- function(v) {
  is.null(v) || length(v) == 0L || (length(v) == 1L && is.na(v)) ||
    (is.character(v) && !nzchar(trimws(v)))
}

#' An Excel cell as text (a header)
#' @noRd
xl_text <- function(v) {
  if (xl_empty(v)) return(NA_character_)
  if (inherits(v, "POSIXt") || inherits(v, "Date")) return(format(as.Date(v), "%Y-%m-%d"))
  if (is.numeric(v)) return(format(v, digits = 15, scientific = FALSE, trim = TRUE))
  trimws(as.character(v))
}

#' A column of Excel cells as an R vector
#'
#' Numbers stay numbers (whole numbers become integers, as read.csv() reads
#' them), date cells become YYYY-MM-DD text (with the time when one is not
#' midnight), logical cells stay logical; anything mixed becomes text, for
#' [me_convert_columns()] to decide.
#' @noRd
xl_column <- function(cells) {
  type <- vapply(cells, function(v) {
    if (xl_empty(v)) "na"
    else if (inherits(v, "POSIXt") || inherits(v, "Date")) "date"
    else if (is.numeric(v)) "num"
    else if (is.logical(v)) "lgl"
    else "chr"
  }, character(1))
  kinds <- setdiff(unique(type), "na")
  if (!length(kinds)) return(rep(NA, length(cells)))
  if (identical(kinds, "num")) {
    x <- vapply(cells, function(v) if (xl_empty(v)) NA_real_ else as.numeric(v), numeric(1))
    whole <- x[!is.na(x)]
    if (all(whole == round(whole)) && all(abs(whole) < .Machine$integer.max)) x <- as.integer(x)
    return(unname(x))
  }
  if (identical(kinds, "lgl")) {
    return(unname(vapply(cells, function(v) if (xl_empty(v)) NA else as.logical(v), logical(1))))
  }
  if (identical(kinds, "date")) {
    t <- do.call(c, lapply(cells, function(v) {
      if (xl_empty(v)) as.POSIXct(NA, tz = "UTC") else as.POSIXct(v, tz = "UTC")
    }))
    timed <- any(format(t[!is.na(t)], "%H:%M:%S", tz = "UTC") != "00:00:00")
    x <- format(t, if (timed) "%Y-%m-%d %H:%M" else "%Y-%m-%d", tz = "UTC")
    x[is.na(t)] <- NA_character_
    attr(x, "xl_dates") <- TRUE
    return(x)
  }
  unname(vapply(cells, function(v) {
    if (xl_empty(v)) NA_character_
    else if (inherits(v, "POSIXt") || inherits(v, "Date")) format(as.Date(v), "%Y-%m-%d")
    else if (is.numeric(v)) format(v, digits = 15, scientific = FALSE, trim = TRUE)
    else trimws(as.character(v))
  }, character(1)))
}
