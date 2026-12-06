# Preparing a study's data: the dashboard's steps, as package functions
# (CODE_REVIEW.md R20-AB).
#
# Before any analysis the dashboard reads the file, removes the animals, arms
# and cages the user excluded, turns dates into study days, calculates volume
# from calipers, labels arms by treatment and dose, and, for survival, reduces
# each animal to its time and event. Until 0.37.0 these steps existed only in
# the dashboard, so the same file analysed with the package directly could get
# different inputs. The dashboard now calls these functions, and its R script
# can replay them from the uploaded file.

#' Read a study CSV file, whatever its delimiter, decimal mark and encoding
#'
#' Reads what spreadsheet programs write: comma-, semicolon- or tab-separated
#' values; a decimal comma or point, with or without thousands separators;
#' UTF-8, Windows-1252 (Excel's "CSV" on Windows) or UTF-16. A row whose
#' number of fields differs from the header's stops with a message naming the
#' line, usually a value with an unquoted separator in it. This is how the
#' dashboard reads an upload.
#'
#' Each column decides its own decimal mark from values that can only be read
#' one way ("101,5" or "0.25"); a column of values such as "1,234" follows the
#' rest of the file. Rows with no values at all, and columns with neither a
#' header nor a value (both left by spreadsheets after the data), are dropped.
#'
#' @param path Path to the file.
#' @return A data frame. Column names are made syntactic, as by
#'   [utils::read.csv()]. Empty fields, "NA", "N/A", "#N/A", "-" and "NULL"
#'   are missing values. The sex column, as Data Upload detects it (a name
#'   containing "sex" or "gender"), is always text: [utils::read.csv()] reads a
#'   column of only "F" as `FALSE`. A column of whole numbers with leading
#'   zeros ("007") is text. The attribute `notes` describes what was decided
#'   or dropped, and columns that look numeric but contain text; it is
#'   absent when there is nothing to say. When names were changed, the
#'   attribute `header` gives them as written; when rows are not simply the
#'   lines after the header (blank lines, dropped rows), `file_lines` gives
#'   each row's line in the file.
#' @seealso [read_study_excel()] for a workbook; [wide_to_long()] for a sheet
#'   with a column per day.
#' @export
#' @examples
#' f <- system.file("sample_data", "combo_treatment_synthetic_data.csv",
#'                  package = "mouseExperiment")
#' head(read_study_csv(f))
read_study_csv <- function(path) {
  # R25.10: the whole file decides the encoding (a cut at 256 kB could fall
  # inside a character and send a UTF-8 file to Latin-1); a file that is not
  # UTF-8 is Windows-1252, a superset of Latin-1 that Excel writes.
  raw <- readBin(path, "raw", n = file.size(path))
  if (length(raw) >= 4L && all(raw[1:4] == as.raw(c(0x50, 0x4B, 0x03, 0x04)))) {
    stop("This file is an Excel workbook, not a CSV file. Read it with ",
         "read_study_excel(), or in Excel use File > Save As and choose \"CSV UTF-8\".",
         call. = FALSE)
  }
  enc <- if (length(raw) >= 2L && raw[1] == as.raw(0xFF) && raw[2] == as.raw(0xFE)) {
    "UTF-16LE"
  } else if (length(raw) >= 2L && raw[1] == as.raw(0xFE) && raw[2] == as.raw(0xFF)) {
    "UTF-16BE"
  } else if (length(raw) >= 3L && all(raw[1:3] == as.raw(c(0xEF, 0xBB, 0xBF)))) {
    "UTF-8-BOM"
  } else if (validUTF8(rawToChar(raw[raw != as.raw(0)]))) {
    "UTF-8"
  } else {
    "CP1252"
  }
  rm(raw)
  con <- file(path, encoding = enc)
  all_lines <- tryCatch(readLines(con, warn = FALSE), finally = close(con))
  filled <- which(nzchar(trimws(all_lines)))
  if (!length(filled)) stop("The file is empty.", call. = FALSE)
  notes <- character(0)
  # R25.45: Excel's "sep=;" line, and title lines above the header, are
  # skipped. The header is the first line from which the next lines (up to
  # 50) all have its number of fields; a title line has fewer.
  head_idx <- filled[seq_len(min(60L, length(filled)))]
  head_lines <- all_lines[head_idx]
  sep_line <- regmatches(head_lines[1], regexec('^"?sep=(.)"?[,;\t]*$', trimws(head_lines[1])))[[1]]
  first <- if (length(sep_line) == 2L) 2L else 1L
  # Fields outside quotes, per line, for each candidate delimiter.
  unquoted <- gsub('"[^"]*"', "", head_lines)
  n_by <- lapply(c(",", ";", "\t"), function(d) lengths(regmatches(unquoted, gregexpr(d, unquoted, fixed = TRUE))))
  names(n_by) <- c(",", ";", "\t")
  pick <- function(k) {
    vapply(n_by, function(n) {
      n <- n[k:min(length(n), k + 49L)]
      if (all(n == n[1]) && n[1] > 0) n[1] else 0L
    }, integer(1))
  }
  start <- first
  counts <- pick(start)
  if (all(counts == 0L) && length(head_lines) > first + 1L) {
    for (k in seq.int(first + 1L, min(first + 10L, length(head_lines) - 1L))) {
      ck <- pick(k)
      # Title lines have fewer fields than the header; a header followed by
      # a malformed row is not a title (that row's error is reported below).
      if (any(ck > 0L) &&
          all(n_by[[which.max(ck)]][seq.int(first, k - 1L)] < max(ck))) {
        start <- k; counts <- ck; break
      }
    }
  }
  sep <- if (length(sep_line) == 2L && sep_line[2] %in% c(",", ";", "\t")) sep_line[2]
         else if (any(counts > 0)) names(counts)[which.max(counts)] else ","
  skip <- head_idx[start] - 1L                    # physical lines above the header
  if (start > 1L) {
    dropped <- head_lines[seq_len(start - 1L)]
    notes <- c(notes, sprintf("The line%s above the header %s skipped: %s.",
                              if (length(dropped) > 1L) "s" else "",
                              if (length(dropped) > 1L) "were" else "was",
                              paste0("'", substr(dropped, 1L, 60L), "'", collapse = ", ")))
  }
  # Every row must have the header's number of fields. The line named is the
  # line in the file (R25.45: it was the count of filled lines, off by one for
  # each blank line above it).
  con <- file(path, encoding = enc)
  nf <- tryCatch(utils::count.fields(con, sep = sep, quote = "\"", blank.lines.skip = TRUE,
                                     comment.char = "", skip = skip), finally = close(con))
  if (length(nf) > 1L && any(nf != nf[1], na.rm = TRUE)) {
    bad <- which(nf != nf[1])[1]
    body <- filled[filled > skip]
    line <- if (length(body) == length(nf)) body[bad] else skip + bad
    stop(sprintf(paste0(
      "Line %d has %d fields but the header has %d. A value probably contains ",
      "an unquoted '%s'; put that value in quotes, or remove the '%s'."),
      line, nf[bad], nf[1], if (sep == "\t") "tab" else sep, if (sep == "\t") "tab" else sep),
      call. = FALSE)
  }
  # R25.10: everything is read as text, and each column then decides how it
  # writes numbers (me_convert_columns()).
  df <- utils::read.table(path, sep = sep, header = TRUE, quote = "\"", skip = skip,
                          comment.char = "", fill = FALSE, stringsAsFactors = FALSE,
                          check.names = FALSE, strip.white = TRUE, fileEncoding = enc,
                          na.strings = .me_na_strings, colClasses = "character")
  # Each row's line in the file (F25.1): blank lines are not rows. With a
  # value over several lines (a quoted line break) the lines are not known.
  lines <- filled[filled > skip][-1L]
  if (length(lines) != nrow(df)) lines <- NULL
  # Spreadsheets leave empty rows and unnamed empty columns after the data
  # (R25.1: an empty row gave every arm p = 1).
  empty_col <- !nzchar(trimws(names(df))) & vapply(df, function(x) all(is.na(x)), logical(1))
  if (any(empty_col)) df <- df[!empty_col]
  empty_row <- if (ncol(df)) rowSums(!is.na(df)) == 0L else logical(0)
  if (any(empty_row)) {
    df <- df[!empty_row, , drop = FALSE]
    if (!is.null(lines)) lines <- lines[!empty_row]
    notes <- c(notes, sprintf("%d empty row(s) were dropped.", sum(empty_row)))
  }
  rownames(df) <- NULL
  header <- names(df)
  names(df) <- make.names(names(df), unique = TRUE)
  # R24.11: a sex column of only "F" (all females, the usual xenograft study)
  # was read as FALSE, a logical, like any column of only "F" or "T". Sex is
  # a label, so it stays text.
  roles <- detect_columns(names(df))
  sex <- roles$sex
  # R25.45: an ID or cage written like a number in exponent form ("1E2") is a
  # label, not 100.
  expo <- Filter(function(nm) any(grepl("^[0-9]+([.][0-9]+)?[eE][+-]?[0-9]+$", trimws(df[[nm]]))),
                 intersect(c(roles$id, roles$cage), names(df)))
  df <- me_convert_columns(df, sep, keep_text = c(sex, expo))
  notes <- c(notes, attr(df, "notes"))
  # Only when there is something to say, so an ordinary file reads as
  # read.csv() would read it: the notes; the names as written, when they were
  # changed (wide_to_long() reads days from them, F25.2); and the lines, when
  # they are not simply the row numbers after the header.
  attr(df, "notes") <- if (length(notes)) notes
  if (!identical(header, names(df))) attr(df, "header") <- header
  if (!is.null(lines) && !identical(as.integer(lines), seq_len(nrow(df)) + 1L)) {
    attr(df, "file_lines") <- as.integer(lines)
  }
  df
}

#' Remove excluded animals, arms and cages
#'
#' An animal is identified by its arm, its ID and, when the study has cages,
#' its cage: ear tags are often reused in each arm or cage, so an ID alone
#' would remove an animal from every arm.
#'
#' @param df Study data, one row per measurement.
#' @param animals Animals to remove: a data frame with columns `arm` and `id`,
#'   and `cage` when `cage_column` is given. `arm` is the treatment, or
#'   "Treatment Dose" when `dose_column` is given (as [label_arms()] writes it).
#' @param treatments Values of `treatment_column` to remove.
#' @param arms Arms to remove, as [label_arms()] writes them ("Drug A 10"): one
#'   dose of a treatment given at several.
#' @param cages Cages to remove: values of `cage_column`, or a data frame with
#'   columns `arm` and `cage` to remove one arm's cage when cages are numbered
#'   within each arm ("C1" in Vehicle but not "C1" in Drug A).
#' @param treatment_column,id_column Column names.
#' @param cage_column,dose_column Column names, or NULL when the study has none.
#' @return `df` without the excluded rows.
#' @export
#' @examples
#' d <- master_synthetic_data
#' nrow(d)
#' d <- apply_exclusions(d, animals = data.frame(arm = "Vehicle", id = 1),
#'                       treatments = "Drug_B")
#' nrow(d)
apply_exclusions <- function(df, animals = NULL, treatments = NULL, cages = NULL,
                             treatment_column = "Treatment", id_column = "ID",
                             cage_column = NULL, dose_column = NULL, arms = NULL) {
  if (is.null(df) || nrow(df) == 0L) return(df)
  has_cage <- has_col(df, cage_column)
  if (!is.null(animals) && NROW(animals) > 0L && has_col(df, id_column) &&
      has_col(df, treatment_column)) {
    animals <- as.data.frame(animals, stringsAsFactors = FALSE)
    if (!all(c("arm", "id") %in% names(animals)) || (has_cage && !"cage" %in% names(animals))) {
      stop("`animals` needs columns arm and id", if (has_cage) ", and cage", ".", call. = FALSE)
    }
    drop <- animal_key(animals$arm, animals$id, if (has_cage) animals$cage)
    key  <- animal_key(arm_labels(df, treatment_column, dose_column), df[[id_column]],
                       if (has_cage) df[[cage_column]])
    df <- df[!(key %in% drop), , drop = FALSE]
  }
  if (length(treatments) && has_col(df, treatment_column)) {
    df <- df[!(as.character(df[[treatment_column]]) %in% as.character(treatments)), , drop = FALSE]
  }
  if (length(arms) && has_col(df, treatment_column)) {   # R22.16
    df <- df[!(arm_labels(df, treatment_column, dose_column) %in% as.character(arms)), , drop = FALSE]
  }
  if (NROW(cages) && has_cage) {
    cage <- as.character(df[[cage_column]])
    if (is.data.frame(cages)) {
      # One arm's cage, for cages numbered within each arm (R22.3).
      if (!all(c("arm", "cage") %in% names(cages))) {
        stop("`cages` as a data frame needs columns arm and cage.", call. = FALSE)
      }
      drop <- animal_key(cages$arm, cages$cage)
      df <- df[!(animal_key(arm_labels(df, treatment_column, dose_column), cage) %in% drop), ,
               drop = FALSE]
    } else {
      df <- df[!(cage %in% as.character(cages)), , drop = FALSE]
    }
  }
  df
}

#' Make cage labels unique across the study
#'
#' Cages are often numbered within each arm: C1 and C2 in Vehicle, and C1 and
#' C2 again in every other arm. The analyses read a cage label as one cage, so
#' those would be two cages that each hold every arm, and the cage effect would
#' be estimated across arms. `label_cages()` puts each cage's arm in front of
#' its label ("Vehicle C1"), so each cage has its own label. Run it after
#' [apply_exclusions()] and before the analyses.
#'
#' From the labels alone, cages numbered within each arm cannot be told apart
#' from cages that really hold several arms, so the choice is the study's. The
#' analyses warn when every arm's cage labels come from one set.
#'
#' @param df Study data.
#' @param cage_column The cage column.
#' @param treatment_column,dose_column The treatment column, and the dose
#'   column or NULL. With a dose, the arm is "Treatment Dose", as
#'   [label_arms()] writes it.
#' @return `df` with the cage column relabelled, as character. A missing cage
#'   stays missing.
#' @export
#' @examples
#' d <- data.frame(ID = 1:8, Treatment = rep(c("Vehicle", "Drug A"), each = 4),
#'                 Cage = rep(c("C1", "C1", "C2", "C2"), 2))
#' label_cages(d)$Cage
label_cages <- function(df, cage_column = "Cage", treatment_column = "Treatment",
                        dose_column = NULL) {
  for (col in c(cage_column, treatment_column)) {
    if (!has_col(df, col)) stop("Column '", col, "' is not in the data.", call. = FALSE)
  }
  cage <- as.character(df[[cage_column]])
  df[[cage_column]] <- ifelse(is.na(cage), NA_character_,
                              paste(arm_labels(df, treatment_column, dose_column), cage))
  df
}

#' Add a study Day column computed from a date column
#'
#' The whole column decides how dates are read: a value such as 13/03/2025
#' settles day-first for every date, and a column with no such value stops
#' unless `date_order` says which order it uses. Dates are counted from
#' `reference_date`, the study's Day 0. Values that cannot be read get no Day,
#' and dates before the reference date are reported; both come as a warning.
#'
#' Layouts read: YYYY-MM-DD (with a time of day, which is ignored), DD/MM/YYYY
#' and MM/DD/YYYY, 24-Mar-2025, 24-Mar-25 (as Excel displays a typed date;
#' the year is 20yy), March 24, 2025, and dates without a year, which take
#' the year nearest the reference date.
#'
#' @param df Study data.
#' @param date_column The column of dates.
#' @param reference_date The study's Day 0, preferably as YYYY-MM-DD.
#' @param date_order "auto", "dmy" or "mdy": how to read d/d/yyyy dates when
#'   the column does not decide it.
#' @return `df` with a numeric `Day` column.
#' @seealso [calculate_dates()], which reads one date format given to it.
#' @export
#' @examples
#' d <- data.frame(ID = 1:3, Date = c("24/03/2025", "27/03/2025", "31/03/2025"))
#' study_days(d, "Date", "2025-03-24")
study_days <- function(df, date_column, reference_date,
                       date_order = c("auto", "dmy", "mdy")) {
  info <- study_days_info(df, date_column, reference_date, match.arg(date_order))
  if (length(info$notes)) warning(paste(info$notes, collapse = " "), call. = FALSE)
  info$data
}

#' Label each row's arm by treatment and dose
#'
#' When arms differ by dose, as in a dose series, an arm is its treatment and
#' dose, for example "Drug_A 10". Without a dose column the arm is the
#' treatment.
#'
#' @param df Study data.
#' @param treatment_column The treatment column.
#' @param dose_column The dose column, or NULL.
#' @param name The new column's name.
#' @return `df` with the column `name`.
#' @export
#' @examples
#' d <- label_arms(master_synthetic_data, "Treatment", "Dose", name = "Arm")
#' table(d$Arm)
label_arms <- function(df, treatment_column = "Treatment", dose_column = NULL,
                       name = "Arm") {
  if (!has_col(df, treatment_column)) {
    stop("Treatment column '", treatment_column, "' is not in the data.", call. = FALSE)
  }
  df[[name]] <- arm_labels(df, treatment_column, dose_column)
  df
}

#' Stop unless there are two arms, each with enough animals
#'
#' CODE_REVIEW.md R25.45: with one arm the analyses stopped inside their
#' contrasts ("contrasts can be applied only to factors with 2 or more
#' levels"); with one animal in an arm the mixed model returned a p of 1 from
#' a test with no denominator degrees of freedom.
#' @param df The data.
#' @param treatment_column,id_column,cage_column The arm, animal and cage
#'   columns; `id_column = NULL` checks the arms only.
#' @param value_column Only rows with a number here count; NULL for all rows.
#' @param fn The calling function, for the message.
#' @param min_animals The fewest animals an arm may have.
#' @keywords internal
#' @noRd
me_check_arm_sizes <- function(df, treatment_column, id_column = NULL, cage_column = NULL,
                               value_column = NULL, fn = "analysis", min_animals = 2L) {
  ok <- !is.na(df[[treatment_column]])
  if (!is.null(value_column) && has_col(df, value_column)) {
    ok <- ok & is.finite(suppressWarnings(as.numeric(df[[value_column]])))
  }
  arm <- as.character(df[[treatment_column]][ok])
  arms <- unique(arm)
  if (length(arms) < 2L) {
    stop(fn, "() compares arms, and the data have ",
         if (length(arms)) paste0("one arm ('", arms, "')") else "no arm with a measurement",
         ". Add the other arms to the data.", call. = FALSE)
  }
  if (!is.null(id_column) && has_col(df, id_column) && min_animals > 1L) {
    cage <- if (has_col(df, cage_column)) as.character(df[[cage_column]][ok]) else rep("", sum(ok))
    key <- paste(arm, as.character(df[[id_column]][ok]), cage, sep = "\r")
    n <- tapply(key, arm, function(k) length(unique(k)))
    small <- names(n)[n < min_animals]
    if (length(small)) {
      stop(fn, "(): ", if (length(small) == 1L) "arm " else "arms ",
           paste0("'", small, "'", collapse = ", "),
           if (length(small) == 1L) " has" else " have", " a single animal. An arm's growth ",
           "cannot be compared from one animal: leave ", if (length(small) == 1L) "it" else "them",
           " out, or check the ID and treatment columns.", call. = FALSE)
    }
  }
  invisible(NULL)
}

#' An event column as 0 and 1
#'
#' CODE_REVIEW.md R25.45: an event column of "Yes"/"No" or TRUE/FALSE (as
#' Excel and R write them) became all missing in [survival_events()] and
#' [aft_survival()], which then reported that no animal had an event, or no
#' arms at all. Yes, Y, TRUE and T are 1; No, N, FALSE and F are 0, in any
#' case; numbers are kept. Any other text is left as it is, for the caller's
#' own check to report.
#' @param x The column.
#' @return The column, with yes/no and true/false values as 1 and 0.
#' @keywords internal
#' @noRd
me_event_values <- function(x) {
  if (is.logical(x)) return(as.integer(x))
  if (is.factor(x)) x <- as.character(x)
  if (!is.character(x)) return(x)
  s <- tolower(trimws(x))
  yes <- s %in% c("yes", "y", "true", "t")
  no  <- s %in% c("no", "n", "false", "f")
  if (!any(yes | no)) return(x)
  out <- x
  out[yes] <- "1"
  out[no]  <- "0"
  out
}

#' Each animal's survival time and event
#'
#' Reduces longitudinal data to one row per animal, keyed by arm, ID and cage,
#' with `Time` and `Event` (1 = event, 0 = censored):
#' * with `event_column`, an animal's event is at its first flagged day; an
#'   animal flagged on every row is an event at its last day;
#' * with `volume_limit`, an animal's event is the first day its tumour
#'   reached the limit, and an animal that never did is censored at its last
#'   measurement.
#'
#' With `removal_reason_column` and `death_reasons`, an animal removed for one
#' of those reasons (death from another cause) and not already an event
#' becomes one, at its last measurement.
#'
#' @param df Study data, one row per measurement.
#' @param time_column,treatment_column,id_column Column names. Give the arm
#'   column (see [label_arms()]) as `treatment_column` when arms differ by dose.
#' @param cage_column Cage column, or NULL.
#' @param event_column A 0/1 event column, or NULL when `volume_limit` defines
#'   events.
#' @param volume_column,volume_limit The volume column and the limit, in the
#'   data's units, when the limit defines events.
#' @param removal_reason_column,death_reasons The column of removal reasons,
#'   and the reasons that count as deaths.
#' @details An animal's last row is its last observed one: a row with a volume
#'   (when `volume_column` is given), a flagged event or a removal reason.
#'   Empty rows after it, as in a sheet with a row for every animal on every
#'   day, do not extend its time. Give `volume_column` with an event column
#'   too, so that rows with no volume are recognized.
#' @return One row per animal (its event row, or its last), with `Time`,
#'   `Event` and `.animal_key`. The attribute `death_events_added` is the
#'   number of deaths added from the removal reasons (NA when not used).
#' @export
#' @examples
#' ev <- survival_events(master_synthetic_data, volume_column = "Volume",
#'                       volume_limit = 1500)
#' table(ev$Treatment, ev$Event)
survival_events <- function(df, time_column = "Day", treatment_column = "Treatment",
                            id_column = "ID", cage_column = NULL, event_column = NULL,
                            volume_column = NULL, volume_limit = NULL,
                            removal_reason_column = NULL, death_reasons = NULL) {
  # R25.45: "Yes"/"No" and TRUE/FALSE events are 1 and 0.
  if (has_col(df, event_column)) df[[event_column]] <- me_event_values(df[[event_column]])
  # R25.9: a numeric column with text in it says so, instead of losing values.
  df <- me_numeric_columns(df, list(time_column, volume_column, event_column), "survival_events")
  df <- me_resolve_cages(df, treatment_column, id_column, cage_column, time_column, "survival_events")
  for (col in c(time_column, treatment_column, id_column)) {
    if (!has_col(df, col)) stop("Column '", col, "' is not in the data.", call. = FALSE)
  }
  if (!has_col(df, cage_column)) cage_column <- NULL
  by_volume <- !is.null(volume_limit)
  if (by_volume && !has_col(df, volume_column)) {
    stop("Events from a volume limit need the volume column.", call. = FALSE)
  }
  if (!by_volume && !has_col(df, event_column)) {
    stop("Give an event column, or a volume column and a volume limit.", call. = FALSE)
  }
  # R25.11: an animal's time is its last observed row, not its last row. A
  # sheet with a row for every animal on every day (volumes left empty after
  # removal) credited animals lost early with event-free time to the end of
  # the study. A row is observed when it has a volume (with a volume column),
  # an event flagged, or a removal reason; animals with no such row keep all
  # their rows.
  df <- survival_observed_rows(df, treatment_column, id_column, cage_column,
                               volume_column, event_column, removal_reason_column)
  out <- survival_animal_rows(df, time_column, treatment_column, id_column, cage_column,
                              event_col = if (!by_volume) event_column)
  if (by_volume) {
    ev <- volume_threshold_events(df, time_column, treatment_column, id_column, cage_column,
                                  vol_col = volume_column, threshold = volume_limit)
    m <- match(out$.animal_key, ev$.animal_key)
    out$Time  <- ev$Time[m]
    out$Event <- ev$Event[m]
  } else {
    out$Time  <- suppressWarnings(as.numeric(out[[time_column]]))
    out$Event <- suppressWarnings(as.numeric(out[[event_column]]))
  }
  added <- NA_integer_
  if (length(death_reasons) && has_col(df, removal_reason_column)) {
    reasons <- animal_removal_reasons(df, treatment_column, id_column, cage_column,
                                      removal_reason_column, time_column)
    died <- names(reasons)[!is.na(reasons) & reasons %in% death_reasons]
    hit  <- out$.animal_key %in% died & (is.na(out$Event) | out$Event == 0)
    out$Event <- ifelse(hit, 1, out$Event)
    added <- sum(hit)
  }
  attr(out, "death_events_added") <- added
  out
}

#' The rows on which an animal was observed
#'
#' @inheritParams survival_events
#' @return `df` without the rows that carry nothing: no volume (with
#'   `volume_column`), no flagged event and no removal reason. Without a
#'   volume column, a row with any event value is observed. An animal with no
#'   observed row keeps its rows.
#' @noRd
survival_observed_rows <- function(df, treatment_column, id_column, cage_column = NULL,
                                   volume_column = NULL, event_column = NULL,
                                   removal_reason_column = NULL) {
  ev <- if (has_col(df, event_column)) suppressWarnings(as.numeric(df[[event_column]]))
  obs <- if (has_col(df, volume_column)) {
    flagged <- if (is.null(ev)) FALSE else ev %in% 1
    !is.na(suppressWarnings(as.numeric(df[[volume_column]]))) | flagged
  } else if (!is.null(ev)) {
    !is.na(ev)
  } else {
    return(df)
  }
  if (has_col(df, removal_reason_column)) {
    r <- trimws(as.character(df[[removal_reason_column]]))
    obs <- obs | (!is.na(r) & nzchar(r))
  }
  key <- animal_key(df[[treatment_column]], df[[id_column]],
                    if (has_col(df, cage_column)) df[[cage_column]])
  seen <- key %in% key[obs]
  df[obs | !seen, , drop = FALSE]
}
