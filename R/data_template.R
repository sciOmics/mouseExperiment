# A data template (CODE_REVIEW.md R24.7, GitHub issue #51): every column the
# dashboard reads, with example animals, for the Data tab's "Download data
# template" and for anyone setting up a study's spreadsheet.

#' A data template: every column the dashboard reads, with example animals
#'
#' The layout the dashboard and the package's functions read, as a data frame
#' to fill in or to copy (CODE_REVIEW.md R24.7, issue #51). One row per animal
#' per measurement day ("long format"). The first four columns are required;
#' the others are used by particular analyses and may be left out:
#'
#' | Column | Required | What it holds |
#' |---|---|---|
#' | `ID` | yes | The animal's identifier, the same on every row of that animal and different from every other animal's |
#' | `Treatment` | yes | Its arm, spelled the same way on every row |
#' | `Day` | yes, or `Date` | Study day of the measurement (0 = the first day of treatment) |
#' | `Volume` | yes, or `Length` and `Width` | Tumour volume, mm3 |
#' | `Date` | | The measurement's date, YYYY-MM-DD |
#' | `Length`, `Width` | | Caliper measurements, mm; the longer one is the length |
#' | `Cage` | | The animal's cage |
#' | `Dose` | | The dose, a number (0 for the vehicle) |
#' | `Weight` | | Body weight, g, weighed on the day of the measurement |
#' | `Sex` | | `F` or `M` |
#' | `Necrotic` | | 1 when the tumour was necrotic at the measurement, else 0 |
#' | `Survival_Censor` | | 1 on the last row of an animal removed at an endpoint, else 0 |
#' | `Removal_Reason` | | Why the animal left the study, on its last row; empty on the others |
#'
#' The example has eight animals, two arms of two cages each (one cage of
#' females and one of males per arm), measured on days 0, 3, 7, 10 and 14. One vehicle animal reached the volume limit on day 10.
#' `Volume` is the ellipsoid volume of `Length` and `Width`
#' ([calculate_volume()]), and `Day` counts from the first `Date`
#' ([calculate_dates()]).
#'
#' @param file A path, to write the template there as a CSV file as well
#'   (UTF-8, without row names, missing values as empty cells).
#' @return The template, a data frame; invisibly when `file` is given.
#' @seealso The dashboard's Help page, "Collecting and recording data".
#' @export
#' @examples
#' tpl <- data_template()
#' head(tpl)
#' # The package reads it as it is.
#' growth_delay(tpl, volume = 500, cage_column = "Cage", reference_group = "Vehicle", n_boot = 0)
data_template <- function(file = NULL) {
  days <- c(0, 3, 7, 10, 14)
  animals <- data.frame(
    ID = sprintf("M%02d", 1:8),
    Treatment = rep(c("Vehicle", "Drug A"), each = 4),
    Cage = rep(c("C1", "C2", "C3", "C4"), each = 2),
    Dose = rep(c(0, 10), each = 4),
    # One sex per cage. Both appear: a column of only "F" (or "T") is read
    # by read.csv() as FALSE (TRUE), a logical, and not as text.
    Sex = rep(c("F", "F", "M", "M"), 2),
    # Each tumour's day-0 volume (mm3) and daily growth on the log scale.
    v0 = c(98, 112, 105, 91, 102, 95, 110, 99),
    rate = c(0.21, 0.30, 0.19, 0.22, 0.10, 0.12, 0.08, 0.11),
    w0 = c(20.4, 21.1, 19.8, 20.9, 20.6, 19.7, 21.3, 20.2),
    stringsAsFactors = FALSE)
  rows <- do.call(rbind, lapply(seq_len(nrow(animals)), function(i) {
    a <- animals[i, ]
    v <- a$v0 * exp(a$rate * days)
    # Removed at the volume limit (2,000 mm3) on the first day past it.
    last <- which(v >= 2000)[1]
    keep <- if (is.na(last)) seq_along(days) else seq_len(last)
    v <- v[keep]
    # Calipers: the width from the volume of an ellipsoid with L = 1.5 W.
    width <- round((4 * v / pi)^(1 / 3), 1)
    length <- round(1.5 * width, 1)
    removed <- !is.na(last)
    data.frame(ID = a$ID, Treatment = a$Treatment,
               Day = days[keep],
               Volume = round(pi * length * width^2 / 6, 1),
               Date = format(as.Date("2025-03-03") + days[keep]),
               Length = length, Width = width,
               Cage = a$Cage, Dose = a$Dose,
               Weight = round(a$w0 + c(0, 0.3, 0.5, 0.4, 0.6)[keep] -
                                if (a$Treatment == "Drug A") c(0, 0.6, 1.0, 1.2, 1.1)[keep] else 0, 1),
               Sex = a$Sex,
               Necrotic = as.integer(v >= 1800),
               Survival_Censor = as.integer(removed & seq_along(keep) == length(keep)),
               Removal_Reason = ifelse(seq_along(keep) == length(keep),
                                       if (removed) "Tumour volume limit" else "End of study",
                                       NA_character_),
               stringsAsFactors = FALSE)
  }))
  rownames(rows) <- NULL
  if (!is.null(file)) {
    # Missing values as empty cells, as a spreadsheet shows them.
    utils::write.csv(rows, file, row.names = FALSE, na = "", fileEncoding = "UTF-8")
    return(invisible(rows))
  }
  rows
}
