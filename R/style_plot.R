#' Style a plot as the dashboard does
#'
#' The dashboard's plot options as one function: a theme, colours and shapes
#' for the groups, titles and axis labels, the text size, the legend's place,
#' a log scale and the axis ranges. The R script in the dashboard's Download
#' Results calls it with the options you chose, so its plots look like the
#' dashboard's (R22 proposal F9). Each argument left `NULL` leaves that part of
#' the plot as it is.
#'
#' @param p A ggplot.
#' @param theme `"classic"`, `"minimal"` or `"bw"`; NULL keeps the plot's own.
#' @param colors Named colours for the groups, applied to colour and fill.
#' @param shapes Named point shapes (integers) for the groups.
#' @param title,subtitle,x_label,y_label,legend_title Text; NULL or "" keeps the
#'   plot's own.
#' @param title_align `"center"`, `"left"` or `"right"`; NULL keeps the plot's own.
#' @param text_size Base text size, in points.
#' @param legend_position `"right"`, `"left"`, `"top"`, `"bottom"`, `"none"`, or
#'   inside the plot: `"inplot_tl"`, `"inplot_tr"`, `"inplot_bl"`, `"inplot_br"`.
#' @param y_scale `"linear"` or `"log10"`.
#' @param x_limits,y_limits Two numbers, the range of the x or y axis shown;
#'   either may be `NA`, which leaves that end as it is (since 0.62.0). The
#'   data outside the range are kept, as with [ggplot2::coord_cartesian()]:
#'   the view zooms, nothing is dropped. With `y_scale = "log10"` the y range
#'   is on the volume scale and must be positive; a bound of 0 or below is
#'   dropped with a warning. An axis not given keeps the range the plot
#'   already had (CODE_REVIEW.md R24.6).
#' @return The styled ggplot.
#' @export
#' @examples
#' p <- plot_tumor_growth(master_synthetic_data, cage_column = "Cage")
#' style_plot(p, theme = "classic", title = "Tumour growth", text_size = 14,
#'            legend_position = "bottom", y_scale = "log10")
#' # Zoom to 0-1,000 mm3 from day 7; the larger tumours are kept, out of view.
#' style_plot(p, x_limits = c(7, NA), y_limits = c(0, 1000))
style_plot <- function(p, theme = NULL, colors = NULL, shapes = NULL, title = NULL,
                       subtitle = NULL, title_align = NULL,
                       text_size = NULL, x_label = NULL, y_label = NULL, legend_title = NULL,
                       legend_position = NULL, y_scale = c("linear", "log10"), x_limits = NULL,
                       y_limits = NULL) {
  y_scale <- match.arg(y_scale)
  x_limits <- me_axis_limits(x_limits, "x_limits")
  y_limits <- me_axis_limits(y_limits, "y_limits")
  if (y_scale == "log10" && !is.null(y_limits) && any(y_limits <= 0, na.rm = TRUE)) {
    warning("A log10 y axis has no 0 or negative values: the y range's bound of ",
            paste(y_limits[!is.na(y_limits) & y_limits <= 0], collapse = " and "),
            " was dropped.", call. = FALSE)
    y_limits[!is.na(y_limits) & y_limits <= 0] <- NA_real_
    if (all(is.na(y_limits))) y_limits <- NULL
  }
  given <- function(x) length(x) == 1L && !is.na(x) && nzchar(trimws(x))
  if (!is.null(theme)) {
    p <- p + switch(match.arg(theme, c("classic", "minimal", "bw")),
                    classic = ggplot2::theme_classic(), minimal = ggplot2::theme_minimal(),
                    bw = ggplot2::theme_bw())
  }
  # The plot functions set default colours and shapes (Okabe-Ito, one per
  # arm); these replace them, without ggplot2's "Scale ... already present".
  if (length(colors)) {
    p <- suppressMessages(p + ggplot2::scale_color_manual(values = colors) +
                            ggplot2::scale_fill_manual(values = colors))
  }
  if (length(shapes)) p <- suppressMessages(p + ggplot2::scale_shape_manual(values = shapes))
  if (given(title))    p <- p + ggplot2::labs(title = title)
  if (given(subtitle)) p <- p + ggplot2::labs(subtitle = subtitle)
  if (given(x_label))  p <- p + ggplot2::labs(x = x_label)
  if (given(y_label))  p <- p + ggplot2::labs(y = y_label)
  if (given(legend_title)) p <- p + ggplot2::labs(fill = legend_title, color = legend_title,
                                                  shape = legend_title)
  if (!is.null(title_align)) {
    hjust <- c(left = 0, center = 0.5, right = 1)[[match.arg(title_align, c("center", "left", "right"))]]
    p <- p + ggplot2::theme(plot.title = ggplot2::element_text(hjust = hjust),
                            plot.subtitle = ggplot2::element_text(hjust = hjust))
  }
  if (!is.null(text_size)) p <- p + ggplot2::theme(text = ggplot2::element_text(size = text_size))
  if (!is.null(legend_position)) {
    inside <- c(inplot_tl = "left top", inplot_tr = "right top",
                inplot_bl = "left bottom", inplot_br = "right bottom")
    if (legend_position %in% names(inside)) {
      just <- strsplit(inside[[legend_position]], " ")[[1L]]
      p <- p + ggplot2::theme(
        legend.position = "inside",
        legend.position.inside = c(if (just[1] == "left") 0.02 else 0.98,
                                   if (just[2] == "top") 0.98 else 0.02),
        legend.justification = just,
        legend.background = ggplot2::element_rect(fill = grDevices::adjustcolor("white", 0.8),
                                                  colour = NA))
    } else {
      p <- p + ggplot2::theme(legend.position = legend_position)
    }
  }
  if (y_scale == "log10") {
    p <- p + ggplot2::scale_y_log10(expand = ggplot2::expansion(mult = c(0, 0.05)))
  }
  # R24.6: one coordinate system holds both ranges (a second would replace
  # the first), and an axis not given keeps the plot's own range.
  if (!is.null(x_limits) || !is.null(y_limits)) {
    old <- if (inherits(p$coordinates, "CoordCartesian")) p$coordinates$limits else list()
    p <- suppressMessages(p + ggplot2::coord_cartesian(xlim = x_limits %||% old$x,
                                                       ylim = y_limits %||% old$y))
  }
  p
}

#' An axis range for style_plot(): two numbers, NA for an open end
#'
#' @param x NULL, or two numbers.
#' @param arg The argument's name, for the error.
#' @return NULL when nothing is set, otherwise a numeric vector of length 2.
#' @noRd
#' @keywords internal
me_axis_limits <- function(x, arg) {
  if (is.null(x) || !length(x) || all(is.na(x))) return(NULL)
  if (length(x) != 2L || !is.numeric(x) || any(is.infinite(x))) {
    stop("`", arg, "` must be two numbers (NA leaves that end as it is).", call. = FALSE)
  }
  x <- as.numeric(x)
  if (!anyNA(x) && x[1] >= x[2]) {
    stop("`", arg, "`: the first number must be below the second.", call. = FALSE)
  }
  x
}
