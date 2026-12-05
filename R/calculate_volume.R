#' Calculate tumor volume using length and width measurements
#'
#' @param df A data frame containing tumor measurements
#' @param length_column The name of the column storing tumor length measurements
#' @param width_column The name of the column storing tumor width measurements
#' @param height_column The name of the column storing tumor height measurements (optional, for 3D formulas)
#' @param formula The formula to use for volume calculation. Options:
#'   \itemize{
#'     \item "ellipsoid" (default): V = (length × width² × π) / 6 (assuming height not provided)
#'     \item "modified_ellipsoid": V = (length × width²) / 2
#'     \item "ellipsoid_3axis": V = (length × width × height × π) / 6 (requires height_column)
#'     \item "cylinder": V = (π × width² × length) / 4
#'     \item "sphere": V = (π × width³) / 6, with the shorter of length and
#'       width as the diameter
#'     \item "box": V = length × width × height (requires height_column)
#'   }
#'
#' @return `df` with a "Volume" column, calculated using the specified formula.
#' @export
#'
#' @details
#' This function calculates tumor volume using different formulas common in preclinical oncology research.
#' For two-dimensional measurements (length and width), the function ensures the longer dimension
#' is used as length and the shorter as width, regardless of how they are labeled in the input data;
#' a message says in how many rows the two were swapped. A negative length, width or height gives
#' a missing volume, with a warning (it gave a positive volume before 0.71.0).
#' 
#' When 3D formulas are used and the height_column is not provided, the height is estimated as equal to
#' the width (a common approximation in models like ellipsoid_3axis).
#'
#' Common volume estimation formulas in the literature include:
#' \itemize{
#'   \item Ellipsoid (default): V = (length × width² × π) / 6 
#'     - Most accurate for ovoid tumors when true height isn't measured
#'     - Widely used in xenograft studies
#'   \item Modified ellipsoid: V = (length × width²) / 2
#'     - Simplified formula omitting π/3
#'     - Used in many older studies
#'   \item Ellipsoid with 3 axes: V = (length × width × height × π) / 6
#'     - Most accurate when all three dimensions can be measured
#'   \item Cylinder: V = (π × width² × length) / 4
#'     - Used for more cylindrical tumors
#'   \item Sphere: V = (π × width³) / 6
#'     - For spherical tumors where only diameter is measured
#'   \item Box: V = length × width × height
#'     - Simple approximation when tumors have more rectangular shape
#' }
#'
#' @examples
#' # Ellipsoid (pi * L * W^2 / 6) from length and width, the default
#' d <- calculate_volume(combo_treatment_synthetic_data)
#' summary(d$Volume)
#'
#' # Three-axis ellipsoid when a height was measured
#' d <- calculate_volume(master_synthetic_data, height_column = "Height",
#'                       formula = "ellipsoid_3axis")
calculate_volume <- function(df, length_column = "Length", width_column = "Width",
                            height_column = NULL,
                            formula = c("ellipsoid", "modified_ellipsoid",
                                        "ellipsoid_3axis", "cylinder",
                                        "sphere", "box")) {
  # match.arg fails loudly on typo (e.g. "ellipsoid_3axes" → error) instead
  # of silently dropping into the previous default-catch ellipsoid branch.
  formula <- match.arg(formula)
  
  # Input validation
  if(!length_column %in% colnames(df)) {
    stop(paste("Column", length_column, "not found in data frame"))
  }
  if(!width_column %in% colnames(df)) {
    stop(paste("Column", width_column, "not found in data frame"))
  }
  
  # Validate and check height column if needed for 3D formulas
  need_height <- formula %in% c("ellipsoid_3axis", "box")
  if(need_height && is.null(height_column)) {
    message("Note: Height column not provided. Using width as approximation for height.")
  } else if(need_height && !is.null(height_column) && !height_column %in% colnames(df)) {
    stop(paste("Column", height_column, "not found in data frame but required for", formula, "formula."))
  }
  
  df_result <- df
  
  # Ensure longer dimension is always stored in length_column 
  # and shorter dimension in width_column
  # [[ ]] rather than [, ]: on a tibble, [, ] returns a one-column tibble and
  # the arithmetic below failed (R20.30).
  len_in <- df[[length_column]]
  wid_in <- df[[width_column]]
  length_tmp <- ifelse(len_in > wid_in, len_in, wid_in)
  width_tmp  <- ifelse(wid_in < len_in, wid_in, len_in)
  # R25.45: the swap is said, not silent.
  n_swap <- sum(wid_in > len_in, na.rm = TRUE)
  if (n_swap > 0L) {
    message("calculate_volume(): in ", n_swap, " row(s) the width was larger than the ",
            "length; the two were swapped, so the longer is the length.")
  }

  # Get height if needed, otherwise use width as approximation
  if(!is.null(height_column) && height_column %in% colnames(df)) {
    height_tmp <- df[[height_column]]
  } else {
    height_tmp <- width_tmp  # Common approximation when height not measured
  }
  # R25.45: a negative dimension is a recording error; squaring it gave a
  # positive volume.
  negative <- (!is.na(len_in) & len_in < 0) | (!is.na(wid_in) & wid_in < 0) |
    (!is.na(height_tmp) & height_tmp < 0)
  
  # Calculate tumor volume using selected formula. match.arg() above
  # guarantees `formula` is one of the listed choices, so no default-catch
  # branch is needed (it had previously silently masked typos with ellipsoid).
  Volume <- switch(formula,
    "modified_ellipsoid" = (length_tmp * width_tmp^2) / 2,
    "ellipsoid" = (length_tmp * width_tmp^2 * pi) / 6,
    "ellipsoid_3axis" = (length_tmp * width_tmp * height_tmp * pi) / 6,
    "cylinder" = (pi * width_tmp^2 * length_tmp) / 4,
    "sphere" = (pi * width_tmp^3) / 6,
    "box" = length_tmp * width_tmp * height_tmp
  )
  if (any(negative)) {
    warning("calculate_volume(): ", sum(negative), " row(s) have a negative length, width ",
            "or height; their volume is missing.", call. = FALSE)
    Volume[negative] <- NA_real_
  }
  
  # R20.30: cbind() appended a second "Volume" column when one existed, and
  # $Volume then returned the old values. Replace it, and say so.
  if ("Volume" %in% names(df_result)) {
    message("calculate_volume(): replacing the existing Volume column (",
            formula, " formula).")
  }
  df_result[["Volume"]] <- Volume
  df_result
}
