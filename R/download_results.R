# =============================================================================
# "Download Results": the user chooses which tables, plots, diagnostics, data
# and report go into one ZIP, with a README.txt listing every file, the run's
# settings and the package versions (2026-10-22, CODE_REVIEW.md R20-D.X).
#
# It replaced "Download All", which zipped a fixed set of tables and PNG plots
# and left out the diagnostics, the analysed data and the report.
#
# A module describes what it can export as a list of dl_item()s built from its
# result. The checklist is built from that list alone; plots are drawn only when
# the ZIP is written, so changing a colour on the Plots tab does not rebuild the
# checklist and reset the user's ticks.
# =============================================================================

# The checklist's groups, in display order. Each is also a folder in the ZIP,
# except "code" and "report", whose files sit at the top level.
DL_GROUPS <- c(tables      = "Tables (CSV)",
               plots       = "Plots",
               diagnostics = "Diagnostics",
               data        = "Data (CSV)",
               code        = "R script",
               report      = "Report")
DL_TOP_LEVEL <- c("code", "report")

#' One file the "Download Results" tab can put in its ZIP
#'
#' @param id Unique within the module; the checkbox value.
#' @param group One of `names(DL_GROUPS)`.
#' @param label What the checkbox says.
#' @param file File name; tables and plots without the extension.
#' @param kind "table" (a data frame), "plot" (a ggplot or other printable
#'   plot), "file" (a function that writes the file to the path it is given)
#'   or "files" (a function that writes several files into the directory it is
#'   given and returns their paths relative to it, e.g. a script and its data).
#' @param value For "table" and "plot", a function returning the object (or
#'   NULL when it cannot be made); for "file", a function(path); for "files",
#'   a function(dir).
#' @param about One line describing the file, for README.txt.
#' @param row_names Write the data frame's row names (e.g. an ANOVA table).
#' @keywords internal
#' @noRd
dl_item <- function(id, group, label, file, kind = c("table", "plot", "file", "files"),
                    value, about = label, row_names = FALSE) {
  kind <- match.arg(kind)
  stopifnot(group %in% names(DL_GROUPS), is.function(value))
  list(id = id, group = group, label = label, file = file, kind = kind,
       value = value, about = about, row_names = row_names)
}

#' The "Download Results" tab's contents
#' @param ns The module's namespace function.
#' @param prefix Input-ID prefix for this module (e.g. "tg").
#' @param upload Offer to include the uploaded file, so the R script starts
#'   from it (R20-AC); not on Power, which reads no data.
#' @keywords internal
#' @noRd
download_results_ui <- function(ns, prefix, upload = TRUE) {
  id <- function(x) ns(paste0(prefix, "_dl_", x))
  tagList(
    tags$p("Choose what to download. It all goes into one ZIP file, with a README.txt ",
           "that lists every file, the settings of the run and the package versions."),
    uiOutput(id("choices")),
    if (upload) checkboxInput(id("include_upload"), tagList(
      "Include my original file, so the R script starts from it",
      help_tip(paste(
        "The ZIP then holds the file you uploaded, as it was, and the R script rebuilds",
        "the analyzed data from it with the package's preparation functions: your",
        "exclusions, the study days, the volumes and the arm labels. It checks the result",
        "against the data the dashboard analyzed before running the analysis. The file",
        "includes any animals you excluded and columns no analysis uses."))),
      value = FALSE),
    fluidRow(
      column(6,
        radioButtons(id("plot_format"),
          tagList("Plot format", help_tip(paste(
            "PNG for slides and documents. PDF or SVG scale without losing quality and",
            "can be edited in Illustrator or Inkscape. Plots use the size and resolution",
            "set under Plot Size / Export on the Plots tab."))),
          # R25.38: SVG only where R can write it (Cairo, or the svglite package).
          choices = c(PNG = "png", PDF = "pdf", if (svg_available()) c(SVG = "svg")),
          selected = "png",
          inline = TRUE)),
      column(6, style = "padding-top:28px;",
        actionLink(id("all"), "Select all"), " \u00b7 ",
        actionLink(id("none"), "Select none"))
    ),
    downloadButton(id("zip"), "Download selected (ZIP)",
                   class = "btn-lg btn-primary", icon = icon("download"))
  )
}

#' Server side of the "Download Results" tab
#'
#' @param input,output,session The module's.
#' @param prefix Input-ID prefix, as in `download_results_ui()`.
#' @param module Short module name, for the ZIP's file name and analytics.
#' @param items A reactive returning the list of `dl_item()`s for the current
#'   result, or NULL before a successful run. It must not draw plots.
#' @param readme_header A function returning the README's opening lines.
#' @param plot_size A function returning list(width, height, dpi): pixels and
#'   pixels per inch.
#' @keywords internal
#' @noRd
add_download_results <- function(input, output, session, prefix, module,
                                 items, readme_header, plot_size) {
  ns  <- session$ns
  id  <- function(x) paste0(prefix, "_dl_", x)
  gid <- function(g) id(paste0("group_", g))
  # F4: every tab's report is built from its other items, and the tab is
  # registered for the study report (session$userData is the session's).
  title <- function() sub("^mouseExperiment dashboard: (.*) results$", "\\1",
                          tryCatch(readme_header()[1L], error = function(e) module))
  base_items <- function() Filter(function(x) x$id != "report", items() %||% list())
  current <- function() {
    it <- base_items()
    if (!length(it)) return(it)
    c(it, list(report_dl_item(title(), base_items, readme_header, plot_size)))
  }
  reg <- session$userData$dl_registry %||% list()
  reg[[module]] <- list(title = title, items = base_items, header = readme_header, size = plot_size)
  session$userData$dl_registry <- reg

  output[[id("choices")]] <- renderUI({
    it <- current()
    if (!length(it)) {
      return(div(class = "alert alert-info", icon("circle-info"),
                 " Run an analysis first; what it produced will be listed here."))
    }
    groups <- intersect(names(DL_GROUPS), vapply(it, `[[`, "", "group"))
    fluidRow(lapply(groups, function(g) {
      gi <- Filter(function(x) x$group == g, it)
      ids <- vapply(gi, `[[`, "", "id")
      column(4, checkboxGroupInput(ns(gid(g)), DL_GROUPS[[g]],
        choices = stats::setNames(ids, vapply(gi, `[[`, "", "label")),
        selected = ids))
    }))
  })

  select <- function(all) {
    it <- current()
    for (g in names(DL_GROUPS)) {
      ids <- vapply(Filter(function(x) x$group == g, it), `[[`, "", "id")
      if (length(ids))
        updateCheckboxGroupInput(session, gid(g), selected = if (all) ids else character(0))
    }
  }
  observeEvent(input[[id("all")]],  select(TRUE))
  observeEvent(input[[id("none")]], select(FALSE))

  output[[id("zip")]] <- downloadHandler(
    filename = function() {
      paste0("mouseExperiment_", module, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".zip")
    },
    content = function(file) {
      chosen <- unlist(lapply(names(DL_GROUPS), function(g) input[[gid(g)]]))
      it <- Filter(function(x) x$id %in% chosen, current())
      write_results_zip(file, it, fmt = input[[id("plot_format")]] %||% "png",
                        size = plot_size(), header = readme_header(),
                        opts = list(include_upload = isTRUE(input[[id("include_upload")]])))
      shinyjs::runjs(sprintf("window.trackDownload(%s, 'selected_results', 'zip');",
                             js_string(module)))
      log_info(sprintf("download_results | module=%s | files=%d", module, length(it)))
    },
    contentType = "application/zip"
  )
}

#' Write the chosen items and a README into a ZIP
#'
#' An item whose object cannot be made (NULL or an error) is left out and
#' listed in the README as not available, rather than failing the download.
#' `opts` goes to "files" items: `include_upload`, the "Include my original
#' file" tick (R20-AC).
#' @return The ZIP's path, invisibly.
#' @keywords internal
#' @noRd
write_results_zip <- function(zipfile, items, fmt = c("png", "pdf", "svg"),
                              size = list(width = 800, height = 600, dpi = 100),
                              header = character(0), opts = list()) {
  fmt <- match.arg(fmt)
  outdir <- tempfile("results_")
  on.exit(unlink(outdir, recursive = TRUE), add = TRUE)
  written <- write_results_dir(outdir, items, fmt, size, header, opts)
  old <- setwd(outdir)
  on.exit(setwd(old), add = TRUE, after = FALSE)
  utils::zip(zipfile, c("README.txt", written), flags = "-q9X")
  invisible(zipfile)
}

#' Write the chosen items and a README into a folder
#'
#' The body of `write_results_zip()`; the Results tab writes one folder per
#' run (R23.15).
#' @return The files written, relative to `outdir`, without the README.
#' @keywords internal
#' @noRd
write_results_dir <- function(outdir, items, fmt = c("png", "pdf", "svg"),
                              size = list(width = 800, height = 600, dpi = 100),
                              header = character(0), opts = list()) {
  fmt <- match.arg(fmt)
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  written <- character(0)
  listing <- character(0)
  missing <- character(0)
  for (x in items) {
    folder <- if (x$group %in% DL_TOP_LEVEL) "" else x$group
    dir <- if (nzchar(folder)) file.path(outdir, folder) else outdir
    dir.create(dir, showWarnings = FALSE)
    f <- tryCatch(dl_write(x, dir, fmt, size, opts), error = function(e) NULL)
    if (!length(f)) {
      missing <- c(missing, x$label)
      next
    }
    # A "files" item writes several; the first is the item, the rest its data.
    rel <- if (nzchar(folder)) file.path(folder, f) else f
    new <- !rel %in% written
    written <- c(written, rel[new])
    listing <- c(listing, sprintf("  %-40s %s", rel[new],
                                  c(x$about, rep(paste("read by", rel[1L]), length(rel) - 1L))[new]))
  }

  readme <- c(header, "", "Files", listing)
  if (any(grepl("[.]csv$", written)))
    readme <- c(readme, "", paste(
      "In the tables (.csv), a text cell that begins with =, +, - or @ (an arm named",
      "\"+aPD1\", say) is written with a leading ' so that Excel shows it as text and",
      "does not run it as a formula. The data files read by the R script are unchanged."))
  if (length(missing))
    readme <- c(readme, "", "Chosen but not available for this run",
                paste0("  ", missing))
  writeLines(readme, file.path(outdir, "README.txt"))
  written
}

# Write one item into `dir`; returns its file name (several for "files"), or
# NULL when the object is not available.
dl_write <- function(x, dir, fmt, size, opts = list()) {
  if (identical(x$kind, "files")) {
    rel <- x$value(dir, opts)
    return(rel[file.exists(file.path(dir, rel))])
  }
  if (identical(x$kind, "file")) {
    x$value(file.path(dir, x$file))
    return(if (file.exists(file.path(dir, x$file))) x$file else NULL)
  }
  v <- x$value()
  if (is.null(v)) return(NULL)
  if (identical(x$kind, "table")) {
    level <- attr(v, "conf_level")
    v <- as.data.frame(v)
    if (!nrow(v)) return(NULL)
    # R23.23 in the CSV too (R25.45, review 6.6): "Lower 95% CI", not lower.CL.
    names(v) <- interval_col_labels(names(v), if (is.null(level)) 0.95 else level)
    f <- paste0(x$file, ".csv")
    utils::write.csv(csv_safe(v), file.path(dir, f), row.names = x$row_names)
    return(f)
  }
  f <- paste0(x$file, ".", fmt)
  path <- file.path(dir, f)
  w <- size$width %||% 800
  h <- size$height %||% 600
  dpi <- size$dpi %||% 100
  # grDevices, not ggsave: ggplot2 saves SVG only through svglite, which the
  # image does not have; R's own svg() device uses Cairo.
  # R25.38: without Cairo, svg() only warned, the plot went to Rplots.pdf and
  # the README listed a file the ZIP did not have. svglite is used where
  # Cairo is missing, and a plot whose file was not written is left out.
  if (identical(fmt, "svg") && !svg_available()) return(NULL)
  dev <- grDevices::dev.cur()
  opened <- tryCatch({
    switch(fmt,
      png = grDevices::png(path, width = w, height = h, units = "px", res = dpi),
      pdf = grDevices::pdf(path, width = w / dpi, height = h / dpi),
      svg = if (isTRUE(capabilities("cairo"))) grDevices::svg(path, width = w / dpi, height = h / dpi)
            else svglite::svglite(path, width = w / dpi, height = h / dpi))
    grDevices::dev.cur() != dev
  }, warning = function(w) FALSE, error = function(e) FALSE)
  if (!isTRUE(opened)) return(NULL)
  # A plot object is printed; a function draws (base graphics, e.g. cox.zph).
  tryCatch(if (is.function(v)) v() else print(v), finally = grDevices::dev.off())
  if (!file.exists(path) || isTRUE(file.size(path) == 0)) return(NULL)
  f
}

#' Can R write SVG here? (R25.38)
#'
#' R's svg() device needs Cairo; svglite, a suggested package, needs nothing.
#' @keywords internal
#' @noRd
svg_available <- function() {
  isTRUE(capabilities("cairo")) || requireNamespace("svglite", quietly = TRUE)
}

#' The README's opening lines: module, time, versions and the run's settings
#' @param module_title E.g. "Tumor Growth".
#' @param res The module's stored result.
#' @param settings_fn A function(res) returning the run's settings as a named
#'   list (as for the HTML report), or NULL.
#' @keywords internal
#' @noRd
dl_readme_header <- function(module_title, res, settings_fn = NULL) {
  # As written in DESCRIPTION: packageVersion() prints 26.10.008 as 26.10.8.
  ver <- function(p) tryCatch(utils::packageDescription(p)$Version %||% "?",
                              error = function(e) "?")
  s <- if (is.function(settings_fn)) tryCatch(settings_fn(res), error = function(e) NULL)
  s <- Filter(function(v) length(v) && !all(is.na(v)) && any(nzchar(as.character(v))), s %||% list())
  run <- tryCatch(run_record_lines(res),
                  error = function(e) list(about = character(0), calls = character(0)))
  c(paste("mouseExperiment dashboard:", module_title, "results"),
    paste("Downloaded:", format(Sys.time(), "%Y-%m-%d %H:%M %Z")),
    paste0("Versions: mouseExperiment ", ver("mouseExperiment"), ", R ", getRversion()),
    run$about,
    if (length(s)) c("", "Settings of the run",
                     sprintf("  %s: %s", names(s),
                             vapply(s, function(v) paste(as.character(v), collapse = ", "), ""))),
    run$calls)
}

#' What a result records about its run, for the README and the report (R25.39)
#'
#' The time of the run, the uploaded file (name, size and MD5), the rows and
#' animals left out, the random seed, and each call as it was made: its
#' every argument, so thresholds, bootstrap and permutation counts, chains,
#' draws and priors are all there. The settings block above it read only what
#' each tab chose to report ("analysis: therapeutic window").
#' @param res A module's stored result.
#' @return list(about, calls): lines.
#' @keywords internal
#' @noRd
run_record_lines <- function(res) {
  if (!is.list(res)) return(list(about = character(0), calls = character(0)))
  # [[ ]], not $: res$call_record would match call_records.
  is_rec <- function(r) is.list(r) && !is.null(r[["fun"]])
  recs <- if (is_rec(res[["call_record"]])) list(analysis = res[["call_record"]])
          else Filter(is_rec, res[["call_records"]] %||% list())
  if (length(recs) && is.null(names(recs))) names(recs) <- paste("run", seq_along(recs))
  if (is_rec(res[["perm_call_record"]]))
    recs[["randomization test"]] <- res[["perm_call_record"]]
  when <- Filter(Negate(is.null), lapply(recs, function(r) r[["when"]]))
  about <- character(0)
  if (length(when)) about <- c(about, paste("Run:", format(when[[1L]], "%Y-%m-%d %H:%M %Z")))
  src <- res[["source_file"]]
  if (is.list(src) && length(src$bytes)) {
    tmp <- tempfile()
    on.exit(unlink(tmp), add = TRUE)
    writeBin(src$bytes, tmp)
    about <- c(about, sprintf("Data file: %s (%s bytes; MD5 %s)%s", src$name %||% "?",
                              format(length(src$bytes), big.mark = ","),
                              unname(tools::md5sum(tmp)),
                              if (!is.null(src$sheet)) paste0(", sheet ", src$sheet) else ""))
  }
  ex <- Filter(function(st) is.list(st) && identical(st[["fun"]], "apply_exclusions"),
               res[["prep_steps"]] %||% list())
  about <- c(about, if (length(ex)) exclusion_lines(ex[[1L]]) else "Excluded: nothing")
  seed <- run_seed(recs)
  if (length(seed)) about <- c(about, paste("Random seed:", seed))
  calls <- unlist(lapply(names(recs), function(nm) {
    c("", if (length(recs) > 1L) paste0("The call that ran (", nm, ")") else "The call that ran",
      paste0("  ", script_call(recs[[nm]], "result", data_name = "data")))
  }))
  list(about = about, calls = calls)
}

#' The exclusions of a run, in words (R25.39)
#' @param rec The `apply_exclusions` step.
#' @keywords internal
#' @noRd
exclusion_lines <- function(rec) {
  a <- rec$args
  parts <- c(
    if (NROW(a$animals)) sprintf("%d animal%s", NROW(a$animals), if (NROW(a$animals) == 1L) "" else "s"),
    if (length(a$treatments)) paste0("arms ", paste(a$treatments, collapse = ", ")),
    if (length(a$arms)) paste0("arms ", paste(a$arms, collapse = ", ")),
    if (NROW(a$cages)) sprintf("%d cage%s", NROW(a$cages), if (NROW(a$cages) == 1L) "" else "s"))
  rows <- rec$rows
  c(paste0("Excluded: ", if (length(parts)) paste(parts, collapse = "; ") else "nothing",
           if (length(rows) == 2L) sprintf(" (%s of %s rows left out)",
                                           format(rows[[1]] - rows[[2]], big.mark = ","),
                                           format(rows[[1]], big.mark = ",")) else ""))
}

#' The random seed a run used, from its recorded calls (F25.7)
#' @param recs Named list of `record_call()` records.
#' @keywords internal
#' @noRd
run_seed <- function(recs) {
  for (r in recs) {
    if (!is.null(r[["args"]][["seed"]])) return(as.character(r[["args"]][["seed"]]))
    pe <- r[["exprs"]][["permutation_test"]]
    if (is.call(pe) && !is.null(pe[["seed"]])) return(as.character(pe[["seed"]]))
  }
  character(0)
}

#' Text cells that spreadsheet programs would read as formulas, neutralized
#'
#' R25.45 (review 10.5): Excel runs a cell that begins with `=`, `+`, `-` or
#' `@` as a formula, so an arm named "+aPD1" was misread, and a crafted name
#' could run one. Such text cells get a leading `'`. Numbers are not text and
#' are left alone, as is text like "-0.5".
#' @param df A data frame.
#' @return The data frame, with text columns made safe.
#' @keywords internal
#' @noRd
csv_safe <- function(df) {
  risky <- function(x) !is.na(x) & grepl("^[=+@\t\r]|^-[^0-9.]", x)
  for (nm in names(df)) {
    col <- df[[nm]]
    if (is.factor(col)) col <- as.character(col)
    if (is.character(col)) {
      bad <- risky(col)
      if (any(bad)) {
        col[bad] <- paste0("'", col[bad])
        df[[nm]] <- col
      }
    }
  }
  df
}
