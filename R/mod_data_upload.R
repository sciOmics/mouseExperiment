# Server modules for the mouseExperiment dashboard

#' Data Upload Server Logic
#' @keywords internal
#' @noRd
data_upload_server <- function(id, rv) {
  moduleServer(id, function(input, output, session) {

  # Helper: reset all downstream analysis state when new data is loaded
  #
  # D.8: this cleared `rv$pw_results` and `rv$tox_results` was absent entirely.
  # No module has ever written `pw_results` — the Power module uses `ap_results`
  # (18 references). So loading a new dataset reset every tab except the two it
  # named wrongly or not at all, leaving the Power and Toxicity tabs displaying
  # results computed from the previous dataset. Power is mostly a priori, but
  # "Seed SD from loaded data" ties it to whatever was loaded at the time, so the
  # stale figure is genuinely wrong rather than merely old.
  #
  # Same failure mode as §K.2 throughout this review: a name that matches nothing
  # fails silently and looks like it works.
  reset_analyses <- function(rv) {
    rv$tg_results       <- NULL
    rv$surv_results     <- NULL
    rv$syn_results      <- NULL
    rv$ap_results       <- NULL
    rv$tox_results      <- NULL
    rv$dr_results       <- NULL
    rv$processed_data   <- NULL
    rv$tg_running       <- FALSE
    rv$surv_running     <- FALSE
    rv$tg_plot_groups   <- NULL
    rv$surv_plot_groups <- NULL
    rv$syn_plot_inputs  <- NULL
    rv$syn_over_time    <- FALSE
    gc()
  }

  # R24.7 (issue #51): the data template, and the Help section on collecting
  # and recording data.
  output$download_template <- downloadHandler(
    filename = "mouseExperiment_data_template.csv",
    content = function(file) {
      data_template(file)
      shinyjs::runjs("window.trackDownload('data', 'template', 'csv');")
    })
  # Help sits in the navbar's right-hand list (navbar.js moves it there), out
  # of reach of updateNavbarPage(), so the link clicks its tab as a user would,
  # then scrolls the section to just below the fixed navbar.
  observeEvent(input$help_collecting, {
    shinyjs::runjs(paste0(
      "$('#nav-right a[data-value=\"Help\"]').click();",
      "setTimeout(function () {",
      "  var e = document.getElementById('help-collecting-data'); if (!e) return;",
      "  var nav = document.querySelector('.navbar');",
      "  window.scrollTo(0, e.getBoundingClientRect().top + window.scrollY -",
      "    (nav ? nav.offsetHeight : 0) - 10);",
      "}, 300);"))
  })

  # Reactive value to store uploaded data
  rv$uploaded_data <- NULL
  rv$data_valid <- FALSE
  rv$detected_cols <- NULL

  # Initial selections for the Study Design panel. A demo declares mm3, and
  # so does an upload whose volume will be calculated from caliper
  # measurements; otherwise the units start undeclared. A preset fills the
  # rest (see setup_settings_preset()).
  study_defaults <- reactiveVal(list())

  # R25.4: the Reference Date box starts at the earliest date in the mapped
  # date column (a demo's own date where it has one), not a fixed 2025 date
  # that put a 2026 study at Day 343. `column` is the column it came from, so
  # choosing another date column moves it, unless the user has typed a date.
  ref_default <- reactiveVal(list(value = "", column = NULL))
  
  # Demo data loader
  observeEvent(input$load_demo_data, {
    req(nzchar(input$demo_dataset))

    # `all_features` (formerly "Master", D.12) is the only demo that exercises
    # every module without the user supplying data: 604 rows across six arms with
    # Length/Width/Height, Weight, Dose, Cage, Necrotic, Survival_Censor and
    # Removal_Reason. The "Simple" and "Necrotic" demos were removed 2026-10-09.
    demo_files <- list(
      combo = list(
        data     = "combo_treatment_synthetic_data.csv",
        ref_date = "2025-03-24",
        label    = "Combo Treatment demo"
      ),
      dose_levels = list(
        data     = "dose_levels_synthetic_data.csv",
        ref_date = "2025-03-24",
        label    = "Dose Levels demo"
      ),
      weight = list(
        data     = "weight_synthetic_data.csv",
        ref_date = "2025-03-01",
        label    = "Weight demo"
      ),
      all_features = list(
        data     = "all_features_synthetic_data.csv",
        ref_date = "",
        label    = "All Features demo"
      )
    )

    chosen   <- demo_files[[input$demo_dataset]]
    pkg_name <- "mouseExperiment"

    # Locate files: installed package first, then development source tree
    find_demo <- function(filename) {
      p <- system.file("sample_data", filename, package = pkg_name)
      if (nzchar(p)) return(p)
      # fallback for devtools::load_all() / running from source
      local_p <- file.path("inst", "sample_data", filename)
      if (file.exists(local_p)) return(local_p)
      NULL
    }

    data_path <- find_demo(chosen$data)
    if (is.null(data_path)) {
      output$demo_load_msg <- renderUI({
        status_alert("Demo file not found. Please reinstall the package.", "danger")
      })
      shinyjs::runjs("window.trackError('file_read', 'Demo file not found', 'data_upload');")
      return()
    }

    # Load main data file
    result <- validate_uploaded_file(data_path, "csv")
    if (!result$valid) {
      output$demo_load_msg <- renderUI({
        status_alert(result$message, "danger")
      })
      shinyjs::runjs("window.trackError('validation', 'Demo file invalid', 'demo_data_load');")  # R20.D12
      return()
    }

    reset_analyses(rv)
    upload_src(NULL)
    upload_info(NULL)
    study_defaults(list(volume_units = "mm3"))  # every demo is in mm3
    rv$uploaded_data  <- result$data
    rv$source_file    <- source_file_record(data_path)   # R20-AC: for the R script
    rv$data_valid     <- TRUE
    rv$detected_cols  <- detect_columns(colnames(result$data))
    ref_default(list(
      value  = if (nzchar(chosen$ref_date)) chosen$ref_date
               else earliest_study_date(result$data, rv$detected_cols$date),
      column = rv$detected_cols$date))

    log_upload(session, chosen$label, nrow(result$data), ncol(result$data), demo = TRUE)

    # Track demo data loading with Umami
    shinyjs::runjs(sprintf("window.trackDemoDataLoaded(%s); window.trackDataUpload('csv', %d, %d);",
                           js_string(chosen$label), nrow(result$data), ncol(result$data)))  # R20.D22

    # Set reference date for this dataset
    updateTextInput(session, "reference_date", value = chosen$ref_date)

    output$file_validation_msg <- renderUI({
      status_alert(paste(chosen$label, "loaded:",
                nrow(result$data), "rows,",
                ncol(result$data), "cols."), "success")
    })

    output$demo_load_msg <- renderUI({
      div(class="alert alert-success", style="margin:0;",
          icon("check"), " Loaded!")
    })

  })

  # File upload handler. The file is kept for the session, so that another
  # sheet of a workbook (F25.1), or the layout of a sheet with a column per
  # day (F25.2), can be chosen without uploading it again.
  upload_src  <- reactiveVal(NULL)   # list(path, name, ext)
  upload_info <- reactiveVal(NULL)   # list(sheets, sheet, wide), for the options below

  load_upload <- function(sheet = 1, reshape = TRUE, value_name = "Volume") {
    src <- upload_src()
    result <- validate_uploaded_file(src$path, src$ext, sheet = sheet, reshape = reshape,
                                     value_name = value_name)
    if (result$valid) {
      reset_analyses(rv)
      rv$uploaded_data <- result$data
      # R20-AC: for the R script, with the sheet and the reshape (F25.1, F25.2).
      rv$source_file   <- source_file_record(src$path, src$name, sheet = result$sheet,
                                             wide = if (isTRUE(result$wide$applied)) result$wide)
      rv$data_valid <- TRUE
      rv$detected_cols <- detect_columns(colnames(result$data))
      ref_default(list(value  = earliest_study_date(result$data, rv$detected_cols$date),
                       column = rv$detected_cols$date))
      study_defaults(if (is.null(rv$detected_cols$volume)) list(volume_units = "mm3") else list())
      upload_info(result[c("sheets", "sheet", "wide")])

      log_upload(session, src$name, nrow(result$data), ncol(result$data))

      # Display validation message, and what reading decided (R25.9/R25.10)
      output$file_validation_msg <- renderUI({
        if (length(result$notes)) {
          div(class = "alert alert-warning", icon("exclamation-triangle"), result$message,
              tags$ul(style = "margin:6px 0 0 0;", lapply(result$notes, tags$li)))
        } else status_alert(result$message, "success")
      })
    } else {
      rv$data_valid <- FALSE
      rv$uploaded_data <- NULL
      rv$source_file   <- NULL
      upload_info(NULL)
      output$file_validation_msg <- renderUI({
        status_alert(result$message, "danger")
      })
      # Track file upload error
      shinyjs::runjs("window.trackError('validation', 'Upload invalid', 'data_upload');")  # R20.D12
    }
    result
  }

  observeEvent(input$data_file, {
    req(input$data_file)
    file_info <- input$data_file
    # Extract file extension manually
    file_parts <- strsplit(file_info$name, "\\.")[[1]]
    file_ext <- tolower(file_parts[length(file_parts)])
    upload_src(list(path = file_info$datapath, name = file_info$name, ext = file_ext))
    result <- load_upload()
    if (result$valid) {
      # Track file upload with Umami
      shinyjs::runjs(sprintf("window.trackDataUpload(%s, %d, %d);",
                             js_string(file_ext), nrow(result$data), ncol(result$data)))  # R20.D22
    }
  })

  # F25.1, F25.2: a workbook's sheet, and a sheet with a column per day.
  output$upload_options_ui <- renderUI({
    info <- upload_info()
    if (is.null(info)) return(NULL)
    sheet_ui <- if (length(info$sheets) > 1L) {
      selectInput(session$ns("upload_sheet"), "Sheet", choices = info$sheets,
                  selected = info$sheet)
    }
    wide_ui <- if (!is.null(info$wide)) {
      tagList(
        checkboxInput(session$ns("upload_reshape"),
                      tagList("One row per animal with a column per day: make each day a row",
                              help_tip(paste0(
                                "The day columns (", paste(utils::head(info$wide$day_columns, 3L),
                                                           collapse = ", "),
                                if (length(info$wide$day_columns) > 3L) ", ...",
                                ") become rows, with a Day (or Date) column. Untick to use ",
                                "the sheet as it is."))),
                      value = isTRUE(info$wide$applied)),
        selectInput(session$ns("upload_value_name"),
                    tagList("The day columns hold",
                            help_tip("For day columns whose names do not say, such as \"Day 7\". Names such as \"Day 7 L\" and \"Day 7 W\" say they hold a length and a width.")),
                    choices = c("Tumor volume" = "Volume", "Body weight" = "Weight",
                                "Length" = "Length", "Width" = "Width"),
                    selected = info$wide$value_name, width = "220px"))
    }
    if (is.null(sheet_ui) && is.null(wide_ui)) return(NULL)
    div(class = "well well-sm", style = "margin:6px 0;", sheet_ui, wide_ui)
  })

  observeEvent(list(input$upload_sheet, input$upload_reshape, input$upload_value_name), {
    info <- upload_info()
    req(upload_src(), info)
    sheet   <- input$upload_sheet %||% info$sheet %||% 1
    reshape <- input$upload_reshape %||% TRUE
    vname   <- input$upload_value_name %||% "Volume"
    same <- identical(sheet, info$sheet %||% 1) &&
      (is.null(info$wide) || (identical(reshape, isTRUE(info$wide$applied)) &&
                                identical(vname, info$wide$value_name)))
    if (same) return()
    # Another sheet starts from its own layout: reshaped when it has a column per day.
    if (!identical(sheet, info$sheet %||% 1)) { reshape <- TRUE; vname <- "Volume" }
    load_upload(sheet = sheet, reshape = reshape, value_name = vname)
  }, ignoreInit = TRUE)

  # File info output
  output$file_info <- renderText({
    if (is.null(rv$uploaded_data)) {
      "No file loaded yet"
    } else {
      paste("Rows:", nrow(rv$uploaded_data), "\n",
            "Columns:", ncol(rv$uploaded_data), "\n",
            "Column names:", paste(colnames(rv$uploaded_data), collapse = ", "))
    }
  })
  
  # Column mapping UI
  output$column_mapping_ui <- renderUI({
    if (!rv$data_valid) return(NULL)
    column_mapping_ui(colnames(rv$uploaded_data), rv$detected_cols, ns = session$ns,
                      reference_date = isolate(ref_default())$value)
  })

  observeEvent(input$col_date_for_day, {
    col <- input$col_date_for_day
    cur <- ref_default()
    if (!nzchar(col) || identical(col, cur$column)) return()
    typed <- input$reference_date %||% ""
    new <- earliest_study_date(rv$uploaded_data, col, input$date_order %||% "auto")
    ref_default(list(value = new, column = col))
    if (nzchar(new) && (!nzchar(typed) || identical(typed, cur$value))) {
      updateTextInput(session, "reference_date", value = new)
    }
  }, ignoreInit = TRUE)

  # Study Design panel (R20-D.H). Rendered once per dataset so that changing
  # a column mapping does not reset the declared units; the control-group
  # choices follow the treatment column through the observer below.
  output$study_design_ui <- renderUI({
    if (!rv$data_valid) return(NULL)
    data <- rv$uploaded_data
    study_design_ui(treatment_values(data, rv$detected_cols$treatment),
                    isolate(study_defaults()), ns = session$ns)
  })

  observe({
    req(rv$data_valid)
    tx <- input$col_treatment
    req(!is.null(tx))
    vals <- treatment_values(rv$uploaded_data, tx)
    cur  <- isolate(input$control_group) %||% ""
    pend <- isolate(study_defaults()$control_group) %||% ""
    sel  <- if (pend %in% vals) pend
            else if (cur %in% vals) cur
            else pick_reference_group(vals)
    updateSelectInput(session, "control_group", choices = vals, selected = sel)
  })

  # R20-D.H: what each value of the removal-reason column means. A preset's
  # categories are the defaults; otherwise they are guessed from the wording.
  output$removal_reasons_ui <- renderUI({
    col <- input$col_removal_reason %||% ""
    if (!isTRUE(rv$data_valid) || !nzchar(col)) return(NULL)
    removal_reason_map_ui(removal_reason_values(rv$uploaded_data, col),
                          isolate(study_defaults()$removal_reason_map) %||% list(),
                          col = col, ns = session$ns)
  })

  removal_reason_map <- reactive({
    col <- input$col_removal_reason %||% ""
    if (!isTRUE(rv$data_valid) || !nzchar(col)) return(list())
    vals <- removal_reason_values(rv$uploaded_data, col)
    if (!length(vals)) return(list())
    pend  <- isolate(study_defaults()$removal_reason_map) %||% list()
    guess <- guess_removal_category(vals)
    cats <- vapply(seq_along(vals), function(i) {
      x <- input[[paste0("reason_cat_", i)]]
      p <- pend[[vals[i]]]
      if (length(x) == 1L && x %in% removal_reason_categories) x
      else if (length(p) == 1L && p %in% removal_reason_categories) p
      else guess[i]
    }, character(1L))
    as.list(stats::setNames(cats, vals))
  })

  # R22.3: are the cage labels unique, or numbered within each arm? From the
  # labels alone the two cannot be told apart. When every arm's labels come
  # from one set, "within each arm" is chosen (the error on that side is the
  # conservative one), unless a preset says otherwise.
  reused_cages <- reactive({
    cg <- input$col_cage %||% ""
    tx <- input$col_treatment %||% ""
    d  <- rv$uploaded_data
    if (!isTRUE(rv$data_valid) || !has_col(d, cg) || !has_col(d, tx)) return(NULL)
    reused_cage_labels(d[[cg]], arm_labels(d, tx, input$col_dose))
  })
  output$cage_labels_ui <- renderUI({
    lab <- reused_cages()
    if (is.null(lab)) return(NULL)
    cage_labels_ui(lab, isolate(study_defaults()$cage_labels), ns = session$ns)
  })
  output$cage_labels_status <- renderUI({
    lab <- reused_cages()
    if (!length(lab)) return(NULL)
    cage_labels_note(lab, input$cage_labels %||% "arm")
  })

  output$volume_units_status <- renderUI({
    if (!is.null(input$volume_units)) return(NULL)
    tags$small(class = "text-danger", icon("exclamation-circle"),
               " Not declared yet. The Toxicity tab's tumour-mass correction ",
               "needs it.")
  })
  
  # ---------------------------------------------------------------------------
  # Reactive: compute preview data with calculated columns applied
  # Mirrors the same transformations used in tumor_growth_server so the preview
  # shows Volume and Day exactly as analysis will see them.
  # ---------------------------------------------------------------------------
  # R20.D4: the preview used to swallow a date error silently. R20.D1: it
  # also says how the dates were read, and what the user should check.
  date_calc_error <- reactiveVal(NULL)
  date_calc_info  <- reactiveVal(NULL)
  output$reference_date_status <- renderUI({
    err <- date_calc_error()
    if (!is.null(err)) return(status_alert(err, "warning"))
    info <- date_calc_info()
    if (is.null(info)) return(NULL)
    tagList(
      tags$p(class = "text-muted", style = "font-size:12px; margin:0 0 6px 0;",
             icon("calendar-check"), " Dates read as ",
             strong(info$layout, .noWS = "after"),
             paste0(if (!is.null(info$reason)) paste0(" (", info$reason, ")"), ".")),
      if (length(info$notes))
        div(class = "alert alert-warning", style = "padding:6px 10px; font-size:12px;",
            lapply(info$notes, tags$div))
    )
  })

  preview_data <- reactive({
    req(rv$uploaded_data, rv$data_valid)
    # Reactivity hook: when the user clicks Apply / Clear on the
    # Subset Filter panel, rv$filter_applied_at ticks and this reactive
    # recomputes so the Dataset Summary and Data Preview both update to
    # reflect the active exclusion state.
    rv$filter_applied_at
    data <- rv$uploaded_data

    # Apply date -> Day calculation if selected
    if (!is.null(input$time_method) && input$time_method == "from_date" &&
        !is.null(input$col_date_for_day) && input$col_date_for_day != "") {
      tryCatch({
        sd <- study_days_info(data, input$col_date_for_day,
                         input$reference_date %||% "",
                         input$date_order %||% "auto")
        data <- sd$data
        date_calc_error(NULL)
        date_calc_info(sd[c("layout", "reason", "notes")])
      }, error = function(e) {
        message("[TG Preview] Date calculation failed (", log_condition(e), ")")
        date_calc_error(conditionMessage(e))
        date_calc_info(NULL)
      })
    } else {
      date_calc_error(NULL)
      date_calc_info(NULL)
    }
    
    # Apply volume calculation if selected
    if (!is.null(input$volume_method) && input$volume_method == "calculate" &&
        !is.null(input$col_length) && input$col_length != "" &&
        !is.null(input$col_width)  && input$col_width  != "") {
      tryCatch({
        ht_col <- if (!is.null(input$col_height) && nzchar(input$col_height)) input$col_height else NULL
        data <- mouseExperiment::calculate_volume(
          data,
          length_column = input$col_length,
          width_column  = input$col_width,
          height_column = ht_col,
          formula       = input$volume_formula
        )
      }, error = function(e) {
        message("[TG Preview] Volume calculation failed (", log_condition(e), ")")
      })
    }

    # Apply the active subset filter so what the user sees here matches
    # what every analysis module will actually fit. apply_subset_filter
    # is a no-op when no exclusions are active.
    apply_subset_filter(data, rv)
  })

  # Detect rows where the user has width > length before auto-correction.
  # Returns a named integer vector: names are the 1-based row indices, values
  # are those same indices (for easy display and DT highlighting).
  transposed_rows <- reactive({
    req(rv$uploaded_data, rv$data_valid)
    if (!isTRUE(input$volume_method == "calculate")) return(integer(0))
    len_col <- input$col_length %||% ""
    wid_col <- input$col_width  %||% ""
    if (!nzchar(len_col) || !nzchar(wid_col)) return(integer(0))
    d <- rv$uploaded_data
    if (!len_col %in% colnames(d) || !wid_col %in% colnames(d)) return(integer(0))
    len_vals <- suppressWarnings(as.numeric(d[[len_col]]))
    wid_vals <- suppressWarnings(as.numeric(d[[wid_col]]))
    which(!is.na(len_vals) & !is.na(wid_vals) & wid_vals > len_vals)
  })

  # ---------------------------------------------------------------------------
  # Dataset Summary
  # ---------------------------------------------------------------------------
  output$data_summary_ui <- renderUI({
    if (!rv$data_valid) return(NULL)
    
    data    <- preview_data()
    tx_col  <- if (!is.null(input$col_treatment) && input$col_treatment != "") input$col_treatment else NULL
    dose_col <- if (!is.null(input$col_dose) && input$col_dose != "" && input$col_dose != "None") input$col_dose else NULL
    cage_col <- if (!is.null(input$col_cage) && input$col_cage != "") input$col_cage else NULL
    id_col  <- if (!is.null(input$col_id) && input$col_id != "") input$col_id else NULL
    
    # Determine the time column used in the preview
    time_col <- if (!is.null(input$time_method) && input$time_method == "from_date") "Day"
                else if (!is.null(input$col_day) && input$col_day != "") input$col_day
                else NULL
    
    # --- Treatment groups ---
    tx_box <- if (has_col(data, tx_col)) {
      if (has_col(data, dose_col)) {
        # Show treatment × dose breakdown as a table
        td <- unique(data[, c(tx_col, dose_col)])
        td[[tx_col]]   <- as.character(td[[tx_col]])
        td[[dose_col]] <- as.character(td[[dose_col]])
        td <- td[order(td[[tx_col]], td[[dose_col]]), ]
        # Collapse doses per treatment into a single row
        dose_per_tx <- tapply(td[[dose_col]], td[[tx_col]], function(d)
          paste(sort(unique(d)), collapse = ", "))
        tx_rows <- lapply(sort(names(dose_per_tx)), function(g)
          tags$tr(tags$td(g), tags$td(dose_per_tx[[g]]))
        )
        div(class = "panel panel-default",
          div(class = "panel-heading", tags$b("Treatment Groups")),
          div(class = "panel-body",
            tags$table(
              class = "table table-condensed table-bordered",
              style = "width:auto;",
              tags$thead(tags$tr(tags$th("Treatment"), tags$th("Dose(s)"))),
              tags$tbody(tx_rows)
            )
          )
        )
      } else {
        groups <- sort(unique(na.omit(as.character(data[[tx_col]]))))
        div(class = "panel panel-default",
          div(class = "panel-heading", tags$b("Treatment Groups")),
          div(class = "panel-body",
            tags$ul(lapply(groups, tags$li))
          )
        )
      }
    } else div(class = "text-muted", "(Treatment column not configured)")
    
    # --- Cage IDs removed --- #

    # --- Day / date range ---
    time_box <- if (has_col(data, time_col)) {
      vals <- suppressWarnings(as.numeric(data[[time_col]]))
      vals <- vals[!is.na(vals)]
      if (length(vals) > 0) {
        div(class = "panel panel-default",
          div(class = "panel-heading", tags$b("Day Range")),
          div(class = "panel-body",
            p(paste0("Min: ", min(vals), " \u2014 Max: ", max(vals),
                    " (", length(unique(vals)), " unique timepoints)"))
          )
        )
      } else NULL
    } else NULL
    
    # --- Mice per group ---
    mice_box <- if (has_col(data, tx_col) && has_col(data, id_col)) {

      has_dose <- has_col(data, dose_col)

      inner <- if (has_col(data, cage_col)) {
        # Cage × treatment (× dose) table
        key_cols <- c(id_col, cage_col, tx_col, if (has_dose) dose_col)
        ct <- unique(data[, key_cols])
        group_cols <- c("Cage", "Treatment", if (has_dose) "Dose")
        ct_renamed <- data.frame(
          Cage      = as.character(ct[[cage_col]]),
          Treatment = as.character(ct[[tx_col]]),
          stringsAsFactors = FALSE
        )
        if (has_dose) ct_renamed$Dose <- as.character(ct[[dose_col]])
        ct_counts <- as.data.frame(table(ct_renamed[, group_cols, drop = FALSE]))
        ct_counts <- ct_counts[ct_counts$Freq > 0, ]
        ct_counts <- ct_counts[do.call(order, ct_counts[, group_cols, drop = FALSE]), ]
        ct_rows <- lapply(seq_len(nrow(ct_counts)), function(i) {
          cells <- lapply(group_cols, function(col) tags$td(as.character(ct_counts[[col]][i])))
          do.call(tags$tr, c(cells, list(tags$td(ct_counts$Freq[i]))))
        })
        header_cells <- lapply(c(group_cols, "Mice"), tags$th)
        tags$table(
          class = "table table-condensed table-bordered",
          style = "width:auto;",
          tags$thead(do.call(tags$tr, header_cells)),
          tags$tbody(ct_rows)
        )
      } else {
        # Per-treatment (+ dose) when no cage column configured
        key_cols <- c(id_col, tx_col, if (has_dose) dose_col)
        ct <- unique(data[, key_cols])
        if (has_dose) {
          group_df <- data.frame(
            Treatment = as.character(ct[[tx_col]]),
            Dose      = as.character(ct[[dose_col]]),
            stringsAsFactors = FALSE
          )
          counts <- as.data.frame(table(group_df))
          counts <- counts[counts$Freq > 0, ]
          counts <- counts[order(counts$Treatment, counts$Dose), ]
          tx_rows <- lapply(seq_len(nrow(counts)), function(i)
            tags$tr(tags$td(counts$Treatment[i]),
                    tags$td(counts$Dose[i]),
                    tags$td(counts$Freq[i]))
          )
          tags$table(
            class = "table table-condensed table-bordered",
            style = "width:auto;",
            tags$thead(tags$tr(tags$th("Treatment"), tags$th("Dose"), tags$th("Mice"))),
            tags$tbody(tx_rows)
          )
        } else {
          tx_counts <- tapply(
            as.character(data[[id_col]]),
            as.character(data[[tx_col]]),
            function(x) length(unique(x))
          )
          tx_rows <- lapply(sort(names(tx_counts)), function(g)
            tags$tr(tags$td(g), tags$td(tx_counts[[g]]))
          )
          tags$table(
            class = "table table-condensed table-bordered",
            style = "width:auto;",
            tags$thead(tags$tr(tags$th("Treatment"), tags$th("Unique Mice"))),
            tags$tbody(tx_rows)
          )
        }
      }

      div(class = "panel panel-default",
        div(class = "panel-heading", tags$b("Cage Info")),
        div(class = "panel-body", inner)
      )
    } else NULL
    
    # --- Transposed measurement warning ---
    tr           <- transposed_rows()
    raw_data     <- rv$uploaded_data
    len_col_raw  <- if (!is.null(input$col_length) && input$col_length != "") input$col_length else NULL
    wid_col_raw  <- if (!is.null(input$col_width)  && input$col_width  != "") input$col_width  else NULL
    id_col_disp  <- if (!is.null(input$col_id)     && input$col_id     != "") input$col_id     else NULL
    time_col_disp <- if (has_col(raw_data, time_col)) time_col else NULL

    transposed_box <- if (length(tr) > 0 && !is.null(len_col_raw) && !is.null(wid_col_raw)) {
      tbl_rows <- lapply(tr, function(i) {
        len_v <- raw_data[[len_col_raw]][i]
        wid_v <- raw_data[[wid_col_raw]][i]
        id_v  <- if (has_col(raw_data, id_col_disp))   raw_data[[id_col_disp]][i]   else ""
        day_v <- if (has_col(raw_data, time_col_disp)) raw_data[[time_col_disp]][i] else ""
        tags$tr(
          tags$td(i),
          tags$td(if (nzchar(trimws(as.character(id_v))))  as.character(id_v)  else tags$em("\u2014")),
          tags$td(if (nzchar(trimws(as.character(day_v)))) as.character(day_v) else tags$em("\u2014")),
          tags$td(style = "color:#c0392b; font-weight:bold;", round(as.numeric(wid_v), 3)),
          tags$td(round(as.numeric(len_v), 3)),
          tags$td(style = "color:#27ae60;",
                  paste(round(as.numeric(len_v), 3), "/", round(as.numeric(wid_v), 3)))
        )
      })
      div(class = "alert alert-warning", style = "margin-top: 10px;",
        icon("exclamation-triangle"), " ",
        strong(paste(length(tr), "measurement row(s) auto-corrected: width value exceeded length")),
        tags$br(),
        tags$small(
          "The dimensions were automatically swapped so length \u2265 width before calculating volume. ",
          "These rows are highlighted in yellow in the Data Preview below."
        ),
        tags$br(), tags$br(),
        div(style = "overflow-x:auto;",
          tags$table(
            class = "table table-condensed table-bordered",
            style = "width:auto; background:#fff;",
            tags$thead(
              tags$tr(
                tags$th("Row #"),
                tags$th(if (!is.null(id_col_disp))   id_col_disp   else "ID"),
                tags$th(if (!is.null(time_col_disp)) time_col_disp else "Day"),
                tags$th(style = "color:#c0392b;",
                        paste0(wid_col_raw, " (was larger \u2014 swapped to width)")),
                tags$th(paste0(len_col_raw, " (was smaller \u2014 swapped to length)")),
                tags$th("Corrected: Length / Width")
              )
            ),
            tags$tbody(tbl_rows)
          )
        )
      )
    } else NULL

    tagList(
      wellPanel(
        h4("Dataset Summary"),
        p(strong(paste(nrow(data), "rows \u00d7", ncol(data), "columns"))),
        transposed_box,
        fluidRow(
          column(4, tx_box),
          column(4, time_box),
          column(4, mice_box)
        )
      )
    )
  })
  
  # Data preview
  output$data_preview_ui <- renderUI({
    if (!rv$data_valid) return(NULL)
    data_preview_ui(ns = session$ns)
  })
  
  output$preview_summary <- renderText({
    if (!rv$data_valid) return("")
    data <- preview_data()
    paste("Dataset:", nrow(data), "rows \u00d7", ncol(data), "columns")
  })
  
  output$data_table <- DT::renderDT({
    req(rv$data_valid)
    tr   <- transposed_rows()
    d    <- preview_data()
    # R25.33: paged, so a large file is not sent to the browser whole. The
    # swapped rows are marked by a hidden column, since a page's row index is
    # no longer the row's index in the data.
    opts <- list(scrollX = TRUE, paging = TRUE, pageLength = 25, dom = "tip")
    if (length(tr) > 0) {
      d$.Swapped <- seq_len(nrow(d)) %in% tr
      hidden <- ncol(d) - 1L + as.integer(isTRUE(me_named_rows(d)))
      opts$columnDefs <- list(list(visible = FALSE, targets = hidden))
      opts$rowCallback <- DT::JS(sprintf(
        "function(row, data) {
           if (data[%d] === true) {
             $(row).css({'background-color': '#fff3cd', 'font-weight': 'bold'});
             $(row).attr('title',
               'Auto-corrected: width exceeded length \\u2014 dimensions were swapped before volume calculation');
           }
         }", hidden))
    }
    dt_table(d, options = opts)
  })
  
  output$download_preview_data <- downloadHandler(
    filename = function() paste0("processed_data_", format(Sys.Date(), "%Y%m%d"), ".csv"),
    content  = function(file) write.csv(preview_data(), file, row.names = FALSE)
  )
  
  # Proceed button is always clickable - validation enforced at analysis time
  # No need to disable/enable the button

  # ---------------------------------------------------------------------------
  # Live validation feedback on column mapping inputs (shinyFeedback)
  # ---------------------------------------------------------------------------

  # Helper: show success/warning on a selectInput depending on whether a
  # non-empty value is selected.
  validate_col_input <- function(input_id) {
    val <- input[[input_id]]
    # R20.D33: the observers below fire as soon as data is valid, before the
    # mapping selectors are rendered. Feedback aimed at an input that has no
    # binding yet made shinyFeedback throw "Cannot read properties of undefined"
    # (20 console errors per demo load). An unbound input reads NULL; once
    # bound it reports a value (possibly "") and the observer runs again.
    if (is.null(val)) return(invisible(NULL))
    # R25.5: a column suggested from a word within a longer name ("Tumor
    # Volume (mm3)" for Volume) is shown as one to check, not with a tick,
    # until the user picks another.
    role <- c(col_id = "id", col_treatment = "treatment", col_day = "day",
              col_date_for_day = "date", col_volume = "volume",
              col_length = "length", col_width = "width")[[input_id]]
    det <- rv$detected_cols
    fuzzy <- nzchar(val) && role %in% attr(det, "fuzzy") && identical(val, det[[role]])
    if (fuzzy) {
      shinyFeedback::hideFeedback(input_id)
      shinyFeedback::showFeedbackWarning(input_id, text = "Suggested from the column name: please check")
    } else if (nzchar(val)) {
      shinyFeedback::hideFeedback(input_id)
      shinyFeedback::showFeedbackSuccess(input_id, text = "")
    } else {
      shinyFeedback::hideFeedback(input_id)
      shinyFeedback::showFeedbackWarning(input_id, text = "Required")
    }
  }

  # Watch required column selectors (only after data is uploaded)
  observe({
    req(rv$data_valid)
    validate_col_input("col_id")
    validate_col_input("col_treatment")
  })

  observe({
    req(rv$data_valid)
    if ((input$time_method %||% "") == "direct_day") {
      validate_col_input("col_day")
    } else {
      validate_col_input("col_date_for_day")
    }
  })

  observe({
    req(rv$data_valid)
    if ((input$volume_method %||% "") == "direct") {
      validate_col_input("col_volume")
    } else {
      validate_col_input("col_length")
      validate_col_input("col_width")
    }
  })

  # ---------------------------------------------------------------------------
  # Sync column mapping inputs into rv$settings for cross-module access.
  # Other modules (TG, survival, synergy, etc.) read rv$settings$* instead of
  # input$col_* so they work correctly under moduleServer() namespacing.
  # ---------------------------------------------------------------------------
  observe({
    rv$settings <- list(
      col_treatment     = input$col_treatment %||% "",
      col_id            = input$col_id %||% "",
      col_day           = input$col_day %||% "",
      col_date_for_day  = input$col_date_for_day %||% "",
      col_volume        = input$col_volume %||% "",
      col_length        = input$col_length %||% "",
      col_width         = input$col_width %||% "",
      col_height        = input$col_height %||% "",
      col_cage          = input$col_cage %||% "",
      col_dose          = input$col_dose %||% "",
      col_survival_event = input$col_survival_event %||% "",
      col_weight        = input$col_weight %||% "",
      col_sex           = input$col_sex %||% "",
      col_necrotic      = input$col_necrotic %||% "",
      time_method       = input$time_method %||% "direct_day",
      volume_method     = input$volume_method %||% "direct",
      volume_formula    = input$volume_formula %||% "ellipsoid",
      reference_date    = input$reference_date %||% "",
      date_order        = input$date_order %||% "auto",
      # Study Design panel (R20-D.H). The randomisation unit is "mouse"
      # whenever no cage column is mapped.
      volume_units      = input$volume_units %||% "",
      control_group     = input$control_group %||% "",
      # Why each animal left, and what each reason means (R20-D.H).
      col_removal_reason = input$col_removal_reason %||% "",
      removal_reason_map = removal_reason_map(),
      randomisation_unit = if (nzchar(input$col_cage %||% ""))
                             input$randomisation_unit %||% "mouse" else "mouse",
      # R22.3: "arm" when cages are numbered within each arm.
      cage_labels       = if (nzchar(input$col_cage %||% ""))
                            input$cage_labels %||% "study" else "study",
      # F25.7: the study's random seed.
      seed              = clamp_count(input$random_seed, 1, .Machine$integer.max, 20260730L)
    )
    
    # Track column mapping when all required columns are set
    if (rv$data_valid &&
        nzchar(rv$settings$col_treatment) &&
        nzchar(rv$settings$col_id) &&
        (nzchar(rv$settings$col_day) || nzchar(rv$settings$col_date_for_day)) &&
        (nzchar(rv$settings$col_volume) ||
         (nzchar(rv$settings$col_length) && nzchar(rv$settings$col_width)))) {

      # R20.D12: which options were used, not the user's column names.
      shinyjs::runjs(sprintf(
        "window.trackColumnMapping('mapped', %s, %s, %s);",
        js_string(if (identical(rv$settings$time_method, "from_date")) "date" else "day"),
        js_string(if (identical(rv$settings$volume_method, "calculate")) "calculated" else "column"),
        tolower(as.character(!is.null(rv$settings$col_survival_event) &&
                nzchar(rv$settings$col_survival_event)))
      ))

      # Eagerly cache preprocessing so the first analysis run doesn't stall.
      # rv$processed_data is already NULL here when settings change (cleared
      # by the observeEvent below), so ensure_preprocessed() will re-run.
      if (is.null(rv$processed_data)) {
        tryCatch(ensure_preprocessed(rv), error = function(e) NULL)
      }
    }
  })

  # Invalidate preprocessing cache whenever column mappings change so that
  # stale results from a previous mapping are not silently reused.
  observeEvent(
    # The reference date, date order, formula and height column change the
    # derived Day and Volume too; they used to leave the cache stale, so tabs
    # that read it disagreed with Tumour Growth, which recomputes each run.
    list(input$col_treatment, input$col_id, input$col_day,
         input$col_date_for_day, input$col_volume, input$col_length,
         input$col_width, input$volume_method, input$time_method,
         input$reference_date, input$date_order, input$volume_formula,
         input$col_height, input$col_cage, input$col_dose, input$cage_labels),
    {
      rv$processed_data <- NULL
    },
    ignoreInit = TRUE
  )

  # ---------------------------------------------------------------------------
  # F5: the data check. The whole file as uploaded (before the Subset Filter),
  # prepared with the mapped columns, so each flag names its line in the file.
  # ---------------------------------------------------------------------------
  data_check <- reactive({
    req(isTRUE(rv$data_valid), rv$uploaded_data)
    s <- rv$settings
    d <- rv$uploaded_data
    req(has_col(d, s$col_treatment), has_col(d, s$col_id))
    # F25.1: the file's own lines (blank lines skipped, a workbook's rows, a
    # reshaped animal's row), when reading recorded them.
    fl <- attr(d, "file_lines")
    d$.File_Line <- if (length(fl) == nrow(d)) fl else seq_len(nrow(d)) + 1L
    # As measured: calculate_volume() swaps a width above the length.
    cal <- identical(s$volume_method, "calculate") && has_col(d, s$col_length) &&
      has_col(d, s$col_width)
    if (cal) {
      d$.Length_As_Measured <- d[[s$col_length]]
      d$.Width_As_Measured  <- d[[s$col_width]]
    }
    pu <- tryCatch(suppressWarnings(prepare_upload(list(settings = s, uploaded_data = d))),
                   error = function(e) NULL)
    req(pu, has_col(pu$data, pu$time_col), has_col(pu$data, pu$vol_col))
    opt <- function(col) if (has_col(pu$data, col)) col
    tryCatch(check_study_data(pu$data, time_column = pu$time_col, volume_column = pu$vol_col,
      treatment_column = s$col_treatment, id_column = s$col_id,
      cage_column = opt(s$col_cage), dose_column = opt(s$col_dose),
      weight_column = opt(s$col_weight), event_column = opt(s$col_survival_event),
      length_column = if (cal) ".Length_As_Measured", width_column = if (cal) ".Width_As_Measured",
      row_column = ".File_Line"), error = function(e) NULL)
  })

  output$data_check_ui <- renderUI({
    qc <- data_check()
    req(qc)
    data_check_panel(qc, ns = session$ns)
  })

  output$data_check_flagged <- DT::renderDT({
    qc <- data_check()
    req(qc, nrow(qc$flagged))
    f <- qc$flagged
    names(f)[names(f) == "Row"] <- "Line"
    dt_table(f, rownames = FALSE, filter = "top",
                  options = list(pageLength = 10, scrollX = TRUE))
  })

  output$download_data_check <- downloadHandler(
    filename = "data_check.csv",
    content = function(file) {
      f <- data_check()$flagged
      names(f)[names(f) == "Row"] <- "Line"
      utils::write.csv(f, file, row.names = FALSE)
    })

  # F4: the study report: the data check, then each tab with a result.
  output$download_study_report <- downloadHandler(
    filename = function() paste0("study_report_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".html"),
    content = function(file) {
      qc <- tryCatch(data_check(), error = function(e) NULL)
      data_part <- if (!is.null(qc)) paste0(
        "<section><h1>Data</h1>",
        if (nrow(qc$summary)) report_table(qc$summary[, c("Severity", "Check", "Animals", "Rows", "What")],
                                           "The data check: what was found in the file")
        else "<p>The data check found nothing.</p>", "</section>")
      tabs <- study_report_sections(session$userData$dl_registry %||% list())
      if (!length(tabs)) tabs <- "<section><h1>Analyses</h1><p>No analysis has been run in this session yet.</p></section>"
      report_document(file, "Study report", c(data_part, tabs))
    })

  # Settings preset handlers
  setup_settings_preset(input, output, session, rv, study_defaults)

  # Subset Filter (CODE_REVIEW.md Round 2 F.5)
  setup_subset_filter(input, output, session, rv)

  })
}
