#' Run the mouseExperiment dashboard
#'
#' Launch the interactive dashboard for mouse tumour-growth experiments: data
#' upload, tumour growth, survival, toxicity, dose response, drug synergy and
#' power analysis, with downloadable results. The dashboard's own packages are
#' Suggests; an interactive session offers to install any that are missing.
#'
#' @param host The host IP address to listen on. Default: "127.0.0.1" (localhost)
#' @param port The port number. Default: 3838
#' @return Called for its side effect; runs until the app is stopped.
#'
#' @import shiny
#' @importFrom grDevices dev.off png
#' @importFrom graphics plot.new title
#' @importFrom utils capture.output write.csv
#' @export
#'
#' @examples
#' if (interactive()) {
#'   run_dashboard()
#' }
run_dashboard <- function(host = "127.0.0.1", port = 3838) {

  rlang::check_installed(dashboard_packages(), reason = "to run the dashboard.")

  startup_proxy_reminder(host)

  # R20.D23: uploads were capped at Shiny's default 5 MB without anyone having
  # chosen it. A study CSV of 100,000 rows is about 8 MB. The caller's value
  # comes back when the app stops.
  old_options <- options(shiny.maxRequestSize = 30 * 1024^2)
  on.exit(options(old_options), add = TRUE)

  app <- dashboard_app()

  # Bayesian fits run on one background worker (each fit runs its chains in
  # parallel inside it). See use_background_worker().
  use_background_worker()
  on.exit(future::plan(future::sequential), add = TRUE)

  # R20.D28: only an interactive session opens a browser; the container runs
  # `R -e`, where there is none to open.
  shiny::runApp(app, host = host, port = port, launch.browser = interactive())
}

#' The packages the dashboard needs beyond the analysis functions
#'
#' They are Suggests, so that installing mouseExperiment for its analysis
#' functions does not pull in the Shiny stack; [run_dashboard()] checks them.
#' @keywords internal
#' @noRd
dashboard_packages <- function() {
  c("DT", "shinyjs", "shinyFeedback", "shinycssloaders", "colourpicker", "sortable",
    "logger", "future", "promises", "later", "survminer", "scales", "jsonlite",
    "htmlwidgets")
}

#' The usage-analytics tracker this server asks for
#'
#' The package names no analytics server. A server that records usage with
#' Umami sets `MOUSEEXPERIMENT_ANALYTICS_SRC` to the URL of the tracker script
#' and `MOUSEEXPERIMENT_ANALYTICS_ID` to the website id.
#' `MOUSEEXPERIMENT_ANALYTICS_DOMAINS` (optional, comma-separated host names)
#' limits counting to pages served under those names. Unless the first two are
#' set, as on any local run, the dashboard loads no tracker.
#' @return The tracker's `<script>` tag, or `NULL`.
#' @keywords internal
#' @noRd
dashboard_analytics <- function() {
  setting <- function(name) {
    trimws(Sys.getenv(paste0("MOUSEEXPERIMENT_ANALYTICS_", name)))
  }
  src <- setting("SRC")
  id <- setting("ID")
  domains <- setting("DOMAINS")
  if (!nzchar(src) || !nzchar(id)) return(NULL)
  shiny::tags$script(
    async = NA,
    src = src,
    `data-website-id` = id,
    # R20.D12: count only the names the server lists.
    `data-domains` = if (nzchar(domains)) domains
  )
}

#' Link-preview tags for the hosted dashboard
#'
#' The Open Graph and Twitter tags that let a shared link show a title and an
#' image. They need the dashboard's public address, which the package does not
#' hold: the server gives it in `MOUSEEXPERIMENT_PUBLIC_URL` (for example
#' `https://example.org`). Without it, as on any local run, there are none.
#' @return A `tagList`, or `NULL`.
#' @keywords internal
#' @noRd
dashboard_preview_tags <- function() {
  url <- sub("/+$", "", trimws(Sys.getenv("MOUSEEXPERIMENT_PUBLIC_URL")))
  if (!nzchar(url)) return(NULL)
  image <- paste0(url, "/images/og_preview.png")
  shiny::tagList(
    shiny::tags$meta(property = "og:type",         content = "website"),
    shiny::tags$meta(property = "og:url",          content = paste0(url, "/")),
    shiny::tags$meta(property = "og:title",        content = "mouseExperiment Dashboard"),
    shiny::tags$meta(property = "og:description",  content = "Interactive survival and phenotype analysis for mouse experiment data. Easy data upload, curve fitting, and statistical analysis for preclinical research."),
    shiny::tags$meta(property = "og:image",        content = image),
    shiny::tags$meta(property = "og:image:width",  content = "1200"),
    shiny::tags$meta(property = "og:image:height", content = "630"),
    shiny::tags$meta(name = "twitter:card",        content = "summary_large_image"),
    shiny::tags$meta(name = "twitter:title",       content = "mouseExperiment Dashboard"),
    shiny::tags$meta(name = "twitter:description", content = "Interactive survival and phenotype analysis for mouse experiment data."),
    shiny::tags$meta(name = "twitter:image",       content = image))
}

#' Remind the operator about the reverse proxy's timeouts
#'
#' CODE_REVIEW.md Round 2 E.3: Bayesian fits run for minutes with no traffic
#' on the websocket, and a reverse proxy's default `proxy_read_timeout` (60 s
#' in nginx) kills it mid-fit, which users see as Shiny's disconnect overlay.
#' The proxy's configuration cannot be read from inside the container, so the
#' app logs a reminder at startup.
#'
#' R20.D28: the reminder fired only when `SHINY_PORT` or
#' `SHINY_SERVER_VERSION` was set. The production containers run R directly
#' with neither, so it never fired where it matters. It now fires whenever the
#' app binds a non-local address, which is what it does behind a proxy.
#'
#' @param host The address `run_dashboard()` binds.
#' @return `TRUE` (invisibly) when the reminder was shown.
#' @keywords internal
#' @noRd
startup_proxy_reminder <- function(host) {
  behind_proxy <- !host %in% c("127.0.0.1", "localhost", "::1") ||
    nzchar(Sys.getenv("SHINY_PORT", unset = "")) ||
    nzchar(Sys.getenv("SHINY_SERVER_VERSION", unset = ""))
  if (!behind_proxy) return(invisible(FALSE))
  message(strrep("=", 78))
  message("[startup] Serving on ", host, ", presumably behind a reverse proxy.")
  message("[startup] Bayesian fits can take minutes; verify that the proxy uses")
  message("[startup] proxy_read_timeout >= 3600s (NPM \"Advanced\" tab) AND")
  message("[startup] allow_websocket_upgrade = true. Otherwise long fits drop their")
  message("[startup] websocket and surface as Shiny's disconnect overlay.")
  message(strrep("=", 78))
  invisible(TRUE)
}

#' One background R process for the Bayesian fits
#'
#' CODE_REVIEW.md R20.D62: `future::plan(multisession, workers = 1L)` is not a
#' background worker. future treats a one-worker multisession plan as
#' sequential, so every Bayesian fit ran in the Shiny process itself and froze
#' every session for its 3-12 minutes, while the job registry and its modal
#' behaved as if it ran elsewhere. `workers = I(1)` asks for one real worker
#' (future >= 1.33.2).
#' @keywords internal
#' @noRd
use_background_worker <- function() {
  future::plan(future::multisession, workers = I(1L))
}

#' Build the dashboard app without running it
#'
#' Everything `run_dashboard()` serves: static assets, the UI, the TTL sweeper
#' and the server function. Split out so a test can start a real session with
#' `shiny::testServer(dashboard_app(), ...)`. The full server had no test, and
#' a start-up error in it crashed every session while the page still loaded
#' with HTTP 200.
#'
#' @return A `shiny.appobj`.
#' @keywords internal
#' @noRd
dashboard_app <- function() {
  # Mount static assets from inst/www/ (bundled with package)
  # system.file() returns the installation path during normal use, and the
  # source directory root during devtools::load_all(), so inst/www resolves correctly in both cases.
  www_dir <- system.file("www", package = "mouseExperiment")
  
  if (!nzchar(www_dir) || !dir.exists(www_dir)) {
    stop(
      "Static assets (www/) folder not found in package installation.\n",
      "Expected location: ", system.file(package = "mouseExperiment"), "/www\n",
      "To fix: Reinstall the package to ensure inst/www/ is included:\n",
      "  devtools::install() or R CMD INSTALL ."
    )
  }
  
  shiny::addResourcePath("css",    file.path(www_dir, "css"))
  shiny::addResourcePath("images", file.path(www_dir, "images"))
  shiny::addResourcePath("js",     file.path(www_dir, "js"))

  # JS files are loaded from www/js/ via tags$script(src = ...) in the UI header

  # Cache-bust static assets per release so browsers never serve stale CSS/JS after
  # a deploy. Query strings are ignored by the file server but make the URL unique,
  # forcing a fresh fetch whenever the package version changes.
  asset_ver <- tryCatch(
    as.character(utils::packageVersion("mouseExperiment")),
    error = function(e) as.character(as.integer(Sys.time()))
  )
  v <- function(path) sprintf("%s?v=%s", path, asset_ver)

  ui <- navbarPage(
    # R25.37: the dark-mode switch is a button (the logo was an image the
    # keyboard could not reach), and says whether it is on.
    title = tags$span(id = "nav-brand", "mouseExperiment",
               tags$button(type = "button", id = "dark-mode-toggle",
                           title = "Dark mode", `aria-label` = "Dark mode",
                           `aria-pressed` = "false",
                           tags$img(src = "images/mouse_icon.png", id = "nav-brand-icon",
                                    alt = "")),
               beta_badge()),   # R24.8 (issue #52)
    windowTitle = "mouseExperiment",
    id       = "main_nav",
    position = "fixed-top",
    lang     = "en",   # R25.37
    header = tagList(
      # R25.37: a skip link, and the page's one h1 for screen readers.
      tags$a(class = "skip-link", href = "#main-content", "Skip to the main content"),
      tags$h1(class = "visually-hidden", "mouseExperiment: analysis of mouse tumor studies"),
      shinyjs::useShinyjs(),
      shinyFeedback::useShinyFeedback(),

      tags$head(
        tags$meta(name = "viewport", content = "width=device-width, initial-scale=1"),
        # Link-preview tags, only where the server gives its public address.
        dashboard_preview_tags(),
        tags$link(rel = "stylesheet", href = v("css/custom.css")),
        tags$link(rel = "stylesheet", href = v("css/dark.css")),
        # session-id.js must load first so the mE_session cookie is set
        # before Shiny opens its websocket — see CODE_REVIEW.md F.7.
        tags$script(src = v("js/session-id.js")),
        tags$script(src = v("js/navbar.js")),
        tags$script(src = v("js/sidebar.js")),
        tags$script(src = v("js/darkmode.js")),
        tags$script(src = v("js/overlay.js")),
        tags$script(src = v("js/help-tips.js")),
        tags$script(src = v("js/a11y.js")),
        tags$script(HTML(
          "$(document).ready(function(){",
          "  if(window.innerWidth>768)return;",
          "  var o=$('<div style=\"position:fixed;top:0;left:0;right:0;bottom:0;z-index:99999;",
          "    background:#f5f5f5;color:#333;display:flex;flex-direction:column;",
          "    align-items:center;justify-content:center;text-align:center;",
          "    padding:2rem 1.5rem\">",
          "    <div style=\"font-size:4rem;margin-bottom:1rem\">&#x1F4BB;</div>",
          "    <h2 style=\"font-size:1.4rem;margin-bottom:.75rem\">Desktop Recommended</h2>",
          "    <p style=\"font-size:1rem;line-height:1.5;max-width:360px;",
          "      margin:0 auto 1.5rem;color:#555\">This dashboard requires a larger screen ",
          "      for the best experience. Please visit on a desktop or laptop computer.</p>",
          "    <button id=\"mobile-dismiss\" style=\"padding:.5rem 1.5rem;border:1px solid #999;",
          "      border-radius:4px;background:transparent;color:#555;font-size:.85rem;",
          "      cursor:pointer\">Continue anyway</button></div>');",
          "  $('body').append(o);",
          "  o.on('click','#mobile-dismiss',function(){o.remove();});",
          "});"
        )),
        # Usage analytics only where the server asks for them.
        dashboard_analytics(),
        tags$script(src = v("js/umami-events.js"))
      ),
      # F.7 — resume banner sits above the navbar tabs. Renders nothing
      # when the current sid has no outstanding jobs.
      resume_banner_ui("resume_banner")
    ),

    tabPanel("Data",          dataUploadUI("data")),
    tabPanel("Tumor Growth",  tumorGrowthUI("tg")),
    tabPanel("Survival",           survivalUI("surv")),
    tabPanel("Toxicity",            toxicityUI("tox")),
    tabPanel("Dose Response",       doseResponseUI("dr")),
    tabPanel("Drug Synergy",        synergyUI("syn")),
    # Power Analysis last among the analyses (2026-10-22): it plans the next
    # study, while the others analyse the loaded one.
    tabPanel("Power Analysis",  powerAnalysisUI("pw")),
    # R23.15: every run of the session, to open again or download together.
    tabPanel("Results",         runHistoryUI("history")),
    tabPanel("Help",          helpUI()),
    tabPanel("About",          citationUI())
  )

  # F.7 — start the registry TTL sweeper once per R process. Idempotent
  # so repeat `run_dashboard()` calls (dev reloads) don't stack sweepers.
  start_ttl_sweeper()

  server <- function(input, output, session) {

    # Initialise structured logging (JSON to stdout + in-process buffer)
    setup_logging()   # R20.D25: no in-process buffer
    log_session(session, "start")
    session$onSessionEnded(function() {
      log_session(session, "end")
    })

    rv <- reactiveValues()

    # F.7 — capture the session-identity cookie. Server-authoritative:
    # read from the HTTP Cookie header, never from input$. NULL until
    # the JS that sets the cookie has run, but get_sid_or_none() returns
    # SID_NONE as a sentinel so downstream observers can pattern-match.
    # R20.D3: a session without the cookie gets a local registry key rather than
    # a separate inline path (see make_local_sid()). Resolved into a plain local
    # first: reading rv$session_id here, outside a reactive context, is an error.
    sid <- get_sid_or_none(session)
    if (identical(sid, SID_NONE)) sid <- make_local_sid()
    rv$session_id <- sid
    # Mount the resume banner. on_resume dispatches by job$kind; the
    # per-kind handlers are registered by each Bayesian module in
    # commits 3-4 via register_resume_handler().
    resume_banner_server(
      id         = "resume_banner",
      session_id = reactive(rv$session_id),
      on_resume  = function(job) dispatch_resume(job, session, rv)
    )

    # Startup disclaimer modal — shown once per session
    shiny::showModal(
      shiny::modalDialog(
        title = shiny::tagList(
          shiny::icon("triangle-exclamation"), " Disclaimer", beta_badge()
        ),
        # R24.8 (issue #52)
        shiny::p(
          shiny::strong("mouseExperiment is in beta."), " Its features, defaults and",
          " results may still change between releases, so note the version you used:",
          " it is under About and in every download."
        ),
        shiny::p(
          shiny::strong("mouseExperiment"), " is provided \"as is\" for research purposes only,",
          " without warranty of any kind, express or implied. The authors and contributors",
          " accept no liability for errors, inaccuracies, or any consequences \u2014 including",
          " but not limited to incorrect results, data loss, or decisions made on the basis",
          " of outputs from this software.",
          " All results must be independently validated before use in publications, reports,",
          " regulatory submissions, clinical decisions, or any other application."
        ),
        # R25.7: what happens to uploaded data, and the private alternative.
        shiny::p(
          shiny::strong("Your data."), " An uploaded file stays in your session: it is",
          " not saved on the server, it is not shared with other users, and it goes when",
          " the session ends. For unpublished or confidential studies, run the dashboard on",
          " your own computer instead: install the mouseExperiment R package and run",
          " ", shiny::code("run_dashboard()"), "; nothing then leaves your computer.",
          " Privacy under About gives the detail."
        ),
        # R25.46: what to report, and where. GitHub Issues only (0.40.0; the
        # email address of 0.70.0 was withdrawn in 0.72.0).
        shiny::p(
          shiny::strong("Feedback."), " Tell us what does not work, what is unclear and what",
          " is missing on ",
          shiny::tags$a("GitHub Issues", href = "https://github.com/sciOmics/mouseExperiment/issues",
                        target = "_blank", rel = "noopener"),
          ". Issues are public, so please show a problem with a demo dataset or a few",
          " made-up rows, not with unpublished study data."
        ),
        shiny::p(
          "By clicking ", shiny::strong("I Understand"),
          ", you acknowledge that you have read this disclaimer and accept full responsibility",
          " for validating any results produced by this software."
        ),
        footer = shiny::modalButton("I Understand"),
        easyClose = FALSE
      )
    )

    data_upload_server("data", rv)
    tumor_growth_server("tg", rv)
    survival_server("surv", rv)
    toxicity_server("tox", rv)
    synergy_server("syn", rv)
    power_server("pw", rv)
    dose_response_server("dr", rv)
    run_history_server("history", rv)   # R23.15

    # Guard: redirect away from placeholder tabs if reached via keyboard
    observeEvent(input$main_nav, {
      log_navigation(session, input$main_nav)
      shinyjs::runjs(sprintf("window.trackTabNavigation(%s);", js_string(input$main_nav)))  # R20.D22
    }, ignoreInit = TRUE)

    # Analysis tabs that require data to be uploaded first
    analysis_tabs <- c("Tumor Growth", "Survival", "Toxicity",
                       "Dose Response", "Drug Synergy")

    # Disable all analysis tabs on startup. R25.37: each disabled tab says why.
    no_data <- "Load data on the Data tab first."
    disable_tabs <- function(tabs, why = no_data) {
      shinyjs::runjs(paste(sprintf("window.disableNavTab(%s, %s);", vapply(tabs, js_string, ""),
                                   js_string(why)), collapse = "\n"))
    }
    disable_tabs(analysis_tabs)
    # Power Analysis is always accessible (a priori modes need no data)
    shinyjs::runjs("window.enableNavTab('Power Analysis');")

    # R25.37: the study's arms, so that an arm has one colour on every tab
    # (arm_colors()), also where a tab shows only some of the arms.
    observe({
      set_session_arms(session, rv$uploaded_data, rv$settings$col_treatment,
                       rv$settings$col_dose, rv$settings$control_group)
    })

    # Enable / disable analysis tabs reactively
    observe({
      if (isTRUE(rv$data_valid)) {
        # Always available once data is loaded
        shinyjs::runjs("window.enableNavTab('Tumor Growth');")

        # Survival: only when a censor/event column is mapped
        surv_mapped <- !is.null(rv$settings$col_survival_event) &&
                       nzchar(rv$settings$col_survival_event) &&
                       rv$settings$col_survival_event != "None"
        if (surv_mapped) {
          shinyjs::runjs("window.enableNavTab('Survival');")
        } else {
          disable_tabs("Survival", "Map an event column on the Data tab to use this tab.")
        }

        # Toxicity: only when a weight column is mapped
        wt_mapped <- !is.null(rv$settings$col_weight) &&
                     nzchar(rv$settings$col_weight) &&
                     rv$settings$col_weight != "None"
        if (wt_mapped) {
          shinyjs::runjs("window.enableNavTab('Toxicity');")
        } else {
          disable_tabs("Toxicity", "Map a body weight column on the Data tab to use this tab.")
        }

        # Drug Synergy: available once data is loaded
        shinyjs::runjs("window.enableNavTab('Drug Synergy');")


        # Dose Response: only when a dose column is mapped
        dose_mapped <- !is.null(rv$settings$col_dose) &&
                       nzchar(rv$settings$col_dose) &&
                       rv$settings$col_dose != "None"
        if (dose_mapped) {
          shinyjs::runjs("window.enableNavTab('Dose Response');")
        } else {
          disable_tabs("Dose Response", "Map a dose column on the Data tab to use this tab.")
        }

      } else {
        disable_tabs(analysis_tabs)
      }
    })

    # Navigate to Tumor Growth after data configuration
    observeEvent(rv$proceed_to_analysis, {
      if (isTRUE(rv$proceed_to_analysis))
        updateNavbarPage(session, "main_nav", selected = "Tumor Growth")
      rv$proceed_to_analysis <- FALSE
    })
  }

  shinyApp(ui = ui, server = server)
}
