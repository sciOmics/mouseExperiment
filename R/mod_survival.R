#' Survival Analysis UI
#' @keywords internal
#' @noRd
survivalUI <- function(id) {
  ns <- NS(id)
  fluidPage(
    h2("Survival Analysis",
       tags$small(class = "text-muted", style = "font-size:0.55em; margin-left:0.6em;",
                  "(Time-to-Endpoint)")),


    tags$div(class = "row collapsible-sidebar-row",
      tags$div(class = "col-sm-3 sidebar-panel-col",
        wellPanel(
          h4("Analysis Parameters"),

          # Explanations sit in help_tip() tooltips (26.10.009, as on Tumour
          # Growth); state and caveats stay visible.
          selectInput(ns("surv_model_type"),
            tagList("Statistical Model", help_tip(paste(
              "Cox Proportional Hazards compares each arm's hazard with the control's",
              "(Firth's penalized version when an arm has no events, or when one",
              "arm's events all come before another's). Accelerated",
              "failure time (AFT) reports time ratios, how many times longer an arm",
              "takes to reach the endpoint, and does not assume proportional hazards.",
              "Bayesian Weibull is an AFT model with credible intervals; it runs in",
              "the background and takes seconds to a few minutes."))),
            choices = c(
              "Cox Proportional Hazards" = "frequentist",
              "Accelerated Failure Time (AFT)" = "aft",
              "Bayesian (Weibull/brms)" = "bayes"
            ),
            selected = "frequentist"
          ),

          # R23.11: the AFT model's settings.
          conditionalPanel(ns = ns, "input.surv_model_type == 'aft'",
            selectInput(ns("surv_aft_dist"),
              tagList("Distribution", help_tip(paste(
                "The shape assumed for the times to the endpoint. 'Best by AIC' fits",
                "Weibull, log-normal and log-logistic and uses the one that fits best;",
                "Diagnostics compares them and draws the fit against Kaplan-Meier."))),
              choices = c("Best by AIC" = "auto", "Weibull" = "weibull",
                          "Log-normal" = "lognormal", "Log-logistic" = "loglogistic"),
              selected = "auto")
          ),
          # 0.72.0: Cox has the choice too (it was Bonferroni, with no choice);
          # Holm by default, as on every tab whose comparisons are not from one
          # model (me_default_p_adjust()).
          conditionalPanel(ns = ns, "input.surv_model_type != 'bayes'",
            selectInput(ns("surv_p_adjust"),
              tagList("Multiple-comparison correction", help_tip(paste(
                "Over the comparisons of each arm with the control. Holm never",
                "rejects less than Bonferroni."))),
              choices = c("Holm" = "holm", "Bonferroni" = "bonferroni",
                          "FDR (Benjamini-Hochberg)" = "fdr", "None" = "none"),
              selected = "holm")
          ),

          # The reference is the study's control group (R20-D.H).
          uiOutput(ns("surv_reference_note")),
          uiOutput(ns("surv_design_note")),

          conditionalPanel(ns = ns, "input.surv_model_type == 'bayes'",
            hr(),
            h5(strong("Bayesian Settings")),
            selectInput(ns("surv_bayes_family"), "Survival family",
              choices = c(
                "Weibull"     = "weibull",
                "Log-normal"  = "lognormal"
              ),
              selected = "weibull"
            ),
            selectInput(ns("surv_prior_strength"), "Prior Strength",
              choices = c(
                "Skeptical (recommended)" = "skeptical",
                "Weakly informative"      = "weakly_informative",
                "Informative"             = "informative",
                "Diffuse"                 = "diffuse"
              ),
              selected = "skeptical"
            ),
            numericInput(ns("surv_bayes_chains"), "MCMC chains",
                         value = 4, min = 1, max = 8, step = 1),
            numericInput(ns("surv_bayes_warmup"), "Warmup per chain",
                         value = 1000, min = 200, max = 5000, step = 100),
            numericInput(ns("surv_bayes_iter"), "Post-warmup draws per chain",
                         value = 500, min = 200, max = 5000, step = 100),
            # R23.3: no Stan backend menu; the dashboard fits with rstan.
            # R23.10: the note on compiling and queueing is in Help.
          ),

          hr(),
          h5(strong("Endpoint"), help_tip(paste(
            "The Event/Censor column uses its codes: 1 = endpoint reached, 0 = censored.",
            "Deriving from the volume limit makes the first day an animal's tumour",
            "reaches the limit its event; animals that never reach it are censored at",
            "their last measurement."))),
          uiOutput(ns("surv_endpoint_source_ui")),

          hr(),
          # R20.D13: a "Treat natural death as event" checkbox sat here and
          # nothing read it. It works now, and appears only when a
          # removal-reason column says which animals died (R20-D.H);
          # otherwise the tab states what it assumes.
          uiOutput(ns("surv_death_option_ui")),
          uiOutput(ns("surv_event_assumption")),

          br(),
          actionButton(ns("run_surv_analysis"),
                      "Run Analysis",
                      class = "btn-lg btn-primary btn-block"),

          uiOutput(ns("surv_status_msg"))
        )
      ),
      
      tags$div(class = "col-sm-9 main-panel-col",
        tags$button(
          class = "btn btn-default btn-xs sidebar-toggle-btn",
          type  = "button",
          title = "Toggle options panel",
          tags$i(class = "fa fa-chevron-left fa-fw"), " Collapse"
        ),
        uiOutput(ns("stale_banner")),   # R25.35
        tabsetPanel(
          id = ns("surv_results_tabs"),

          tabPanel("Info",
            fluidRow(
              column(10, offset = 1,
                br(),

                # ── Note on "survival" semantics ────────────────────────────
                div(class = "alert alert-warning",
                    style = "font-size:0.88em; margin-bottom:12px; padding:10px 14px;",
                  icon("triangle-exclamation"), " ",
                  strong("Note on \u2018survival\u2019 in mouse tumour experiments: "),
                  "Most IACUC protocols require euthanasia once tumour volume exceeds a set limit ",
                  "(e.g.\u202f2000\u202fmm\u00b3). The recorded endpoint is therefore ",
                  strong("time until tumour volume threshold"),
                  ", not true death. This is mathematically identical to survival analysis, but results ",
                  "should be labelled as \u2018Time-to-Endpoint\u2019 or \u2018Time-to-Tumour-Volume-Threshold\u2019 ",
                  "rather than \u2018survival\u2019 in publications.",
                  tags$br(),
                  tags$span(style = "color:#555; font-size:0.95em;",
                    "Occasionally a mouse dies before reaching the volume limit. ",
                    "Competing-risks models (e.g.\u202fFine\u2013Gray) are the rigorous solution, but they require ",
                    "large per-group sample sizes rarely achievable in mouse experiments. ",
                    "The recommended pragmatic approach is to treat any death as an event (\u2018endpoint reached\u2019), ",
                    "because the animal did not survive the study regardless of cause. ",
                    "Map a removal-reason column on Data Upload and the sidebar offers exactly that. ",
                    "Without one, with an Event/Censor column events are exactly the rows coded 1, so code such ",
                    "deaths 1 to follow this approach; when events are derived from a volume threshold, only a ",
                    "tumour reaching the limit is an event and other removals are censored. The sidebar says ",
                    "which applies."
                  )
                ),

                # ── Overview ────────────────────────────────────────────────
                div(class = "panel panel-default",
                  div(class = "panel-heading", h4(class = "panel-title", "Overview")),
                  div(class = "panel-body",
                    p("The Survival tab fits Kaplan\u2013Meier (KM) survival curves and a Cox proportional hazards model to time-to-endpoint data. In mouse tumor experiments the 'endpoint' is typically the day a tumor exceeds the IACUC volume limit, not true animal death."),
                    p("Three outputs are produced:"),
                    tags$ul(
                      tags$li(strong("Kaplan\u2013Meier curves"), ", with the log-rank test across all arms (not adjusted for multiple comparisons)."),
                      tags$li(strong("Cox proportional hazards model"), " reporting hazard ratios (HR) per group relative to the reference."),
                      tags$li(strong("Risk table"), " showing animals at risk, events, and KM estimates at each event time.")
                    )
                  )
                ),

                # ── KM ───────────────────────────────────────────────────────
                div(class = "panel panel-default",
                  div(class = "panel-heading",
                    h4(class = "panel-title", tags$span(class = "label label-info", "Kaplan\u2013Meier Estimator"))),
                  div(class = "panel-body",
                    p("The KM estimator computes a non-parametric step-function survival probability S(t) = P(T > t) from event times. Each downward step corresponds to one or more events on that day."),
                    tags$dl(class = "dl-horizontal",
                      tags$dt("Log-rank test"),
                      tags$dd("Tests whether the survival curves of two or more groups are the same. The plot shows the test across all arms at once, unadjusted. The comparisons of each arm with the reference are in Model Results: Cox (or Firth) p-values, adjusted for the number of comparisons; when the Cox model cannot be fitted, they come from pairwise log-rank tests."),
                      tags$dt("Median survival"),
                      tags$dd("Day by which 50 % of animals reached the endpoint. 'Not reached' if fewer than half had events before study end."),
                      tags$dt("Censoring"),
                      tags$dd("Animals that never reach the endpoint contribute their last observation day as a censored time. This correctly uses partial information rather than excluding them.")
                    ),
                    p(tags$small(class = "text-muted",
                      "When an arm has no events, or one arm's events all come before another's, the hazard ratio is estimated with Firth's correction, which stays finite. ",
                      "If that fit fails, the comparisons come from pairwise log-rank tests."
                    ))
                  )
                ),

                # ── Cox ───────────────────────────────────────────────────────
                div(class = "panel panel-default",
                  div(class = "panel-heading",
                    h4(class = "panel-title", tags$span(class = "label label-warning", "Cox Proportional Hazards Model"))),
                  div(class = "panel-body",
                    p("The Cox model estimates the hazard ratio (HR) for each treatment group relative to the reference:"),
                    tags$blockquote(tags$code("h(t) = h\u2080(t) \u00d7 exp(\u03b2\u2081 \u00d7 Treatment)")),
                    tags$dl(class = "dl-horizontal",
                      tags$dt("HR < 1"),
                      tags$dd("Lower hazard than reference \u2014 animals reach the endpoint more slowly (better outcome)."),
                      tags$dt("HR = 1"),
                      tags$dd("Identical hazard to reference."),
                      tags$dt("HR > 1"),
                      tags$dd("Higher hazard than reference \u2014 animals reach the endpoint faster (worse outcome).")
                    ),
                    p(strong("Firth's bias-reduced estimation"), " is applied automatically when any group has zero events, or when one group's events all come before another's (a monotone likelihood). Standard Cox partial likelihood produces infinite coefficient estimates in these cases; Firth's penalization keeps them finite."),
                    p(tags$small(class = "text-muted",
                      "The proportional hazards assumption requires that the HR is constant over time. ",
                      "Crossing KM curves indicate a time-varying HR, which violates this assumption \u2014 interpret Cox results with caution in that case."
                    ))
                  )
                ),

                # ── Endpoint ─────────────────────────────────────────────────
                div(class = "panel panel-default",
                  div(class = "panel-heading", h4(class = "panel-title", "Endpoint Configuration")),
                  div(class = "panel-body",
                    tags$dl(class = "dl-horizontal",
                      tags$dt("Mapped censor column"),
                      tags$dd("When an Event/Censor column is mapped in Data Upload (0 = censored, 1 = event), it is used directly."),
                      tags$dt("No censor column"),
                      tags$dd("Without a mapped Event/Censor column, choose 'Derive from tumour volume threshold' as the event source. An animal's disappearance is not treated as an event by itself."),
                      tags$dt("Volume threshold"),
                      tags$dd("Optionally generate an event indicator by flagging animals whose tumor volume exceeds a specified threshold at any timepoint."),
                      tags$dt("Natural death"),
                      tags$dd("With a removal-reason column mapped on Data Upload, the sidebar offers to count deaths from other causes as events (recommended): an animal whose reason is marked 'Death or moribund' under Study Design is an event at its last measurement, with either event source. Without one, or with the box unticked: Event/Censor column, an animal that died of other causes is an event only if its row is coded 1; volume threshold, it is censored at its last measurement, which assumes its later risk was like that of the animals still on study; if such deaths are treatment-related, this favours the treatment."),
                      tags$dt("Event time"),
                      tags$dd("The first day an animal's row is flagged 1 (or its tumour reaches the limit). An animal whose every row is flagged has an animal-level status, and its last day is used. Animals are identified by treatment, ID and cage, so an ear tag reused in another arm is a different animal.")
                    )
                  )
                ),

                br()
              )
            )
          ),

          tabPanel("Summary",
            tab_info(strong("Time-to-Endpoint summary: "), "Per-group event counts, total subjects, event rate, and median time-to-endpoint (the day by which 50\u202f% of animals reached the endpoint \u2014 typically tumour volume exceeding the IACUC limit). \u2018Not reached\u2019 means fewer than half the group experienced an event by study end."),
            shinycssloaders::withSpinner(
              verbatimTextOutput(ns("surv_summary"))
            )
          ),
          
          tabPanel("Model Results",
            # R23.11: what the AFT table shows.
            conditionalPanel(ns = ns, "input.surv_model_type == 'aft'",
              tab_info(
                strong("Accelerated failure time model. "),
                "Each arm's time to the endpoint compared with the reference's, as a ",
                strong("time ratio"), ": 1.8 means the arm's animals take 1.8 times as long to reach ",
                "the endpoint, 0.5 half as long. It does not assume proportional hazards; it assumes ",
                "a distribution for the times (Diagnostics compares them).",
                tags$ul(
                  tags$li(strong("Time_Ratio"), " \u2014 with its 95 % confidence interval (Lower / Upper 95% CI)."),
                  tags$li(strong("P_Value / P_Adjusted"), " \u2014 test that the time ratio is 1, ",
                          "with a small-sample t reference (events \u2212 arms degrees of freedom), ",
                          "then corrected over the arms compared with the reference."),
                  tags$li(strong("Median_Predicted"), " \u2014 the arm's median time to the endpoint from the model."),
                  tags$li(strong("Note"), " \u2014 an arm in which no animal reached the endpoint has no ",
                          "finite time ratio: every time is censored.")
                )
              )
            ),
            conditionalPanel(ns = ns, "input.surv_model_type != 'aft'",
            tab_info(
              strong("Cox proportional hazards model. "),
              "Hazard Ratios (HR) are computed relative to the reference group. Firth\u2019s bias-reduced method is applied automatically when a group has zero events, or when one group\u2019s events all come before another\u2019s.",
              tags$ul(
                tags$li(strong("Group"), " \u2014 treatment group name."),
                tags$li(strong("HR"), " \u2014 Hazard Ratio: the instantaneous risk of the event in this group relative to the reference. HR\u202f<\u202f1 means lower hazard (better survival); HR\u202f>\u202f1 means higher hazard."),
                tags$li(strong("Lower / Upper 95% CI"), " \u2014 95\u202f% confidence interval for the HR, not adjusted for multiple comparisons. It can exclude 1.0 while the adjusted P_Value is above 0.05; judge significance by P_Value."),
                tags$li(strong("P_Value"), " \u2014 p-value for the comparison with the reference, adjusted for the number of comparisons (P_Adjust_Method; unadjusted in P_Value_Unadjusted)."),
                tags$li(strong("P_Method"), " \u2014 shown when whole cages were randomised (Study Design on Data Upload): the p-value comes from a cage-level permutation log-rank, and the hazard ratio has no interval."),
                tags$li(strong("Events"), " \u2014 number of animals that reached the endpoint (tumour volume exceeded the IACUC threshold, or died before reaching it if natural death is treated as an event)."),
                tags$li(strong("Total"), " \u2014 total number of animals in the group."),
                tags$li(strong("Event_Rate"), " \u2014 Events \u00f7 Total. Values close to 1.0 mean most animals reached the endpoint."),
                tags$li(strong("Median_Survival"), " \u2014 day by which 50\u202f% of the group reached the endpoint. \u2018Not reached\u2019 if fewer than half had events by study end."),
                tags$li(strong("Note"), " \u2014 flags the reference group row.")
              )
            )
            ),
            div(class = "text-right", style = "margin-bottom: 6px;",
              downloadButton(ns("download_surv_cox"), "Download Results")
            ),
            # C-index (mE v0.4.5 E.2) + Cox PH check summary (mE v0.4.5 A.1)
            uiOutput(ns("surv_model_quality_panel")),
            shinycssloaders::withSpinner(
              verbatimTextOutput(ns("surv_cox_summary"))
            ),
            shinycssloaders::withSpinner(
              DT::DTOutput(ns("surv_cox_table"))
            )
          ),

          tabPanel("Risk Table",
            tab_info(
              strong("Numbers at risk table: "), "one row per group per event time point, summarising what happened to the cohort at that moment.",
              tags$ul(
                tags$li(strong("Group"), " \u2014 treatment group name."),
                tags$li(strong("Time"), " \u2014 the day on which one or more events occurred."),
                tags$li(strong("N_Risk"), " \u2014 number of animals still alive and uncensored at the start of this time interval."),
                tags$li(strong("N_Events"), " \u2014 number of animals that experienced the endpoint at exactly this time."),
                tags$li(strong("N_Censored"), " \u2014 number of animals whose last observation was at this time without reaching the endpoint (e.g. still within tumour volume limit at study end, or removed from study)."),
                tags$li(strong("Survival"), " \u2014 Kaplan\u2013Meier estimated survival probability at this time point (1.0\u202f=\u202f100\u202f% surviving).")
              ),
              "N_Risk decreases over time as events and censoring accumulate; a rapid drop indicates many events in a short window."
            ),
            div(class = "text-right", style = "margin-bottom: 6px;",
              downloadButton(ns("download_surv_risk_table"), "Download Table")
            ),
            shinycssloaders::withSpinner(
              DT::DTOutput(ns("surv_risk_table"))
            )
          ),
          tabPanel("Plots",
            fluidRow(
              column(3,
                wellPanel(
                  selectInput(ns("surv_plot_selector"), "Select Plot",
                    choices = c(
                      "Kaplan-Meier Curve"       = "km",
                      "Forest Plot (hazard or time ratios)" = "forest",
                      "Posterior Distributions (Bayesian)" = "posterior"
                    )
                  ),
                  ctrl_section("surv-groups", "sort", "Groups",
                    conditionalPanel(ns = ns,"input.surv_plot_selector == 'km'",
                      uiOutput(ns("surv_group_order_color_ui"))
                    ),
                    conditionalPanel(ns = ns,"input.surv_plot_selector == 'forest'",
                      tags$p(class = "text-muted", style = "font-size:12px; margin:4px 0;",
                             "Group colours are mapped automatically from the analysis groups.")
                    )
                  ),
                  ctrl_section("surv-elements", "layer-group", "Elements",
                    conditionalPanel(ns = ns,"input.surv_plot_selector == 'km'",
                      checkboxInput(ns("surv_opt_conf_int"),
                                    tagList("Show confidence interval",
                                            help_tip("Displays 95% confidence bands around the Kaplan-Meier survival curves.")),
                                    value = FALSE),
                      checkboxInput(ns("surv_opt_risk_table"),
                                    tagList("Show risk table on plot",
                                            help_tip("Number of subjects still at risk at each timepoint, displayed beneath the KM curve.")),
                                    value = TRUE),
                      numericInput(ns("surv_km_xstart"),
                                   "X-axis start (Day)",
                                   value = 0, min = 0, step = 1)
                    ),
                    # R23.12: the posterior's options.
                    conditionalPanel(ns = ns, "input.surv_plot_selector == 'posterior'",
                      checkboxInput(ns("surv_opt_post_prior"),
                                    tagList("Show the prior", help_tip(paste(
                                      "Overlays each coefficient's prior, over the posterior's range.",
                                      "A weak prior shows as a nearly flat line."))),
                                    value = FALSE),
                      numericInput(ns("surv_opt_post_hdi"), "Highest-density interval (%)",
                                   value = 95, min = 50, max = 99.9, step = 1)
                    ),
                    conditionalPanel(ns = ns,"input.surv_plot_selector == 'forest'",
                      colourpicker::colourInput(ns("surv_forest_pt_color"),
                                               "Point colour", value = "steelblue"),
                      h6("Annotation"),
                      checkboxInput(ns("surv_forest_show_hr"), "Show HR",      value = TRUE),
                      checkboxInput(ns("surv_forest_show_ci"), "Show 95% CI",  value = TRUE),
                      checkboxInput(ns("surv_forest_show_p"),  "Show p-value", value = TRUE)
                    ),
                    selectInput(ns("surv_opt_legend_pos"), "Legend position",
                      choices = c("None"   = "none",
                                  "Top"    = "top",    "Bottom" = "bottom",
                                  "Left"   = "left",   "Right"  = "right",
                                  "In plot \u2013 top left"     = "inplot_tl",
                                  "In plot \u2013 top right"    = "inplot_tr",
                                  "In plot \u2013 bottom left"  = "inplot_bl",
                                  "In plot \u2013 bottom right" = "inplot_br"),
                      # R25.34: below, where long arm names do not squeeze the curves.
                      selected = "bottom"
                    ),
                    textInput(ns("surv_plot_title"), "Title",
                              placeholder = "Leave blank for default"),
                    selectInput(ns("surv_plot_title_align"), "Title alignment",
                      choices = c("Left" = "left", "Center" = "center", "Right" = "right"),
                      selected = "center"),
                    textInput(ns("surv_plot_subtitle"), "Subtitle",
                              placeholder = "Optional subtitle"),
                    textInput(ns("surv_plot_xaxis_label"), "X-axis label",
                              placeholder = "Leave blank for default"),
                    textInput(ns("surv_plot_yaxis_label"), "Y-axis label",
                              placeholder = "Leave blank for default"),
                    textInput(ns("surv_plot_legend_label"), "Legend label",
                              placeholder = "Leave blank for default")
                  ),
                  ctrl_section("surv-scaling", "expand", "Scaling",
                    sliderInput(ns("surv_opt_text_size"), "Text size (pt)",
                                min = 10, max = 24, value = 16, step = 1),
                    conditionalPanel(ns = ns, "input.surv_plot_selector == 'km'",
                      y_range_inputs(ns, "surv_ylim_km"))   # R24.6
                  ),
                  ctrl_section("surv-export", "arrows-alt", "Plot Size / Export",
                    fluidRow(
                      column(6, numericInput(ns("surv_plot_width"),  "Width (px)",  800, min = 200, max = 5000, step = 50)),
                      column(6, numericInput(ns("surv_plot_height"), "Height (px)", 600, min = 200, max = 5000, step = 50))
                    ),
                    numericInput(ns("surv_plot_dpi"), "Resolution (DPI)", 100, min = 72, max = 600, step = 10),
                    tags$div(style = "margin-top: 10px;", uiOutput(ns("surv_download_plot_btn")))
                  )
                )
              ),
              column(9,
                conditionalPanel(ns = ns,"input.surv_plot_selector == 'km'",
                  h4("Kaplan-Meier Survival Curves"),
                  shinycssloaders::withSpinner(
                    plotOutput(ns("surv_plot_km"), width = "auto", height = "auto")
                  )
                ),
                conditionalPanel(ns = ns,"input.surv_plot_selector == 'forest'",
                  h4("Forest Plot"),
                  shinycssloaders::withSpinner(
                    plotOutput(ns("surv_forest_plot"), width = "auto", height = "auto")
                  )
                ),
                conditionalPanel(ns = ns,"input.surv_plot_selector == 'posterior'",
                  h4("Posterior Distributions"),
                  shinycssloaders::withSpinner(
                    plotOutput(ns("surv_plot_posterior"), width = "auto", height = "auto")
                  )
                )
              )
            )
          ),

          tabPanel("Diagnostics",
            tab_info(
              strong("Model-fit diagnostics. "),
              "Cox PH: proportional-hazards assumption check (Schoenfeld). ",
              "AFT: the distributions compared, and the fit against Kaplan-Meier. ",
              "Bayesian (brms): MCMC convergence + posterior diagnostics. ",
              "The view switches based on the selected Statistical Model."
            ),
            # ── Freq diagnostics (Cox PH) ──────────────────────────────────
            conditionalPanel(ns = ns,
                            "input.surv_model_type == 'frequentist'",
            tab_info(
              strong("Cox proportional-hazards assumption check via Schoenfeld residuals (cox.zph). "),
              "The Cox model assumes the hazard ratio is constant over time. A small global p-value indicates the assumption is violated and the reported HRs / CIs may be misleading (a treatment whose effect accelerates or attenuates over time gives inconsistent HRs depending on when you look).",
              tags$ul(
                tags$li(strong("chisq"), " \u2014 Schoenfeld-residual test statistic per covariate, plus a GLOBAL row."),
                tags$li(strong("df"), " \u2014 degrees of freedom for the test."),
                tags$li(strong("p"), " \u2014 p-value. < 0.05 in the GLOBAL row means the PH assumption is rejected at the 5 % level. A larger p is no evidence against it, not evidence for it: with few events the test has little power.")
              ),
              em("Only available for the standard Cox path. NA for Firth (coxphf) and log-rank fallbacks.")
            ),
            uiOutput(ns("surv_ph_test_banner")),
            shinycssloaders::withSpinner(
              DT::DTOutput(ns("surv_ph_test_table"))
            ),
            hr(),
            h4("Schoenfeld residuals plot"),
            tab_info(
              strong("How to read this plot. "),
              "Each panel shows the smoothed Schoenfeld residuals for one ",
              "covariate against transformed survival time. ",
              strong("Flat horizontal smoother around 0 (within the shaded CI band)"),
              " = no sign of a time-varying effect for that term. ",
              strong("Monotonic trend"),
              " = the hazard ratio drifts over time (treatment effect ",
              "strengthens or weakens). ",
              strong("Sinusoidal / non-monotonic shape"),
              " = a more complex time-varying effect \u2014 usually means a ",
              "Cox model with a time-varying coefficient (or a parametric ",
              "AFT) fits better. The dashed line at zero is the null."
            ),
            shinycssloaders::withSpinner(
              plotOutput(ns("surv_schoenfeld_plot"), height = "500px")
            )
            ),  # /freq conditionalPanel
            # ── AFT (R23.11) ───────────────────────────────────────────────
            conditionalPanel(ns = ns, "input.surv_model_type == 'aft'",
              h4("The distributions compared"),
              tab_info(
                "Each distribution's fit to the data, by AIC (lower is better; a difference under ",
                "about 2 is not a real difference). 'Used' marks the one the results come from."
              ),
              DT::DTOutput(ns("surv_aft_dist_table")),
              hr(),
              h4("Fit against Kaplan-Meier"),
              plot_help(
                "Each arm's Kaplan-Meier curve (steps) with the AFT model's fitted curve (dashed). ",
                strong("The dashed curves follow the steps: "), "the distribution fits. ",
                strong("They part systematically: "), "try another distribution, or the Cox model."),
              shinycssloaders::withSpinner(plotOutput(ns("surv_aft_fit_plot"), height = "450px"))
            ),
            # ── Bayes MCMC diagnostics ─────────────────────────────────────
            conditionalPanel(ns = ns,
                            "input.surv_model_type == 'bayes'",
              tab_info(
                strong("MCMC convergence diagnostics"),
                " for all fixed-effect parameters. All chains should have ",
                "converged (R\u0302 \u2248 1.00) and have sufficient effective ",
                "samples before interpreting results.",
                tags$ul(
                  tags$li(strong("Rhat"), " \u2014 potential scale-reduction factor; values > 1.01 indicate non-convergence."),
                  tags$li(strong("Bulk_ESS"), " \u2014 bulk effective sample size, over all chains; aim for 400 or more (ESS_Adequate)."),
                  tags$li(strong("Tail_ESS"), " \u2014 tail ESS; important for credible interval accuracy."),
                  tags$li(strong("Converged"), " \u2014 TRUE when R\u0302 \u2264 1.01. The table lists the fixed effects, the group-level SDs (such as the cage SD) and the shape, so each is checked.")
                ),
                em("If Rhat > 1.01, try increasing iterations or chains before reporting results.")
              ),
              uiOutput(ns("surv_bayes_diagnostics")),
              bayes_diagnostics_help(),   # R23.6
              shinycssloaders::withSpinner(DT::DTOutput(ns("surv_mcmc_diag_table"))),
              br(),
              h5(strong("Influential observations (Pareto-k > 0.7)")),
              # R23.6: the rows now name the animal and the measurement.
              em(class = "text-muted",
                 "Measurements that move the fit too much for the leave-one-out estimate, with their animal. ",
                 "Check them against the raw data; 'What these diagnostics mean' above explains Pareto-k."),
              shinycssloaders::withSpinner(DT::DTOutput(ns("surv_bayes_influential"))),
              br(),
              # R23.5: was its own "Posterior Check" tab.
              h5(strong("Posterior predictive check")),
              plot_help(
                "The model simulates new datasets from the posterior and overlays their densities ",
                "(y_rep) on the observed survival times (y). ",
                strong("The observed density inside the simulated envelope: "), "the model reproduces the data. ",
                strong("Outside it: "), "consider the other likelihood family."),
              div(class = "text-right", style = "margin-bottom: 6px;",
                downloadButton(ns("download_surv_pp_check"), "Download Plot")
              ),
              shinycssloaders::withSpinner(
                plotOutput(ns("surv_pp_check_plot"), height = "450px")),
              br(),
              h5(strong("MCMC trace plots")),
              plot_help(
                "Each line is one chain's draws of a parameter, after warmup. Converged chains ",
                "overlap and look like stationary noise around one level (a \u2018fuzzy ",
                "caterpillar\u2019). ", strong("A drift, a trend, or a chain at a different level: "),
                "the chains have not converged and the estimates are unreliable; run more warmup ",
                "iterations or simplify the model."),
              shinycssloaders::withSpinner(
                plotOutput(ns("surv_mcmc_trace_plot"), height = "500px"))
            )
          ),

          # R20-D.Y: choose which results go into one ZIP.
          tabPanel(
            title = tags$span(icon("file-zipper"), " Download Results"),
            value = "__download_results__",
            wellPanel(download_results_ui(ns, "surv"))
          )
        )
      )
    )
  )
}

#' Survival Analysis Server Logic
#' @keywords internal
#' @noRd
survival_server <- function(id, rv) {
  moduleServer(id, function(input, output, session) {

    # R25.35: a banner when the settings have changed since the results ran.
    watch_stale_results(input, output, rv, "surv_results", "run_surv_analysis",
                        sidebar_input_ids(survivalUI(id), id))

  
  # D.7: this was an unconditional `rv$surv_results <- NULL`. `rv` is created empty
  # in app.R and each module mounts once, so the assignment never cleared anything
  # in production -- but it wiped the slot at module init, which made these five
  # modules impossible to drive through testServer() with a pre-populated result.
  # That is why I.2 stayed open across four rounds: every attempt to assert render
  # behaviour got the "run an analysis first" placeholder back. Removed; the slot
  # reads NULL until an analysis writes it either way.
  rv$surv_running <- FALSE

  ordered_surv_grps <- reactive(
    get_ordered_groups(input, "surv", rv$surv_plot_groups)
  )

  observe({
    toggle_downloads(
      session,
      c("download_surv_cox", "download_surv_risk_table"),
      enabled = !is.null(rv$surv_results) && !isTRUE(rv$surv_results$error)
    )
  })

  # The reference is the study's control group in this tab's labels
  # ("Treatment Dose" when a dose column is mapped).
  surv_ref <- reactive({
    req(rv$uploaded_data, rv$data_valid)
    study_reference(rv, analysis_group_labels(rv))
  })

  output$surv_reference_note <- renderUI({
    reference_note(rv, tryCatch(surv_ref(), error = function(e) NULL))
  })

  output$surv_design_note <- renderUI({
    unit <- rv$settings$randomisation_unit %||% "mouse"
    if (identical(unit, "cage")) {
      tags$p(style = "font-size:12px;", "Unit of randomisation: ", strong("whole cages"),
             " (Study Design on Data Upload).", help_tip(paste(
               "Each arm is compared with the reference by moving whole cages between",
               "them (a cage-level permutation log-rank). With 2 cages per arm no",
               "p-value can fall below 1/3, and with 3 below 0.1.")))
    } else {
      tags$p(style = "font-size:12px;", "Unit of randomisation: ",
             strong("individual animals"), " (Study Design on Data Upload).")
    }
  })

  output$surv_death_option_ui <- renderUI({
    spec <- removal_reason_spec(rv)
    if (is.null(spec)) return(NULL)
    deaths <- reasons_in(spec, "death")
    tagList(
      checkboxInput(session$ns("surv_death_as_event"),
                    "Count deaths from other causes as events (recommended)",
                    value = isolate(input$surv_death_as_event) %||% TRUE),
      tags$p(tags$small(class = "text-muted",
        "Deaths are the removal reasons marked 'Death or moribund' under Study ",
        "Design on Data Upload: ",
        if (length(deaths)) paste(sQuote(deaths, FALSE), collapse = ", ")
        else "none at present", "."))
    )
  })

  output$surv_event_assumption <- renderUI({
    src <- input$surv_event_source %||% "column"
    spec <- removal_reason_spec(rv)
    deaths_counted <- !is.null(spec) && isTRUE(input$surv_death_as_event)
    div(class = "alert alert-info", style = "font-size:0.85em; padding:8px;",
      icon("circle-info"), " ",
      if (deaths_counted) {
        tagList(strong("Deaths from other causes are events. "),
          if (identical(src, "volume"))
            "A tumour reaching the volume limit is an event, and so is an animal whose removal reason is a death, at its last measurement. Other removals are censored."
          else
            "Events are the rows coded 1, and any animal whose removal reason is a death, whatever the Event/Censor column says.")
      } else if (identical(src, "volume")) {
        tagList(strong("Deaths from other causes are censored. "),
          "Only a tumour reaching the volume limit is an event; an animal that ",
          "leaves the study for another reason is censored at its last ",
          "measurement. If such removals are treatment-related, this favours ",
          "the treatment.",
          if (is.null(spec)) " Map a removal-reason column on Data Upload to count deaths as events.")
      } else {
        tagList(strong("Events are the rows coded 1. "),
          "An animal that died of other causes counts as an event only if the ",
          "Event/Censor column codes it 1.",
          if (is.null(spec)) " Map a removal-reason column on Data Upload to count deaths as events.")
      })
  })

  # Endpoint source UI: always shows both options; warns inline if volume column not configured
  output$surv_endpoint_source_ui <- renderUI({
    has_vol <- nzchar(rv$settings$col_volume %||% "") ||
               (isTRUE(rv$settings$volume_method == "calculate") &&
                nzchar(rv$settings$col_length %||% "") &&
                nzchar(rv$settings$col_width  %||% ""))
    tagList(
      radioButtons(session$ns("surv_event_source"), NULL,
        choices = c(
          "Use Event/Censor column"             = "column",
          "Derive from tumour volume threshold" = "volume"
        ),
        selected = isolate(input$surv_event_source) %||% "column"
      ),
      conditionalPanel(ns = session$ns, "input.surv_event_source == 'volume'",
        if (!has_vol)
          div(class = "alert alert-warning", style = "font-size:0.85em; padding:6px 10px; margin-bottom:6px;",
            icon("triangle-exclamation"), " ",
            "No Tumour Volume column is configured. Go to ",
            strong("Data Upload"), " and map the Volume column, then return here."
          ),
        numericInput(session$ns("surv_vol_threshold"),
                     paste0("IACUC volume limit (", volume_unit_label(rv), ")"),
                     value = isolate(input$surv_vol_threshold) %||%
                       if (identical(rv$settings$volume_units, "cm3")) 2 else 2000,
                     min = 0, step = if (identical(rv$settings$volume_units, "cm3")) 0.05 else 50)
      )
    )
  })

  # Run survival analysis
  observeEvent(input$run_surv_analysis, {
    req(rv$uploaded_data, rv$data_valid)

    event_src <- input$surv_event_source %||% "column"

    # Validate that required columns are configured from data upload
    if (rv$settings$col_treatment == "" || rv$settings$col_treatment == "-- Select a reference group --") {
      output$surv_status_msg <- renderUI({
        status_alert("Error: Please select a Treatment Group on the Data Upload tab", "danger")
      })
      shinyjs::runjs("window.trackError('validation', 'Treatment column not selected', 'survival');")
      return()
    }

    if (event_src == "column") {
      if (is.null(rv$settings$col_survival_event) || rv$settings$col_survival_event == "" || rv$settings$col_survival_event == "None") {
        output$surv_status_msg <- renderUI({
          status_alert("Error: Please select an Event/Censor Status column in Data Upload, or switch to \u2018Derive from tumour volume threshold\u2019.", "danger")
        })
        shinyjs::runjs("window.trackError('validation', 'Survival event column not selected', 'survival');")
        return()
      }
    } else {
      has_vol_surv <- nzchar(rv$settings$col_volume %||% "") ||
                      (isTRUE(rv$settings$volume_method == "calculate") &&
                       nzchar(rv$settings$col_length %||% "") &&
                       nzchar(rv$settings$col_width  %||% ""))
      if (!has_vol_surv) {
        output$surv_status_msg <- renderUI({
          status_alert("Error: No Tumour Volume column configured. Configure it in Data Upload or switch to \u2018Use Event/Censor column\u2019.", "danger")
        })
        return()
      }
    }
    
    ref_group <- surv_ref()
    if (is.null(ref_group) || !nzchar(ref_group)) {
      output$surv_status_msg <- renderUI(status_alert(paste(
        "Error: no reference group. Choose the control group under Study",
        "Design on Data Upload."), "danger"))
      return()
    }
    if (!nzchar(rv$settings$col_id %||% "")) {
      output$surv_status_msg <- renderUI(status_alert(paste(
        "Error: map the Mouse/Subject ID column on Data Upload; survival",
        "needs one record per animal."), "danger"))
      return()
    }

    # Track analysis start (no study strings: R20.D12)
    shinyjs::runjs("window.trackAnalysisStart('survival', 'cox', 'study_control');")
    
    rv$surv_running <- TRUE
    output$surv_status_msg <- renderUI({
      status_alert("Running survival analysis...", "info")
    })
    
    # Prepare data — reuse canonical preprocessing if available.
    # R20.D4: every other module wraps this; unwrapped, a date error reached
    # the user as a raw message and left the run flag set.
    pp <- tryCatch(ensure_preprocessed(rv), error = function(e) {
      log_caught_error("survival", "preprocessing", e)
      output$surv_status_msg <- renderUI({
        status_alert(paste0("Preprocessing failed: ", conditionMessage(e)), "danger")
      })
      rv$surv_running <- FALSE
      NULL
    })
    if (is.null(pp)) return()
    if (!is.null(pp$date_fmt_warning)) {
      showNotification(pp$date_fmt_warning, type = "warning", duration = 8)
    }
    data <- pp$data

    # Resolve dose column from UI input directly — do NOT use rv$dose_col which
    # is only set after TG analysis runs. rv$settings$col_dose always reflects the
    # current column mapping regardless of analysis order.
    dose_col_surv <- if (!is.null(rv$settings$col_dose) && nzchar(rv$settings$col_dose) &&
                         rv$settings$col_dose != "None") rv$settings$col_dose else NULL

    # When a dose column is mapped, each treatment-dose combination is its own
    # arm, labelled "Treatment Dose" (label_arms(), exported in R20-AB).
    has_dose_surv <- has_col(data, dose_col_surv) && has_col(data, rv$settings$col_treatment)
    prep_steps <- pp$steps   # R20-AC: the preparation, for the R script
    if (has_dose_surv) {
      la_args <- list(df = data, treatment_column = rv$settings$col_treatment,
                      dose_column = dose_col_surv, name = "TreatmentGroup")
      data <- do.call(label_arms, la_args)
      prep_steps <- c(prep_steps, list(record_call("label_arms", la_args, keep_data = FALSE)))
    }

    time_col  <- pp$time_col
    id_col_surv   <- rv$settings$col_id
    cage_col_surv <- if (!is.null(rv$settings$col_cage) && nzchar(rv$settings$col_cage) &&
                         rv$settings$col_cage != "None") rv$settings$col_cage else NULL
    if (!has_col(data, cage_col_surv)) cage_col_surv <- NULL
    tx_col_surv <- if (has_dose_surv) "TreatmentGroup" else rv$settings$col_treatment

    if (!has_col(data, id_col_surv) || nrow(data) == 0L) {
      output$surv_status_msg <- renderUI(status_alert(
        if (nrow(data) == 0L) "Error: No data available for analysis"
        else paste0("Error: ID column '", id_col_surv, "' is not in the data."),
        "danger"))
      rv$surv_running <- FALSE
      return()
    }
    if (event_src == "volume" && (is.null(pp$vol_col) || !pp$vol_col %in% names(data))) {
      showNotification(
        "Volume column not mapped. Cannot derive survival events from volume threshold.",
        type = "error"
      )
      rv$surv_running <- FALSE
      return(NULL)
    }

    # One row per animal with its Time and Event (survival_events(), exported
    # in R20-AB): keyed by arm + ID (+ cage), at the first flagged day
    # (R20.D2), or at the first day the tumour reached the volume limit. With
    # a removal-reason column, deaths from other causes can count as events,
    # at the animal's last measurement (R20.D13 / R20-D.H).
    death_spec <- removal_reason_spec(rv)
    use_deaths <- !is.null(death_spec) && isTRUE(input$surv_death_as_event)
    ev_args <- list(
      df = data, time_column = time_col, treatment_column = tx_col_surv,
      id_column = id_col_surv, cage_column = cage_col_surv,
      event_column = if (event_src == "column") rv$settings$col_survival_event,
      # R25.11: with an event column too, so empty rows are not observations.
      volume_column = pp$vol_col,
      volume_limit = if (event_src == "volume") as.numeric(input$surv_vol_threshold %||% 2000),
      removal_reason_column = if (use_deaths) death_spec$column,
      death_reasons = if (use_deaths) reasons_in(death_spec, "death"))
    data <- tryCatch(do.call(survival_events, ev_args), error = function(e) {
      output$surv_status_msg <- renderUI(status_alert(conditionMessage(e), "danger"))
      NULL
    })
    if (is.null(data)) {
      rv$surv_running <- FALSE
      return()
    }
    prep_steps <- c(prep_steps, list(record_call("survival_events", ev_args, keep_data = FALSE)))
    n_death_events <- attr(data, "death_events_added")
    censor_col_use <- "Event"
    time_col_use   <- "Time"

    # Validate all required columns exist before analysis
    required <- c(Treatment = tx_col_surv,
                  Time      = time_col_use,
                  Event     = censor_col_use)
    missing_cols <- check_required_cols(data, required)
    if (length(missing_cols) > 0) {
      output$surv_status_msg <- renderUI({
        status_alert(paste0("Required column(s) not found: ",
                   paste(names(missing_cols), "=", sQuote(missing_cols), collapse = ", ")), "danger")
      })
      rv$surv_running <- FALSE
      return()
    }

    # ── Bayesian async path ────────────────────────────────────────────────────
    if (isTRUE(input$surv_model_type == "bayes")) {

      bayes_params <- list(
        data           = data,
        time_col       = time_col_use,
        event_col      = censor_col_use,
        tx_col         = tx_col_surv,
        id_col         = id_col_surv,
        cage_col       = cage_col_surv,
        ref_group      = ref_group,
        family         = input$surv_bayes_family    %||% "weibull",
        prior_str      = input$surv_prior_strength  %||% "skeptical",
        # R25.30: the inputs' own limits, kept on the server too.
        n_chains       = clamp_count(input$surv_bayes_chains, 1, 8, 4),
        n_warmup       = clamp_count(input$surv_bayes_warmup, 200, 5000, 1000),
        n_iter         = clamp_count(input$surv_bayes_iter, 200, 5000, 500),
        seed           = analysis_seed(rv),   # F25.7
        backend        = "rstan",   # R23.3: no backend menu
        event_src      = event_src,
        death_events_added = n_death_events,
        vol_threshold  = if (event_src == "volume") as.numeric(input$surv_vol_threshold %||% 2000) else NA_real_,
        time_method    = rv$settings$time_method,
        time_col_orig  = time_col,
        ref_date       = rv$settings$reference_date,
        prep_steps     = prep_steps,       # R20-AC: for the R script
        source_file    = rv$source_file
      )

      # F.7 — route through the job registry so the fit survives tab
      # disconnect / NPM proxy timeout.
      launch_surv_bayes_job(rv$session_id, bayes_params,
                            input, output, session, rv)
      return()
    }

    # ── Frequentist (Cox) path ─────────────────────────────────────────────────
    show_analysis_modal("Fitting survival model\u2026", "Results will appear automatically when complete.")
    on.exit(shiny::removeModal(), add = TRUE)

    # R20.D14: the ID column is passed (it used to have to be named "ID").
    # R20.6: the declared unit of randomisation decides the test.
    rand_unit <- if (!is.null(cage_col_surv)) rv$settings$randomisation_unit %||% "mouse" else "mouse"
    if (isTRUE(input$surv_model_type == "aft")) {
      # R23.11: the accelerated failure time model.
      surv_fun <- "aft_survival"
      surv_args <- list(
        df = data, time_column = time_col_use, event_column = censor_col_use,
        treatment_column = tx_col_surv, id_column = id_col_surv, cage_column = cage_col_surv,
        dose_column = dose_col_surv, reference_group = ref_group,
        distribution = input$surv_aft_dist %||% "auto",
        p_adjust_method = input$surv_p_adjust %||% "holm",
        randomisation_unit = rand_unit)
    } else {
      surv_fun <- "survival_statistics"
      surv_args <- list(
        df = data,
        time_column = time_col_use,
        event_column = censor_col_use,
        treatment_column = tx_col_surv,
        cage_column = cage_col_surv,
        id_column = id_col_surv,
        randomisation_unit = rand_unit,
        dose_column = dose_col_surv,
        reference_group = ref_group,
        firth_correction = TRUE,
        p_adjust_method = input$surv_p_adjust %||% "holm",
        verbose = FALSE
      )
    }
    result <- safe_analysis(module = "survival",
                            do.call(getExportedValue("mouseExperiment", surv_fun), surv_args))
    # R20-AA: the call exactly as made, for the R script in Download Results.
    result <- with_provenance(result, record_call(surv_fun, surv_args),
                              prep_steps, rv$source_file)
    if (identical(surv_fun, "aft_survival") && !isTRUE(result$error)) {
      result$model_type_used <- "aft"
      result$method_used <- sprintf("Accelerated failure time (%s)", result$distribution)
    }

    # Store event source for downstream use (KM plot titles, summary text)
    result$event_src_used     <- event_src
    result$vol_threshold_used <- if (event_src == "volume") as.numeric(input$surv_vol_threshold %||% 2000) else NA_real_
    # Deaths counted as events through the removal-reason column (NA: not used).
    result$death_events_added <- n_death_events

    # Store time calculation info for later display
    result$time_method <- rv$settings$time_method
    result$time_column_used <- time_col
    result$reference_date <- rv$settings$reference_date
    
    # Generate Kaplan-Meier plot if analysis succeeded
    if (!isTRUE(result$error) && !is.null(result$survival_data)) {
      tryCatch({
        # Use the survival_data returned by survival_statistics (has Time, Event, Treatment columns)
        surv_df <- result$survival_data

        # Keep a survfit object for the risk table tab
        km_fit <- survival::survfit(survival::Surv(Time, Event) ~ Treatment, data = surv_df)
        result$km_fit <- km_fit

        # R17.3: this called mouseExperiment::plot_survival(), which was removed
        # from the backend in ace5b94 ("Remove plot_survival and plot_forest
        # functions"). The dashboard was never updated, so the call threw on
        # every survival run, the tryCatch below logged it, and the fallback
        # ggsurvplot rendered instead. Users saw a plot, so nothing looked wrong
        # -- but the intended plot has never once been drawn. Build it here
        # directly rather than reaching for a function that no longer exists.
        pal <- build_color_vector(input, "surv_color", levels(factor(surv_df$Treatment)))
        km_plot_obj <- survminer::ggsurvplot(
          km_fit,
          data         = surv_df,
          pval         = km_pval_label(surv_df),   # R20.D29
          conf.int     = TRUE,
          risk.table   = TRUE,
          palette      = if (!is.null(pal)) unname(pal) else NULL,
          linetype     = "strata",                 # R25.37: not by colour alone
          legend       = "bottom",                 # R25.34
          legend.labs  = km_strata_labels(km_fit),
          ggtheme      = ggplot2::theme_classic(),
          title        = "Kaplan-Meier Survival Curves by Treatment",
          legend.title = "Treatment"
        )
        result$km_plot <- km_plot_obj

      }, error = function(e) {
        # Fallback to manual ggsurvplot if plot_survival() fails
        log_caught_error("survival", "plot_survival()", e)
        tryCatch({
          surv_df <- result$survival_data
          km_fit <- survival::survfit(survival::Surv(Time, Event) ~ Treatment, data = surv_df)
          result$km_fit <<- km_fit
          km_plot_obj <- survminer::ggsurvplot(
            km_fit,
            data = surv_df,
            risk.table = TRUE,
            risk.table.y.text.col = TRUE,
            conf.int = FALSE,
            xlab = if (event_src == "volume") "Time to Endpoint (Days)" else "Time (Days)",
            ylab = if (event_src == "volume") "Proportion Below Volume Threshold" else "Survival Probability",
            title = if (event_src == "volume") "Time-to-Tumour-Volume-Threshold by Treatment" else "Kaplan-Meier Survival Curves by Treatment"
          )
          result$km_plot <<- km_plot_obj
        }, error = function(e2) {
          log_caught_error("survival", "ggsurvplot fallback", e2)
          NULL
        })
      })
    }
    
    rv$surv_results <- result
    updateTabsetPanel(session, "surv_results_tabs", selected = "Summary")
    rv$surv_running <- FALSE

    # Track analysis completion with Umami
    if (isTRUE(result$error)) {
      shinyjs::runjs(sprintf("window.trackAnalysisComplete('survival', false, %s);",
                             js_string(result$message)))
    } else {
      shinyjs::runjs("window.trackAnalysisComplete('survival', true);")
    }

    # Store treatment group names for the per-group colour pickers in the Plots tab
    rv$surv_plot_groups <- if (!is.null(result$survival_data) && has_col(result$survival_data, "Treatment")) {
      unique(as.character(result$survival_data$Treatment))
    } else NULL
    
    if (isTRUE(result$error)) {
      output$surv_status_msg <- renderUI({
        status_alert(paste("Error:", result$message), "danger")
      })
    } else {
      # R20.D34: the backend's warnings are shown, not dropped.
      output$surv_status_msg <- renderUI(
        completion_status(list(result), "Survival analysis completed successfully!"))
    }
  })
  
  # R23.5/R23.12: the posterior predictive check is in Diagnostics, and the
  # prior and posterior distributions are a plot type in Plots; neither is a
  # tab of its own any more.

  # ── Bayesian render outputs ────────────────────────────────────────────────
  output$surv_pp_check_plot <- renderPlot({
    req(rv$surv_results)
    req(isTRUE(rv$surv_results$model_type_used == "bayes"))
    # R20.D18: from the result; the fitted model is no longer kept.
    req(!isTRUE(rv$surv_results$error), !is.null(rv$surv_results$pp_check_plot))
    rv$surv_results$pp_check_plot
  })

  output$surv_mcmc_diag_table <- DT::renderDT({
    req(rv$surv_results)
    req(isTRUE(rv$surv_results$model_type_used == "bayes"))
    req(!isTRUE(rv$surv_results$error))
    diag <- rv$surv_results$mcmc_diagnostics
    req(!is.null(diag))
    dt_table(
      format_df_for_display(as.data.frame(diag)),
      options = list(scrollX = TRUE, paging = FALSE, searching = FALSE)
    )
  })

  # Round 2 D — Bayesian diagnostics panel + influential observations.
  output$surv_bayes_diagnostics <- renderUI({
    req(rv$surv_results)
    req(isTRUE(rv$surv_results$model_type_used == "bayes"))
    req(!isTRUE(rv$surv_results$error))
    bayes_diagnostics_panel(rv$surv_results)
  })

  output$surv_bayes_influential <- DT::renderDT({
    req(rv$surv_results)
    req(isTRUE(rv$surv_results$model_type_used == "bayes"))
    req(!isTRUE(rv$surv_results$error))
    inf_df <- bayes_influential_obs(rv$surv_results)
    if (nrow(inf_df) == 0L) {
      return(dt_table(
        data.frame(Note = sprintf("No observations exceed the Pareto-k threshold (%s).",
                                  format(rv$surv_results$loo_diagnostics$k_threshold %||% 0.7))),
        options = list(dom = "t", paging = FALSE, searching = FALSE), rownames = FALSE
      ))
    }
    dt_table(
      inf_df,
      options = list(scrollX = TRUE, paging = FALSE, searching = FALSE), rownames = FALSE
    )
  })

  output$surv_mcmc_trace_plot <- renderPlot({
    req(rv$surv_results)
    req(isTRUE(rv$surv_results$model_type_used == "bayes"))
    req(!isTRUE(rv$surv_results$error), !is.null(rv$surv_results$posterior_draws))
    bayesplot::mcmc_trace(rv$surv_results$posterior_draws)
  })


  # Summary output
  output$surv_summary <- renderText({
    req(rv$surv_results)
    if (isTRUE(rv$surv_results$error)) {
      return(paste("Error:", rv$surv_results$message))
    }

    summary_text <- capture.output({
      cat("=== SURVIVAL ANALYSIS SUMMARY ===\n\n")
      
      # Show time specification method
      if (rv$surv_results$time_method == "from_date") {
        cat("Time Method: Calculated from Date Column\n")
        cat("Date Column:", rv$settings$col_date_for_day, "\n")
        cat("Reference Date:", rv$settings$reference_date, "\n")
      } else {
        cat("Time Method: Direct Day Column\n")
        cat("Day Column:", rv$settings$col_day, "\n")
      }
      
      if (isTRUE(rv$surv_results$event_src_used == "volume")) {
        cat("Event Source: Derived from tumour volume threshold (>=",
            rv$surv_results$vol_threshold_used, volume_unit_label(rv), ")\n")
      } else {
        cat("Event Column:", rv$settings$col_survival_event, "\n")
      }
      nd <- rv$surv_results$death_events_added
      if (length(nd) == 1L && !is.na(nd)) {
        cat("Deaths from other causes counted as events:", nd,
            "animal(s), from the removal-reason column\n")
      }
      cat("Treatment Column:", rv$settings$col_treatment, "\n")
      cat("Statistical Method:", rv$surv_results$method_used, "\n")
      unit <- rv$surv_results$randomisation_unit %||% "mouse"
      aft <- identical(rv$surv_results$model_type_used, "aft")
      cat("Unit of Randomisation:",
          if (identical(unit, "cage") && aft) "whole cages (the AFT model treats animals as independent: its p-values are too small)"
          else if (identical(unit, "cage")) "whole cages (p-values from a cage-level permutation log-rank)"
          else "individual animals", "\n")
      # R23.11: the AFT model's time ratios.
      if (aft && is.data.frame(rv$surv_results$time_ratios)) {
        tr <- rv$surv_results$time_ratios
        cat("Reference Group:", rv$surv_results$reference_group, "\n\n")
        cat("--- Time ratios against the reference (", rv$surv_results$distribution, ") ---\n", sep = "")
        for (i in seq_len(nrow(tr))) {
          if (identical(tr$Note[i], "reference")) next
          cat(sprintf("  %-20s %s\n", tr$Treatment[i],
                      if (is.na(tr$Time_Ratio[i])) "not estimable (no events)"
                      else sprintf("%.2f [%.2f, %.2f], adjusted p = %s", tr$Time_Ratio[i], tr$Lower_CL[i],
                                   tr$Upper_CL[i], format_pval(tr$P_Adjusted[i]))))
        }
      }
      
      if (!is.null(rv$surv_results$results)) {
        res <- rv$surv_results$results
        cat("Reference Group:", rv$surv_results$reference_group, "\n\n")
        
        cat("--- Median Survival ---\n")
        for (i in seq_len(nrow(res))) {
          med <- if (is.na(res$Median_Survival[i])) "Not reached" else paste0(res$Median_Survival[i], " days")
          note <- if (!is.na(res$Note[i]) && res$Note[i] != "") paste0(" [", res$Note[i], "]") else ""
          cat(sprintf("  %-20s %s%s\n", res$Group[i], med, note))
        }
      }
      elapsed_str <- format_elapsed(rv$surv_results$elapsed_seconds)
      if (!is.null(elapsed_str))
        cat("\nCOMPUTATION TIME:", elapsed_str, "\n")
    })

    paste(summary_text, collapse = "\n")
  })
  
  # Group order and color combined control for KM/Survival plots
  output$surv_group_order_color_ui <- renderUI({
    req(rv$surv_plot_groups)
    group_order_and_color_ui("surv", rv$surv_plot_groups, ns = session$ns)
  })

  # Apply colorblind-friendly palette presets when selector changes
  observe_palette_preset(input, session, "surv", reactive(rv$surv_plot_groups))

  output$surv_download_plot_btn <- renderUI({
    btn_id <- switch(input$surv_plot_selector %||% "km",
      km        = "download_surv_plot_km",
      forest    = "download_surv_forest_plot",
      posterior = "download_surv_plot_posterior",   # R23.12
      "download_surv_plot_km"
    )
    downloadButton(session$ns(btn_id), "Download Plot")
  })

  # KM plot builder — shared by renderPlot and download handler
  # R24.6: the KM plot's "Y-axis from / to", debounced while it is typed.
  surv_y_range <- debounce(reactive(y_range_value(input, "surv_ylim_km")), 600)

  km_plot_r <- reactive({
    req(rv$surv_results)
    if (isTRUE(rv$surv_results$error)) return(NULL)
    req(rv$surv_results$km_fit, rv$surv_results$survival_data)

    surv_df      <- rv$surv_results$survival_data
    ordered_grps <- ordered_surv_grps()
    if (!is.null(ordered_grps) && has_col(surv_df, "Treatment"))
      surv_df$Treatment <- factor(surv_df$Treatment, levels = ordered_grps)
    km_fit <- tryCatch(
      survival::survfit(survival::Surv(Time, Event) ~ Treatment, data = surv_df),
      error = function(e) {
        log_caught_error("survival", "KM refit", e)
        rv$surv_results$km_fit
      }
    )
    groups  <- if (!is.null(ordered_grps)) ordered_grps else rv$surv_plot_groups
    pal     <- build_color_vector(input, "surv_color", groups)
    # In the fit's strata order: without a chosen order the strata are sorted,
    # while the groups were in data order, so arms took each other's colours.
    strata  <- km_strata_labels(km_fit)
    pal <- if (!is.null(pal) && !is.null(strata) && all(strata %in% names(pal)))
      unname(pal[strata]) else "hue"

    x_start       <- if (!is.null(input$surv_km_xstart) && !is.na(input$surv_km_xstart))
                       as.numeric(input$surv_km_xstart) else 0
    text_size     <- input$surv_opt_text_size %||% 16
    event_src_km  <- rv$surv_results$event_src_used %||% "column"
    default_title <- if (event_src_km == "volume") "Time-to-Tumour-Volume-Threshold by Treatment"
                     else                          "Kaplan-Meier Survival Curves by Treatment"
    plot_title    <- if (nzchar(trimws(input$surv_plot_title %||% "")))
                       input$surv_plot_title else default_title
    plot_sub      <- input$surv_plot_subtitle %||% ""
    title_hjust   <- switch(input$surv_plot_title_align %||% "center",
                            left = 0, center = 0.5, right = 1, 0.5)
    xlab_custom   <- trimws(input$surv_plot_xaxis_label  %||% "")
    ylab_custom   <- trimws(input$surv_plot_yaxis_label  %||% "")
    leg_label     <- trimws(input$surv_plot_legend_label %||% "")
    legend_pos    <- input$surv_opt_legend_pos %||% "bottom"

    tryCatch({
      km_obj <- survminer::ggsurvplot(
        km_fit,
        data                  = surv_df,
        palette               = pal,
        linetype              = "strata",   # R25.37: not by colour alone
        legend.labs           = km_strata_labels(km_fit),   # not "Treatment=..."
        risk.table            = isTRUE(input$surv_opt_risk_table),
        risk.table.y.text.col = TRUE,
        conf.int              = isTRUE(input$surv_opt_conf_int),
        xlim                  = c(x_start, NA),
        xlab                  = if (nzchar(xlab_custom)) xlab_custom else
                                  if (event_src_km == "volume") "Time to Endpoint (Days)" else "Time (Days)",
        ylab                  = if (nzchar(ylab_custom)) ylab_custom else
                                  if (event_src_km == "volume") "Proportion Below Volume Threshold" else "Survival Probability",
        legend.title          = if (nzchar(leg_label)) leg_label else "Treatment",
        title                 = plot_title,
        ggtheme               = ggplot2::theme_classic(base_size = text_size)
      )
      km_obj$plot <- km_obj$plot +
        ggplot2::theme(plot.title = ggplot2::element_text(hjust = title_hjust))
      if (nzchar(trimws(plot_sub))) {
        km_obj$plot <- km_obj$plot +
          ggplot2::labs(subtitle = plot_sub) +
          ggplot2::theme(plot.subtitle = ggplot2::element_text(hjust = title_hjust))
      }
      if (startsWith(legend_pos, "inplot_")) {
        coord <- switch(legend_pos,
          inplot_tl = c(0.02, 0.98), inplot_tr = c(0.98, 0.98),
          inplot_bl = c(0.02, 0.02), inplot_br = c(0.98, 0.02), c(0.5, 0.5))
        just <- switch(legend_pos,
          inplot_tl = c("left","top"),  inplot_tr = c("right","top"),
          inplot_bl = c("left","bottom"), inplot_br = c("right","bottom"),
          c("center","center"))
        # "inside" with its own coordinates: a numeric legend.position is
        # deprecated since ggplot2 3.5.0 (R25.45).
        km_obj$plot <- km_obj$plot +
          ggplot2::theme(
            legend.position      = "inside",
            legend.position.inside = coord,
            legend.justification = just,
            legend.background    = ggplot2::element_rect(
              fill = scales::alpha("white", 0.8), colour = NA))
      } else {
        km_obj$plot <- km_obj$plot + ggplot2::theme(legend.position = legend_pos)
      }
      # R24.6: zoom the curves; the x range set above (xlim) is kept.
      km_obj$plot <- style_plot(km_obj$plot, y_limits = surv_y_range())
      km_obj
    }, error = function(e) rv$surv_results$km_plot)
  })

  output$surv_plot_km <- renderPlot({
    km_obj <- km_plot_r()
    req(!is.null(km_obj))
    print(km_obj)
  }, width = function() input$surv_plot_width %||% 800,
     height = function() input$surv_plot_height %||% 600)
  
  # Cox model summary
  output$surv_cox_summary <- renderText({
    req(rv$surv_results)
    if (isTRUE(rv$surv_results$error)) return("Analysis error \u2014 see Status.")
    if (isTRUE(rv$surv_results$model_type_used == "bayes")) {
      ps <- rv$surv_results$posterior_summary
      if (is.null(ps)) return("Posterior summary not available.")
      return(paste(capture.output(print(as.data.frame(ps))), collapse = "\n"))
    }
    if (identical(rv$surv_results$model_type_used, "aft")) {   # R23.11
      r <- rv$surv_results
      return(paste(c(sprintf("Accelerated failure time model, %s distribution (%s).", r$distribution,
                             if (nrow(r$distribution_comparison) > 1L) "lowest AIC of the three" else "as chosen"),
                     sprintf("Scale %.3f; p-values corrected by %s.", r$scale, r$p_adjust_method)),
                   collapse = "\n"))
    }
    if (is.null(rv$surv_results$model)) return("Model not available")
    # R25.45 (review 2.6): R's print of the model, above the table, showed
    # unadjusted p-values with significance stars; it is labelled as such,
    # without the stars.
    m <- rv$surv_results$model
    adj <- rv$surv_results$results$P_Adjust_Method[1] %||% "holm"
    printed <- if (inherits(m, "coxph")) {
      utils::capture.output(print(summary(m), signif.stars = FALSE))
    } else utils::capture.output(summary(m))
    paste(c(sprintf(paste("The fitted model, as R prints it. Its p-values are NOT corrected for",
                          "multiple comparisons; the table below gives them corrected (%s)."), adj),
            "", printed),
          collapse = "\n")
  })

  # C-index + PH-check summary panel (frequentist Cox path only).
  # mE v0.4.5 E.2 (c_index) and A.1 (ph_test); rendered alongside the Cox table
  # so users can read model quality at a glance.
  output$surv_model_quality_panel <- renderUI({
    req(rv$surv_results)
    if (isTRUE(rv$surv_results$error)) return(NULL)
    if (isTRUE(rv$surv_results$model_type_used == "bayes")) return(NULL)
    if (identical(rv$surv_results$model_type_used, "aft")) return(NULL)   # R23.11: see Diagnostics

    c_idx  <- rv$surv_results$c_index
    ph     <- rv$surv_results$ph_test

    parts <- list()

    # Concordance / C-index (Cox path only)
    if (!is.null(c_idx) && !is.null(c_idx$concordance)) {
      val <- as.numeric(c_idx$concordance)
      se  <- tryCatch(sqrt(as.numeric(c_idx$var)), error = function(e) NA_real_)
      ci_lo <- if (is.finite(se)) val - 1.96 * se else NA_real_
      ci_hi <- if (is.finite(se)) val + 1.96 * se else NA_real_
      txt <- if (is.finite(se)) {
        sprintf("Concordance (C-index): %.3f (95%% CI %.3f \u2013 %.3f). 0.5 = no discrimination, 1.0 = perfect.",
                val, ci_lo, ci_hi)
      } else {
        sprintf("Concordance (C-index): %.3f. 0.5 = no discrimination, 1.0 = perfect.", val)
      }
      parts$c_index <- shiny::div(class = "alert alert-info",
        shiny::icon("scale-balanced"), " ", txt)
    }

    # PH check (cox.zph) global summary
    if (!is.null(ph) && !is.null(ph$table)) {
      tab <- as.data.frame(ph$table)
      if ("GLOBAL" %in% rownames(tab) && "p" %in% colnames(tab)) {
        gp <- as.numeric(tab["GLOBAL", "p"])
        if (is.finite(gp) && gp < 0.05) {
          parts$ph <- shiny::div(class = "alert alert-warning",
            shiny::icon("triangle-exclamation"),
            shiny::strong(" Proportional-hazards assumption may be violated: "),
            sprintf("global cox.zph p = %.4f (< 0.05). ", gp),
            "Inspect the PH Assumption tab for details; reported HRs / CIs may be misleading.")
        } else if (is.finite(gp)) {
          # R25.45 (review 2.6): a non-significant test with few events is no
          # evidence that the hazards are proportional.
          n_ev <- suppressWarnings(sum(rv$surv_results$survival_data$Event == 1L, na.rm = TRUE))
          parts$ph <- shiny::div(class = "alert alert-info",
            shiny::icon("circle-info"),
            shiny::strong(" No evidence against proportional hazards: "),
            sprintf("global cox.zph p = %.4f (\u2265 0.05)%s. ", gp,
                    if (is.finite(n_ev) && n_ev > 0) sprintf(", from %d events", n_ev) else ""),
            "The test has little power with few events, so this does not show that the hazards are proportional.")
        }
      }
    }

    # Unit of randomisation (package R20.6)
    cp <- rv$surv_results$cage_permutation
    if (identical(rv$surv_results$randomisation_unit, "cage") && !is.null(cp) && nrow(cp)) {
      parts$cage <- shiny::div(class = "alert alert-info",
        shiny::icon("layer-group"), shiny::strong(" Whole cages were randomised. "),
        "Each p-value comes from a cage-level permutation log-rank, which moves whole ",
        "cages between the arm and the reference; the hazard ratios have no interval, ",
        "because no valid cage-level interval is available. With few cages the ",
        "smallest attainable p-value can exceed 0.05, whatever the effect.",
        shiny::tags$table(class = "table table-condensed",
          style = "width:auto; margin:8px 0 0 0; background:#fff;",
          shiny::tags$thead(shiny::tags$tr(
            shiny::tags$th("Arm"), shiny::tags$th("Cages (arm / reference)"),
            shiny::tags$th("Cage assignments"), shiny::tags$th("p (unadjusted)"),
            shiny::tags$th("Smallest attainable p"),
            shiny::tags$th("Smallest after correction"))),
          shiny::tags$tbody(lapply(seq_len(nrow(cp)), function(i) shiny::tags$tr(
            shiny::tags$td(cp$Group[i]),
            shiny::tags$td(sprintf("%d / %d", cp$Cages_Treated[i], cp$Cages_Reference[i])),
            shiny::tags$td(paste0(format(cp$Assignments[i], big.mark = ","),
                                  if (isTRUE(cp$Exact[i])) " (all enumerated)" else " (sampled)")),
            shiny::tags$td(format_pval(cp$P_Value[i])),
            shiny::tags$td(signif(cp$Min_Attainable_P[i], 3)),
            # R25.23: the floor after the multiplicity correction.
            shiny::tags$td(if (is.null(cp$Min_Attainable_P_Adjusted)) ""
                           else signif(cp$Min_Attainable_P_Adjusted[i], 3))))))
      )
    }
    # R25.2: why Firth's correction was used.
    if (!is.null(rv$surv_results$firth_reason)) {
      parts$firth_reason <- shiny::div(class = "alert alert-info",
        shiny::icon("circle-info"), " ", rv$surv_results$firth_reason)
    }
    if (!is.null(rv$surv_results$cage_caveat)) {
      parts$cage_caveat <- shiny::div(class = "alert alert-warning",
        shiny::icon("triangle-exclamation"), " ", rv$surv_results$cage_caveat)
    }

    if (length(parts) == 0L) return(NULL)
    do.call(shiny::tagList, unname(parts))
  })

  # PH Assumption tab — Schoenfeld test table (cox.zph)
  output$surv_ph_test_banner <- renderUI({
    req(rv$surv_results)
    if (isTRUE(rv$surv_results$error)) return(NULL)
    ph <- rv$surv_results$ph_test
    if (is.null(ph)) {
      return(shiny::div(class = "alert alert-info",
        shiny::icon("info-circle"),
        " The PH check is only computed for the standard Cox path. ",
        sprintf("This analysis used method_used = '%s'; no Schoenfeld test available.",
                rv$surv_results$method_used %||% "unknown")))
    }
    # R23.11: when proportional hazards look violated, point to the model
    # that does not assume them.
    tab <- tryCatch(as.data.frame(ph$table), error = function(e) NULL)
    p_global <- if (!is.null(tab) && "GLOBAL" %in% rownames(tab)) tab["GLOBAL", "p"] else NA_real_
    if (is.finite(p_global) && p_global < 0.05) {
      return(shiny::div(class = "alert alert-warning",
        shiny::icon("triangle-exclamation"),
        sprintf(" The proportional-hazards assumption looks violated (global p = %s), so the hazard ratios may mislead. ",
                format_pval(p_global)),
        "An accelerated failure time model (Statistical Model: AFT) does not assume it and reports time ratios."))
    }
    NULL
  })

  # R23.11: the AFT model's distributions, and its fit against Kaplan-Meier.
  output$surv_aft_dist_table <- DT::renderDT({
    req(rv$surv_results, identical(rv$surv_results$model_type_used, "aft"))
    dc <- rv$surv_results$distribution_comparison
    dt_table(format_df_for_display(dc), rownames = FALSE,
             options = list(dom = "t", paging = FALSE, searching = FALSE))
  })
  output$surv_aft_fit_plot <- renderPlot({
    req(rv$surv_results, identical(rv$surv_results$model_type_used, "aft"))
    cols <- tryCatch(build_color_vector(input, "surv_color", ordered_surv_grps()), error = function(e) NULL)
    aft_fit_plot(rv$surv_results, colors = cols)
  })

  # Schoenfeld residuals plot — the `cox.zph` object supports plot()
  # natively (base graphics). We wrap in a guarded block so the panel
  # gracefully shows a message when ph_test isn't available (Firth /
  # log-rank fallback) or when the user is in Bayesian mode.
  output$surv_schoenfeld_plot <- renderPlot({
    req(rv$surv_results)
    if (isTRUE(rv$surv_results$error)) return(NULL)
    ph <- rv$surv_results$ph_test
    if (is.null(ph)) {
      plot(1, 1, type = "n", axes = FALSE, xlab = "", ylab = "",
           main = "Schoenfeld plot not available for this fit path")
      return(invisible(NULL))
    }
    # cox.zph's plot method does the right thing — one panel per
    # covariate plus a global panel; smoothers with 95% CI ribbons.
    tryCatch(plot(ph), error = function(e) {
      plot(1, 1, type = "n", axes = FALSE, xlab = "", ylab = "",
           main = sprintf("Schoenfeld plot failed: %s",
                          conditionMessage(e)))
    })
  })

  output$surv_ph_test_table <- DT::renderDT({
    req(rv$surv_results)
    if (isTRUE(rv$surv_results$error)) {
      return(dt_table(data.frame(Message = "Results not available")))
    }
    ph <- rv$surv_results$ph_test
    if (is.null(ph) || is.null(ph$table)) {
      return(dt_table(
        data.frame(Note = "cox.zph not available \u2014 non-Cox method was used."),
        options = list(dom = "t", paging = FALSE, searching = FALSE), rownames = FALSE
      ))
    }
    tab <- as.data.frame(ph$table)
    tab <- cbind(Covariate = rownames(tab), tab)
    rownames(tab) <- NULL
    tab <- format_df_for_display(tab)
    dt_table(tab,
              options = list(scrollX = TRUE, paging = FALSE, searching = FALSE),
              rownames = FALSE)
  })

  # Results table — Cox HR table (frequentist) or treatment effects (Bayesian)
  output$surv_cox_table <- DT::renderDT({
    req(rv$surv_results)
    if (isTRUE(rv$surv_results$error)) {
      return(dt_table(data.frame(Message = "Results not available")))
    }
    if (isTRUE(rv$surv_results$model_type_used == "bayes")) {
      te <- rv$surv_results$treatment_effects
      if (is.null(te)) return(dt_table(data.frame(Message = "Treatment effects not available")))
      return(dt_table(format_df_for_display(as.data.frame(te)),
                       options = list(scrollX = TRUE, paging = FALSE, searching = FALSE)))
    }
    if (identical(rv$surv_results$model_type_used, "aft")) {   # R23.11
      tr <- surv_effects(rv$surv_results)$table
      return(dt_table(format_df_for_display(tr),
                      options = list(scrollX = TRUE, paging = FALSE, searching = FALSE)))
    }
    if (is.null(rv$surv_results$results)) {
      return(dt_table(data.frame(Message = "Results not available")))
    }
    results_df <- format_df_for_display(rv$surv_results$results)
    dt_table(results_df, options = list(scrollX = TRUE, paging = FALSE, searching = FALSE))
  })
  
  # Risk table output - numbers at risk per time point per group
  output$surv_risk_table <- DT::renderDT({
    req(rv$surv_results)
    if (isTRUE(rv$surv_results$error) || is.null(rv$surv_results$km_fit)) {
      return(dt_table(data.frame(Message = "Risk table not available")))
    }
    
    km_sum <- summary(rv$surv_results$km_fit)
    risk_df <- data.frame(
      Time      = km_sum$time,
      Group     = sub("^Treatment=", "", as.character(km_sum$strata)),
      N_Risk    = km_sum$n.risk,
      N_Events  = km_sum$n.event,
      N_Censored = km_sum$n.censor,
      Survival  = round(km_sum$surv, 4)
    )
    # Reorder columns for readability
    risk_df <- risk_df[, c("Group", "Time", "N_Risk", "N_Events", "N_Censored", "Survival")]
    risk_df <- risk_df[order(risk_df$Group, risk_df$Time), ]
    
    dt_table(risk_df,
              options = list(scrollX = TRUE, paging = FALSE, searching = FALSE),
              rownames = FALSE)
  })
  
  # build_surv_forest_plot() lives in helpers_plot.R (R20.D19): the download
  # handler in mod_survival_downloads.R could not see it as a local here.
  # Forest plot
  # R22.2: the same plot as the download (surv_forest_plot_styled()), so a
  # Bayesian run's time ratios are drawn too; it read the Cox table only.
  # R23.12: the posterior distributions, Bayesian runs only.
  output$surv_plot_posterior <- renderPlot({
    if (!identical(rv$surv_results$model_type_used, "bayes")) {
      plot(1, 1, type = "n", axes = FALSE, xlab = "", ylab = "",
           main = "Posterior distributions come from a Bayesian fit.\nRun the Bayesian model first.")
      return(invisible(NULL))
    }
    p <- surv_posterior_plot_styled(rv$surv_results, input)
    req(!is.null(p))
    p
  }, width = function() input$surv_plot_width %||% 800,
     height = function() input$surv_plot_height %||% 600)

  output$surv_forest_plot <- renderPlot({
    req(rv$surv_results)
    p <- surv_forest_plot_styled(rv$surv_results, input)
    req(!is.null(p))
    p
  }, width = function() input$surv_plot_width %||% 800,
     height = function() input$surv_plot_height %||% 600)

  # All 6 download handlers (2 Bayesian + 4 frequentist) live in
  # `mod_survival_downloads.R` (CODE_REVIEW.md C.1/C.3). km_plot_r is
  # passed explicitly so the KM-PNG handler's reactive dependency stays
  # visible at the call site.
  add_surv_download_handlers(input, output, session, rv, km_plot_r)

  # F.7 — register the resume handler for bayes_surv jobs.
  register_surv_resume(input, output, session, rv)

  })
}
