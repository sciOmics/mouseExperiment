# R25.17 (decided 2026-12-04): the endpoint model behind AUC, TGI, synergy,
# dose response and the therapeutic window gets a cage intercept where each
# cage holds one arm and arms have two or more cages, with Satterthwaite df.

.pkg <- tryCatch(getNamespace("mouseExperiment"), error = function(e) NULL)
skip_if(is.null(.pkg), "mouseExperiment namespace not loadable")
g <- function(nm) get(nm, envir = .pkg)
quiet <- function(expr) suppressWarnings(suppressMessages(expr))
m <- master_synthetic_data
ed <- function(cage = m$Cage, data = m) {
  out <- data.frame(MouseKey = paste(data$Treatment, data$ID, data$Cage), Treatment = data$Treatment,
                    Day = data$Day, Volume = data$Volume)
  if (!is.null(cage)) out$Cage <- as.character(cage)
  out
}

test_that("nested, replicated cages: a cage intercept and Satterthwaite df", {
  em <- g("me_endpoint_model")(ed(), df_day = 16)
  expect_true(em$cage_term)
  expect_match(g("me_endpoint_model_info")(em)$formula, "+ (1 | cage)", fixed = TRUE)
  expect_true(any(grepl("^Cage", names(lme4::VarCorr(em$fit)))))
  expect_match(em$df_method, "^Satterthwaite")
  # The smallest Satterthwaite df over the pairs of arms at the day, by hand.
  lt <- lmerTest::as_lmerModLmerTest(em$fit)
  X <- lapply(em$levels, function(a) g("me_endpoint_X")(em, a, 16))
  pairs <- utils::combn(length(em$levels), 2, simplify = FALSE)
  dfs <- vapply(pairs, function(p) lmerTest::contest(lt, matrix(X[[p[1]]] - X[[p[2]]], nrow = 1),
                                                     joint = FALSE)$df, numeric(1))
  expect_equal(em$df, min(dfs), tolerance = 1e-6)
  n_animals <- length(unique(ed()$MouseKey)); n_arms <- length(em$levels)
  expect_lt(em$df, n_animals - n_arms)
})

test_that("no cage, one cage label, or cages that hold several arms: no cage term", {
  em0 <- g("me_endpoint_model")(ed(cage = NULL))
  expect_false(em0$cage_term)
  expect_identical(em0$df_method, "animals - arms")
  expect_identical(em0$df, length(unique(ed()$MouseKey)) - length(em0$levels))
  expect_false(g("me_endpoint_model")(ed(cage = rep("1", nrow(m))))$cage_term)
  # Crossed: cages hold every arm.
  crossed <- ed(cage = paste0("C", as.integer(factor(m$ID)) %% 3))
  expect_false(g("me_endpoint_model")(crossed)$cage_term)
})

test_that("every endpoint analysis passes the cage on", {
  auc <- quiet(tumor_growth_statistics(m, model_type = "auc", reference_group = "Vehicle",
                                       plots = FALSE, include_diagnostics = FALSE))
  expect_true(auc$endpoint_model$cage_term)
  expect_equal(auc$anova$Den_Df, auc$endpoint_model$df)
  expect_match(auc$summary$methods$posthoc_method, "Satterthwaite", fixed = TRUE)
  auc0 <- quiet(tumor_growth_statistics(m, model_type = "auc", cage_column = NULL,
                                        reference_group = "Vehicle", plots = FALSE,
                                        include_diagnostics = FALSE))
  expect_false(auc0$endpoint_model$cage_term)

  syn <- quiet(analyze_drug_synergy(m, drug_a_name = "Drug_A Mid", drug_b_name = "Drug_B",
                                    combo_name = "Drug_A Mid + Drug_B", reference_group = "Vehicle",
                                    cage_column = "Cage", n_boot = 0, verbose = FALSE))
  expect_true(syn$endpoint_model$cage_term)
  syn0 <- quiet(analyze_drug_synergy(m, drug_a_name = "Drug_A Mid", drug_b_name = "Drug_B",
                                     combo_name = "Drug_A Mid + Drug_B", reference_group = "Vehicle",
                                     n_boot = 0, verbose = FALSE))
  expect_false(syn0$endpoint_model$cage_term)

  tw <- quiet(therapeutic_window_metric(m, reference_group = "Vehicle", cage_column = "Cage",
                                        volume_units = "mm3", n_boot = 0))
  expect_true(tw$endpoint_model$cage_term)

  sot <- quiet(analyze_drug_synergy_over_time(m, drug_a_name = "Drug_A Mid", drug_b_name = "Drug_B",
                                              combo_name = "Drug_A Mid + Drug_B",
                                              reference_group = "Vehicle", cage_column = "Cage",
                                              n_boot = 0, verbose = FALSE))
  expect_true(sot$endpoint_model$cage_term)
})

test_that("dose response passes the cage on", {
  d <- m[m$Treatment %in% c("Vehicle", "Drug_A Low", "Drug_A Mid", "Drug_A High"), ]
  d$Treatment <- ifelse(d$Treatment == "Vehicle", "Vehicle", "Drug_A")
  dr <- quiet(dose_response_statistics(d, cage_column = "Cage", reference_group = "Vehicle",
                                       verbose = FALSE))
  expect_true(dr$endpoint_model$cage_term)
})
