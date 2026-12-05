# The hosted app (CODE_REVIEW.md Round 25, R25-D: R25.7, R25.30-R25.33).

.pkg <- tryCatch(getNamespace("mouseExperiment"), error = function(e) NULL)
skip_if(is.null(.pkg), "mouseExperiment namespace not loadable")
g <- function(nm) get(nm, envir = .pkg)
html_of <- function(x) paste(as.character(x), collapse = " ")

# ---- R25.7: the model cache keeps no study -----------------------------------

test_that("R25.7: a cached model holds no data, labels or names from its study", {
  skip_on_cran()
  skip_if_not_installed("brms")
  dir <- tempfile("cache_")
  dir.create(dir)
  old <- options(mouseExperiment.model_cache_dir = dir, mouseExperiment.cache_compiled_models = TRUE)
  on.exit({ options(old); g("clear_compiled_model_cache")(disk = TRUE) }, add = TRUE)
  g("clear_compiled_model_cache")()
  d <- master_synthetic_data[master_synthetic_data$Treatment %in% c("Vehicle", "Drug_A High"), ]
  d$Treatment <- ifelse(d$Treatment == "Vehicle", "ZZMARKERARM", "QQOTHERARM")
  d$Cage <- paste0("CAGEMARK", d$Cage)
  fit <- function() suppressWarnings(suppressMessages(bayesian_tumor_growth(
    d, cage_column = "Cage", reference_group = "ZZMARKERARM",
    n_chains = 2L, n_warmup = 200L, n_iter = 100L, seed = 3L, plots = FALSE)))
  a <- fit()
  files <- list.files(dir, pattern = "[.]rds$", full.names = TRUE)
  expect_length(files, 1L)
  raw <- serialize(readRDS(files), NULL)
  for (m in c("ZZMARKERARM", "QQOTHERARM", "CAGEMARK")) {
    expect_length(grepRaw(m, raw, fixed = TRUE), 0L)
  }
  # The template still serves the next fit, with the same draws.
  b <- fit()
  expect_true(isTRUE(b$model_reused) || identical(b$analysis_summary$compiled_model, "reused from an earlier fit"))
  expect_equal(as.data.frame(b$pairwise_comparisons)$estimate,
               as.data.frame(a$pairwise_comparisons)$estimate)
})

test_that("R25.7: the logs carry a fingerprint, not the file name or the message", {
  id <- g("log_text_id")("my unpublished study.csv")
  expect_match(id, "^[0-9a-f]{12}$")
  expect_identical(g("log_text_id")(""), "none")
  expect_match(g("log_condition")(simpleError("arm 'Secret drug' failed")),
               "^class=simpleError \\| id=[0-9a-f]{12}$")
  skip_if_not_installed("logger")
  g("setup_logging")()
  out <- paste(utils::capture.output(
    g("log_upload")(list(token = "tok"), "my unpublished study.csv", 10L, 3L)), collapse = "")
  expect_false(grepl("unpublished", out, fixed = TRUE))
  expect_match(out, paste0("file_id=", id), fixed = TRUE)
  out <- paste(utils::capture.output(
    g("log_upload")(list(token = "tok"), "Combo Treatment demo", 10L, 3L, demo = TRUE)), collapse = "")
  expect_match(out, "demo=Combo Treatment demo", fixed = TRUE)
})

test_that("R25.7: the user is told where the data go, and offered the local app", {
  about <- html_of(g("citationUI")())
  expect_match(about, "Privacy", fixed = TRUE)
  expect_match(about, "30 minutes", fixed = TRUE)
  expect_match(about, "One cookie", fixed = TRUE)
  expect_match(html_of(g("dataUploadUI")("data")), "not saved on the server", fixed = TRUE)
  src <- paste(deparse(g("dashboard_app")), collapse = "\n")
  expect_match(src, "run_dashboard()", fixed = TRUE)
})

# ---- R25.30: limits on the server ---------------------------------------------

test_that("R25.30: counts are kept within the input's limits on the server", {
  cc <- g("clamp_count")
  expect_identical(cc(20000 * 10, 0, 20000, 2000), 20000L)
  expect_identical(cc(-5, 1, 8, 4), 1L)
  expect_identical(cc("abc", 1, 8, 4), 4L)
  expect_identical(cc(NULL, 99, 9999, 999), 999L)
  # No count goes from an input straight to an analysis.
  for (f in c("mod_tumor_growth.R", "mod_survival.R", "mod_synergy.R", "mod_toxicity.R", "mod_power.R")) {
    src <- paste(readLines(pkg_source_files(f), warn = FALSE), collapse = "\n")
    expect_false(grepl("as.integer\\(input\\$(tg|surv)_bayes_(chains|warmup|iter)", src), info = f)
    expect_false(grepl("as.integer\\(input\\$(syn|tox)_n_boot", src), info = f)
    expect_false(grepl("as.integer\\(input\\$pw_lmm_n_sims", src), info = f)
  }
})

test_that("R25.30: the queue has a global cap", {
  skip_if_not_installed("promises")
  old <- options(mE.job_pump = FALSE, mE.job_queue_cap = 2)
  on.exit({ g(".reset_job_registry")(); options(old) }, add = TRUE)
  g(".reset_job_registry")()
  expect_false(g("job_queue_full")())
  g("launch_job")("s1", "test", promise = promises::promise(function(resolve, reject) NULL))
  g("launch_job")("s2", "test", promise = promises::promise(function(resolve, reject) NULL))
  expect_true(g("job_queue_full")())
})

# ---- R25.31: cancel stops the job's processes; a dead worker fails its job ---

test_that("R25.31, R25.30: a real worker: cancel, death and the time limit", {
  skip_on_cran()
  skip_on_os("windows")
  skip_if_not_installed("future")
  skip_if(!nzchar(Sys.which("ps")) && !file.exists("/proc/self/environ"))
  old <- options(mE.job_pump = FALSE)
  future::plan(future::multisession, workers = I(1L))
  on.exit({ g(".reset_job_registry")(); future::plan(future::sequential); options(old) }, add = TRUE)
  g(".reset_job_registry")()
  wait <- function(sid, id, until) {
    for (i in 1:120) {
      g(".pump_jobs")(FALSE)
      j <- g("get_job")(sid, id)
      if (until(j)) return(j)
      Sys.sleep(0.5)
    }
    j
  }
  # Cancel: the processes the job started (as rstan starts its chains) stop.
  task <- list(fun = function() {
    cl <- parallel::makePSOCKcluster(2)
    parallel::clusterEvalQ(cl, Sys.sleep(120))
  }, args = list(), packages = character(0))
  id <- g("launch_job")("sa", "test", task = task)
  wait("sa", id, function(j) identical(j$status, "running") && !is.na(g(".job_worker_pid")(j)))
  started <- integer(0)
  for (i in 1:40) {
    started <- g(".tagged_processes")(id)
    if (length(started) >= 2L) break
    Sys.sleep(0.5)
  }
  expect_gte(length(started), 2L)
  g("cancel_job")("sa", id)
  Sys.sleep(1)
  expect_false(any(vapply(started, g(".process_alive"), logical(1))))
  # A worker killed mid-job: the job fails with a message, and the next runs.
  id2 <- g("launch_job")("sb", "test", task = list(fun = function() Sys.sleep(120),
                                                    args = list(), packages = character(0)))
  j <- wait("sb", id2, function(j) identical(j$status, "running") && !is.na(g(".job_worker_pid")(j)))
  tools::pskill(g(".job_worker_pid")(j), tools::SIGKILL)
  j <- wait("sb", id2, function(j) !identical(j$status, "running"))
  expect_identical(j$status, "failed")
  expect_match(j$error, "background worker stopped")
  id3 <- g("launch_job")("sc", "test", task = list(fun = function() 42, args = list(),
                                                    packages = character(0)))
  j <- wait("sc", id3, function(j) j$status %in% c("completed", "failed"))
  expect_identical(j$result, 42)
  # The time limit.
  options(mE.job_max_secs = 2)
  id4 <- g("launch_job")("sd", "test", task = list(fun = function() Sys.sleep(60), args = list(),
                                                    packages = character(0)))
  j <- wait("sd", id4, function(j) j$status %in% c("completed", "failed"))
  options(mE.job_max_secs = NULL)
  expect_identical(j$status, "failed")
  expect_match(j$error, "limit for one analysis")
})

test_that("R25.31: a process that has exited but was never reaped counts as dead", {
  # In a container with no init process (CI's docker run), a killed worker
  # stays a zombie, which still answers signal 0.
  skip_on_cran()
  skip_on_os("windows")
  f <- tempfile()
  system2("sh", c("-c", shQuote(paste0("sleep 0 & echo $! > ", f, "; exec sleep 5"))),
          wait = FALSE)
  for (i in 1:50) {
    if (file.exists(f) && length(readLines(f, warn = FALSE))) break
    Sys.sleep(0.1)
  }
  pid <- as.integer(readLines(f, warn = FALSE))
  Sys.sleep(0.5)
  skip_if_not(isTRUE(tools::pskill(pid, 0L)), "the child was reaped")
  expect_identical(g(".process_state")(pid), "Z")
  expect_false(g(".process_alive")(pid))
  expect_true(g(".process_alive")(Sys.getpid()))
})

# ---- R25.32: influence above 60 animals ----------------------------------------

test_that("R25.32: per-animal influence is left out above the limit, with a note", {
  tg <- suppressWarnings(suppressMessages(tumor_growth_statistics(
    master_synthetic_data, reference_group = "Vehicle", plots = FALSE,
    influence_max_animals = 10)))
  expect_null(tg$diag_cooks_distance)
  expect_match(tg$influence_note, "this study has 48 animals")
  src <- paste(deparse(g("tumor_growth_server")), collapse = "\n")
  expect_match(src, "influence_max_animals = 60", fixed = TRUE)
})

# ---- R25.33: size and cost ---------------------------------------------------

test_that("R25.33: a bound on study size at upload", {
  f <- tempfile(fileext = ".csv")
  write.csv(data.frame(ID = 1:10, Day = 0, Volume = 100), f, row.names = FALSE)
  old <- options(mouseExperiment.max_rows = 5)
  on.exit(options(old), add = TRUE)
  r <- g("validate_uploaded_file")(f, "csv")
  expect_false(r$valid)
  expect_match(r$message, "at most 5 rows")
  options(mouseExperiment.max_rows = NULL)
  expect_true(g("validate_uploaded_file")(f, "csv")$valid)
})

test_that("R25.33: growth delay's closed-form median is survfit's", {
  set.seed(9)
  for (i in 1:500) {
    n <- sample(2:14, 1)
    time <- sample(1:12, n, replace = TRUE)
    event <- stats::rbinom(n, 1, 0.7)
    ref <- if (!any(event == 1L)) Inf else {
      m <- unname(summary(survival::survfit(survival::Surv(time, event) ~ 1))$table["median"])
      if (is.na(m)) Inf else m
    }
    expect_equal(g("gd_km_median")(time, event), ref, info = paste(time, event, collapse = " "))
  }
})

test_that("R25.30: a file name cannot leave its comment in the R script", {
  lines <- g("script_prep_lines")(list(
    steps = list(), source = list(name = "study.csv\nsystem('x')", ext = "csv")), "df")
  expect_false(any(grepl("^system", lines)))
})
