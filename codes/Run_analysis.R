#!/usr/bin/env Rscript
# One entry point for setup, data/model checks, figures, reports and estimation.
# Existing results are inputs. New outputs default to results/reproduced/.
file_arg <- grep("^--file=", commandArgs(), value = TRUE)
root <- normalizePath(file.path(dirname(sub("^--file=", "", file_arg[1])), ".."), winslash = "/")
setwd(root)
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || "--help" %in% args) {
  cat("Usage: Rscript codes/Run_analysis.R STAGE [options]\n",
    "Stages: setup, check, figures, summaries, verify, fit, mcmc, profile, all\n",
    "  --results PATH     Input result directory (default: results)\n",
    "  --output PATH      New outputs (default: results/reproduced)\n",
    "  --font FAMILY      Installed font (default: Arial)\n",
    "  --workers 1..4     MCMC workers (default: 4)\n",
    "  --iterations N     Optional test-run length (>= 2000)\n",
    sep = ""
  )
  quit(save = "no")
}
stage <- args[1]
stopifnot(stage %in% c("setup", "check", "figures", "summaries", "verify", "fit", "mcmc", "profile", "all"))
flags <- c("--results", "--output", "--font", "--workers", "--iterations")
if (length(args) > 1) {
  if (length(args) %% 2 != 1 || any(!args[seq(2, length(args), by = 2)] %in% flags)) stop("Use flag/value pairs. See --help.")
}
value <- function(flag, default) {
  i <- match(flag, args)
  if (is.na(i)) default else args[i + 1L]
}
if (stage == "setup") {
  packages <- c("deSolve", "readxl", "coda", "HDInterval", "ragg", "digest")
  missing <- packages[!vapply(packages, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
  if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
  cat("R dependencies available. Model checks/estimation also need a C compiler.\n")
  quit(save = "no")
}
# Resolve new output paths and protect the archived results from overwriting.
absolute_path <- function(path) {
  if (any(strsplit(gsub("\\\\", "/", path), "/", fixed = TRUE)[[1]] == "..")) stop("Use a path without '..' components.")
  tail <- character()
  while (!file.exists(path)) {
    tail <- c(basename(path), tail)
    path <- dirname(path)
  }
  do.call(file.path, as.list(c(normalizePath(path, winslash = "/"), tail)))
}
source_results <- absolute_path(value("--results", "results"))
output <- absolute_path(value("--output", "results/reproduced"))
font <- value("--font", "Arial")
workers <- as.integer(value("--workers", "4"))
iterations <- value("--iterations", NA_character_)
stopifnot(workers %in% 1:4)
if (!is.na(iterations)) stopifnot(as.integer(iterations) >= 2000L)
within <- function(path, parent) identical(path, parent) || startsWith(path, paste0(parent, "/"))
protected <- vapply(c("codes", "data", "figure"), function(p) within(output, file.path(root, p)), logical(1))
if (identical(output, root) || any(protected) || (within(output, file.path(root, "results")) && !within(output, file.path(root, "results/reproduced")))) {
  stop("--output must be results/reproduced/ or a separate work directory.")
}
source("codes/Model_functions.R")
source("codes/Posterior_functions.R")
source("codes/Check_results.R")

# estimate_and_report
# ------------------------------------------------------------------------
estimate_and_report <- function(stage, root, input) {
  compile_model()
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  initialization <- readRDS("data/estimation_starting_states.rds")

  if (stage == "fit") {
    inp <- read_data(file.path(root, "data"))
    objective <- make_objective(subset(inp$data, use_for_fit))
    stopifnot(sum(inp$data$use_for_fit) == 86L, sum(inp$data$use_for_validation) == 68L)
    out <- file.path(root, "main")
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    set.seed(seed + 3009)
    b <- range_bounds()
    message("Optimizing the fixed main-analysis domain with eight starts")
    fit <- fit_multistart(objective, b, nstart = 8, start = initialization$main_fit, maxit = 4000)
    fit$bounds <- b
    saveRDS(list(fit = fit, data = inp$data), file.path(out, "fit.rds"))
    message("Fitted RSS: ", format(fit$rss, digits = 15))
  }

  if (stage == "mcmc") {
    niter <- as.integer(Sys.getenv("CCCDNA_ITER", "320000"))
    workers <- as.integer(Sys.getenv("CCCDNA_WORKERS", "4"))
    stopifnot(niter >= 2000, workers >= 1, workers <= 4)
    # A new fit takes precedence; otherwise use the fit stored with the archived posterior.
    fit_file <- file.path(input, "main", "fit.rds")
    if (!file.exists(fit_file)) fit_file <- file.path(input, "main", "analysis.rds")
    obj <- readRDS(fit_file)
    d <- subset(obj$data, use_for_fit)
    objective <- make_objective(d)
    fit <- obj$fit
    b <- fit$bounds
    out <- file.path(root, "main")
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    starts <- lapply(initialization$posterior_starts, function(s) pmin(pmax(s, b$lower + 1e-6), b$upper - 1e-6))
    starts[[1]] <- pmin(pmax(fit$par, b$lower + 1e-6), b$upper - 1e-6)
    one_chain <- function(ch) {
      # Each chain has its own deterministic seed, independent of worker count.
      set.seed(2026120900L + ch)
      run_mcmc(objective, d, b, fit$par, niter, floor(niter / 2),
        nchains = 1,
        initial_states = list(starts[[ch]]), global_r_probability = .1
      )
    }
    # Serial execution also works on Windows, where fork-based parallelism is unavailable.
    chains <- if (workers > 1 && .Platform$OS.type != "windows") {
      parallel::mclapply(1:4, one_chain, mc.cores = workers, mc.set.seed = FALSE)
    } else {
      lapply(1:4, one_chain)
    }
    if (any(vapply(chains, inherits, logical(1), "try-error"))) stop("One or more chains failed")
    m <- chains[[1]]
    m$chains <- lapply(chains, function(x) x$chains[[1]])
    m$acceptance <- vapply(chains, function(x) x$acceptance, numeric(1))
    m$initial_states <- lapply(chains, function(x) x$initial_states[[1]])
    ans <- list(
      fit = fit,
      data = obj$data, mcmc = m, settings = list(mode = "one_sided_4", chain_seed_base = 2026120900L,
        lambda_lower_decades = 4L, r_upper_decades = 4L, iterations = niter)
    )
    saveRDS(ans, file.path(out, "analysis.rds"))
    diag <- mcmc_diagnostics(m)
    write_csv(diag, "mcmc_diagnostics", out)
    print(diag)
    if (!all(diag$convergence_screen_pass)) warning("Convergence screen failed; do not treat this run as publication results.")
  }

  if (stage == "report") {
    obj <- readRDS(file.path(input, "main", "analysis.rds"))
    out <- file.path(root, "main")
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    destination <- file.path(out, "analysis.rds")
    original <- file.path(input, "main", "analysis.rds")
    if (normalizePath(original) != normalizePath(destination, mustWork = FALSE)) {
      stopifnot(file.copy(original, destination, overwrite = TRUE))
    }
    post <- posterior_reports(obj$mcmc, obj$fit, obj$data, out, ndraw = 2000)
    validation_report(obj$data, out, post)
    ratio <- etv_report(obj, out, ndraw = 1000)
    manuscript_report(obj, out, ratio)
  }
}

if (stage %in% c("check", "all")) {
  check_archive()
  check_model()
  check_data_results()
}
if (stage %in% c("fit", "all")) estimate_and_report("fit", file.path(output, "results"), source_results)
if (stage %in% c("mcmc", "all")) {
  fit_source <- if (stage == "all") file.path(output, "results") else source_results
  Sys.setenv(CCCDNA_WORKERS = workers)
  if (!is.na(iterations)) Sys.setenv(CCCDNA_ITER = iterations)
  estimate_and_report("mcmc", file.path(output, "results"), fit_source)
}

if (stage == "all") source_results <- file.path(output, "results")
if (stage %in% c("summaries", "all")) {
  target <- file.path(output, "results")
  estimate_and_report("report", target, source_results)
}
if (stage %in% c("figures", "all")) {
  source("codes/Figure_functions.R")
  plot_data <- file.path(output, "figure_data")
  export_plot_data(plot_data, file.path(source_results, "main"))
  common <- c("--results", file.path(source_results, "main"), "--plot-data", plot_data, "--output", file.path(output, "figure"), "--font", font)
  scripts <- c("Fig1and2_fitting_validation", "Fig3_source_contributions", "FigS1_experimental_data", "FigS2_predictive_intervals", "FigS3_parameter_pairs", "FigS4_ETV_simulation", "FigS5_parameter_distributions")
  for (name in scripts) {
    script <- paste0("codes/", name, ".R")
    message("Running ", script)
    status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(c(script, common)))
    if (status != 0) stop(script, " failed (exit ", status, ")")
  }
}
if (stage == "verify") check_reproduction(output)
if (stage == "profile") {
  compile_model()
  source("codes/Profile_likelihood.R")
  profile_likelihood_report(source_results, file.path(output, "profile_likelihood"))
}
message("Completed ", stage, ". New outputs: ", output)
