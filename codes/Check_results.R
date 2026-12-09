# Archive, model/data and regenerated-output checks.
# Run with: Rscript codes/Run_analysis.R check (or verify after reproduction).

# check_archive
# ------------------------------------------------------------------------
check_archive <- function() {
  manifest <- readLines("results/verification/SHA256SUMS.txt")
  expected <- substr(manifest, 1, 64)
  paths <- substring(manifest, 67)
  stopifnot(all(file.exists(paths)))
  actual <- vapply(paths, digest::digest, character(1), algo = "sha256", file = TRUE, serialize = FALSE)
  bad <- paths[actual != expected]
  if (length(bad)) stop("Archive checksum mismatch: ", paste(bad, collapse = ", "))
  cat("PASS: ", length(paths), " archive checksums\n", sep = "")
}

# check_model
# ------------------------------------------------------------------------
check_model <- function() {
  compile_model()
  p <- initial
  for (cs in list(1:4, 5:8)) {
    tt <- c(0, 2, 29.999, 30, 30.001, 44.999, 45, 45.001, 60)
    cc <- simulate_model(p, tt, cs)
    rr <- simulate_model(p, tt, cs, TRUE)
    stopifnot(max(abs(log(cc[, -1] / rr[, -1]))) < 1e-5)
  }
  y <- rep(c(2e5, 1e7), 4)
  for (tt in c(0, 29.999999, 30, 30.000001, 44.999999, 45, 45.000001)) {
    for (cs in list(1:4, 5:8)) {
      expected <- rhs_R(tt, y, p, cs)[[1]]
      for (i in 1:4) {
        k <- cs[i]
        e <- if (tt >= schedules$ETV[k]) 1 - p["epsilon"] else 1
        src <- if (tt >= schedules$Tet[k]) 0 else p["lambda"] * (-expm1(-p["rr"] * tt))
        stopifnot(abs(expected[2 * i] - (e * (src + p["alpha"] * y[2 * i - 1]) - p["rho"] * y[2 * i])) < 1e-8)
      }
    }
  }
  p["epsilon"] <- 1
  tt <- c(0, 1, 10, 30, 45, 60)
  z <- simulate_model(p, tt)
  stopifnot(max(abs(log(z[, "dna2"] / (p["y0"] * exp(-p["rho"] * tt))))) < 1e-5)
  p <- initial
  a <- simulate_model(p, c(2, 30, 45, 60))
  b <- simulate_model(p, sort(unique(c(seq(0, 60, .1), 2, 30, 45, 60))), rtol = 1e-10)
  stopifnot(max(abs(log(a[, -1] / b[match(a[, 1], b[, 1]), -1]))) < 1e-5)
  stopifnot(
    length(initial) == 9, !("tme30" %in% names(initial)), make_bounds(initial)$upper["epsilon"] == 0,
    isTRUE(all.equal(exp(range_bounds()$lower[c("lambda", "rr")]), c(lambda=1.115e7, rr=1.4e-10))),
    isTRUE(all.equal(exp(range_bounds()$upper[c("lambda", "rr")]), c(lambda=1.115e17, rr=1.4)))
  )
  cat("PASS: C/R equivalence, switches, ETV limiting case, mesh/tolerance invariance, parameter bounds\n")
}

# check_data_results
# ------------------------------------------------------------------------
check_data_results <- function() {
  compile_model()
  out <- tempfile("data_check_")
  dir.create(out)
  input <- read_data(out)
  now <- input$data
  stopifnot(
    all(table(paste(input$raw$condition, input$raw$marker, input$raw$time)) == 3L),
    isTRUE(all.equal(read.csv("data/processed/analysis_data.csv"), now))
  )
  a <- readRDS("results/main/analysis.rds")
  stopifnot(
    identical(a$data, now), nrow(now) == 260L,
    sum(now$use_for_fit) == 86L, sum(now$use_for_validation) == 68L,
    sum(now$use_for_validation & now$marker == "ccc") == 35L,
    sum(now$use_for_validation & now$marker == "dna") == 33L,
    !anyDuplicated(now$observation_id[now$use_for_fit | now$use_for_validation])
  )
  # Workbook drug annotations must agree with the ODE schedules.
  for (file in list.files("data/raw", pattern = "xlsx$", full.names = TRUE)) {
    for (k in 1:8) {
      x <- as.data.frame(readxl::read_excel(file, sheet = paste("Condition", k)))
      etv <- x$day[!is.na(x$drug) & grepl("ETV", x$drug)]
      tet <- x$day[!is.na(x$drug) & grepl("TET", x$drug, ignore.case = TRUE)]
      stopifnot(
        identical(if (length(etv)) min(etv) else Inf, schedules$ETV[k]),
        identical(if (length(tet)) min(tet) else Inf, schedules$Tet[k])
      )
    }
  }
  # Shared observations must have compatible drug histories at sampling.
  for (g in split(now, now$observation_id)) {
    if (nrow(g) > 1) {
      s <- schedules[g$condition, c("ETV", "Tet")]
      s[s >= g$time[1]] <- Inf
      stopifnot(nrow(unique(s)) == 1L)
    }
  }
  stopifnot(
    is.null(a$mcmc$fixed_variance),
    identical(unname(a$mcmc$prior), c(2, .5)),
    all(vapply(a$mcmc$chains, function(x) identical(colnames(x), c(parameter_names, "sigma_ccc", "sigma_dna")), logical(1))),
    length(a$mcmc$chains) == 4,
    all(vapply(a$mcmc$chains, nrow, integer(1)) == 640000L),
    a$mcmc$global_r_probability == .1,
    isTRUE(all.equal(range_bounds(), a$fit$bounds))
  )
  objective <- make_objective(subset(now, use_for_fit))
  stopifnot(abs(objective(a$fit$par) - a$fit$rss) < 1e-8)
  stopifnot(all(read.csv("results/main/mcmc_diagnostics.csv")$convergence_screen_pass))
  # Guard against using a different point estimate in Fig. 2b than in Fig. 2a.
  obs <- read.csv("results/main/observed_vs_predicted.csv")
  trajectory <- read.csv("results/main/trajectory_credible_95.csv")
  key <- function(x) paste(x$condition, x$marker, x$time)
  ix <- match(key(obs), key(trajectory))
  stopifnot(!anyNA(ix), !anyDuplicated(key(trajectory)),
    all(obs$prediction_summary == "pointwise posterior mean trajectory"),
    isTRUE(all.equal(obs$predicted, trajectory$mean[ix], tolerance = 1e-12)),
    identical(obs$use_for_validation, now$use_for_validation))
  cat("PASS: canonical data, treatment schedules, shared observations, archived draws, bounds and RSS.\n")
  cat("PASS: Fig. 2a/2b use the same posterior mean predictions.\n")
}

# check_reproduction
# ------------------------------------------------------------------------
check_reproduction <- function(generated = "results/reproduced") {
  records <- list()
  record <- function(file, check) {
    records[[length(records) + 1L]] <<- data.frame(file = file, check = check, passed = TRUE)
  }
  for (folder in c("main", "figure_data")) {
    for (file in list.files(file.path("results", folder), pattern = "\\.csv$", full.names = TRUE)) {
      # This optional sensitivity table comes from separate multi-domain runs,
      # not from the main posterior. Reproduce it with Range_sensitivity.R all.
      if (basename(file) == "range_sensitivity.csv") next
      a <- read.csv(file, check.names = FALSE)
      target <- if (folder == "figure_data") {
        file.path(generated, "figure_data", basename(file))
      } else {
        file.path(generated, file)
      }
      b <- read.csv(target, check.names = FALSE)
      stopifnot(identical(dim(a), dim(b)), identical(names(a), names(b)))
      for (column in names(a)) {
        x <- a[[column]]
        y <- b[[column]]
        stopifnot(identical(is.na(x), is.na(y)))
        keep <- !is.na(x)
        if (is.numeric(x) && is.numeric(y)) {
          stopifnot(all(x[keep] == y[keep] | abs(x[keep] - y[keep]) <= 1e-12 + 1e-11 * abs(x[keep])))
        } else {
          stopifnot(identical(as.character(x), as.character(y)))
        }
      }
      record(file, "table values")
    }
  }
  for (file in list.files("figure", pattern = "\\.png$", full.names = TRUE, recursive = TRUE)) {
    a <- digest::digest(file, algo = "sha256", file = TRUE)
    b <- digest::digest(file.path(generated, file), algo = "sha256", file = TRUE)
    if (a != b) stop("PNG differs: ", file, ". Check installed font, R/ragg versions and numerical inputs.")
    record(file, "identical R PNG export")
  }
  dir.create(file.path(generated, "verification"), recursive = TRUE, showWarnings = FALSE)
  write.csv(do.call(rbind, records), file.path(generated, "verification/reproduction_checks.csv"), row.names = FALSE)
  cat("PASS: ", length(records), " table/figure checks\n", sep = "")
}
