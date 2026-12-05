# Numerical outputs from the adopted joint posterior.
# Functions are called by Run_analysis.R; no analysis runs when sourced.

# 1. Parameter, trajectory and validation summaries
# ------------------------------------------------------------------------
write_csv <- function(x, name, outdir) write.csv(x, file.path(outdir, paste0(name, ".csv")), row.names = FALSE)
posterior_reports <- function(m, fit, d, outdir, ndraw = 2000) {
  samples <- do.call(rbind, m$chains)
  diagnostics <- mcmc_diagnostics(m)
  write_csv(diagnostics, "mcmc_diagnostics", outdir)
  ok <- all(diagnostics$convergence_screen_pass)
  label <- if (ok) "Convergence screen passed; inspect traces" else "EXPLORATORY: MCMC convergence screen failed"
  summary <- do.call(rbind, lapply(seq_len(ncol(samples)), function(i) {
    x <- samples[, i]
    qq <- quantile(x, c(.025, .5, .975))
    h <- HDInterval::hdi(x, credMass = .95)
    data.frame(parameter = colnames(samples)[i], RSS_best_fit = if (i <= 9) exp(fit$par[i]) else NA, mean = mean(x), median = qq[2], ETI_lower = qq[1], ETI_upper = qq[3], HDI_lower = h[1], HDI_upper = h[2])
  }))
  write_csv(summary, "Table1_parameter_summary", outdir)
  # The manuscript reports Pearson correlations on log10-transformed parameters.
  # Use all retained draws; the Fig. S3 display subset is exported separately.
  write.csv(
    cor(log10(samples[, parameter_names])),
    file.path(outdir, "parameter_correlations_log10.csv")
  )
  # Pointwise intervals on model trajectories, and future observations at the SAME summary-data level.
  times <- sort(unique(c(seq(0, 60, .5), d$time)))
  grid <- expand.grid(time = times, marker = c("ccc", "dna"), condition = 1:8, stringsAsFactors = FALSE)
  set.seed(seed + 32)
  draws <- samples[sample.int(nrow(samples), min(ndraw, nrow(samples))), , drop = FALSE]
  trajectories <- matrix(NA_real_, nrow(draws), nrow(grid))
  predictive <- trajectories
  for (i in seq_len(nrow(draws))) {
    pred <- predict_rows(setNames(draws[i, parameter_names], parameter_names), grid)
    trajectories[i, ] <- pred
    sig <- ifelse(grid$marker == "ccc", draws[i, "sigma_ccc"], draws[i, "sigma_dna"])
    predictive[i, ] <- exp(log(pred) + rnorm(nrow(grid), 0, sig))
  }
  for (type in c("credible", "predictive")) {
    values <- if (type == "credible") trajectories else predictive
    q <- t(apply(values, 2, quantile, c(.025, .5, .975)))
    z <- cbind(grid, lower = q[, 1], median = q[, 2], upper = q[, 3])
    z$role <- ifelse(z$condition <= 4, "Fitting: Conditions 1-4", "Validation: Conditions 5-8")
    z$status <- label
    if (type == "credible") {
      # Average trajectories on the original copies/well scale, then plot on
      # the logarithmic axis, as in the original Fig. 1/2 implementation.
      # This is not a trajectory evaluated at posterior-mean parameters.
      z$mean <- colMeans(values)
      for (marker in c("ccc", "dna")) {
        initial_parameter <- if (marker == "ccc") "x0" else "y0"
        initial_q <- quantile(samples[, initial_parameter], c(.025, .5, .975))
        z[z$time == 0 & z$marker == marker, c("lower", "median", "upper")] <- matrix(rep(initial_q, each = sum(z$time == 0 & z$marker == marker)), ncol = 3)
        z$mean[z$time == 0 & z$marker == marker] <- mean(samples[, initial_parameter])
      }
    }
    write_csv(z, paste0("trajectory_", type, "_95"), outdir)
    if (type == "credible") credible <- z
    if (type == "predictive") pi <- z
  }
  # Fig.3 uses the SAME joint parameter/initial-value draws as Figs.1/2.
  # Flux bands are deterministic-model 2.5th/97.5th percentiles: parameter
  # uncertainty only. Do not add sigma-based observation noise here.
  t3 <- seq(0, 60, .5)
  contrib <- matrix(NA_real_, nrow(draws), length(t3))
  integrated <- contrib
  cccflux <- contrib
  for (i in seq_len(nrow(draws))) {
    p <- setNames(draws[i, parameter_names], parameter_names)
    z <- simulate_model(p, t3)
    integrated[i, ] <- p["lambda"] * (-expm1(-p["rr"] * t3))
    cccflux[i, ] <- p["alpha"] * z[, "ccc1"]
    contrib[i, ] <- cccflux[i, ] / (cccflux[i, ] + integrated[i, ])
  }
  flux <- do.call(rbind, lapply(c("integrated source", "cccDNA source", "cccDNA fraction"), function(nm) {
    x <- switch(nm,
      "integrated source" = integrated,
      "cccDNA source" = cccflux,
      "cccDNA fraction" = contrib
    )
    q <- t(apply(x, 2, quantile, c(.025, .5, .975)))
    data.frame(
      time = t3, quantity = nm, lower = q[, 1], median = q[, 2], upper = q[, 3],
      mean = colMeans(x), sd = apply(x, 2, sd)
    )
  }))
  write_csv(flux, "Fig3_source_flux_and_fraction", outdir)
  invisible(list(summary = summary, diagnostics = diagnostics, credible = credible, pi = pi, ok = ok))
}
# Compare observations with the same pointwise posterior means drawn in
# Figs. 1/2a/S2. These are means of trajectories on the original scale, not
# a trajectory evaluated at mean parameters. Use distinct observations only.
validation_report <- function(d, outdir, posterior) {
  obs <- d
  key <- function(x) paste(x$condition, x$marker, x$time)
  credible <- posterior$credible
  pi <- posterior$pi
  stopifnot(!is.null(credible), !is.null(pi),
    !anyDuplicated(key(credible)), !anyDuplicated(key(pi)))
  ix <- match(key(obs), key(credible))
  ip <- match(key(obs), key(pi))
  stopifnot(!anyNA(ix), !anyNA(ip), all(is.finite(credible$mean[ix])),
    all(credible$mean[ix] > 0))
  obs$predicted <- credible$mean[ix]
  obs$prediction_summary <- "pointwise posterior mean trajectory"
  obs$ln_residual <- log(obs$value / obs$predicted)
  obs$log10_residual <- obs$ln_residual / log(10)
  obs$PI_lower <- pi$lower[ip]
  obs$PI_upper <- pi$upper[ip]
  obs$PI_covered <- obs$value >= obs$PI_lower & obs$value <= obs$PI_upper
  write_csv(obs, "observed_vs_predicted", outdir)
  metric <- function(z) {
    a <- log10(z$value)
    b <- log10(z$predicted)
    n <- length(a)
    ccc <- if (n > 1) 2 * mean((a - mean(a)) * (b - mean(b))) / (mean((a - mean(a))^2) + mean((b - mean(b))^2) + (mean(a) - mean(b))^2) else NA_real_
    data.frame(
      n = n, RSS_ln = sum(z$ln_residual^2), RMSE_log10 = sqrt(mean(z$log10_residual^2)), Pearson_log10 = if (n > 2) cor(a, b) else NA, Lin_CCC_log10 = ccc,
      PI_coverage = if ("PI_covered" %in% names(z)) mean(z$PI_covered) else NA
    )
  }
  evalobs <- subset(obs, use_for_fit | use_for_validation)
  metrics <- do.call(rbind, lapply(split(evalobs, list(evalobs$role, evalobs$marker), drop = TRUE), function(z) cbind(role = z$role[1], marker = z$marker[1], condition = "all", metric(z))))
  bycondition <- do.call(rbind, lapply(split(evalobs, list(evalobs$condition, evalobs$marker), drop = TRUE), function(z) cbind(role = z$role[1], marker = z$marker[1], condition = as.character(z$condition[1]), metric(z))))
  write_csv(rbind(metrics, bycondition), "fit_validation_metrics", outdir)
}

# Fig. S4 and the day-60 treatment contrast reported in the main text.
# Use the same 1,000 joint draws as the adopted analysis (seed + 91).
etv_report <- function(obj, outdir, ndraw = 1000) {
  samples <- do.call(rbind, obj$mcmc$chains)
  set.seed(seed + 91)
  draws <- samples[sample.int(nrow(samples), min(ndraw, nrow(samples))), , drop = FALSE]
  grid <- data.frame(time = seq(30, 395, 5), scenario = "ETV from day 30")
  trajectory <- matrix(NA_real_, nrow(draws), nrow(grid))
  day60_ratio <- numeric(nrow(draws))
  for (i in seq_len(nrow(draws))) {
    p <- setNames(draws[i, parameter_names], parameter_names)
    trajectory[i, ] <- simulate_model(p, grid$time, 3L)[, "ccc3"]
    z <- simulate_model(p, c(30, 45, 60), 1:4)
    day60_ratio[i] <- z[3, "ccc2"] / z[3, "ccc1"]
  }
  q <- t(apply(trajectory, 2, quantile, c(.025, .5, .975)))
  write_csv(
    cbind(grid, lower = q[, 1], median = q[, 2], upper = q[, 3], mean = colMeans(trajectory)),
    "ETV_one_year_trajectory", outdir
  )
  invisible(mean(day60_ratio))
}

# Values explicitly reported in the main text, beyond Table 1.
# The basis column distinguishes full-posterior summaries from trajectory subsets.
manuscript_report <- function(obj, outdir, day60_ratio) {
  s <- do.call(rbind, obj$mcmc$chains)
  co <- cor(log10(s[, parameter_names]))
  other <- setdiff(parameter_names, c("lambda", "rr"))
  flux <- read.csv(file.path(outdir, "Fig3_source_flux_and_fraction.csv"))
  fraction <- subset(flux, time == 50 & quantity == "cccDNA fraction")
  etv <- read.csv(file.path(outdir, "ETV_one_year_trajectory.csv"))
  rows <- list()
  add <- function(quantity, value, unit, basis) {
    rows[[length(rows) + 1L]] <<- data.frame(quantity, value, unit, basis)
  }
  add("unique_fitting_means", sum(obj$data$use_for_fit), "observations", "shared measurements counted once")
  add("unique_validation_means", sum(obj$data$use_for_validation), "observations", "excludes observations used for fitting")
  # Original manuscript convention: transform the posterior mean rate.
  # This plug-in estimate is NOT the posterior mean of individual half-lives.
  add("cccDNA_half_life_at_mean_rate", log(2) / mean(s[, "dx"]), "days", "ln(2) / posterior mean d; all retained draws")
  add("HBV_DNA_half_life_at_mean_rate", log(2) / mean(s[, "rho"]), "days", "ln(2) / posterior mean rho; all retained draws")
  add("lambda_r_Pearson_log10", co["lambda", "rr"], "correlation", "all retained posterior draws, log10 scale")
  add("lambda_r_max_abs_Pearson_with_others_log10", max(abs(co[c("lambda", "rr"), other])), "correlation", "all retained posterior draws, log10 scale")
  # Conditional half-life summaries used to assess the lambda/r compensation.
  r_group <- cut(s[, "rr"], quantile(s[, "rr"], seq(0, 1, .25)), include.lowest = TRUE, labels = FALSE)
  conditional_half_life <- tapply(s[, "dx"], r_group, function(d) log(2) / mean(d))
  add("r_quartile_cccDNA_half_life_at_mean_rate_min", min(conditional_half_life), "days", "ln(2) / group mean d; all retained draws; quartiles of r")
  add("r_quartile_cccDNA_half_life_at_mean_rate_max", max(conditional_half_life), "days", "ln(2) / group mean d; all retained draws; quartiles of r")
  add("cccDNA_source_fraction_day50_mean", fraction$mean, "fraction", "2000 joint draws; Fig. 3")
  add("ETV_cccDNA_after_365_days_mean", etv$mean[etv$time == 395], "copies/well", "1000 joint draws; Fig. S4")
  add("ETV0_vs_untreated_cccDNA_day60_log10_reduction", -log10(day60_ratio), "log10 units", "negative log10 of mean within-draw ratio; 1000 joint draws")
  write_csv(do.call(rbind, rows), "manuscript_summary", outdir)
}
