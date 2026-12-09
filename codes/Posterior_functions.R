# Numerical outputs from the adopted joint posterior.
# Functions are called by Run_analysis.R; no analysis runs when sourced.

# 1. Parameter, trajectory and validation summaries
# ------------------------------------------------------------------------
write_csv <- function(x, name, outdir) write.csv(x, file.path(outdir, paste0(name, ".csv")), row.names = FALSE)
posterior_reports <- function(m, fit, d, outdir, ndraw = 20000) {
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
  # Balance the same 20,000 joint draws across chains for Figs. 1, 2 and 3.
  per_chain <- floor(min(ndraw, nrow(samples)) / length(m$chains))
  draw_indices <- lapply(m$chains, function(x) sample.int(nrow(x), per_chain))
  draws <- do.call(rbind, lapply(seq_along(m$chains), function(ch) m$chains[[ch]][draw_indices[[ch]], , drop = FALSE]))
  saveRDS(draw_indices, file.path(outdir, 'trajectory_draw_indices.rds'))
  trajectories <- matrix(NA_real_, nrow(draws), nrow(grid))
  predictive <- trajectories
  for (i in seq_len(nrow(draws))) {
    pred <- predict_rows(setNames(draws[i, parameter_names], parameter_names), grid)
    trajectories[i, ] <- pred
    # Pair each trajectory with its conditional marker-specific variance draw.
    # This integrates variance uncertainty as well as parameter uncertainty.
    stopifnot(all(c("sigma_ccc", "sigma_dna") %in% colnames(draws)))
    noise_sd <- draws[i, paste0("sigma_", grid$marker)]
    predictive[i, ] <- exp(log(pred) + rnorm(nrow(grid), 0, noise_sd))
  }
  for (type in c("credible", "predictive")) {
    values <- if (type == "credible") trajectories else predictive
    q <- t(apply(values, 2, quantile, c(.025, .5, .975)))
    z <- cbind(grid, lower = q[, 1], median = q[, 2], upper = q[, 3])
    z$role <- ifelse(z$condition <= 4, "Fitting: Conditions 1-4", "Validation: Conditions 5-8")
    z$status <- label
    if (type == "credible") {
      # Curves use the arithmetic posterior mean on the original scale.
      # Medians are also retained for comparison; intervals remain quantiles.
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
    z <- simulate_model(p, t3, 1L)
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
# Figs. 1/2a/S2. Each trajectory uses a joint posterior draw; the plotted line
# is not obtained by substituting marginal parameter means into the ODE.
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
# Long-term predictions use 20,000 joint draws (seed + 91).
etv_report <- function(obj, outdir, ndraw = 20000) {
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
  invisible(list(mean = mean(day60_ratio), median = median(day60_ratio)))
}


# Manuscript values use the same posterior and plotted means as the figures.
manuscript_report <- function(obj, outdir, unused = NULL) {
  s <- do.call(rbind, obj$mcmc$chains)
  co <- cor(log10(s[, parameter_names]))
  other <- setdiff(parameter_names, c("lambda", "rr"))
  flux <- read.csv(file.path(outdir, "Fig3_source_flux_and_fraction.csv"))
  fraction <- subset(flux, time == 50 & quantity == "cccDNA fraction")
  etv <- read.csv(file.path(outdir, "ETV_one_year_trajectory.csv"))
  trajectory <- read.csv(file.path(outdir, "trajectory_credible_95.csv"))
  z <- subset(trajectory, marker == "ccc" & time == 60)
  ratio <- z$mean[z$condition == 2] / z$mean[z$condition == 1]
  rows <- list()
  add <- function(quantity, value, unit, basis) {
    rows[[length(rows)+1L]] <<- data.frame(quantity, value, unit, basis)
  }
  add("unique_fitting_means", sum(obj$data$use_for_fit), "observations", "shared measurements counted once")
  add("unique_validation_means", sum(obj$data$use_for_validation), "observations", "excludes observations used for fitting")
  add("cccDNA_half_life_median", median(log(2)/s[,"dx"]), "days", "median of draw-specific half-lives; all retained draws")
  add("HBV_DNA_half_life_median", median(log(2)/s[,"rho"]), "days", "median of draw-specific half-lives; all retained draws")
  add("lambda_r_Pearson_log10", co["lambda","rr"], "correlation", "all retained draws; log10 scale")
  add("lambda_r_max_abs_Pearson_with_others_log10", max(abs(co[c("lambda","rr"),other])), "correlation", "all retained draws; log10 scale")
  group <- cut(s[,"rr"],quantile(s[,"rr"],seq(0,1,.25)),include.lowest=TRUE,labels=FALSE)
  h <- tapply(log(2)/s[,"dx"],group,median)
  add("r_quartile_cccDNA_half_life_median_min",min(h),"days","r quartiles; all retained draws")
  add("r_quartile_cccDNA_half_life_median_max",max(h),"days","r quartiles; all retained draws")
  add("cccDNA_source_fraction_day50_mean",fraction$mean,"fraction","20000 chain-balanced joint draws; Fig. 3")
  add("cccDNA_source_fraction_day50_SD",fraction$sd,"fraction","20000 chain-balanced joint draws; Fig. 3")
  add("ETV_cccDNA_after_365_days_mean",etv$mean[etv$time==395],"copies/well","20000 joint draws; Fig. S4")
  add("ETV0_vs_untreated_cccDNA_day60_log10_reduction",-log10(ratio),"log10 units","ratio of plotted posterior mean trajectories; Figs. 1/2")
  write_csv(do.call(rbind,rows),"manuscript_summary",outdir)
}
