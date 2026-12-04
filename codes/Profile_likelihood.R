# Optional likelihood diagnostic for lambda and r.
# Run with: Rscript codes/Run_analysis.R profile
# This check never replaces the adopted least-squares fit or posterior draws.
profile_likelihood_report <- function(input, outdir) {
  obj <- readRDS(file.path(input, "main", "analysis.rds"))
  dat <- subset(obj$data, use_for_fit)
  bounds <- obj$mcmc$bounds
  rss <- make_objective(dat)
  n <- as.numeric(table(factor(dat$marker, levels = c("ccc", "dna"))))
  stopifnot(length(n) == 2L, all(n > 9), !anyDuplicated(dat$observation_id),
    identical(bounds, obj$fit$bounds))

  # Same normal observation model on log replicate means as the main analysis.
  # Each marker's variance is profiled at RSS_m/n_m. Up to an additive constant,
  # -2 log likelihood is sum_m n_m log(RSS_m/n_m). Priors are not included.
  deviance <- function(theta) {
    x <- rss(theta, TRUE)
    if (any(!is.finite(x)) || any(x <= 0)) return(1e100)
    sum(n * log(x / n))
  }
  set.seed(20261125)
  fit <- fit_multistart(deviance, bounds, nstart = 8, start = obj$fit$par, maxit = 2500)
  if (!is.finite(fit$rss) || fit$rss >= 1e50) stop("No valid likelihood optimum found")
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  fit_starts <- fit$starts
  names(fit_starts)[names(fit_starts) == "RSS"] <- "profile_deviance"
  write.csv(fit_starts, file.path(outdir, "likelihood_fit_starts.csv"), row.names = FALSE)

  profile_one <- function(j, grid) {
    rows <- list()
    warm <- fit$par
    for (i in seq_along(grid)) {
      fixed <- grid[i]
      # For r, log(lambda*r) follows the compensatory ridge efficiently.
      # The feasible lambda bounds are updated at each fixed r value.
      encode <- if (j == 9) to_q else identity
      decode <- if (j == 9) from_q else identity
      qb <- if (j == 9) q_bounds(bounds) else bounds
      if (j == 9) {
        qb$lower[5] <- bounds$lower[5] + fixed
        qb$upper[5] <- bounds$upper[5] + fixed
      }
      objective <- function(x) deviance(decode(append(x, fixed, after = j - 1)))
      ridge <- fit$par
      other <- if (j == 9) 5 else 9
      ridge[other] <- sum(fit$par[c(5, 9)]) - fixed
      ridge[j] <- fixed
      starts <- list(ridge, warm, fit$par, obj$fit$par)
      # Historical RSS-profile solutions in the archived object are optional
      # optimization starts only; all likelihood values are freshly evaluated.
      old <- obj$profiles
      if (!is.null(old) && all(parameter_names %in% names(old)) && nrow(old)) {
        near <- old[which.min(abs(log(old[[parameter_names[j]]]) - fixed)), ]
        starts[[5]] <- setNames(log(unlist(near[parameter_names])), parameter_names)
      }
      fits <- lapply(starts, function(s) {
        s[j] <- fixed
        p <- encode(s)[-j]
        nlminb(pmin(pmax(p, qb$lower[-j]), qb$upper[-j]), objective,
          lower = qb$lower[-j], upper = qb$upper[-j],
          control = list(iter.max = 2000, eval.max = 6000, rel.tol = 1e-10, x.tol = 1e-8))
      })
      objectives <- vapply(fits, function(x) x$objective, numeric(1))
      minimum <- which.min(objectives)
      selected <- minimum
      # Prefer a converged solution when its deviance is numerically identical
      # to the minimum. Keep the minimum-start status in the exported audit.
      equivalent <- which(vapply(fits, function(x) x$convergence == 0, logical(1)) &
        objectives <= objectives[minimum] + 1e-7)
      if (length(equivalent)) selected <- equivalent[which.min(objectives[equivalent])]
      best <- fits[[selected]]
      warm <- setNames(decode(append(best$par, fixed, after = j - 1)), parameter_names)
      stopifnot(all(is.finite(warm)), all(warm >= bounds$lower - 1e-8),
        all(warm <= bounds$upper + 1e-8))
      components <- rss(warm, TRUE)
      rows[[i]] <- data.frame(parameter = parameter_names[j], value = exp(fixed),
        deviance = best$objective, delta = best$objective - fit$rss,
        convergence = best$convergence, minimum_start_convergence = fits[[minimum]]$convergence,
        t(exp(warm)),
        RSS_ccc = components[1], RSS_dna = components[2])
      message("Profile ", parameter_names[j], ": ", i, "/", length(grid))
    }
    ans <- do.call(rbind, rows)
    if (min(ans$delta) < -1e-4) stop("Profile improved the likelihood optimum; inspect optimization before interpreting this run")
    if (any(ans$convergence != 0)) warning("Some ", parameter_names[j], " profile points have nonzero optimizer convergence codes; inspect the exported table")
    write.csv(ans, file.path(outdir, paste0("profile_likelihood_", parameter_names[j], ".csv")), row.names = FALSE)
    ans
  }
  # Cover the complete fixed domain, with a finer grid near the optimum.
  grid <- function(j, extra) {
    z <- c(seq(bounds$lower[j], bounds$upper[j], length.out = 35), log(extra), fit$par[j])
    sort(unique(z[z >= bounds$lower[j] & z <= bounds$upper[j]]))
  }
  pr <- profile_one(9, grid(9, c(.005, .01, .015, .02, .03, .05, .08, .1, .15, .2, .3, .4, .6, 1)))
  pl <- profile_one(5, grid(5, c(5e7, 7e7, 1e8, 1.5e8, 2e8, 3e8, 5e8, 8e8, 1e9, 2e9, 5e9)))
  threshold <- qchisq(.95, 1)
  summary <- do.call(rbind, lapply(list(pr, pl), function(z) {
    best <- which.min(z$delta)
    data.frame(parameter = z$parameter[1], threshold_approx_95 = threshold,
      min_delta = min(z$delta), lower_endpoint_delta = z$delta[1],
      upper_endpoint_delta = tail(z$delta, 1),
      lower_crossing_observed = any(z$delta[seq_len(best)] > threshold),
      upper_crossing_observed = any(z$delta[best:nrow(z)] > threshold),
      nonzero_convergence_points = sum(z$convergence != 0))
  }))
  # This is a numerical, finite-grid diagnostic conditional on the fixed bounds.
  # The chi-square cutoff is approximate; crossings do not prove structural
  # identifiability or precision independently of the chosen parameter domain.
  write.csv(summary, file.path(outdir, "summary.csv"), row.names = FALSE)
  print(summary)
  invisible(summary)
}
