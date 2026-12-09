# Model settings, data preparation, propagation and inference.
# Source this file from the archive root; Run_analysis.R does so automatically.

# 1. Initial values, priors and fixed search domains
# ------------------------------------------------------------------------
# Prespecified reference values for bounds; bounds are not recentered on fitted values.
initial <- c(
  x0 = 1.829e5, y0 = 1, dx = .193, epsilon = .999, lambda = 1.115e14,
  f = .0877, alpha = 1, rho = .1, rr = 1.4e-7
)
seed <- 20260930L
# Independent marker-specific observation variances use IG(shape=2, scale=0.5).
shared_observation_map_file <- "data/shared_observations.csv"
# Expand only lambda's lower bound and r's upper bound from the baseline.
# Four additional decades give lambda=[1.115e7,1.115e17], r=[1.4e-10,1.4].
# D(0)<=100 encodes the assumed low initial DNA level; f and epsilon are <=1.
range_bounds <- function(extra_decades = 4) {
  stopifnot(length(extra_decades) == 1, is.finite(extra_decades), extra_decades >= 0)
  b <- make_bounds(initial)
  b$lower["lambda"] <- b$lower["lambda"] - extra_decades * log(10)
  b$upper["rr"] <- b$upper["rr"] + extra_decades * log(10)
  b
}

# 2. Piecewise model and objective
# ------------------------------------------------------------------------
# C'=f*rho*D-d*C; D'=e(t)*[s(t)+alpha*C]-rho*D.
# e(t)=1-epsilon after ETV. s(t)=lambda*(1-exp(-r*t)) until Tet, then 0.
# States are continuous at treatment switches; days 30 and 45 are fixed.
parameter_names <- c("x0", "y0", "dx", "epsilon", "lambda", "f", "alpha", "rho", "rr")
schedules <- read.csv("data/treatment_schedules.csv", stringsAsFactors = FALSE)
make_bounds <- function(initial, expanded = FALSE) {
  lo <- initial * 1e-3
  hi <- initial * 1e3
  lo["y0"] <- 1e-3
  hi["y0"] <- 100
  hi[c("epsilon", "f")] <- 1
  if (expanded) {
    lo[c("lambda", "rr")] <- initial[c("lambda", "rr")] * 1e-6
    hi[c("lambda", "rr")] <- initial[c("lambda", "rr")] * 1e6
  }
  list(lower = log(lo), upper = log(hi))
}
compile_model <- function() {
  src <- normalizePath("codes/Model_equations.c")
  dir.create("results/reproduced/build", recursive = TRUE, showWarnings = FALSE)
  file.copy(src, "results/reproduced/build/final.c", overwrite = TRUE)
  old <- getwd()
  setwd("results/reproduced/build")
  on.exit(setwd(old))
  dll <- paste0("final", .Platform$dynlib.ext)
  if ("final" %in% names(getLoadedDLLs())) dyn.unload(getLoadedDLLs()[["final"]][["path"]])
  status <- system2(file.path(R.home("bin"), "R"), c("CMD", "SHLIB", "final.c"), stdout = "compile.log", stderr = "compile.log")
  if (status != 0) stop(paste(readLines("compile.log"), collapse = "\n"))
  dyn.load(normalizePath(dll))
}
# Reference R RHS for C/R cross-checks at either side of every intervention.
rhs_R <- function(t, y, p, conditions = 1:4) {
  ans <- numeric(length(y))
  for (i in seq_along(conditions)) {
    k <- conditions[i]
    x <- y[2 * i - 1]
    v <- y[2 * i]
    e <- if (t >= schedules$ETV[k]) 1 - p["epsilon"] else 1
    source <- if (t >= schedules$Tet[k]) 0 else p["lambda"] * (-expm1(-p["rr"] * t))
    ans[2 * i - 1] <- p["f"] * p["rho"] * v - p["dx"] * x
    ans[2 * i] <- e * (source + p["alpha"] * x) - p["rho"] * v
  }
  list(ans)
}
simulate_ode <- function(p, times, conditions = 1:4, reference = FALSE, rtol = 1e-8) {
  stopifnot(
    identical(names(p), parameter_names), all(is.finite(p)), all(p > 0), p["epsilon"] <= 1, p["f"] <= 1,
    identical(conditions, 1:4) || identical(conditions, 5:8), all(times >= 0)
  )
  tt <- sort(unique(c(0, times)))
  end <- max(tt)
  breaks <- sort(unique(c(0, c(30, 45)[c(30, 45) < end], end)))
  state <- rep(unname(p[c("x0", "y0")]), 4)
  out <- matrix(c(0, state), nrow = 1)
  if (end > 0) {
    for (j in seq_len(length(breaks) - 1)) {
      a <- breaks[j]
      b <- breaks[j + 1]
      grid <- sort(unique(c(a, tt[tt > a & tt <= b], b)))
      # Integrate up to each switch and restart; no step may overshoot the switch.
      args <- list(y = state, times = grid, parms = p, rtol = rtol, atol = 1e-7, method = "lsoda", tcrit = b, maxsteps = 10000)
      if (reference) {
        args$func <- function(t, y, p) rhs_R(t, y, p, conditions)
      } else {
        args$func <- if (conditions[1] == 1) "derivs" else "derivs1"
        args$initfunc <- "initparms"
        args$dllname <- "final"
        args$nout <- 0
      }
      z <- do.call(deSolve::ode, args)
      if (nrow(z) != length(grid)) stop("Incomplete ODE integration")
      out <- rbind(out, z[-1, , drop = FALSE])
      state <- unname(z[nrow(z), -1])
    }
  }
  out <- out[match(times, out[, 1]), , drop = FALSE]
  if (any(!is.finite(out)) || any(out[, -1] <= 0)) stop("Non-positive or non-finite ODE result")
  colnames(out) <- c("time", as.vector(rbind(paste0("ccc", conditions), paste0("dna", conditions))))
  out
}
predict_rows <- function(p, d) {
  result <- rep(NA_real_, nrow(d))
  for (cs in list(1:4, 5:8)) {
    rows <- which(d$condition %in% cs)
    if (!length(rows)) next
    times <- sort(unique(d$time[rows]))
    m <- simulate_model(p, times, cs)
    result[rows] <- m[cbind(match(d$time[rows], m[, 1]), match(paste0(d$marker[rows], d$condition[rows]), colnames(m)))]
  }
  result
}
make_objective <- function(d) {
  stopifnot(all(d$condition %in% 1:4))
  force(d)
  function(theta, components = FALSE) {
    p <- setNames(exp(theta), parameter_names)
    pred <- tryCatch(suppressWarnings(predict_rows(p, d)), error = function(e) rep(NA_real_, nrow(d)))
    if (any(!is.finite(pred)) || any(pred <= 0)) {
      return(if (components) c(ccc = Inf, dna = Inf) else 1e100)
    }
    rss <- vapply(c("ccc", "dna"), function(m) sum((log(pred[d$marker == m]) - log(d$value[d$marker == m]))^2), numeric(1))
    if (components) rss else sum(rss)
  }
}

simulate_model <- function(p, times, conditions = 1:4, reference = FALSE, rtol = 1e-8) {
  if (reference) {
    return(simulate_ode(p, times, conditions, TRUE, rtol))
  }
  stopifnot(identical(names(p), parameter_names), all(is.finite(p)), all(p > 0), p["epsilon"] <= 1, p["f"] <= 1, all(times >= 0), all(conditions %in% 1:8))
  tt <- sort(unique(times))
  n <- length(tt)
  nc <- length(conditions)
  z <- .C("exact_all", as.double(p), as.double(tt), as.integer(n), as.integer(conditions), as.integer(nc), result = double(n * nc * 2), PACKAGE = "final")$result
  z <- matrix(z, nrow = n)
  if (any(!is.finite(z)) || any(z <= 0)) stop("Non-positive or non-finite exact ODE propagation")
  z <- cbind(time = tt, z)
  colnames(z) <- c("time", as.vector(rbind(paste0("ccc", conditions), paste0("dna", conditions))))
  z[match(times, tt), , drop = FALSE]
}

# 3. Canonical data and shared-observation accounting
# ------------------------------------------------------------------------
# Read the canonical replicate workbooks and rebuild arithmetic means.
# Condition numbers already match the model; never swap sheets during import.
read_data <- function(outdir) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  raw <- list()
  for (k in 1:8) {
    for (m in c("ccc", "dna")) {
      file <- if (m == "ccc") "cccDNA (d0-d60).xlsx" else "intracellular HBV DNA (d0-d60).xlsx"
      x <- as.data.frame(readxl::read_excel(file.path("data/raw", file), sheet = paste("Condition", k)))
      stopifnot(all(c("day", "exp-1", "exp-2", "exp-3") %in% names(x)))
      for (re in c("exp-1", "exp-2", "exp-3")) {
        raw[[length(raw) + 1]] <- data.frame(
          condition = k, marker = m, time = x$day, replicate = re, value = x[[re]],
          source = paste(file, paste("Condition", k), sep = ":")
        )
      }
    }
  }
  r <- do.call(rbind, raw)
  r <- r[!is.na(r$value), ]
  validate_data(r, replicates = TRUE)
  d <- aggregate(value ~ condition + marker + time, r, mean)
  d$source <- "authoritative replicate arithmetic mean"
  validate_data(d)
  write.csv(r, file.path(outdir, "replicates.csv"), row.names = FALSE)
  d$shared_group <- ifelse(d$time <= 24, ifelse(d$condition %in% c(2, 5), "ETV0_shared", "untreated_shared"), paste0("condition", d$condition))
  # Additional sharing is defined by confirmed provenance, not deduced by an
  # automatic equality scan. The map uses corrected model condition numbers.
  shared <- read.csv(shared_observation_map_file, stringsAsFactors = FALSE)
  stopifnot(!anyDuplicated(shared[, c("condition", "marker", "time")]))
  key <- function(x) paste(x$condition, x$marker, x$time, sep = ":")
  map_index <- match(key(shared), key(d))
  if (anyNA(map_index)) stop("Confirmed shared observation is absent from the data")
  d$shared_group[map_index] <- shared$shared_group
  d$observation_id <- paste(d$shared_group, d$marker, d$time, sep = ":")
  # Prefer the lowest-numbered fitting condition for a common observation.
  # A shared observation used for fitting cannot also count as validation.
  ord <- order(d$condition, d$marker, d$time)
  representative <- ord[!duplicated(d$observation_id[ord])]
  d$use_for_fit <- seq_len(nrow(d)) %in% representative & d$condition <= 4
  d$use_for_validation <- seq_len(nrow(d)) %in% representative & d$condition >= 5
  groups <- split(d$value, d$observation_id)
  if (any(vapply(groups, function(x) max(x) / min(x) - 1 > 1e-6, logical(1)))) stop("Shared measurement values disagree; inspect provenance")
  # Check every replicate as well as the means before excluding repetitions.
  rr <- merge(r, d[, c("condition", "marker", "time", "observation_id")], by = c("condition", "marker", "time"))
  replicate_groups <- split(rr$value, paste(rr$observation_id, rr$replicate, sep = ":"))
  if (any(vapply(replicate_groups, function(x) max(x) / min(x) - 1 > 1e-12, logical(1)))) stop("Shared replicate values disagree; inspect provenance")
  stopifnot(!anyDuplicated(d$observation_id[d$use_for_fit | d$use_for_validation]))
  d$role <- ifelse(d$condition <= 4, "fitting", "independent validation")
  write.csv(d, file.path(outdir, "analysis_data.csv"), row.names = FALSE)
  write.csv(subset(d, duplicated(observation_id) | duplicated(observation_id, fromLast = TRUE)),
    file.path(outdir, "shared_observation_audit.csv"),
    row.names = FALSE
  )
  list(data = d, raw = r)
}
validate_data <- function(d, replicates = FALSE) {
  stopifnot(
    all(is.finite(d$time)), all(d$time >= 0), all(is.finite(d$value)), all(d$value > 0),
    all(d$condition %in% 1:8), all(d$marker %in% c("ccc", "dna"))
  )
  keys <- c("condition", "marker", "time", if (replicates) "replicate")
  if (anyDuplicated(d[, keys])) stop("Duplicate observation key")
}

# 4. Optimization, posterior sampling and diagnostics
# ------------------------------------------------------------------------
# Constrained multistart RSS optimization, followed by posterior sampling.
# theta denotes natural-log model parameters; q is the sampling coordinate system.
fit_multistart <- function(objective, bounds, nstart = 8, start = log(initial), maxit = 2500) {
  starts <- list(pmin(pmax(start, bounds$lower + 1e-8), bounds$upper - 1e-8))
  if (nstart > 1) {
    for (i in 2:nstart) {
      # Alternate broad uniform starts and local perturbations in log space.
      starts[[i]] <- if (i %% 2 == 0) {
        runif(length(start), bounds$lower, bounds$upper)
      } else {
        pmin(pmax(start + rnorm(length(start), 0, 1), bounds$lower + 1e-8), bounds$upper - 1e-8)
      }
    }
  }
  fits <- lapply(seq_along(starts), function(i) {
    qb <- q_bounds(bounds)
    fun <- function(q) {
      th <- from_q(q)
      if (any(!is.finite(th))) {
        return(1e100)
      }
      if (any(th < bounds$lower | th > bounds$upper)) {
        return(1e50 + sum(pmax(bounds$lower - th, 0)^2 + pmax(th - bounds$upper, 0)^2))
      }
      objective(th)
    }
    z <- nlminb(to_q(starts[[i]]), fun,
      lower = qb$lower, upper = qb$upper,
      control = list(iter.max = maxit, eval.max = maxit * 3, rel.tol = 1e-10, x.tol = 1e-8)
    )
    z$par <- from_q(z$par)
    message("fit start ", i, ": RSS=", signif(z$objective, 7), " convergence=", z$convergence)
    z
  })
  best <- fits[[which.min(vapply(fits, function(x) x$objective, numeric(1)))]]
  list(
    par = setNames(best$par, parameter_names), rss = best$objective, best = best,
    starts = do.call(rbind, lapply(seq_along(fits), function(i) data.frame(start = i, RSS = fits[[i]]$objective, convergence = fits[[i]]$convergence, message = fits[[i]]$message, t(setNames(exp(fits[[i]]$par), parameter_names))))), all = fits
  )
}
# The (log(lambda*r), log(r)) transformation has determinant one.
# q also uses log(1-epsilon); its non-unit Jacobian is included in energy().
# Reparameterization improves movement without changing the model or prior.
to_q <- function(theta) {
  theta[5] <- theta[5] + theta[9]
  theta[4] <- log1p(-min(exp(theta[4]), 1 - 1e-12))
  theta
}
from_q <- function(q) {
  q[5] <- q[5] - q[9]
  q[4] <- log1p(-exp(q[4]))
  q
}
q_bounds <- function(bounds) {
  lo <- bounds$lower
  hi <- bounds$upper
  lo[5] <- sum(bounds$lower[c(5, 9)])
  hi[5] <- sum(bounds$upper[c(5, 9)])
  lo[4] <- log(1e-12)
  hi[4] <- log1p(-exp(bounds$lower[4]))
  list(lower = lo, upper = hi)
}
run_mcmc <- function(objective, d, bounds, start, niter, burn, nchains = 4, initial_states = NULL, global_r_probability = 0, variance_prior = c(shape = 2, scale = .5)) {
  stopifnot(global_r_probability >= 0, global_r_probability < 1)
  stopifnot(identical(names(variance_prior), c("shape", "scale")), all(is.finite(variance_prior)), all(variance_prior > 0))
  a <- variance_prior["shape"]
  b <- variance_prior["scale"]
  n <- table(factor(d$marker, levels = c("ccc", "dna")))
  energy <- function(q) {
    th <- from_q(q)
    if (any(!is.finite(th)) || any(th < bounds$lower | th > bounds$upper)) {
      return(Inf)
    }
    rss <- objective(th, TRUE)
    # Integrate out each observation variance analytically under its IG prior;
    # the final term is the log(1-epsilon) coordinate Jacobian.
    sum((a + as.numeric(n) / 2) * log(b + rss / 2)) - (q[4] - th[4])
  }
  chains <- list()
  rates <- numeric(nchains)
  actual_starts <- list()
  if (!is.null(initial_states)) stopifnot(length(initial_states) == nchains, all(vapply(initial_states, length, integer(1)) == 9))
  for (ch in seq_len(nchains)) {
    chain_start <- if (is.null(initial_states)) start else initial_states[[ch]]
    q <- to_q(chain_start)
    q[c(2, 9)] <- q[c(2, 9)] + runif(2, -2, 2)
    q <- to_q(pmin(pmax(from_q(q), bounds$lower + 1e-6), bounds$upper - 1e-6))
    E <- energy(q)
    if (!is.finite(E)) {
      q <- to_q(chain_start)
      E <- energy(q)
    }
    actual_starts[[ch]] <- from_q(q)
    z <- matrix(NA_real_, niter, 9)
    accepted <- 0L
    postaccepted <- 0L
    sd0 <- c(.04, 1, .035, .12, .04, .035, .1, .05, 1)
    covariance <- diag(sd0^2)
    L <- chol(covariance)
    scale <- 1
    cov_n <- 0L; cov_mean <- numeric(9); cov_M2 <- matrix(0, 9, 9)
    for (i in seq_len(niter)) {
      # 15% coordinate updates retain movement along weakly informed directions.
      candidate <- q
      if (global_r_probability > 0 && runif(1) < global_r_probability) {
        # q[5]=log(lambda*r) is held fixed. Conditional valid limits for log(r)
        # are identical in both directions, so this uniform proposal is symmetric.
        # The existing Metropolis energy therefore preserves exactly the same
        # log-uniform parameter prior and collapsed observation likelihood.
        lo <- max(bounds$lower[9], q[5] - bounds$upper[5])
        hi <- min(bounds$upper[9], q[5] - bounds$lower[5])
        candidate[9] <- runif(1, lo, hi)
      } else if (runif(1) < .15) {
        j <- sample.int(9, 1)
        candidate[j] <- q[j] + rnorm(1, 0, sd0[j])
      } else {
        candidate <- q + as.vector(t(L) %*% rnorm(9)) * scale
      }
      Ec <- energy(candidate)
      if (is.finite(Ec) && log(runif(1)) < E - Ec) {
        q <- candidate
        E <- Ec
        accepted <- accepted + 1L
        if (i > burn) postaccepted <- postaccepted + 1L
      }
      z[i, ] <- q
      if (i <= burn && i %% 100 == 0) {
        # Blockwise stable covariance equals cov(z[1:i, ]), without repeatedly
        # rescanning the entire warmup. Adaptation still stops at warmup.
        block <- z[(i - 99L):i, , drop = FALSE]
        bm <- colMeans(block)
        centered <- sweep(block, 2, bm)
        delta <- bm - cov_mean
        cov_M2 <- cov_M2 + crossprod(centered) + tcrossprod(delta) * cov_n * 100 / (cov_n + 100)
        cov_mean <- cov_mean + delta * 100 / (cov_n + 100)
        cov_n <- cov_n + 100L
        if (i >= 500) {
          covariance <- (2.38^2 / 9) * (cov_M2 / (cov_n - 1) + diag(1e-8, 9))
          L <- chol(covariance)
        }
      }
      if (i %% 10000 == 0) message("chain ", ch, ": ", i, "/", niter)
    }
    th <- t(apply(z[(burn + 1):niter, , drop = FALSE], 1, from_q))
    colnames(th) <- parameter_names
    # Conditional inverse-Gamma variance draws use exactly the likelihood used above.
    sig <- t(apply(th, 1, function(x) {
      rss <- objective(x, TRUE)
      sqrt(1 / rgamma(2, shape = a + as.numeric(n) / 2, rate = b + rss / 2))
    }))
    colnames(sig) <- c("sigma_ccc", "sigma_dna")
    chains[[ch]] <- cbind(exp(th), sig)
    rates[ch] <- postaccepted / (niter - burn)
    message("chain ", ch, " retained acceptance=", signif(rates[ch], 3))
  }
  list(chains = chains, acceptance = rates, niter = niter, burn = burn, bounds = bounds, prior = variance_prior, initial_states = actual_starts, global_r_probability = global_r_probability)
}
# Rank-normalized split R-hat, including folded ranks (Vehtari et al.).
rank_rhat <- function(chains) {
  split <- unlist(lapply(chains, function(m) {
    n <- nrow(m)
    list(m[seq_len(floor(n / 2)), , drop = FALSE], m[(n - floor(n / 2) + 1):n, , drop = FALSE])
  }), recursive = FALSE)
  basic <- function(a) {
    n <- nrow(a)
    W <- mean(apply(a, 2, var))
    B <- n * var(colMeans(a))
    if (W == 0) {
      return(Inf)
    }
    sqrt(((n - 1) / n * W + B / n) / W)
  }
  vapply(seq_len(ncol(split[[1]])), function(j) {
    a <- sapply(split, function(m) m[, j])
    ranked <- function(x) matrix(qnorm((rank(x, ties.method = "average") - .375) / (length(x) + .25)), nrow = nrow(a))
    max(basic(ranked(a)), basic(ranked(abs(a - median(a)))))
  }, numeric(1))
}
mcmc_diagnostics <- function(m) {
  logchains <- lapply(m$chains, log)
  rh <- rank_rhat(logchains)
  ess <- coda::effectiveSize(coda::mcmc.list(lapply(logchains, coda::mcmc)))
  data.frame(
    parameter = colnames(m$chains[[1]]), rank_split_Rhat = rh, ESS_coda = as.numeric(ess),
    convergence_screen_pass = rh < 1.01 & ess > 400
  )
}
