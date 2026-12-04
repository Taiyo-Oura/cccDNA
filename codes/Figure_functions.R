# Shared plotting utilities. All geometry is drawn with R's grid graphics;
# no saved images, SVG templates, or Python programs are used.
library(grid)
# Keep font caches local to this R session when the operating-system cache is read-only.
Sys.setenv(XDG_CACHE_HOME = file.path(tempdir(), "font-cache"))
dir.create(Sys.getenv("XDG_CACHE_HOME"), recursive = TRUE, showWarnings = FALSE)

figure_paths <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  value <- function(flag, default) {
    i <- match(flag, args)
    if (is.na(i)) default else args[i + 1L]
  }
  options(cccdna.font = value("--font", "Arial"))
  list(
    results = value("--results", "results/main"),
    plot_data = value("--plot-data", "results/figure_data"),
    output = value("--output", "results/reproduced/figure")
  )
}

read_result <- function(paths, file) read.csv(file.path(paths$results, file), check.names = FALSE)
select_series <- function(data, condition_id, marker_id) {
  z <- data[data$condition == condition_id & data$marker == marker_id, ]
  z[order(z$time), ]
}
check_intervals <- function(z) stopifnot(all(z$lower > 0), all(z$lower <= z$median), all(z$median <= z$upper))
marker_colors <- c(dna = "#CC3366", ccc = "#3366CC")
parameter_names_figure <- c("x0", "y0", "dx", "epsilon", "lambda", "f", "alpha", "rho", "rr")
parameter_labels <- setNames(c("C(0)", "D(0)", "d", "ε", "λ", "f", "α", "ρ", "r"), parameter_names_figure)

# A canvas uses a readable local coordinate system. Text/line widths scale with
# the physical panel width, so PDF, SVG and PNG retain the same proportions.
canvas <- function(width, height, origin = "bottom") {
  pushViewport(viewport(xscale = c(0, width), yscale = c(height, 0)))
  scale <- convertWidth(unit(1, "npc"), "inches", valueOnly = TRUE) / width
  list(
    w = width, h = height, top = origin == "top", font_scale = 72 * scale,
    line_scale = 96 * scale, Y = if (origin == "top") identity else function(y) height - y
  )
}
finish_canvas <- function() popViewport()
u <- function(x) unit(x, "native")
# Native y coordinates run downward, but physical widths/heights stay positive.
uw <- function(x) unit(x / abs(diff(current.viewport()$xscale)), "npc")
uh <- function(x) unit(x / abs(diff(current.viewport()$yscale)), "npc")
col_alpha <- function(color, alpha = 1) if (is.na(color)) NA else adjustcolor(color, alpha.f = alpha)

text_at <- function(f, x, y, label, size = 7, align = "left", color = "#111111", bold = FALSE, angle = 0) {
  # y is the text baseline, as in the original figure coordinates.
  grid.text(label, u(x), u(f$Y(y) - .30 * size),
    just = c(align, "centre"), rot = angle,
    gp = gpar(
      fontfamily = getOption("cccdna.font", "Arial"), fontsize = size * f$font_scale,
      fontface = if (bold) "bold" else "plain", col = color
    )
  )
}
line_at <- function(f, x, y, color = "#111111", width = .6, alpha = 1, dash = NULL, arrow = FALSE) {
  grid.lines(u(x), u(f$Y(y)),
    arrow = if (arrow) grid::arrow(length = unit((if (is.numeric(arrow)) arrow else 10) * f$font_scale, "pt"), type = "closed") else NULL,
    gp = gpar(
      col = col_alpha(color, alpha), fill = color, lwd = width * f$line_scale,
      linejoin = "round", lineend = "round", lty = if (is.null(dash)) "solid" else "dashed"
    )
  )
}
polygon_at <- function(f, x, y, color, alpha = 1, border = NA, width = .5) {
  grid.polygon(u(x), u(f$Y(y)), gp = gpar(fill = col_alpha(color, alpha), col = border, lwd = width * f$line_scale))
}
rect_at <- function(f, x, y, w, h, fill = NA, border = NA, width = .5, alpha = 1) {
  # For bottom-origin canvases, x/y denotes the lower left corner.
  top <- if (f$top) y else y + h
  grid.rect(u(x), u(f$Y(top)), uw(w), uh(h),
    just = c("left", "top"),
    gp = gpar(fill = col_alpha(fill, alpha), col = border, lwd = width * f$line_scale)
  )
}
points_at <- function(f, x, y, radius, fill = NA, border = NA, width = .45, alpha = 1) {
  grid.circle(u(x), u(f$Y(y)),
    r = u(radius),
    gp = gpar(
      fill = if (all(is.na(fill))) NA else adjustcolor(fill, alpha.f = alpha),
      col = if (all(is.na(border))) NA else adjustcolor(border, alpha.f = alpha), lwd = width * f$line_scale
    )
  )
}
ellipse_at <- function(f, x, y, rx, ry, fill, border = NA, width = .5) {
  t <- seq(0, 2 * pi, length.out = 181)
  polygon_at(f, x + rx * cos(t), y + ry * sin(t), fill, border = border, width = width)
}

# Axes use data coordinates; the plotting functions above use page coordinates.
axes <- function(f, x, y, w, h, xlim, ylim) {
  X <- function(z) x + (z - xlim[1]) * w / diff(xlim)
  Y <- function(z) y + (z - ylim[1]) * h / diff(ylim)
  list(f = f, x = x, y = y, w = w, h = h, X = X, Y = Y, xlim = xlim, ylim = ylim)
}
axis_frame <- function(a, xt, yt, xlabels = TRUE, ylabels = TRUE, log_y = FALSE, tick_size = 6.5) {
  f <- a$f
  line_at(f, c(a$x, a$x, a$x + a$w), c(a$y + a$h, a$y, a$y), width = .55)
  for (t in xt) {
    line_at(f, rep(a$X(t), 2), c(a$y, a$y - 2.3), width = .5)
    if (xlabels) text_at(f, a$X(t), a$y - 10, format(t, trim = TRUE), tick_size, "centre")
  }
  for (t in yt) {
    line_at(f, c(a$x, a$x - 2.3), rep(a$Y(t), 2), width = .5)
    label <- if (log_y) bquote(10^.(t)) else format(t, trim = TRUE)
    if (ylabels) text_at(f, a$x - 5, a$Y(t) - 2.1, label, tick_size, "right")
  }
}
interval_band <- function(a, x, lower, upper, color, alpha) {
  polygon_at(a$f, c(a$X(x), rev(a$X(x))), c(a$Y(lower), rev(a$Y(upper))), color, alpha)
}
clip_panel <- function(a, draw) {
  # Physical clipping rectangle, while keeping the parent's coordinate system.
  pushViewport(viewport(
    x = u(a$x), y = u(a$f$Y(a$y + a$h)), width = uw(a$w), height = uh(a$h),
    just = c("left", "top"), clip = "on",
    xscale = c(a$x, a$x + a$w), yscale = c(a$f$Y(a$y), a$f$Y(a$y + a$h))
  ))
  on.exit(popViewport())
  draw()
}

save_figure <- function(draw, name, paths, group = "supplementary", width_mm = 180, height_mm = 120,
                        long_edge = NULL, dpi = 600) {
  out <- file.path(paths$output, group)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  font <- getOption("cccdna.font", "Arial")
  size <- c(width_mm, height_mm) / 25.4
  pixels <- if (is.null(long_edge)) round(size * dpi) else round(size / max(size) * long_edge)
  for (ext in c("pdf", "svg", "png")) {
    file <- file.path(out, paste0(name, ".", ext))
    if (ext == "pdf") cairo_pdf(file, width = size[1], height = size[2], family = font, bg = "white")
    if (ext == "svg") svg(file, width = size[1], height = size[2], family = font, bg = "white")
    if (ext == "png") ragg::agg_png(file, width = pixels[1], height = pixels[2], units = "px", res = dpi, background = "white")
    tryCatch(draw(), finally = dev.off())
  }
  message("Created ", file.path(out, name), ".{pdf,svg,png}")
}

# export_plot_data
# ------------------------------------------------------------------------
export_plot_data <- function(out, base) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  a <- readRDS(file.path(base, "analysis.rds"))
  ss <- do.call(rbind, a$mcmc$chains)
  pars <- c("x0", "y0", "dx", "epsilon", "lambda", "f", "alpha", "rho", "rr")
  stopifnot(nrow(ss) >= 3000, all(pars %in% colnames(ss)), all(ss[, pars] > 0))
  set.seed(20261027)
  ix <- sample.int(nrow(ss), 3000L)
  rank_r <- (rank(ss[, "rr"], ties.method = "average") - .5) / nrow(ss)
  palette_r <- hcl.colors(100, "Viridis")
  bins <- pmax(1L, pmin(100L, 1L + floor(100 * rank_r[ix])))
  sample <- data.frame(draw_index = ix, log10(ss[ix, pars]), r_percentile = rank_r[ix], color = palette_r[bins], check.names = FALSE)
  write.csv(sample, file.path(out, "pair_plot_draws.csv"), row.names = FALSE)
  write.csv(data.frame(percentile = seq(0, 1, length.out = 100), color = palette_r), file.path(out, "r_palette.csv"), row.names = FALSE)
  summaries <- list()
  # Fig. S3 uses all nine model variables. Fig. S5 shows only the seven
  # dynamic parameters; export marginal tables only for those panels.
  # Full-posterior numerical correlations are saved by Posterior_functions.R.
  for (p in setdiff(pars, c("x0", "y0"))) {
    z <- log10(ss[, p])
    full <- range(z)
    view <- full + c(-1, 1) * .04 * diff(full)
    if (p %in% c("lambda", "rr")) {
      core <- quantile(z, c(.01, .99), names = FALSE)
      view <- core + c(-1, 1) * .10 * diff(core)
    }
    bw <- diff(view) / 40
    edges <- seq(floor(full[1] / bw) - 1, ceiling(full[2] / bw) + 1) * bw
    h <- hist(z, breaks = edges, plot = FALSE, right = FALSE, include.lowest = TRUE)
    k <- density(z, bw = "nrd0", n = 4096)
    q <- quantile(z, c(.025, .5, .975), names = FALSE)
    stopifnot(sum(h$counts) == length(z), abs(sum(h$density * diff(h$breaks)) - 1) < 1e-8)
    write.csv(data.frame(left = head(h$breaks, -1), right = tail(h$breaks, -1), density = h$density, count = h$counts), file.path(out, paste0(p, "_histogram.csv")), row.names = FALSE)
    write.csv(data.frame(x = k$x, density = k$y), file.path(out, paste0(p, "_density.csv")), row.names = FALSE)
    xt <- pretty(view, n = 4)
    xt <- xt[xt >= view[1] & xt <= view[2]]
    in_view <- h$mids >= view[1] & h$mids <= view[2]
    on_curve <- k$x >= view[1] & k$x <= view[2]
    ymax <- max(h$density[in_view], k$y[on_curve]) * 1.08
    yt <- pretty(c(0, ymax), n = 3)
    yt <- yt[yt >= 0 & yt <= ymax]
    summaries[[p]] <- data.frame(parameter = p, n = length(z), lower = q[1], median = q[2], upper = q[3], xmin = view[1], xmax = view[2], ymax = ymax, xticks = paste(xt, collapse = ";"), yticks = paste(yt, collapse = ";"), outside_percent = 100 * mean(z < view[1] | z > view[2]), kde_bandwidth = k$bw)
  }
  write.csv(do.call(rbind, summaries), file.path(out, "marginal_summary.csv"), row.names = FALSE)
  cat("Exported", nrow(ss), "retained posterior draws and plotting summaries to", out, "\n")
}
