#!/usr/bin/env Rscript
# Fig. S5: seven dynamic-parameter marginals.
# Histograms, KDEs and quantiles use all retained draws, including draws outside
# a zoomed axis window. Initial values and observation SDs are not shown here.
source("codes/Figure_functions.R")
paths <- figure_paths()
summary <- read.csv(file.path(paths$plot_data, "marginal_summary.csv"))
parameters <- c("dx", "epsilon", "lambda", "f", "alpha", "rho", "rr")
histograms <- densities <- list()
for (p in parameters) {
  histograms[[p]] <- read.csv(file.path(paths$plot_data, paste0(p, "_histogram.csv")))
  densities[[p]] <- read.csv(file.path(paths$plot_data, paste0(p, "_density.csv")))
  h <- histograms[[p]]
  s <- subset(summary, parameter == p)
  stopifnot(sum(h$count) == s$n, abs(sum(h$density * (h$right - h$left)) - 1) < 1e-10)
}

draw <- function() {
  grid.newpage()
  f <- canvas(180 * 72 / 25.4, 144 * 72 / 25.4)
  left <- 42
  pw <- (f$w - left - 10 - 2 * 28) / 3
  ph <- 86
  line_at(f, c(left, left + 12), rep(f$h - 13, 2), width = .9)
  text_at(f, left + 17, f$h - 15, "Posterior median", 7)
  line_at(f, c(left + 130, left + 142), rep(f$h - 13, 2), width = .8, dash = TRUE)
  text_at(f, left + 147, f$h - 15, "2.5th and 97.5th percentiles", 7)
  for (i in seq_along(parameters)) {
    p <- parameters[i]
    s <- subset(summary, parameter == p)
    h <- histograms[[p]]
    k <- densities[[p]]
    row <- (i - 1) %/% 3
    column <- (i - 1) %% 3
    x <- left + column * (pw + 28)
    y <- f$h - 46 - ph - row * 118
    a <- axes(f, x, y, pw, ph, c(s$xmin, s$xmax), c(0, s$ymax))
    clip_panel(a, function() {
      for (j in which(h$right >= s$xmin & h$left <= s$xmax)) {
        rect_at(
          f, a$X(h$left[j]), y, a$X(h$right[j]) - a$X(h$left[j]), a$Y(h$density[j]) - y,
          "#CCCCCC", "white", .25
        )
      }
      line_at(f, a$X(k$x), a$Y(k$density), width = 1.05)
      for (q in c(s$lower, s$upper)) line_at(f, rep(a$X(q), 2), c(y, y + ph), width = .75, dash = TRUE)
      line_at(f, rep(a$X(s$median), 2), c(y, y + ph), width = .95)
    })
    xt <- as.numeric(strsplit(as.character(s$xticks), ";", fixed = TRUE)[[1]])
    yt <- as.numeric(strsplit(as.character(s$yticks), ";", fixed = TRUE)[[1]])
    axis_frame(a, xt, yt, tick_size = 6.2)
    text_at(f, x + pw / 2, y + ph + 7, parameter_labels[p], 8, "centre")
  }
  text_at(f, 9, f$h / 2, "Density", 7, "centre", angle = 90)
  text_at(f, left + (3 * pw + 2 * 28) / 2, 7, expression(log[10] * "(parameter value)"), 7, "centre")
  finish_canvas()
}
save_figure(draw, "FigS5", paths, height_mm = 144)
