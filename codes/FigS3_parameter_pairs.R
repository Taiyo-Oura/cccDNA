#!/usr/bin/env Rscript
# Fig. S3: posterior pairs on log10 scales.
# These 3,000 paired draws and their full-posterior r percentiles are exported
# by export_plot_data() in Figure_functions.R. No numerical correlation labels are displayed.
source("codes/Figure_functions.R")
paths <- figure_paths()
draws <- read.csv(file.path(paths$plot_data, "pair_plot_draws.csv"))
palette <- read.csv(file.path(paths$plot_data, "r_palette.csv"))
parameters <- parameter_names_figure
stopifnot(nrow(draws) == 3000, nrow(palette) == 100)
limits <- lapply(parameters, function(p) range(draws[[p]]) + c(-1, 1) * .035 * diff(range(draws[[p]])))
names(limits) <- parameters
ticks <- list(
  x0 = c(5, 6), y0 = c(-2, 1), dx = c(-1.5, -.5), epsilon = c(-.004, -.001),
  lambda = c(10, 20), f = c(-1.5, -.5), alpha = c(-3, 0), rho = c(-2, -1), rr = c(-15, 0)
)

draw <- function() {
  grid.newpage()
  f <- canvas(180 * 72 / 25.4, 170 * 72 / 25.4)
  left <- 35
  bottom <- 30
  gap <- 2
  size <- 45
  total <- 9 * size + 8 * gap
  text_at(f, left, bottom + total + 15, expression(log[10] * " parameter values"), 7)
  for (row in 0:8) {
    for (column in 0:8) {
      xp <- parameters[column + 1]
      yp <- parameters[row + 1]
      x <- left + column * (size + gap)
      y <- bottom + (8 - row) * (size + gap)
      a <- axes(f, x, y, size, size, limits[[xp]], limits[[yp]])
      if (row == column) {
        rect_at(f, x, y, size, size, "#F4F4F4")
        text_at(f, x + size / 2, y + size / 2 - 2.5, parameter_labels[xp], 8, "centre", bold = TRUE)
      } else {
        points_at(f, a$X(draws[[xp]]), a$Y(draws[[yp]]), .32, draws$color, alpha = .72)
        rect_at(f, x, y, size, size, border = "#9C9C9C", width = .35)
      }
      if (row == 8) {
        for (t in ticks[[xp]]) {
          if (t >= limits[[xp]][1] && t <= limits[[xp]][2]) {
            line_at(f, rep(a$X(t), 2), c(y, y - 2), width = .4)
            text_at(f, a$X(t), y - 9, format(t, trim = TRUE), 5.2, "centre")
          }
        }
      }
      if (column == 0) {
        for (t in ticks[[yp]]) {
          if (t >= limits[[yp]][1] && t <= limits[[yp]][2]) {
            line_at(f, c(x - 2, x), rep(a$Y(t), 2), width = .4)
            text_at(f, x - 4, a$Y(t) - 1.8, format(t, trim = TRUE), 5.2, "right")
          }
        }
      }
    }
  }
  x <- left + total + 14
  y <- bottom + total * .26
  h <- total * .43
  for (i in 0:99) rect_at(f, x, y + i * h / 100, 6, h / 100 + .05, palette$color[i + 1])
  for (v in c(0, .5, 1)) {
    line_at(f, c(x + 6, x + 8), rep(y + v * h, 2), width = .4)
    text_at(f, x + 11, y + v * h - 2, paste0(100 * v, "%"), 5.6)
  }
  text_at(f, x + 5, y + h + 11, "r percentile", 6.5, "centre")
  finish_canvas()
}
save_figure(draw, "FigS3", paths, height_mm = 170)
