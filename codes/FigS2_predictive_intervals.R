#!/usr/bin/env Rscript
# Fig. S2: latent trajectories (95% CrI) and future mean-level observations
# (95% posterior predictive intervals). Both use the saved joint posterior.
source("codes/Figure_functions.R")
paths <- figure_paths()
credible <- read_result(paths, "trajectory_credible_95.csv")
predictive <- read_result(paths, "trajectory_predictive_95.csv")
observed <- read_result(paths, "observed_vs_predicted.csv")
check_intervals(credible)
check_intervals(predictive)

draw <- function() {
  grid.newpage()
  f <- canvas(180 * 72 / 25.4, 105 * 72 / 25.4)
  left <- 42
  pw <- (f$w - left - 10 - 3 * 16) / 4
  ph <- 88
  for (j in 0:1) {
    x <- left + j * 89
    color <- c(marker_colors["ccc"], marker_colors["dna"])[j + 1]
    line_at(f, c(x, x + 12), rep(f$h - 13, 2), color, 1.1)
    points_at(f, x + 6, f$h - 13, 1.4, color)
    text_at(f, x + 17, f$h - 15, c("cccDNA", "Intracellular HBV DNA")[j + 1], 6.7)
    x <- left + j * 167
    rect_at(f, x, f$h - 31, 12, 6, "#333333", alpha = c(.30, .12)[j + 1])
    text_at(f, x + 17, f$h - 30, c("95% credible interval", "95% posterior predictive interval")[j + 1], 6.7)
  }
  for (k in 1:8) {
    row <- (k - 1) %/% 4
    column <- (k - 1) %% 4
    x <- left + column * (pw + 16)
    y <- f$h - 54 - ph - row * 121
    a <- axes(f, x, y, pw, ph, c(-1, 62), c(-4, 12))
    for (marker in c("dna", "ccc")) {
      color <- marker_colors[marker]
      p <- select_series(predictive, k, marker)
      z <- select_series(credible, k, marker)
      interval_band(a, p$time, log10(p$lower), log10(p$upper), color, .12)
      interval_band(a, z$time, log10(z$lower), log10(z$upper), color, .29)
      line_at(f, a$X(z$time), a$Y(log10(z$median)), color, 1.05)
      v <- select_series(observed, k, marker)
      points_at(f, a$X(v$time), a$Y(log10(v$value)), 1.55, color)
    }
    axis_frame(a, c(0, 30, 60), c(-4, 0, 4, 8, 12), row == 1, column == 0, log_y = TRUE)
    text_at(f, x, y + ph + 6, paste("Condition", k), 7, bold = TRUE)
  }
  text_at(f, left + (4 * pw + 3 * 16) / 2, 7, "Days after Tet withdrawal", 7, "centre")
  text_at(f, 8, f$h / 2 - 5, "DNA (copies per well)", 7, "centre", angle = 90)
  finish_canvas()
}
save_figure(draw, "FigS2", paths, height_mm = 105)
