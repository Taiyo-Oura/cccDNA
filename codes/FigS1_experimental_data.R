#!/usr/bin/env Rscript
# Fig. S1: all three experimental replicates, with one panel per condition.
# Input: copies/well in data/processed/replicates.csv; no model fitting here.
source("codes/Figure_functions.R")
paths <- figure_paths()
replicates <- read.csv("data/processed/replicates.csv")
stopifnot(nrow(replicates) == 780, all(replicates$value > 0))

draw <- function() {
  grid.newpage()
  f <- canvas(180 * 72 / 25.4, 164 * 72 / 25.4)
  left <- 40
  panel_width <- (f$w - left - 10 - 3 * 16) / 4
  panel_height <- 65
  letter_size <- (60 * 510.2 / 1498) * (f$w / 540)
  for (g in 0:1) {
    marker <- c("dna", "ccc")[g + 1]
    top <- f$h - 28 - g * 224
    text_at(f, 12, top + 5, c("a", "b")[g + 1], letter_size)
    text_at(f, left, top + 5, c("Intracellular HBV DNA", "cccDNA")[g + 1], 7, bold = TRUE)
    for (k in 1:8) {
      row <- (k - 1) %/% 4
      column <- (k - 1) %% 4
      x <- left + column * (panel_width + 16)
      y <- top - 17 - panel_height - row * 91
      a <- axes(f, x, y, panel_width, panel_height, c(-2, 62), c(4, 10.5))
      axis_frame(a, c(0, 30, 60), c(4, 6, 8, 10), row == 1, column == 0, log_y = TRUE)
      text_at(f, x, y + panel_height + 5, paste("Condition", k), 6.8, bold = TRUE)
      z <- select_series(replicates, k, marker)
      stopifnot(all(log10(z$value) >= 4), all(log10(z$value) <= 10.5))
      points_at(f, a$X(z$time), a$Y(log10(z$value)), 1.25, border = "#111111")
    }
    text_at(f, left + (4 * panel_width + 3 * 16) / 2, top - 190, "Days after Tet withdrawal", 7, "centre")
    text_at(f, 9, top - 94, "Copies per well", 7, "centre", angle = 90)
  }
  finish_canvas()
}
save_figure(draw, "FigS1", paths, height_mm = 164)
