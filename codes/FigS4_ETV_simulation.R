#!/usr/bin/env Rscript
# Fig. S4: one year of ETV from model day 30.
# Bands show parameter uncertainty, without added observation noise.
source("codes/Figure_functions.R")
paths <- figure_paths()
trajectory <- read_result(paths, "ETV_one_year_trajectory.csv")
z <- subset(trajectory, scenario == "ETV from day 30")
z <- z[order(z$time), ]
t <- z$time - 30
stopifnot(min(t) == 0, max(t) == 365)
check_intervals(z)

draw <- function() {
  grid.newpage()
  f <- canvas(180 * 72 / 25.4, 95 * 72 / 25.4)
  a <- axes(f, 46, 36, f$w - 62, f$h - 66, c(0, 365), c(5.25, 8.35))
  purple <- "#AD80FF"
  interval_band(a, t, log10(z$lower), log10(z$upper), purple, .25)
  line_at(f, a$X(t), a$Y(log10(z$median)), purple, 1.3)
  axis_frame(a, c(0, 90, 180, 270, 365), c(5.5, 6, 6.5, 7, 7.5, 8))
  text_at(f, a$x + a$w / 2, 10, "Days after ETV initiation", 7, "centre")
  text_at(f, 10, a$y + a$h / 2, expression("cccDNA (" * log[10] * " copies/well)"), 7, "centre", angle = 90)
  line_at(f, c(a$x, a$x + 15), rep(f$h - 14, 2), purple, 1.3)
  text_at(f, a$x + 20, f$h - 16, "Posterior median", 7)
  rect_at(f, a$x + 125, f$h - 17, 13, 6, purple, alpha = .25)
  text_at(f, a$x + 143, f$h - 16, "95% credible interval", 7)
  finish_canvas()
}
save_figure(draw, "FigS4", paths, height_mm = 95)
