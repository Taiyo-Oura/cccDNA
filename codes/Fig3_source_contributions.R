#!/usr/bin/env Rscript
# Fig. 3: production fluxes and the relative cccDNA contribution in Condition 1.
# Curves/bands: posterior mean and pointwise 95% CrI, from joint draws.
# Bars/error bars: mean +/- one posterior SD of the untransformed fraction.
source("codes/Figure_functions.R")
paths <- figure_paths()
flux <- read_result(paths, "Fig3_source_flux_and_fraction.csv")
flux <- subset(flux, time > 0 & time <= 50)
bars <- subset(flux, quantity == "cccDNA fraction" & time %% 1 == 0)
bars$lower_sd <- bars$mean - bars$sd
bars$upper_sd <- bars$mean + bars$sd
stopifnot(nrow(bars) == 50, all(bars$mean >= 0 & bars$mean <= 1), all(bars$sd >= 0))

# These transformations describe the two display axes, not a transformation
# of the statistical intervals: the fraction remains on its original scale.
X <- function(day) 358 + 1685 * day / 50
Y <- function(percent) 1381 - 1275 * percent / 100
Z <- function(copies_per_day) 1381 - 139.2 * log10(pmax(copies_per_day, 1e-30))
source_colors <- c("integrated source" = "#FF8C00", "cccDNA source" = "#008000")
annotations <- data.frame(
  quantity = c("integrated source", "cccDNA source", "cccDNA fraction"),
  label = c("integrated HBV DNA-derived production", "cccDNA-derived production", "relative contribution of cccDNA"),
  # Keep the original typography and leader geometry. Raise only the fraction
  # label when the recomputed error bars would cross its text.
  baseline = c(90, 490, min(730, Y(100 * max(bars$upper_sd)) - 35)), target_day = c(15, 24, 19),
  color = c("#FF8C00", "#008000", "black"), slope_sign = c(-1, 1, -1)
)

draw <- function() {
  grid.newpage()
  f <- canvas(2500, 1668, "top")
  for (q in names(source_colors)) {
    z <- flux[flux$quantity == q, ]
    z <- z[order(z$time), ]
    polygon_at(f, c(X(z$time), rev(X(z$time))), c(Z(z$lower), rev(Z(z$upper))), source_colors[q], .22)
  }
  for (i in seq_len(nrow(bars))) {
    x <- X(bars$time[i])
    y <- Y(100 * bars$mean[i])
    lo <- Y(100 * bars$lower_sd[i])
    hi <- Y(100 * bars$upper_sd[i])
    rect_at(f, x - 14, y, 28, Y(0) - y, "#CCCCCC")
    line_at(f, c(x, x), c(lo, hi), "black", 1)
    line_at(f, c(x - 12, x + 12), c(lo, lo), "black", 1)
    line_at(f, c(x - 12, x + 12), c(hi, hi), "black", 1)
  }
  for (q in names(source_colors)) {
    z <- flux[flux$quantity == q, ]
    z <- z[order(z$time), ]
    line_at(f, X(z$time), Z(z$mean), source_colors[q], 14)
  }
  # Right-aligned labels; the leader bends remain 115 degrees. Every endpoint
  # is recomputed from the input table, so labels follow new numerical results.
  for (i in seq_len(nrow(annotations))) {
    a <- annotations[i, ]
    y <- a$baseline - .30 * 60
    pushViewport(viewport(gp = gpar(fontfamily = getOption("cccdna.font"), fontsize = 60 * f$font_scale)))
    text_left <- 2043 - convertWidth(stringWidth(a$label), "inches", valueOnly = TRUE) * 72 / f$font_scale
    popViewport()
    z <- if (a$quantity == "cccDNA fraction") bars else subset(flux, quantity == a$quantity)
    z <- z[which.min(abs(z$time - a$target_day)), ]
    tx <- X(z$time)
    ty <- if (a$quantity == "cccDNA fraction") Y(100 * z$upper_sd) else Z(z$mean)
    slope <- a$slope_sign * tan(65 * pi / 180)
    elbow <- tx - (ty - y) / slope
    line_at(f, c(text_left - 15, elbow, tx), c(y, y, ty), a$color, 5)
    text_at(f, 2043, a$baseline, a$label, 60, "right", color = a$color)
  }
  line_at(f, c(273, 273, 2162, 2162), c(22, 1445, 1445, 22), "black", 7)
  for (t in c(0, 25, 50, 75, 100)) {
    line_at(f, c(224, 273), rep(Y(t), 2), "black", 7)
    text_at(f, 215, Y(t) + 26, as.character(t), 70, "right")
  }
  for (t in seq(0, 50, 10)) {
    line_at(f, rep(X(t), 2), c(1445, 1495), "black", 7)
    text_at(f, X(t), 1557, as.character(t), 70, "centre")
  }
  for (p in seq(0, 8, 2)) {
    line_at(f, c(2162, 2212), rep(Z(10^p), 2), "black", 7)
    text_at(f, 2218, Z(10^p) + 26, bquote(10^.(p)), 70)
  }
  text_at(f, 70, 730, "Contribution of cccDNA (%)", 70, "centre", angle = 90)
  text_at(f, 1225, 1625, "Days after Tet withdrawal", 68, "centre")
  text_at(f, 2420, 750, "HBV DNA production\n(copies/well/day)", 66, "centre", angle = -90)
  finish_canvas()
}
save_figure(draw, "Fig3", paths, "main", height_mm = 180 * 1668 / 2500, long_edge = 3600, dpi = 300)
