#!/usr/bin/env Rscript
# Figs. 1 and 2: schedules, fitting/validation trajectories, and validation.
# Every data mark is generated from numerical tables. The model schematic is
# drawn with R primitives below, with no image or layout-template inputs.
source("codes/Figure_functions.R")
paths <- figure_paths()
credible <- read_result(paths, "trajectory_credible_95.csv")
observed <- read_result(paths, "observed_vs_predicted.csv")
metrics <- read_result(paths, "fit_validation_metrics.csv")
parameters <- read_result(paths, "Table1_parameter_summary.csv")
schedule <- read.csv("data/treatment_schedules.csv")
check_intervals(credible)
# The red HBV-DNA trajectory starts at its estimated initial value, not zero.
for (marker in c("ccc", "dna")) {
  p <- if (marker == "ccc") "x0" else "y0"
  s <- parameters[parameters$parameter == p, ]
  take <- credible$marker == marker & credible$time == 0
  credible[take, c("lower", "median", "upper", "mean")] <- rep(list(s$ETI_lower, s$median, s$ETI_upper, s$mean), 1)
}

# Place a panel inside a larger figure. Coordinates are specified in the parent
# canvas; each panel defines its own readable coordinate system.
panel_at <- function(f, x, y, w, h, draw) {
  pushViewport(viewport(x = u(x), y = u(f$Y(y)), width = uw(w), height = uh(h), just = c("left", "top")))
  draw()
  popViewport()
}

# One condition's trajectory. The same helper serves fitting and validation.
trajectory_panel <- function(k) {
  f <- canvas(1500, 1500, "top")
  X <- function(t) 300 + 1121 * t / 60
  Y <- function(v) 1256 - 1175 * (log10(pmax(v, 1e-30)) + 4) / 16
  drugs <- c(ETV = schedule$ETV[k], Tet = schedule$Tet[k])
  colors <- c(ETV = "#AD80FF", Tet = "#808080")
  active <- names(drugs)[is.finite(drugs)]
  for (drug in active) line_at(f, rep(X(drugs[drug]), 2), c(23, 1311), colors[drug], 17)
  for (marker in c("dna", "ccc")) {
    z <- select_series(credible, k, marker)
    v <- select_series(observed, k, marker)
    polygon_at(f, c(X(z$time), rev(X(z$time))), c(Y(z$lower), rev(Y(z$upper))), marker_colors[marker], .30)
    line_at(f, X(z$time), Y(z$mean), marker_colors[marker], 8)
    points_at(f, X(v$time), Y(v$value), 21, marker_colors[marker])
  }
  line_at(f, c(244, 244, 1475), c(23, 1311, 1311), "black", 8)
  for (p in seq(-4, 12, 2)) {
    line_at(f, c(220, 244), rep(Y(10^p), 2), "black", 8)
    text_at(f, 211, Y(10^p) + 17, bquote(10^.(p)), 60, "right")
  }
  for (t in c(0, 20, 40, 60)) {
    line_at(f, rep(X(t), 2), c(1311, 1338), "black", 8)
    text_at(f, X(t), 1390, as.character(t), 60, "centre")
  }
  text_at(f, 860, 1465, "Days after Tet withdrawal", 60, "centre")
  text_at(f, 65, 670, "ccc / HBV DNA (copies/well)", 60, "centre", angle = 90)
  # Treatment arrows and labels use the actual protocol times in the data.
  for (i in seq_along(active)) {
    drug <- active[i]
    y <- 70 + (i - 1) * 70
    line_at(f, c(X(drugs[drug]), 1450), c(y, y), colors[drug], 17, dash = TRUE, arrow = 50)
  }
  for (onset in unique(drugs[active])) {
    names_at_onset <- active[drugs[active] == onset]
    label <- paste(names_at_onset, collapse = " + ")
    text_at(f, X(onset), 5, label, 80, "centre",
      color = if ("ETV" %in% names_at_onset) "#D85BCB" else colors["Tet"], bold = TRUE
    )
  }
  finish_canvas()
}

schedule_panel <- function() {
  f <- canvas(1498, 672, "top")
  # Leave room beyond day 60 so the final symbols sit inside the treatment bands.
  X <- function(t) 270 + 1176 * t / 60
  band_end <- 1476
  pink <- "#EDB0E9"
  gray <- "#EAEAEA"
  row_height <- 56.4
  for (k in 1:8) {
    y <- 147 + (k - 1) * row_height
    cuts <- sort(unique(c(0, 60, schedule$ETV[k], schedule$Tet[k])))
    cuts <- cuts[is.finite(cuts) & cuts >= 0 & cuts <= 60]
    for (j in seq_len(length(cuts) - 1)) {
      start <- cuts[j]
      end <- cuts[j + 1]
      # Treatment continues beyond the last sampled day; extend its display
      # through the right-hand padding without moving any sampling time.
      right <- if (end == 60) band_end else X(end)
      etv <- start >= schedule$ETV[k]
      tet <- start >= schedule$Tet[k]
      if (etv && tet) {
        rect_at(f, X(start), y - row_height / 2, right - X(start), row_height / 2, pink)
        rect_at(f, X(start), y, right - X(start), row_height / 2, gray)
      } else if (etv || tet) rect_at(f, X(start), y - row_height / 2, right - X(start), row_height, if (etv) pink else gray)
    }
    points_at(f, X(0:60), rep(y, 61), 2, "#AEAEAE")
    times <- sort(unique(observed$time[observed$condition == k]))
    points_at(f, X(times), rep(y, length(times)), 7.8, "black")
    text_at(f, 110, y + 9, paste("Condition", k), 25, bold = TRUE)
  }
  line_at(f, c(X(0), band_end + 4), c(572, 572), "black", 5, arrow = 18)
  for (t in seq(0, 60, 5)) text_at(f, X(t), 609, as.character(t), 22, "centre")
  text_at(f, 860, 651, "Days after Tet withdrawal", 25, "centre", bold = TRUE)
  for (g in 0:1) {
    top <- 119 + g * 225.6
    bottom <- top + 225.6
    line_at(f, c(90, 90), c(top, bottom), "#888888", .8)
    text_at(f, 74, (top + bottom) / 2, c("Fitting", "Validation")[g + 1], 24, "centre", angle = 90)
  }
  points_at(f, 583, 91, 8, "black")
  text_at(f, 598, 101, "Sample collected", 25)
  rect_at(f, 810, 70, 25, 42, pink)
  text_at(f, 845, 101, "ETV treatment", 25)
  rect_at(f, 1020, 70, 25, 42, "#DDDDDD")
  text_at(f, 1055, 101, "Tet treatment", 25)
  rect_at(f, 1214, 70, 25, 21, pink)
  rect_at(f, 1214, 91, 25, 21, "#DDDDDD")
  text_at(f, 1249, 101, "ETV + Tet treatment", 25)
  finish_canvas()
}

marker_legend <- function(f, x, y, size = 26) {
  for (i in 0:1) {
    xx <- x + i * 340
    marker <- c("dna", "ccc")[i + 1]
    color <- marker_colors[marker]
    rect_at(f, xx, y - 12, 32, 18, color, alpha = .3)
    line_at(f, c(xx, xx + 32), c(y - 3, y - 3), color, 4)
    points_at(f, xx + 16, y - 3, 7, color)
    text_at(f, xx + 40, y + 6, c("Intracellular HBV DNA", "Intracellular cccDNA")[i + 1], size)
  }
}
fitting_panel <- function() {
  f <- canvas(851, 976, "top")
  for (k in 1:4) {
    x <- c(101.09, 476.15)[(k - 1) %% 2 + 1]
    y <- c(109.16, 546.84)[(k - 1) %/% 2 + 1]
    text_at(f, x + 180, y - 42, paste0("Condition", k), 30, "centre")
    panel_at(f, x, y, 360, 360, function() trajectory_panel(k))
  }
  marker_legend(f, 201, 951, 26)
  finish_canvas()
}

# Editable vector schematic. Curves are cubic Bezier paths, and the cell, DNA,
# capsid and virion symbols are geometric primitives rather than artwork files.
schematic_panel <- function() {
  f <- canvas(643, 976, "top")
  curve <- function(x, y, color = "#4D4D4D", width = 4, arrow = TRUE) {
    t <- seq(0, 1, length.out = 101)
    B <- cbind((1 - t)^3, 3 * (1 - t)^2 * t, 3 * (1 - t) * t^2, t^3)
    line_at(f, as.vector(B %*% x), as.vector(B %*% y), color, width, arrow = arrow)
  }
  dna <- function(x, y, r = 31) {
    t <- seq(.15, 1.8 * pi, length.out = 120)
    line_at(f, x + r * cos(t), y + r * sin(t), "#BE4332", 3)
    points_at(f, x + r * cos(t[length(t)]), y + r * sin(t[length(t)]), 6, "#BE4332")
  }
  capsid <- function(x, y, outer = FALSE) {
    t <- seq(0, 2 * pi, length.out = 7)
    polygon_at(f, x + 46 * cos(t), y + 46 * sin(t), "#C5DBF0", border = "#4D4D4D", width = 1)
    points_at(f, x, y, 38, "#CBC7D0", border = "#4D4D4D", width = 1)
    dna(x, y)
    if (outer) points_at(f, x, y, 55, border = "black", width = 7)
  }
  text_at(f, 335, 82, "Hep38.7-Tet cell", 66, "centre")
  ellipse_at(f, 332, 417, 304, 280, "#DD5862")
  ellipse_at(f, 254, 350, 193, 166, "#FF8292")
  # Nuclear cccDNA, integrated-DNA transcription, and treatment switch.
  for (x in c(179, 213, 247)) {
    for (w in c(12, 8, 4)) points_at(f, x, 314, 20, border = adjustcolor("#FFFF8A", alpha.f = .12), width = w)
    points_at(f, x, 314, 20, border = "#FFFF8A", width = 4)
  }
  text_at(f, 207, 364, expression(C(t)), 34, "centre")
  curve(c(213, 213, 198, 166), c(278, 250, 242, 230))
  text_at(f, 213, 255, expression(italic(d)), 28)
  text_at(f, 45, 221, "Degradation\nof cccDNA", 24)
  text_at(f, 370, 182, "Tet", 42, "centre")
  line_at(f, c(353, 353), c(250, 193), width = 4, arrow = TRUE)
  line_at(f, c(371, 371), c(193, 250), width = 4, arrow = TRUE)
  x <- seq(320, 405, length.out = 180)
  line_at(f, x, 275 + 9 * sin(seq(0, 26 * pi, length.out = 180)), "#7049BE", 3)
  line_at(f, c(371, 371), c(300, 528), width = 4, arrow = TRUE)
  text_at(f, 380, 357, expression(lambda * (1 - e^{
    -r * t
  })), 28)
  curve(c(280, 343, 353, 353), c(313, 322, 382, 528))
  text_at(f, 304, 357, expression(alpha), 27)
  line_at(f, seq(301, 420, length.out = 180), 414 + 10 * sin(seq(0, 6 * pi, length.out = 180)), "#FFFF8A", 5)
  line_at(f, c(432, 487), c(411, 411), width = 4, arrow = TRUE)
  points_at(f, 543, 413, 37, border = "black", width = 6)
  text_at(f, 382, 467, "Production\nof DNA", 25)
  # Cytoplasmic DNA, intracellular recycling, consumption and export.
  capsid(363, 580)
  text_at(f, 363, 655, expression(D(t)), 34, "centre")
  points_at(f, 180, 454, 47, "#CBC7D0", border = "#4D4D4D", width = 1)
  dna(180, 454, 34)
  line_at(f, c(318, 230), c(555, 484), width = 4, arrow = TRUE)
  text_at(f, 277, 513, expression(rho * f), 29)
  text_at(f, 171, 548, "Recycling\nof DNA", 24)
  curve(c(139, 103, 107, 145), c(415, 388, 342, 318))
  curve(c(546, 539, 492, 363), c(464, 597, 669, 686), arrow = FALSE)
  line_at(f, c(363, 363), c(672, 795), width = 4, arrow = TRUE)
  text_at(f, 371, 752, expression(rho * (1 - f)), 29)
  text_at(f, 228, 751, "Exportation\nof DNA", 24)
  line_at(f, c(310, 280), c(551, 600), width = 4, dash = TRUE)
  line_at(f, c(285, 363), c(675, 718), width = 4, dash = TRUE)
  text_at(f, 130, 643, "Consumption\nof DNA", 24)
  capsid(363, 866, TRUE)
  finish_canvas()
}

validation_panel <- function() {
  f <- canvas(1413, 515, "top")
  for (k in 5:8) {
    x <- c(96.127, 425.8, 755.255, 1084.927)[k - 4]
    text_at(f, x + 164, 82, paste0("Condition", k), 29, "centre")
    panel_at(f, x, 124.855, 327.273, 327.273, function() trajectory_panel(k))
  }
  marker_legend(f, 478, 489, 26)
  finish_canvas()
}
scatter_plot <- function(marker) {
  # The observation table uses the pointwise posterior means shown in panel a.
  # Pearson R, Lin CCC and RMSE are calculated on the log10 scale.
  f <- canvas(1500, 1500, "top")
  color <- marker_colors[marker]
  X <- function(v) 382 + 236 * (log10(v) - 5)
  Y <- function(v) 1130 - 238.75 * (log10(v) - 5)
  z <- observed[observed$use_for_validation & observed$marker == marker, ]
  stopifnot(!anyDuplicated(z$observation_id))
  line_at(f, X(10^c(4.4, 9.7)), Y(10^c(4.4, 9.7)), "black", 4, dash = TRUE)
  points_at(f, X(z$value), Y(z$predicted), 11, color)
  line_at(f, c(231, 231, 1475), c(23, 1280, 1280), "black", 8)
  for (p in 5:9) {
    line_at(f, c(208, 231), rep(Y(10^p), 2), "black", 8)
    line_at(f, rep(X(10^p), 2), c(1280, 1306), "black", 8)
    text_at(f, 199, Y(10^p) + 25, bquote(10^.(p)), 60, "right")
    text_at(f, X(10^p), 1380, bquote(10^.(p)), 60, "centre")
  }
  text_at(f, 855, 1462, "Observed value", 80, "centre")
  text_at(f, 73, 651, "Estimated value", 80, "centre", angle = 90)
  m <- metrics[metrics$role == "independent validation" & metrics$condition == "all" & metrics$marker == marker, ]
  text_at(f, 295, 112, sprintf("R = %.3f; CCC = %.3f", m$Pearson_log10, m$Lin_CCC_log10), 52)
  text_at(f, 295, 175, sprintf("n = %d; RMSE = %.3f", m$n, m$RMSE_log10), 52)
  finish_canvas()
}
scatter_panel <- function() {
  f <- canvas(920, 447, "top")
  panel_at(f, 6.945, 10.945, 435.7095, 435.7095, function() scatter_plot("dna"))
  panel_at(f, 471.455, 10.945, 435.49, 435.7095, function() scatter_plot("ccc"))
  finish_canvas()
}
draw1 <- function() {
  grid.newpage()
  f <- canvas(1498, 1658, "top")
  panel_at(f, 0, 0, 1498, 672, schedule_panel)
  panel_at(f, 0, 682, 851, 976, fitting_panel)
  panel_at(f, 855, 682, 643, 976, schematic_panel)
  text_at(f, 36.9, 77, "a", 60)
  text_at(f, 36.9, 731, "b", 60)
  text_at(f, 867.5, 731, "c", 60)
  finish_canvas()
}
draw2 <- function() {
  grid.newpage()
  f <- canvas(1413, 982, "top")
  panel_at(f, 0, 0, 1413, 515, validation_panel)
  panel_at(f, 75, 535, 920, 447, scatter_panel)
  text_at(f, 36.9, 77, "a", 60)
  text_at(f, 36.9, 545, "b", 60)
  finish_canvas()
}
save_figure(draw1, "Fig1", paths, "main", height_mm = 180 * 1658 / 1498, long_edge = 3600, dpi = 300)
save_figure(draw2, "Fig2", paths, "main", height_mm = 180 * 982 / 1413, long_edge = 3600, dpi = 300)
# Individual panels omit panel letters; the combined figures above retain them.
panels <- list(
  Fig1a = list(schedule_panel, 1498, 672), Fig1b = list(fitting_panel, 851, 976),
  Fig1c = list(schematic_panel, 643, 976), Fig2a = list(validation_panel, 1413, 515),
  Fig2b = list(scatter_panel, 920, 447)
)
for (name in names(panels)) {
  item <- panels[[name]]
  save_figure(
    function() {
      grid.newpage()
      item[[1]]()
    }, name, paths, "panels",
    height_mm = 180 * item[[3]] / item[[2]], long_edge = 3600, dpi = 300
  )
}
