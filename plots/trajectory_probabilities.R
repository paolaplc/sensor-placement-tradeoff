# Plots for trajectory_probabilities.R (sourced by trajectory_probabilities.R, not run on its own)
#
# Author: paolapolanco
# Input : results passed from trajectory_probabilities.R to make_plots()
# Output: figures in the OUTPUT folder of trajectory_probabilities.R

source("plots/plot_style.R")


theta_map <- function(cells, value, fill_scale, pts) {
  # one quantity per cell of Theta
  ggplot(cells, aes(alpha_deg, p_km, fill = .data[[value]])) +
    theta_tiles(D_ALPHA, D_P) + fill_scale +
    lane_layers(R_KM) + passage_points(pts) +
    scale_alpha_axis() + scale_p_axis(R_KM) + theta_coord(R_KM) + theme_report()
}

plot_pi_maps <- function(cells, pts) {
  # posterior mean intensity and pi_k
  a <- theta_map(cells, "lambda_mean",
                 fill_traffic(LAB$lambda2), pts)
  b <- theta_map(cells, "pi", fill_traffic(LAB$pi, log = TRUE), pts)
  save_fig(panels(list(a, b), nrow = 2), "06a_pi_maps", h = 11.5)
}

plot_perspective <- function(cells) {
  # E[lambda | x] as a 3D surface
  a <- unique(cells$alpha_deg); p <- unique(cells$p_km)
  z <- t(matrix(cells$lambda_mean, nrow = J_ROWS))
  zf <- (z[-1, -1] + z[-1, -ncol(z)] + z[-nrow(z), -1] + z[-nrow(z), -ncol(z)]) / 4
  pal <- hcl.colors(100, "Mako", rev = TRUE)
  zlim <- c(0, max(z))
  col <- pal[cut(zf, seq(zlim[1], zlim[2], length.out = 101), include.lowest = TRUE)]

  file <- file.path(OUTPUT, "06e_mean_intensity_3d.png")
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(file, width = FIG_W, height = 10, units = "cm", res = 300, pointsize = BASE_PT)
  } else png(file, width = FIG_W, height = 10, units = "cm", res = 300, pointsize = BASE_PT)
  layout(matrix(1:2, 1), widths = c(9, 1.3))
  par(mar = c(.5, 0, .5, 0))
  pm <- persp(a, p, z, zlim = zlim, theta = 25, phi = 28, expand = .55, r = 4, scale = TRUE,
              col = col, border = adjustcolor("grey30", .35), lwd = .25, shade = .1, ltheta = -60,
              ticktype = "detailed", nticks = 6, cex.axis = .8, cex.lab = .95,
              xlab = "\u03b1 [deg]", ylab = "p [km]", zlab = "E[\u03bb | x]")
  # label the highest cell of each lane
  for (g in c("lane 1", "lane 2")) {
    in_g <- which(cells$region == g)
    k <- in_g[which.max(cells$lambda_mean[in_g])]
    top <- trans3d(cells$alpha_deg[k], cells$p_km[k], cells$lambda_mean[k], pm)
    lab <- trans3d(cells$alpha_deg[k], cells$p_km[k], zlim[2] * 1.18, pm)
    segments(top$x, top$y, lab$x, lab$y, col = "grey35", lwd = .6)
    text(lab$x, lab$y, sprintf("%s: %.2f at (%.2f deg, %.1f km)", g, cells$lambda_mean[k],
                               cells$alpha_deg[k], cells$p_km[k]), pos = 3, cex = .8, xpd = NA)
  }
  colour_bar_base(pal, zlim, "E[\u03bb | x]  (per deg km day)")
  dev.off()
}

plot_marginals <- function(mg) {
  # marginal distributions of alpha and p
  a_mid <- (seq_len(I_COLS) - 0.5) * D_ALPHA
  p_mid <- -R_KM + (seq_len(J_ROWS) - 0.5) * D_P
  shade <- data.frame(x0 = c(0, 30), x1 = c(30, 70), lab = c("lane 1", "lane 2"), col = REGION_COL[1:2])
  ya <- max(mg$ratio$alpha) * 1.08
  a <- ggplot(data.frame(x = a_mid, P = mg$ratio$alpha), aes(x, P)) +
    annotate("rect", xmin = shade$x0, xmax = shade$x1, ymin = 0, ymax = ya, fill = shade$col, alpha = .12) +
    annotate("text", x = shade$x1 - 1, y = ya * .96, label = shade$lab, size = BASE_PT * .3,
             colour = shade$col, hjust = 1, vjust = 1) +
    geom_col(width = D_ALPHA * .85, fill = COL$ratio) +
    scale_x_continuous("\u03b1 [degrees]", breaks = seq(0, 180, 30)) +
    scale_y_continuous("marginal probability") +
    coord_cartesian(xlim = c(0, 180), ylim = c(0, ya), expand = FALSE) + theme_report()
  yp <- max(mg$ratio$p) * 1.08
  b <- ggplot(data.frame(x = p_mid, P = mg$ratio$p), aes(x, P)) +
    geom_col(width = D_P * .85, fill = COL$ratio) +
    scale_x_continuous("p [km]", breaks = seq(-R_KM, R_KM, 5)) +
    scale_y_continuous("marginal probability") +
    coord_cartesian(xlim = c(-R_KM, R_KM), ylim = c(0, yp), expand = FALSE) + theme_report()
  save_fig(panels(list(a, b), rel_widths = c(1.8, 1)), "06b_marginals", h = 5.5)
}

plot_cumulative <- function(cells) {
  # cells holding 90 % of the probability
  K <- nrow(cells)
  n90 <- cells_for_mass(cells$pi)
  cum <- data.frame(n = seq_len(K), mass = cumsum(sort(cells$pi, decreasing = TRUE)))
  a <- ggplot(cum, aes(n, mass)) +
    geom_hline(yintercept = MASS, linetype = "22", colour = "grey50", linewidth = .35) +
    geom_line(colour = COL$ratio, linewidth = .7) +
    annotate("segment", x = n90, xend = n90, y = 0, yend = MASS, linetype = "13", colour = COL$ratio, linewidth = .4) +
    annotate("point", x = n90, y = MASS, colour = COL$ratio, size = 1.6) +
    annotate("text", x = n90, y = MASS + .06, label = sprintf("%d cells", n90), hjust = 1, size = BASE_PT * .32) +
    scale_x_log10("number of cells, largest first", breaks = c(1, 10, 100, 1000)) +
    scale_y_continuous("cumulative probability", limits = c(0, 1.02), breaks = seq(0, 1, .2), expand = c(0, 0)) +
    theme_report()
  in90 <- cells$k %in% cells$k[order(cells$pi, decreasing = TRUE)[seq_len(n90)]]
  b <- ggplot(cells[in90, ], aes(alpha_deg, p_km)) +
    geom_tile(width = D_ALPHA, height = D_P, fill = COL$ratio, alpha = .85, colour = "white", linewidth = .08) +
    lane_layers(R_KM) + scale_alpha_axis() + scale_p_axis(R_KM) + theta_coord(R_KM) + theme_report()
  save_fig(panels(list(a, b), rel_widths = c(1, 1.5)), "06d_cumulative_mass", h = 6)
}

make_plots <- function(cells, pts, mg) {
  plot_pi_maps(cells, pts)
  plot_marginals(mg)
  plot_cumulative(cells)
  plot_perspective(cells)
}
