# Plots for candidate_sensors.R (sourced by candidate_sensors.R, not run on its own)
#
# Author: paolapolanco
# Input : results passed from candidate_sensors.R to make_plots()
# Output: figures in the OUTPUT folder of candidate_sensors.R

source("plots/plot_style.R")


detected_per_passage <- function(f, cand, A) {
  # P(detected) of every passage by the set A
  G <- gamma_C(deg2rad(f$alpha_deg), f$p_km, cand$x[A], cand$y[A])
  1 - apply(1 - G, 1, prod)
}

plot_setup <- function(cand, f, best) {
  # Kim 2025, Fig. 3: profile and footprint of one sensor
  d_half <- sqrt(SIGMA_L * log(2))
  d_max <- ceiling(6 * sqrt(SIGMA_L)) / 2
  prof <- data.frame(d = seq(-d_max, d_max, length.out = 601))
  prof$g <- RHO * exp(-prof$d^2 / SIGMA_L)
  a <- ggplot(prof, aes(d, g)) +
    geom_area(fill = COL$sensor, alpha = .12) + geom_line(colour = COL$sensor, linewidth = .7) +
    geom_hline(yintercept = RHO, linetype = "22", colour = "grey50", linewidth = .3) +
    annotate("text", -d_max + .05, RHO, label = sprintf("\u03c1 = %.2f", RHO), hjust = 0, vjust = 1.6, size = BASE_PT * .32) +
    annotate("segment", x = -d_half, xend = d_half, y = RHO / 2, yend = RHO / 2, colour = "grey20", linewidth = .3,
             arrow = arrow(ends = "both", length = unit(.1, "cm"))) +
    annotate("text", d_half + .08, RHO / 2, label = sprintf("half height at\n|d| = %.2f km", d_half),
             hjust = 0, size = BASE_PT * .3, lineheight = .9) +
    scale_x_continuous("distance from sensor to line, d [km]", breaks = pretty(c(-d_max, d_max))) +
    scale_y_continuous(LAB$gamma, limits = c(0, 1), breaks = seq(0, 1, .25), expand = c(0, 0)) +
    theme_report()

  bx <- cand$x[best]; by <- cand$y[best]
  seg <- segments_in_disc(f$alpha_deg, f$p_km, R_KM)
  seg$g <- drop(gamma_C(deg2rad(f$alpha_deg), f$p_km, bx, by))
  seg <- seg[order(seg$g), ]
  s1 <- data.frame(m = 1, x = bx, y = by)
  b <- ggplot() +
    geom_point(data = cand, aes(x, y), size = .05, colour = "grey75") +
    geom_segment(data = seg, aes(x0, y0, xend = x1, yend = y1, colour = g), linewidth = .4) +
    sensor_layers(s1) + colour_detect(LAB$gamma, c(0, RHO)) +
    disc_layers(R_KM) + theme_report() + theme(legend.position = "none")

  grid <- expand.grid(alpha_deg = seq(.25, 179.75, by = .5), p_km = seq(-R_KM + .025, R_KM - .025, by = .05))
  grid$g <- drop(gamma_C(deg2rad(grid$alpha_deg), grid$p_km, bx, by))
  cth <- ggplot(grid, aes(alpha_deg, p_km)) +
    geom_raster(aes(fill = g)) + fill_detect(LAB$gamma, c(0, RHO)) +
    geom_path(data = sinusoid(bx, by), colour = "white", linewidth = .3, linetype = "22") +
    lane_layers(R_KM) + passage_points(f) +
    scale_alpha_axis() + scale_p_axis(R_KM) + theta_coord(R_KM) + theme_report()

  top <- panels(list(a, b), rel_widths = c(1.25, 1))
  bottom <- plot_grid(cth + tag_space, labels = "(c)", label_size = BASE_PT + 1, label_fontface = "plain",
                      hjust = 0, vjust = 1.1, label_x = .005)
  save_fig(plot_grid(top, bottom, ncol = 1, rel_heights = c(1.1, 1)), "07a_profile_and_candidates", h = 12.5)
}

plot_single <- function(cand, single, rate, f) {
  # value of one sensor at every candidate
  d <- data.frame(cand[, c("x", "y")], P = single / rate)
  best <- d[which.max(d$P), ]
  dp <- pad_disc(d, "P", H_KM, R_KM)
  seg <- segments_in_disc(f$alpha_deg, f$p_km, R_KM)
  p <- ggplot(dp, aes(x, y)) +
    geom_raster(aes(fill = P), interpolate = TRUE) +
    geom_contour(data = d, aes(z = P), colour = "white", linewidth = .2, alpha = .6, bins = 8) +
    disc_mask(R_KM) +
    geom_segment(data = seg, aes(x0, y0, xend = x1, yend = y1), inherit.aes = FALSE,
                 colour = "grey30", alpha = .25, linewidth = .2) +
    sensor_layers(data.frame(m = 1, x = best$x, y = best$y)) +
    annotate("label", best$x + .7, best$y, label = sprintf("(%g, %g) km\nP = %.3f", best$x, best$y, best$P),
             hjust = 0, size = BASE_PT * .3, lineheight = .9, fill = alpha("white", .9)) +
    fill_detect(LAB$single, limits = c(0, NA)) +
    disc_layers(R_KM) + theme_report()
  save_fig(p, "07b_single_sensor_maps", w = 10, h = 8.2)
}

plot_placement <- function(cand, A, f, cells) {
  # Kim 2025, Fig. 4: the M sensors and their footprints
  s <- sensor_table(cand, A)
  seg <- segments_in_disc(f$alpha_deg, f$p_km, R_KM)
  seg$P <- detected_per_passage(f, cand, A)
  seg <- seg[order(seg$P), ]
  a <- ggplot() +
    geom_segment(data = seg, aes(x0, y0, xend = x1, yend = y1, colour = P), linewidth = .45) +
    sensor_layers(s, size = 3) + colour_detect(LAB$detected) +
    disc_layers(R_KM) + theme_report() + legend_bar_below
  sin_df <- do.call(rbind, lapply(s$m, function(i) sinusoid(s$x[i], s$y[i], i)))
  b <- ggplot(cells, aes(alpha_deg, p_km, fill = lambda_mean)) +
    theta_tiles(D_ALPHA, D_P) +
    fill_traffic(LAB$lambda) +
    geom_path(data = sin_df, aes(alpha_deg, p_km, group = id), inherit.aes = FALSE,
              colour = COL$sensor, linewidth = .45) +
    passage_points(f, size = .7) + lane_layers(R_KM, labels = FALSE) +
    sensor_layers(sinusoid_labels(s, 95 + 17 * (s$m - 1)), size = 2.6) +
    scale_alpha_axis() + scale_p_axis(R_KM) + theta_coord(R_KM) + theme_report() + legend_bar_below
  save_fig(panels(list(a, b), rel_widths = c(1, 1.45), align = "h"), "07c_greedy_placement", h = 8.4)
}

plot_thinned <- function(cand, gr, fn, quad, cells, rate, show = c(0, 1, M_SENSORS)) {
  # Kim 2025, Fig. 5: missed traffic after m greedy sensors
  s <- sensor_table(cand, gr$A)
  cell_area <- D_ALPHA * D_P
  maps <- lapply(seq_along(show), function(i) {
    m <- show[i]
    q <- if (m == 0) rep(1, nrow(quad)) else Reduce(`*`, lapply(gr$A[seq_len(m)], function(j) 1 - fn$gamma_of(j)))
    qk <- tapply(q, quad$k, mean)
    d <- cells[, c("k", "alpha_deg", "p_km")]
    d$v <- cells$lambda_mean * as.numeric(qk[as.character(cells$k)])
    missed <- rate * sum(quad$w * q)
    stopifnot(abs(sum(d$v) * cell_area - missed) < 1e-6 * rate)
    d$panel <- sprintf("(%s)  m = %d sensor%s:  %.1f missed passages per day", letters[i], m,
                       if (m == 1) "" else "s", missed)
    d
  })
  d <- do.call(rbind, maps)
  d$panel <- factor(d$panel, levels = unique(d$panel))
  sin_df <- do.call(rbind, lapply(seq_along(show), function(i) {
    if (show[i] == 0) return(NULL)
    x <- do.call(rbind, lapply(seq_len(show[i]), function(j) sinusoid(s$x[j], s$y[j], j)))
    x$panel <- levels(d$panel)[i]; x
  }))
  sin_df$panel <- factor(sin_df$panel, levels = levels(d$panel))
  p <- ggplot(d, aes(alpha_deg, p_km, fill = v)) +
    theta_tiles(D_ALPHA, D_P) +
    fill_traffic(LAB$thinned) +
    geom_path(data = sin_df, aes(alpha_deg, p_km, group = id), inherit.aes = FALSE,
              colour = COL$sensor, linewidth = .3, linetype = "22") +
    lane_layers(R_KM, labels = FALSE) +
    facet_wrap(~panel, ncol = 1) +
    scale_alpha_axis() + scale_p_axis(R_KM) + theta_coord(R_KM) + theme_report() +
    theme(panel.spacing = unit(.25, "cm"))
  save_fig(p, "07e_thinned_intensity", h = 15)
}

plot_curve <- function(tab, rate, bound, regions) {
  # greedy curve and detection by region
  cur <- data.frame(m = 0:M_SENSORS, P = c(0, tab$F) / rate)
  gains <- data.frame(m = tab$m, lo = c(0, head(tab$F, -1)) / rate, hi = tab$F / rate, gain = tab$gain)
  bP <- bound / rate; gP <- tail(tab$F, 1) / rate
  a <- ggplot() +
    geom_rect(data = gains, aes(xmin = m - .18, xmax = m + .18, ymin = lo, ymax = hi), fill = COL$ratio, alpha = .25) +
    geom_text(data = gains, aes(m + .22, (lo + hi) / 2, label = sprintf("+%.1f", gain)), hjust = 0, size = BASE_PT * .28,
              colour = "grey30") +
    geom_line(data = cur, aes(m, P), colour = COL$ratio, linewidth = .7) +
    geom_point(data = cur, aes(m, P), colour = COL$ratio, size = 1.6) +
    annotate("segment", x = M_SENSORS, xend = M_SENSORS, y = gP, yend = bP, linetype = "13", linewidth = .4) +
    annotate("point", M_SENSORS, bP, shape = 25, size = 2, fill = "white", stroke = .6) +
    annotate("text", M_SENSORS - .15, bP, label = sprintf("online bound %.2f", bP), hjust = 1, size = BASE_PT * .3) +
    scale_x_continuous("number of sensors m", breaks = 0:M_SENSORS, expand = expansion(add = c(.2, .5))) +
    scale_y_continuous(LAB$curve, limits = c(0, max(.7, 1.1 * bP)), expand = c(0, 0)) +
    theme_report()
  r <- data.frame(region = factor(names(regions), levels = names(REGION_COL)), P = as.numeric(regions))
  b <- ggplot(r, aes(region, P, fill = region)) +
    geom_col(width = .65) +
    geom_text(aes(label = fmt(P)), vjust = -.4, size = BASE_PT * .32) +
    scale_fill_manual(values = REGION_COL, guide = "none") +
    scale_y_continuous("P(detected | region)", limits = c(0, 1), expand = c(0, 0)) +
    xlab(NULL) + theme_report()
  save_fig(panels(list(a, b), rel_widths = c(1.6, 1), align = "h"), "07d_greedy_curve", h = 6)
}

make_plots <- function(cand, r, quad, cells, rate, bound, out_tabs) {
  f <- read_passages()
  plot_setup(cand, f, which.max(r$single))
  plot_single(cand, r$single, rate, f)
  plot_placement(cand, r$gr$A, f, cells)
  plot_curve(out_tabs$ratio, rate, bound, out_tabs$ratio_regions[names(REGION_COL)])
  plot_thinned(cand, r$gr, r$fn, quad, cells, rate)
}
