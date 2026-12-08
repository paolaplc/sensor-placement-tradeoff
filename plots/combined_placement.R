# Plots for combined_placement.R (sourced by combined_placement.R, not run on its own)
#
# Author: paolapolanco
# Input : results passed from combined_placement.R to make_plots()
# Output: figures in the OUTPUT folder of combined_placement.R

source("plots/plot_style.R")

# eta colours: red (information) to blue (detection)
eta_col <- function(eta) colorRampPalette(c(COL$sensor, "#7B2D8E", COL$ratio))(101)[round(100 * eta) + 1]
eta_scale <- function(aes = "colour") {
  f <- if (aes == "colour") scale_colour_gradientn else scale_fill_gradientn
  f("\u03b7", colours = eta_col(c(0, .5, 1)), limits = c(0, 1), breaks = c(0, .5, 1), na.value = "grey20")
}

plot_tradeoff <- function(curve, tab, pts, front, swp, cons, H_L, bal) {
  # trade-off plane (V, I / H(L)) of all evaluated sets
  V_best <- max(pts$V); I_best <- max(pts$I)
  g <- curve[order(curve$eta), ]
  zoom <- list(x = range(g$V) + c(-1, 1) * .35 * diff(range(g$V)),
               y = range(g$I / H_L) + c(-1, 1) * .45 * diff(range(g$I / H_L)))
  cloud <- list(geom_point(data = pts[pts$source == "random", ], aes(V, I / H_L), colour = "grey65", size = .45),
                geom_point(data = pts[pts$source == "swap", ], aes(V, I / H_L), colour = "grey85", size = .25, alpha = .4))
  axes <- list(scale_x_continuous("V(A) = P(detected)"),
               scale_y_continuous(expression("I(L; " * B[A] * ") / H(L)")))
  a <- ggplot() + cloud +
    annotate("rect", xmin = zoom$x[1], xmax = zoom$x[2], ymin = zoom$y[1], ymax = zoom$y[2],
             fill = NA, colour = "black", linewidth = .35) +
    geom_point(data = g, aes(V, I / H_L, colour = eta), size = 1.2) +
    eta_scale() + axes + theme_report() + theme(legend.position = "none")

  lab <- tab[!is.na(tab$eta_min), ]
  lab$hjust <- ifelse(lab$id %% 2 == 1, 1.7, -.7)
  bal_pt <- tab[bal, ]
  b <- ggplot() + cloud +
    geom_line(data = front, aes(V, I / H_L), colour = "black", linewidth = .35, linetype = "22") +
    geom_path(data = g, aes(V, I / H_L), colour = "grey30", linewidth = .3) +
    geom_point(data = cons, aes(V, I / H_L), shape = 5, size = 2.4, colour = "black", stroke = .5) +
    geom_point(data = swp, aes(V_after_swaps, I_after_swaps / H_L, colour = eta), shape = 1, size = 2.2, stroke = .6) +
    geom_point(data = g, aes(V, I / H_L, colour = eta), size = 2) +
    geom_point(data = bal_pt, aes(V, I_over_H), shape = 17, size = 2.6, colour = "black") +
    geom_text(data = lab, aes(V, I_over_H, label = id, hjust = hjust), size = BASE_PT * .3, colour = "grey15") +
    eta_scale() + axes + coord_cartesian(xlim = zoom$x, ylim = zoom$y, expand = FALSE) +
    theme_report() + theme(legend.position = "none")

  sh <- rbind(data.frame(eta = g$eta, share = g$V / V_best, goal = "detection, V / best V"),
              data.frame(eta = g$eta, share = g$I / I_best, goal = "information, I / best I"))
  c <- ggplot(sh, aes(eta, share, colour = goal)) +
    geom_step(direction = "mid", linewidth = .6) + geom_point(size = 1.2) +
    scale_colour_manual(NULL, values = c(COL$ratio, COL$sensor)) +
    scale_x_continuous("\u03b7", breaks = seq(0, 1, .1), expand = expansion(add = .02)) +
    scale_y_continuous("share of the best set found", labels = function(x) paste0(round(100 * x), " %")) +
    theme_report() + legend_below

  top <- panels(list(a, b))
  bottom <- plot_grid(c + tag_space, labels = "(c)", label_size = BASE_PT + 1, label_fontface = "plain",
                      hjust = 0, vjust = 1.1, label_x = .005)
  save_fig(plot_grid(top, bottom, ncol = 1, rel_heights = c(1, .85)), "09j_tradeoff", h = 15)
}

plot_sets <- function(tab, sets_out) {
  # greedy sets and balanced placement in O
  f <- read_passages()
  seg <- segments_in_disc(f$alpha_deg, f$p_km, R_KM)
  tab <- tab[order(tab$id), ]
  strip <- setNames(sprintf("(%d) %s\nV = %.3f,  I / H(L) = %.3f", tab$id, tab$name, tab$V, tab$I_over_H), tab$name)
  s <- merge(sets_out, data.frame(name = tab$name, eta = (tab$eta_min + tab$eta_max) / 2))
  s$name <- factor(strip[s$name], levels = strip)
  p <- ggplot() +
    geom_segment(data = seg, aes(x0, y0, xend = x1, yend = y1), colour = "grey75", linewidth = .25) +
    geom_point(data = s, aes(x_km, y_km, fill = eta), shape = 21, size = 3.2, colour = "white", stroke = .4) +
    geom_text(data = s, aes(x_km, y_km, label = m), colour = "white", size = BASE_PT * .24, fontface = "bold") +
    eta_scale("fill") + guides(fill = "none") +
    facet_wrap(~name, ncol = 3) +
    disc_layers(R_KM) + theme_report() +
    theme(panel.spacing = unit(.4, "cm"), strip.background = element_blank(), strip.text = element_text(size = rel(.85)))
  n_row <- ceiling(nrow(tab) / 3)
  save_fig(p, "09k_tradeoff_sets", h = 1.2 + 5.6 * n_row)
}

plot_identification <- function(curve, tab, Lambda_rate) {
  # results of the greedy set for every eta
  d <- merge(curve[, c("eta", "set")], tab, by = "set")
  d <- d[order(d$eta), ]
  long <- function(v, lab, src) data.frame(eta = d$eta, value = d[[v]], measure = lab, source = src)
  meas <- c("missed passages per day", "share with the exact cell named", "share with the lane named, if detected",
            "RMSE of p if detected [km]")
  x <- rbind(long("missed_per_day", meas[1], "model"),
             long("P_correct_cell", meas[2], "model"),
             long("P_correct_lane_if_detected", meas[3], "model"),
             long("obs_correct_lane_if_detected", meas[3], "observed passages"),
             long("rmse_p_if_detected", meas[4], "model"),
             long("obs_rmse_p_if_detected", meas[4], "observed passages"))
  x$measure <- factor(x$measure, levels = meas)
  p <- ggplot(x, aes(eta, value, linetype = source, shape = source)) +
    geom_step(direction = "mid", linewidth = .5, colour = "grey20") + geom_point(size = 1.1, colour = "grey20") +
    scale_linetype_manual(NULL, values = c(model = "solid", `observed passages` = "22")) +
    scale_shape_manual(NULL, values = c(model = 16, `observed passages` = 1)) +
    scale_x_continuous("\u03b7", breaks = seq(0, 1, .25), expand = expansion(add = .03)) +
    scale_y_continuous(NULL) +
    facet_wrap(~measure, nrow = 2, scales = "free_y") +
    theme_report() + legend_below +
    theme(panel.spacing = unit(.35, "cm"), strip.background = element_blank(), strip.text = element_text(size = rel(.85)))
  save_fig(p, "09l_tradeoff_identification", h = 11)
}

make_plots <- function(curve, tab, sets_out, pts, front, swp, cons, H_L, Lambda_rate, bal) {
  plot_tradeoff(curve, tab, pts, front, swp, cons, H_L, bal)
  plot_sets(tab, sets_out)
  plot_identification(curve, tab, Lambda_rate)
}
