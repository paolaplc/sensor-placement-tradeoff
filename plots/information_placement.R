# Plots for information_placement.R (sourced by information_placement.R, not run on its own)
#
# Author: paolapolanco
# Input : results passed from information_placement.R to make_plots()
# Output: figures in the OUTPUT folder of information_placement.R

source("plots/plot_style.R")

# colours of the two placements
placement_col <- function() setNames(c(COL$sensor, COL$ratio), NAMES)

# numbered discs
placement_layers <- function(s, size = 3, guide = "legend") {
  list(geom_point(data = s, aes(x, y, fill = placement), inherit.aes = FALSE, shape = 21, size = size,
                  colour = "white", stroke = .5),
       geom_text(data = s, aes(x, y, label = m), inherit.aes = FALSE, colour = "white",
                 size = BASE_PT * .26, fontface = "bold"),
       scale_fill_manual(NULL, values = placement_col(), guide = guide))
}

placement_table <- function(cand, A_info, A_det) {
  s <- rbind(data.frame(placement = names(placement_col())[1], sensor_table(cand, A_info)),
             data.frame(placement = names(placement_col())[2], sensor_table(cand, A_det)))
  s$placement <- factor(s$placement, levels = names(placement_col()))
  s
}

plot_single_information <- function(cand, I1, f) {
  # information of one sensor at every candidate
  d <- data.frame(cand[, c("x", "y")], I = I1)
  best <- d[which.max(d$I), ]
  dp <- pad_disc(d, "I", H_KM, R_KM)
  seg <- segments_in_disc(f$alpha_deg, f$p_km, R_KM)
  p <- ggplot(dp, aes(x, y)) +
    geom_raster(aes(fill = I), interpolate = TRUE) +
    geom_contour(data = d, aes(z = I), colour = "white", linewidth = .2, alpha = .6, bins = 8) +
    disc_mask(R_KM) +
    geom_segment(data = seg, aes(x0, y0, xend = x1, yend = y1), inherit.aes = FALSE,
                 colour = "grey30", alpha = .25, linewidth = .2) +
    sensor_layers(data.frame(m = 1, x = best$x, y = best$y)) +
    annotate("label", best$x + .7, best$y, label = sprintf("(%g, %g) km\nI = %.3f nats", best$x, best$y, best$I),
             hjust = 0, size = BASE_PT * .3, lineheight = .9, fill = alpha("white", .9)) +
    scale_fill_viridis_c(expression("I(L; " * B[j] * ") [nats]"), option = "rocket", direction = -1,
                         limits = c(0, NA)) +
    disc_layers(R_KM) + theme_report()
  save_fig(p, "09a_single_sensor_information", w = 10, h = 8.2)
}

plot_placements <- function(cells, cand, A_info, A_det, f) {
  # placements in O and their sinusoids in Theta
  s <- placement_table(cand, A_info, A_det)
  seg <- segments_in_disc(f$alpha_deg, f$p_km, R_KM)
  a <- ggplot() +
    geom_segment(data = seg, aes(x0, y0, xend = x1, yend = y1), colour = "grey70", linewidth = .25) +
    placement_layers(s, guide = "none") +
    facet_wrap(~placement, nrow = 1) +
    disc_layers(R_KM) + theme_report() + theme(panel.spacing = unit(.5, "cm"))
  sin_df <- do.call(rbind, lapply(seq_len(nrow(s)), function(i)
    data.frame(sinusoid(s$x[i], s$y[i], i), placement = s$placement[i])))
  b <- ggplot(cells, aes(alpha_deg, p_km)) +
    geom_tile(aes(fill = lambda_mean), width = D_ALPHA, height = D_P) +
    scale_fill_viridis_c(LAB$lambda, option = "mako", direction = -1) +
    geom_path(data = sin_df, aes(alpha_deg, p_km, group = id, colour = placement, linetype = placement),
              inherit.aes = FALSE, linewidth = .45) +
    scale_colour_manual(NULL, values = placement_col()) +
    scale_linetype_manual(NULL, values = setNames(c("solid", "22"), names(placement_col()))) +
    passage_points(f, size = .7) + lane_layers(R_KM, labels = FALSE) +
    scale_alpha_axis() + scale_p_axis(R_KM) + theta_coord(R_KM) + theme_report() +
    theme(legend.position = "bottom", legend.box = "horizontal", legend.key.width = unit(.9, "cm"),
          legend.key.height = unit(.25, "cm")) +
    guides(fill = guide_colourbar(title.position = "top", title.hjust = .5, order = 2),
           colour = guide_legend(order = 1, nrow = 2), linetype = guide_legend(order = 1, nrow = 2))
  top <- plot_grid(a + tag_space, labels = "(a)", label_size = BASE_PT + 1, label_fontface = "plain",
                   hjust = 0, vjust = 1.1, label_x = .005)
  bottom <- plot_grid(b + tag_space, labels = "(b)", label_size = BASE_PT + 1, label_fontface = "plain",
                      hjust = 0, vjust = 1.1, label_x = .005)
  save_fig(plot_grid(top, bottom, ncol = 1, rel_heights = c(1, 1.1)), "09b_placements", h = 16)
}

plot_curves <- function(curves) {
  # information and P(detected) after m sensors
  d <- rbind(data.frame(placement = unique(curves$placement), m = 0, I_over_H = 0, P_detected = 0),
             curves[, c("placement", "m", "I_over_H", "P_detected")])
  d$placement <- factor(d$placement, levels = names(placement_col()))
  one <- function(y, lab) {
    last <- d[d$m == max(d$m), ]
    ggplot(d, aes(m, .data[[y]], colour = placement)) +
      geom_line(linewidth = .7) + geom_point(size = 1.5) +
      geom_text(data = last, aes(label = fmt(.data[[y]], 3), vjust = ifelse(.data[[y]] == max(.data[[y]]), -.2, 1.2)),
                hjust = -.3, size = BASE_PT * .3, show.legend = FALSE) +
      scale_colour_manual(NULL, values = placement_col()) +
      scale_x_continuous("number of sensors m", breaks = 0:max(d$m), expand = expansion(add = c(.15, .9))) +
      scale_y_continuous(lab, limits = c(0, NA), expand = expansion(mult = c(0, .08))) +
      theme_report() + legend_below
  }
  a <- one("I_over_H", expression("I(L; " * B[A[m]] * ") / H(L)"))
  b <- one("P_detected", "P(detected)")
  leg <- legend_of(a)
  top <- panels(list(a + theme(legend.position = "none"), b + theme(legend.position = "none")))
  save_fig(plot_grid(top, leg, ncol = 1, rel_heights = c(1, .1)), "09c_greedy_curves", h = 6.5)
}

plot_sensitivity <- function(sens, sets, f) {
  # sensitivity to sigma_l
  lev <- sprintf("%g", sort(unique(sens$sigma_l)))
  d <- data.frame(s = factor(sprintf("%g", sens$sigma_l), levels = lev),
                  placement = factor(sens$placement, levels = names(placement_col())),
                  I_over_H = sens$I_over_H, P_detected = sens$P_detected)
  one <- function(y, lab) {
    ggplot(d, aes(s, .data[[y]], colour = placement, group = placement)) +
      geom_line(linewidth = .7) + geom_point(size = 1.6) +
      geom_text(aes(label = fmt(.data[[y]], 3), vjust = ifelse(.data[[y]] == ave(.data[[y]], s, FUN = max), -.9, 1.8)),
                size = BASE_PT * .28, show.legend = FALSE) +
      scale_colour_manual(NULL, values = placement_col()) +
      scale_x_discrete(expression("length scale " * "\u03c3"[l] * " [km"^2 * "]")) +
      scale_y_continuous(lab, limits = c(0, NA), expand = expansion(mult = c(0, .15))) +
      theme_report() + legend_below
  }
  a <- one("I_over_H", "I(L; B) / H(L)")
  b <- one("P_detected", "P(detected)")
  leg <- legend_of(a)
  top <- panels(list(a + theme(legend.position = "none"), b + theme(legend.position = "none")))
  seg <- segments_in_disc(f$alpha_deg, f$p_km, R_KM)
  sets$s <- factor(sprintf('"\u03c3"[l] * " = %g km"^2', sets$sigma_l),
                   levels = sprintf('"\u03c3"[l] * " = %g km"^2', as.numeric(lev)))
  sets$placement <- factor(sets$placement, levels = names(placement_col()))
  c3 <- ggplot() +
    geom_segment(data = seg, aes(x0, y0, xend = x1, yend = y1), colour = "grey75", linewidth = .2) +
    geom_point(data = sets, aes(x, y, fill = placement), shape = 21, size = 2.5, colour = "white", stroke = .4) +
    geom_text(data = sets, aes(x, y, label = m), colour = "white", size = BASE_PT * .24, fontface = "bold") +
    scale_fill_manual(values = placement_col(), guide = "none") +
    facet_grid(placement ~ s, labeller = labeller(s = label_parsed, placement = label_wrap_gen(14)), switch = "y") +
    disc_layers(R_KM) + theme_report() +
    theme(panel.spacing = unit(.3, "cm"), strip.placement = "outside", strip.text.y.left = element_text(angle = 90))
  bottom <- plot_grid(c3 + tag_space, labels = "(c)", label_size = BASE_PT + 1, label_fontface = "plain",
                      hjust = 0, vjust = 1.1, label_x = .005)
  save_fig(plot_grid(top, leg, bottom, ncol = 1, rel_heights = c(1, .1, 1.75)), "09d_sensitivity_sigma", h = 17)
}

plot_identification <- function(idf, cand, A_info, A_det) {
  # identification and offset error per cell
  s <- placement_table(cand, A_info, A_det)
  sin_df <- do.call(rbind, lapply(seq_len(nrow(s)), function(i)
    data.frame(sinusoid(s$x[i], s$y[i], i), placement = s$placement[i])))
  idf$placement <- factor(idf$placement, levels = names(placement_col()))
  idf$e_p_shown <- ifelse(idf$P_detected < .05, NA, idf$e_p_detected)
  one <- function(fill, scale) {
    ggplot(idf, aes(alpha_deg, p_km)) +
      geom_tile(aes(fill = .data[[fill]]), width = D_ALPHA, height = D_P) + scale +
      geom_path(data = sin_df, aes(alpha_deg, p_km, group = id), inherit.aes = FALSE,
                colour = "grey50", linetype = "22", linewidth = .3) +
      lane_layers(R_KM, labels = FALSE) +
      facet_wrap(~placement, nrow = 1) +
      scale_alpha_axis() + scale_p_axis(R_KM) + theta_coord(R_KM) + theme_report() +
      theme(panel.spacing = unit(.5, "cm"), legend.position = "bottom", legend.key.width = unit(1.2, "cm"),
            legend.key.height = unit(.25, "cm")) +
      guides(fill = guide_colourbar(title.position = "left", title.vjust = .9))
  }
  a <- one("ID", fill_detect(expression("ID"[k] * " = P(" * hat(L) * " = k | L = k)")))
  b <- one("e_p_shown", scale_fill_viridis_c(expression(e[p] * "(k) if detected [km]"), option = "viridis",
                                             limits = c(0, NA), na.value = "grey85"))
  top <- plot_grid(a + tag_space, labels = "(a)", label_size = BASE_PT + 1, label_fontface = "plain",
                   hjust = 0, vjust = 1.1, label_x = .005)
  bottom <- plot_grid(b + tag_space, labels = "(b)", label_size = BASE_PT + 1, label_fontface = "plain",
                      hjust = 0, vjust = 1.1, label_x = .005)
  save_fig(plot_grid(top, bottom, ncol = 1), "09e_identification", h = 14)
}

plot_reconstruction <- function(rec_ex, post_ex, sen_ex) {
  # example passages reconstructed from the sensor answers
  ex_lab <- c(`lane 1` = "a lane 1 passage", `lane 2` = "a lane 2 passage", rest = "a passage outside the lanes")
  lev_p <- names(placement_col())
  lev_e <- unname(ex_lab[unique(rec_ex$region)])
  fix <- function(d) {
    d$example <- factor(ex_lab[rec_ex$region[match(d$passage_id, rec_ex$passage_id)]], levels = lev_e)
    d$placement <- factor(d$placement, levels = lev_p)
    d
  }
  fan <- do.call(rbind, lapply(split(post_ex, list(post_ex$placement, post_ex$passage_id), drop = TRUE), function(d) {
    d <- d[order(-d$w), ]; d <- d[seq_len(which(cumsum(d$w) >= .9)[1]), ]
    data.frame(segments_in_disc(d$alpha_deg, d$p_km, R_KM), w = d$w / max(d$w),
               placement = d$placement[1], passage_id = d$passage_id[1])
  }))
  line_of <- function(a, p) data.frame(segments_in_disc(a, p, R_KM), placement = rec_ex$placement,
                                       passage_id = rec_ex$passage_id)
  tru <- line_of(rec_ex$alpha_true, rec_ex$p_true)
  est <- line_of(rec_ex$alpha_hat, rec_ex$p_hat)
  txt <- data.frame(placement = rec_ex$placement, passage_id = rec_ex$passage_id, label = sprintf(
    "detected by: %s   (P = %.2f)\ntrue:       α = %.1f°, p = %.1f km\nestimate: α = %.1f°, p = %.1f km",
    rec_ex$detected_by, rec_ex$P_pattern, rec_ex$alpha_true, rec_ex$p_true, rec_ex$alpha_hat, rec_ex$p_hat))
  fan <- fix(fan); tru <- fix(tru); est <- fix(est); txt <- fix(txt); sen <- fix(sen_ex)
  sen$fill <- ifelse(sen$detected, as.character(sen$placement), "none")
  sen$text <- ifelse(sen$detected, "white", as.character(sen$placement))
  p <- ggplot() +
    geom_segment(data = fan, aes(x0, y0, xend = x1, yend = y1, colour = placement, alpha = w), linewidth = .5) +
    scale_alpha(range = c(.06, .8), guide = "none") +
    geom_segment(data = est, aes(x0, y0, xend = x1, yend = y1, colour = placement), linewidth = .9, linetype = "22") +
    geom_segment(data = tru, aes(x0, y0, xend = x1, yend = y1), colour = "black", linewidth = .7) +
    geom_point(data = sen, aes(x, y, colour = placement, fill = fill), shape = 21, size = 3, stroke = .7) +
    geom_text(data = sen, aes(x, y, label = m, colour = text), size = BASE_PT * .24, fontface = "bold") +
    geom_text(data = txt, aes(x = -10, y = -11.2, label = label), hjust = 0, vjust = 1, size = BASE_PT * .26,
              lineheight = .95) +
    geom_path(data = disc_df(R_KM), aes(x, y), colour = COL$disc, linewidth = .45) +
    scale_colour_manual(values = c(placement_col(), white = "white"), guide = "none") +
    scale_fill_manual(values = c(placement_col(), none = "white"), guide = "none") +
    facet_grid(placement ~ example, labeller = labeller(placement = label_wrap_gen(14)), switch = "y") +
    coord_equal(xlim = c(-10.5, 10.5), ylim = c(-15.3, 10.5), expand = FALSE) +
    scale_x_continuous("x [km]", breaks = seq(-R_KM, R_KM, 5)) +
    scale_y_continuous("y [km]", breaks = seq(-R_KM, R_KM, 5)) +
    theme_report() + theme(panel.spacing = unit(.3, "cm"), strip.placement = "outside",
                           strip.text.y.left = element_text(angle = 90))
  save_fig(p, "09f_reconstruction_examples", h = 12.5)
}

plot_detection_matrices <- function(gam_ex, f) {
  # detection matrix columns of the sensors
  gam_ex$placement <- factor(gam_ex$placement, levels = names(placement_col()))
  gam_ex$m <- factor(sprintf("sensor %d", gam_ex$m))
  lab <- unique(gam_ex[, c("placement", "m", "sensor")])
  lab$label <- sub("^sensor [0-9]+ at ", "", lab$sensor)
  p <- ggplot(gam_ex, aes(alpha_deg, p_km)) +
    geom_tile(aes(fill = Gamma), width = D_ALPHA, height = D_P) +
    fill_detect(expression("detection matrix  P(" * B[j] * " = 1 | L = k)")) +
    passage_points(f, size = .35) + lane_layers(R_KM, labels = FALSE) +
    geom_label(data = lab, aes(x = 177, y = 8.3, label = label), inherit.aes = FALSE, hjust = 1,
               size = BASE_PT * .26, label.size = 0, fill = alpha("white", .85), label.padding = unit(.08, "cm")) +
    facet_grid(m ~ placement, switch = "y") +
    scale_alpha_axis() + scale_y_continuous("p [km]", breaks = c(-R_KM, 0, R_KM)) + theta_coord(R_KM) +
    theme_report() +
    theme(panel.spacing.x = unit(.6, "cm"), panel.spacing.y = unit(.25, "cm"), strip.placement = "outside", legend.position = "bottom",
          legend.key.width = unit(1.2, "cm"), legend.key.height = unit(.25, "cm")) +
    guides(fill = guide_colourbar(title.position = "left", title.vjust = .9))
  save_fig(p, "09g_detection_matrices", h = 17)
}

make_plots <- function(cells, cand, I1, A_info, A_det, curves, sens, sens_sets, idf, rec_ex, post_ex, sen_ex, gam_ex) {
  f <- read_passages()
  plot_single_information(cand, I1, f)
  plot_placements(cells, cand, A_info, A_det, f)
  plot_curves(curves)
  plot_sensitivity(sens, sens_sets, f)
  plot_identification(idf, cand, A_info, A_det)
  plot_reconstruction(rec_ex, post_ex, sen_ex)
  plot_detection_matrices(gam_ex, f)
}
