# Plots for lane_placement.R (sourced by lane_placement.R, not run on its own)
#
# Author: paolapolanco
# Input : results passed from lane_placement.R to make_plots()
# Output: figures in the OUTPUT folder of lane_placement.R

source("plots/plot_style.R")

# names shown in the figures (the placement names used in the csv files are unchanged)
show_name <- function(x) {
  x <- sub("^information placement$", "cell-information placement", x)
  x <- sub("^lane information placement$", "lane-information placement", x)
  sub("^lane information \\+ detection, ", "weighted placement, ", x)
}

# placement colours
place_col <- function(placements) {
  lane <- setdiff(placements, c(NAMES[["det"]], NAMES[["info"]]))
  c(setNames(c(COL$ratio, COL$sensor), c(NAMES[["det"]], NAMES[["info"]])),
    setNames(colorRampPalette(c("#1B7F74", "#9ED3CB"))(max(length(lane), 2))[seq_along(lane)], lane))
}

plot_placements <- function(tab, sets_out, observed = FALSE) {
  # placements in O and in Theta
  # observed = FALSE: subtitles give missed passages per day (09m)
  # observed = TRUE : panel titles give only the placement name; the numbers are in the paper's table (09s)
  three <- c(NAMES[["det"]], NAMES[["info"]], NAMES[["lane"]])
  tab <- tab[match(three, tab$placement), ]
  f <- read_passages()
  cells <- read.csv(PROB_CSV)
  seg <- segments_in_disc(f$alpha_deg, f$p_km, R_KM)
  strip <- if (observed) {
    setNames(show_name(three), three)
  } else {
    setNames(sprintf("%s\nmissed %.1f per day, I(G; B) = %.3f", show_name(three), tab$missed_per_day, tab$I_lane), three)
  }
  s <- sets_out[sets_out$placement %in% three, ]
  s$panel <- factor(strip[s$placement], levels = strip)
  cols <- place_col(three)
  a <- ggplot() +
    geom_segment(data = seg, aes(x0, y0, xend = x1, yend = y1), colour = "grey75", linewidth = .25) +
    geom_point(data = s, aes(x_km, y_km, fill = placement), shape = 21, size = 3.2, colour = "white", stroke = .4) +
    geom_text(data = s, aes(x_km, y_km, label = m), colour = "white", size = BASE_PT * .24, fontface = "bold") +
    scale_fill_manual(values = cols, guide = "none") +
    facet_wrap(~panel, ncol = 3) +
    disc_layers(R_KM) + theme_report() +
    theme(panel.spacing = unit(.4, "cm"), strip.text = element_text(size = rel(.72)))
  # sinusoids with sensor numbers
  sin_df <- do.call(rbind, lapply(seq_len(nrow(s)), function(i)
    data.frame(sinusoid(s$x_km[i], s$y_km[i], paste(s$placement[i], s$m[i])), placement = s$placement[i],
               panel = s$panel[i])))
  num <- do.call(rbind, lapply(three, function(nm) {
    si <- s[s$placement == nm, ]
    d <- sinusoid_labels(data.frame(m = si$m, x = si$x_km, y = si$y_km), alpha_at = c(15, 52, 90, 128, 165))
    d$placement <- nm; d$panel <- si$panel[1]
    d
  }))
  b <- ggplot(cells, aes(alpha_deg, p_km)) +
    geom_tile(aes(fill = lambda_mean), width = D_ALPHA, height = D_P) +
    scale_fill_viridis_c(LAB$lambda, option = "mako", direction = -1) +
    lane_layers(R_KM, labels = FALSE) +
    passage_points(f, size = .5) +
    geom_path(data = sin_df, aes(alpha_deg, p_km, group = id), inherit.aes = FALSE, colour = "white", linewidth = .9) +
    geom_path(data = sin_df, aes(alpha_deg, p_km, group = id, colour = placement), inherit.aes = FALSE,
              linewidth = .45) +
    geom_point(data = num, aes(x, y, colour = placement), inherit.aes = FALSE, shape = 16, size = 2.6) +
    geom_text(data = num, aes(x, y, label = m), inherit.aes = FALSE, colour = "white", size = BASE_PT * .2,
              fontface = "bold") +
    scale_colour_manual(values = cols, guide = "none") +
    facet_wrap(~panel, ncol = 3) +
    scale_x_continuous("α [degrees]", breaks = seq(0, 180, 60)) + scale_p_axis(R_KM) + theta_coord(R_KM) +
    theme_report() +
    theme(panel.spacing = unit(.4, "cm"), strip.text = element_blank(), strip.background = element_blank(),
          legend.position = "bottom", legend.key.width = unit(.9, "cm"), legend.key.height = unit(.2, "cm")) +
    guides(fill = guide_colourbar(title.position = "top", title.hjust = .5))
  out <- plot_grid(a + tag_space, b + tag_space, ncol = 1, rel_heights = c(1, 1), align = "v", axis = "lr",
                   labels = c("(a)", "(b)"), label_size = BASE_PT + 1, label_fontface = "plain",
                   hjust = 0, vjust = 1.1, label_x = .005)
  save_fig(out, if (observed) "09s_lane_placements_observed" else "09m_lane_placements", h = 14)
}

plot_comparison <- function(tab, by_lane) {
  # lane/cell information, missed passages and errors per placement
  three <- c(NAMES[["det"]], NAMES[["info"]], NAMES[["lane"]])
  tab <- tab[match(three, tab$placement), ]
  by_lane <- by_lane[by_lane$placement %in% three, ]
  lev <- tab$placement
  cols <- place_col(lev)
  short <- setNames(sub("lane information \\+ detection, ", "lane +\ndetection\n", sub(" placement", "", lev)), lev)
  short[] <- sub("^lane information$", "lane\ninformation", short)
  x_axis <- scale_x_discrete(NULL, labels = short)
  info <- rbind(data.frame(placement = lev, part = "lane, I(G; B)", value = tab$I_lane),
                data.frame(placement = lev, part = "within lane, I(L; B | G)", value = tab$I_within_lane))
  info$placement <- factor(info$placement, levels = lev)
  info$part <- factor(info$part, levels = c("within lane, I(L; B | G)", "lane, I(G; B)"))
  a <- ggplot(info, aes(placement, value, fill = part)) +
    geom_col(width = .65, colour = "white", linewidth = .2) +
    scale_fill_manual(NULL, values = c("grey75", "grey30")) +
    scale_y_continuous("information [nats]", expand = expansion(mult = c(0, .05))) +
    x_axis + theme_report() + legend_below +
    theme(axis.text.x = element_text(size = rel(.75)))
  m <- data.frame(placement = factor(lev, levels = lev), value = tab$missed_per_day)
  b <- ggplot(m, aes(placement, value, fill = placement)) +
    geom_col(width = .65) + geom_text(aes(label = sprintf("%.1f", value)), vjust = -.4, size = BASE_PT * .3) +
    scale_fill_manual(values = cols, guide = "none") +
    scale_y_continuous("missed passages per day", expand = expansion(mult = c(0, .12))) +
    x_axis + theme_report() + theme(axis.text.x = element_text(size = rel(.75)))
  d <- by_lane
  d$placement <- factor(d$placement, levels = lev)
  d$lane <- factor(d$lane, levels = c("lane 1", "lane 2", "all"))
  per_lane <- function(v, lab) {
    ggplot(d, aes(lane, .data[[v]], fill = placement)) +
      geom_col(position = position_dodge(width = .8), width = .75) +
      scale_fill_manual(NULL, values = cols) +
      scale_x_discrete(NULL) + scale_y_continuous(lab, expand = expansion(mult = c(0, .05))) +
      theme_report() + theme(legend.position = "none")
  }
  c <- per_lane("rmse_p", "RMSE of p if detected [km]")
  e <- per_lane("correct_lane", "correct lane if detected")
  leg <- legend_of(per_lane("rmse_p", "") + legend_below + guides(fill = guide_legend(nrow = 1)))
  top <- panels(list(a, b), rel_widths = c(1.15, 1))
  bottom <- plot_grid(c + tag_space, e + tag_space, nrow = 1, labels = c("(c)", "(d)"), label_size = BASE_PT + 1,
                      label_fontface = "plain", hjust = 0, vjust = 1.1, label_x = .005, align = "hv", axis = "tblr")
  save_fig(plot_grid(top, bottom, leg, ncol = 1, rel_heights = c(1, .9, .16)), "09n_lane_comparison", h = 17)
}

plot_tradeoff <- function(tab) {
  # lane placements for every eta
  lane <- tab[!is.na(tab$eta), ]
  run <- rle(paste(round(lane$V, 8), round(lane$I, 8)))
  last <- cumsum(run$lengths); first <- last - run$lengths + 1
  pts <- lane[first, ]
  pts$label <- ifelse(first == last, sprintf("\u03b7 = %g", lane$eta[first]),
                      sprintf("\u03b7 = %g\u2013%g", lane$eta[first], lane$eta[last]))
  # label position
  dy <- .04 * diff(range(pts$I_lane))
  pts$hj <- sapply(seq_len(nrow(pts)), function(i) {
    dx <- pts$missed_per_day - pts$missed_per_day[i]
    if (any(dx > 0 & dx < 1.5 & abs(pts$I_lane - pts$I_lane[i]) < dy)) 1.15 else -.15
  })
  ref <- tab[tab$placement %in% c(NAMES[["det"]], NAMES[["info"]]), ]
  ref$label <- sub(" placement", "", ref$placement)
  cols <- setNames(c(COL$ratio, COL$sensor), c(NAMES[["det"]], NAMES[["info"]]))
  one <- function(v, lab, labels = FALSE) {
    p <- ggplot(mapping = aes(missed_per_day, .data[[v]])) +
      geom_point(data = pts, aes(fill = eta), shape = 21, colour = "white", size = 2.4, stroke = .3) +
      geom_point(data = ref, aes(colour = placement), size = 2.6, shape = 17) +
      scale_fill_gradient("\u03b7", low = "#1B7F74", high = "#9ED3CB", limits = c(0, 1)) +
      scale_colour_manual(NULL, values = cols) +
      scale_x_continuous("missed passages per day", expand = expansion(mult = c(.22, .3))) +
      scale_y_continuous(lab, expand = expansion(mult = .08)) +
      theme_report()
    if (labels) p <- p +
      geom_text(data = pts, aes(label = label, hjust = hj), colour = "grey25", size = BASE_PT * .24) +
      geom_text(data = ref, aes(label = label, colour = placement), hjust = 1.15, size = BASE_PT * .26)
    p
  }
  a <- one("I_lane", "lane information I(G; B) [nats]", labels = TRUE)
  b <- one("obs_rmse_p_if_detected", "RMSE of p if detected [km]")
  c <- one("obs_rmse_alpha_if_detected", "RMSE of \u03b1 if detected [degrees]")
  leg <- legend_of(b + legend_below + theme(legend.key.width = unit(1.2, "cm"), legend.key.height = unit(.3, "cm"),
                                             legend.title = element_text(size = rel(.9))) +
                   guides(fill = guide_colourbar(title.position = "top", title.hjust = .5)))
  no_leg <- theme(legend.position = "none")
  save_fig(plot_grid(panels(list(a + no_leg, b + no_leg, c + no_leg), nrow = 3), leg, ncol = 1,
                     rel_heights = c(1, .075)), "09o_lane_tradeoff", h = 23)
}

plot_key_result <- function(tab, sets_out, passages, x_mode = "missed") {
  # main result: detection vs lane placement
  # x_mode = "missed"  : x-axis is missed passages per day (09p)
  # x_mode = "pdet"    : x-axis is the detection probability P(det) of the model (09q)
  # x_mode = "observed": x-axis is the share of the observed passages that are detected (09r)
  tab$P_det_pct <- 100 * tab$V
  tab$obs_det_pct <- 100 * tab$obs_P_detected
  x_var <- c(missed = "missed_per_day", pdet = "P_det_pct", observed = "obs_det_pct")[[x_mode]]
  x_lab <- c(missed = "missed passages per day", pdet = "detection probability P(det) [%]",
             observed = "observed passages detected [%]")[[x_mode]]
  key <- c(NAMES[["det"]], lane_name(ETA_KEY))
  f <- read_passages()
  seg <- cbind(segments_in_disc(f$alpha_deg, f$p_km, R_KM), passage = seq_len(nrow(f)))
  k <- tab[match(key, tab$placement), ]
  strip_fmt <- c(missed = "%s\nmissed %.1f per day, RMSE of p %.2f km",
                 pdet = "%s\nP(det) = %.1f %%, RMSE of p %.2f km",
                 observed = "%s")[[x_mode]]
  key_names <- c("detection placement", sprintf("weighted placement, \u03b7 = %g", ETA_KEY))
  strip <- setNames(if (x_mode == "observed") key_names
                    else sprintf(strip_fmt, key_names, k[[x_var]], k$obs_rmse_p_if_detected), key)
  d <- merge(passages[passages$placement %in% key, ], seg, by = "passage")
  d$panel <- factor(strip[d$placement], levels = strip)
  rare <- d$P_detected < .05
  s <- sets_out[sets_out$placement %in% key, ]
  s$panel <- factor(strip[s$placement], levels = strip)
  top <- ggplot() +
    geom_segment(data = d[rare, ], aes(x0, y0, xend = x1, yend = y1), colour = "grey70", linewidth = .25,
                 linetype = "22") +
    geom_segment(data = d[!rare, ], aes(x0, y0, xend = x1, yend = y1, colour = err_p), linewidth = .4) +
    scale_colour_viridis_c("offset error of the passage if detected [km]", option = "plasma", end = .88,
                           limits = c(0, 3), oob = scales::squish, breaks = 0:3, labels = c("0", "1", "2", "\u2265 3")) +
    geom_point(data = s, aes(x_km, y_km), shape = 21, size = 3.2, fill = COL$sensor, colour = "white", stroke = .4) +
    geom_text(data = s, aes(x_km, y_km, label = m), colour = "white", size = BASE_PT * .24, fontface = "bold") +
    facet_wrap(~panel, ncol = 2) +
    disc_layers(R_KM) + theme_report() +
    theme(panel.spacing = unit(.5, "cm"), strip.text = element_text(size = rel(.8)),
          legend.position = "bottom", legend.key.width = unit(1.1, "cm"), legend.key.height = unit(.2, "cm")) +
    guides(colour = guide_colourbar(title.position = "top", title.hjust = .5))
  # trade-off over eta
  lane <- tab[!is.na(tab$eta), ]
  ref <- tab[tab$placement %in% c(NAMES[["det"]], NAMES[["info"]]), ]
  lab <- lane[lane$eta %in% c(0, ETA_KEY, 0.5), ]
  lab$label <- sprintf("\u03b7 = %g", lab$eta)
  cols <- setNames(c(COL$ratio, COL$sensor), c(NAMES[["det"]], NAMES[["info"]]))
  one <- function(v, ylab) {
    ggplot(mapping = aes(.data[[x_var]], .data[[v]])) +
      geom_point(data = lane, aes(fill = eta), shape = 21, colour = "white", size = 2.4, stroke = .3) +
      geom_point(data = ref, aes(colour = placement), shape = 17, size = 2.6) +
      geom_text(data = lab, aes(label = label), hjust = -.25, vjust = -.5, size = BASE_PT * .25, colour = "grey25") +
      scale_fill_gradient("weighted placement, \u03b7", low = "#1B7F74", high = "#9ED3CB", limits = c(0, 1),
                          breaks = c(0, .5, 1)) +
      scale_colour_manual(NULL, values = cols, labels = show_name) +
      scale_x_continuous(x_lab, expand = expansion(mult = c(.08, .2))) +
      scale_y_continuous(ylab, limits = c(0, NA), expand = expansion(mult = c(0, .12))) +
      theme_report()
  }
  c <- one("obs_rmse_p_if_detected", "RMSE of p if detected [km]")
  e <- one("obs_rmse_alpha_if_detected", "RMSE of \u03b1 if detected [degrees]")
  leg <- legend_of(c + theme(legend.position = "bottom", legend.key.width = unit(.9, "cm"),
                             legend.key.height = unit(.2, "cm")) +
                   guides(fill = guide_colourbar(title.position = "top", title.hjust = .5, order = 1),
                          colour = guide_legend(override.aes = list(shape = 17, size = 2.6), order = 2)))
  no_leg <- theme(legend.position = "none")
  bottom <- plot_grid(c + no_leg + tag_space, e + no_leg + tag_space, nrow = 1, labels = c("(c)", "(d)"),
                      label_size = BASE_PT + 1, label_fontface = "plain", hjust = 0, vjust = 1.1, label_x = .005,
                      align = "hv", axis = "tblr")
  bottom <- plot_grid(bottom, leg, ncol = 1, rel_heights = c(1, .19))
  top <- plot_grid(top + tag_space, labels = "(a)", label_size = BASE_PT + 1, label_fontface = "plain",
                   hjust = 0, vjust = 1.1, label_x = .005) +
    draw_label("(b)", x = .515, y = .985, hjust = 0, vjust = 1, size = BASE_PT + 1)
  name <- c(missed = "09p_lane_key_result", pdet = "09q_lane_key_result_pdet",
            observed = "09r_lane_key_result_observed")[[x_mode]]
  save_fig(plot_grid(top, bottom, ncol = 1, rel_heights = c(1.4, 1.1)), name, h = 19)
}

make_plots <- function(tab, by_lane, sets_out, shown, passages) {
  plot_placements(tab[tab$placement %in% shown, ], sets_out[sets_out$placement %in% shown, ])
  plot_placements(tab[tab$placement %in% shown, ], sets_out[sets_out$placement %in% shown, ], observed = TRUE)
  plot_comparison(tab[tab$placement %in% shown, ], by_lane[by_lane$placement %in% shown, ])
  plot_tradeoff(tab)
  plot_key_result(tab, sets_out, passages)
  plot_key_result(tab, sets_out, passages, x_mode = "pdet")
  plot_key_result(tab, sets_out, passages, x_mode = "observed")
}
