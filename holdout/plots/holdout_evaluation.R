# Plots for holdout_evaluation.R (sourced by holdout_evaluation.R, not run on its own)
#
# Author: paolapolanco
# Input : results passed from holdout_evaluation.R to make_plots()
# Output: figures in the OUTPUT folder of holdout_evaluation.R

source("../plots/plot_style.R")

DAY_COL <- c("#9AA5B1", "#1F6FB2")

short_name <- function(x) {
  # short placement names for the axis
  out <- c("detection", "cell\ninformation", "lane\ninformation", sprintf("η = %g", ETA_KEY))
  out[match(x, PLACEMENTS)]
}

plot_comparison <- function(tab) {
  # the four observed measures for every placement, fit day against held-out day
  tab$place <- factor(short_name(tab$placement), levels = short_name(PLACEMENTS))
  tab$day <- factor(tab$day, levels = DAYS)
  one <- function(v, ylab, pct = FALSE) {
    d <- tab; d$y <- if (pct) 100 * d[[v]] else d[[v]]
    ggplot(d, aes(place, y, fill = day)) +
      geom_col(position = position_dodge(width = .75), width = .7) +
      geom_text(aes(label = sprintf(if (pct) "%.0f" else "%.2f", y)), position = position_dodge(width = .75),
                vjust = -.4, size = BASE_PT * .24, colour = "grey20") +
      scale_fill_manual(NULL, values = setNames(DAY_COL, DAYS)) +
      scale_y_continuous(ylab, limits = c(0, NA), expand = expansion(mult = c(0, .15))) +
      xlab(NULL) + theme_report() +
      theme(axis.text.x = element_text(size = rel(.8)), legend.position = "none")
  }
  p <- list(one("P_detected", "observed passages detected [%]", TRUE),
            one("P_detected_correct_lane", "detected with correct lane [%]", TRUE),
            one("rmse_p", "RMSE of p if detected [km]"),
            one("rmse_alpha", "RMSE of α if detected [degrees]"))
  leg <- get_legend(p[[1]] + theme(legend.position = "bottom", legend.key.width = unit(.5, "cm"),
                                   legend.key.height = unit(.3, "cm")))
  save_fig(plot_grid(panels(p, nrow = 2, ncol = 2), leg, ncol = 1, rel_heights = c(1, .07)),
           "10a_holdout_comparison", h = 13)
}

plot_days <- function(days, sets, cand) {
  # passages of both days in O with the detection and eta = ETA_KEY sensors, and both days together in Theta
  key <- c(NAMES[["det"]], lane_name(ETA_KEY))
  seg <- do.call(rbind, lapply(names(days), function(d)
    cbind(segments_in_disc(days[[d]]$alpha_deg, days[[d]]$p_km, R_KM), day = DAYS[[d]])))
  seg$day <- factor(seg$day, levels = DAYS)
  s <- do.call(rbind, lapply(key, function(nm) cbind(sensor_table(cand, sets[[nm]]), placement = gsub("\n", " ", short_name(nm)))))
  a <- ggplot() +
    geom_segment(data = seg, aes(x0, y0, xend = x1, yend = y1, colour = day), linewidth = .3) +
    scale_colour_manual(NULL, values = setNames(DAY_COL, DAYS)) +
    geom_point(data = s, aes(x, y, shape = placement), size = 2.6, fill = COL$sensor, colour = "white", stroke = .4) +
    scale_shape_manual(NULL, values = c(21, 24)) +
    facet_wrap(~day, ncol = 2) + disc_layers(R_KM) + theme_report() + legend_below
  pts <- do.call(rbind, lapply(names(days), function(d) data.frame(days[[d]][, c("alpha_deg", "p_km")], day = DAYS[[d]])))
  pts$day <- factor(pts$day, levels = DAYS)
  b <- ggplot(pts, aes(alpha_deg, p_km)) +
    geom_point(aes(fill = day, shape = day), size = 1.6, colour = "white", stroke = .25) +
    scale_fill_manual(NULL, values = setNames(DAY_COL, DAYS)) +
    scale_shape_manual(NULL, values = setNames(c(21, 24), DAYS)) +
    lane_layers(R_KM) +
    scale_alpha_axis() + scale_p_axis(R_KM) + theta_coord(R_KM) + theme_report() + legend_below
  save_fig(panels(list(a, b), nrow = 2, rel_heights = c(1.25, 1)), "10b_holdout_passages", h = 17)
}

plot_passages <- function(passages, days, sets, cand) {
  # passage by passage: offset error on 16 Sep for detection and eta = ETA_KEY, and paired errors on both days
  key <- c(NAMES[["det"]], lane_name(ETA_KEY))
  tp <- passages[passages$day == DAYS[["test"]] & passages$placement %in% key, ]
  seg <- cbind(segments_in_disc(days$test$alpha_deg, days$test$p_km, R_KM), passage = seq_len(nrow(days$test)))
  d <- merge(tp, seg, by = "passage")
  pct <- tapply(d$P_detected, d$placement, mean)[key]
  strip <- setNames(sprintf("%s, 16 Sep\nobserved detected %.1f %%", c("detection placement",
                            sprintf("lane information + detection, \u03b7 = %g", ETA_KEY)), 100 * pct), key)
  d$panel <- factor(strip[d$placement], levels = strip)
  rare <- d$P_detected < .05
  s <- do.call(rbind, lapply(key, function(nm) cbind(sensor_table(cand, sets[[nm]]), panel = strip[[nm]])))
  s$panel <- factor(s$panel, levels = strip)
  top <- ggplot() +
    geom_segment(data = d[rare, ], aes(x0, y0, xend = x1, yend = y1), colour = "grey70", linewidth = .25,
                 linetype = "22") +
    geom_segment(data = d[!rare, ], aes(x0, y0, xend = x1, yend = y1, colour = err_p), linewidth = .4) +
    scale_colour_viridis_c("offset error of the passage if detected [km]", option = "plasma", end = .88,
                           limits = c(0, 3), oob = scales::squish, breaks = 0:3, labels = c("0", "1", "2", "\u2265 3")) +
    sensor_layers(s, size = 3) +
    facet_wrap(~panel, ncol = 2) + disc_layers(R_KM) + theme_report() +
    theme(panel.spacing = unit(.5, "cm"), strip.text = element_text(size = rel(.8)),
          legend.position = "bottom", legend.key.width = unit(1.1, "cm"), legend.key.height = unit(.2, "cm")) +
    guides(colour = guide_colourbar(title.position = "top", title.hjust = .5))
  # paired errors: x = detection, y = eta = ETA_KEY, one point per passage
  pair <- function(v) {
    a <- passages[passages$placement == key[1], c("day", "passage", v)]
    b <- passages[passages$placement == key[2], c("day", "passage", v)]
    m <- merge(a, b, by = c("day", "passage"), suffixes = c("_det", "_eta"))
    m$day <- factor(m$day, levels = DAYS)
    lab <- do.call(rbind, lapply(DAYS, function(dd) {
      x <- m[m$day == dd, ]
      data.frame(day = dd, label = sprintf("%s: smaller for %d of %d", sub(" \\(.*", "", dd),
                                            sum(x[[paste0(v, "_eta")]] < x[[paste0(v, "_det")]]), nrow(x)))
    }))
    lim <- c(0, max(m[, paste0(v, c("_det", "_eta"))], na.rm = TRUE) * 1.05)
    unit_lab <- if (v == "err_p") "offset error [km]" else "direction error [degrees]"
    ggplot(m, aes(.data[[paste0(v, "_det")]], .data[[paste0(v, "_eta")]])) +
      geom_abline(slope = 1, intercept = 0, colour = "grey55", linetype = "22", linewidth = .35) +
      geom_point(aes(fill = day, shape = day), size = 1.7, colour = "white", stroke = .25) +
      annotate("text", x = lim[2] * .03, y = lim[2] * c(.96, .89), label = lab$label, hjust = 0, size = BASE_PT * .27,
               colour = DAY_COL) +
      scale_fill_manual(NULL, values = setNames(DAY_COL, DAYS)) +
      scale_shape_manual(NULL, values = setNames(c(21, 24), DAYS)) +
      coord_equal(xlim = lim, ylim = lim, expand = FALSE) +
      labs(x = paste(unit_lab, "\ndetection placement"),
           y = paste(unit_lab, sprintf("\n\u03b7 = %g placement", ETA_KEY))) +
      theme_report()
  }
  c1 <- pair("err_p"); c2 <- pair("err_alpha")
  leg <- get_legend(c1 + theme(legend.position = "bottom", legend.key.width = unit(.5, "cm")))
  no_leg <- theme(legend.position = "none")
  bottom <- plot_grid(c1 + no_leg + tag_space, c2 + no_leg + tag_space, nrow = 1, labels = c("(c)", "(d)"),
                      label_size = BASE_PT + 1, label_fontface = "plain", hjust = 0, vjust = 1.1, label_x = .005,
                      align = "hv", axis = "tblr")
  bottom <- plot_grid(bottom, leg, ncol = 1, rel_heights = c(1, .08))
  top <- plot_grid(top + tag_space, labels = "(a)", label_size = BASE_PT + 1, label_fontface = "plain",
                   hjust = 0, vjust = 1.1, label_x = .005) +
    draw_label("(b)", x = .515, y = .985, hjust = 0, vjust = 1, size = BASE_PT + 1)
  save_fig(plot_grid(top, bottom, ncol = 1, rel_heights = c(1.35, 1.1)), "10c_holdout_key_result", h = 20)
}

make_plots <- function(tab, days, sets, cand, passages) {
  plot_comparison(tab)
  plot_days(days, sets, cand)
  plot_passages(passages, days, sets, cand)
}
