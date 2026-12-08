# Shared ggplot style for all figures (sourced by the plot files)
#
# Author: paolapolanco
# Input : settings of the running script (R_KM, OUTPUT, POINTS, ...)
# Output: helper functions for plotting

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
})

# text device that supports unicode
set_null_device(if (requireNamespace("ragg", quietly = TRUE)) "agg" else "png")

FIG_W   <- 16      # figure width [cm]
BASE_PT <- 9       # font size in pt

COL <- list(sensor = "#D62828", passage = "grey35", disc = "grey15", lane = "grey10",
            ratio = "#1F6FB2", missed = "#D62828", expected = "grey70",
            sigma = c("#F4A261", "#D62828", "#1D3557"))
REGION_COL <- c(`lane 1` = "#2A9D8F", `lane 2` = "#B5179E", rest = "#8D99AE")

theme_report <- function(base = BASE_PT) {
  theme_bw(base_size = base) +
    theme(panel.grid = element_blank(),
          panel.border = element_rect(colour = "grey20", fill = NA, linewidth = .4),
          axis.ticks = element_line(colour = "grey20", linewidth = .3),
          axis.text = element_text(colour = "grey15", size = rel(.9)),
          legend.title = element_text(size = rel(.9)),
          legend.text = element_text(size = rel(.85)),
          legend.key.height = unit(.75, "cm"), legend.key.width = unit(.22, "cm"),
          legend.background = element_blank(),
          legend.margin = margin(0, 0, 0, 2),
          strip.background = element_blank(),
          strip.text = element_text(hjust = 0, size = rel(.95), margin = margin(2, 0, 3, 0)),
          plot.margin = margin(3, 9, 3, 3))
}

# legend below the panel
legend_below <- theme(legend.position = "bottom", legend.key.width = unit(.6, "cm"),
                      legend.key.height = unit(.3, "cm"), legend.title = element_blank())

# colour bar below the panel
legend_bar_below <- list(
  theme(legend.position = "bottom", legend.key.width = unit(.9, "cm"), legend.key.height = unit(.2, "cm")),
  guides(colour = guide_colourbar(title.position = "top", title.hjust = .5),
         fill = guide_colourbar(title.position = "top", title.hjust = .5)))

# save <OUTPUT>/<name>.png
png_device <- function() if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else "png"

save_fig <- function(plot, name, h, w = FIG_W, out = OUTPUT) {
  ggsave(file.path(out, paste0(name, ".png")), plot, width = w, height = h, units = "cm",
         dpi = 300, bg = "white", device = png_device())
}

# several panels tagged (a), (b), ...
tag_space <- theme(plot.margin = margin(12, 9, 3, 3))
panels <- function(plots, nrow = 1, ncol = NULL, rel_widths = 1, rel_heights = 1, align = "hv") {
  plots <- lapply(plots, function(p) if (inherits(p, "ggplot")) p + tag_space else p)
  plot_grid(plotlist = plots, nrow = nrow, ncol = ncol, rel_widths = rel_widths, rel_heights = rel_heights,
            labels = sprintf("(%s)", letters[seq_along(plots)]), label_size = BASE_PT + 1,
            label_fontface = "plain", hjust = 0, vjust = 1.1, label_x = .005, align = align, axis = "tblr")
}

# line space Theta
scale_alpha_axis <- function() scale_x_continuous("\u03b1 [degrees]", breaks = seq(0, 180, 30))
scale_p_axis <- function(R) scale_y_continuous("p [km]", breaks = seq(-R, R, 5))
theta_coord <- function(R) coord_cartesian(xlim = c(0, 180), ylim = c(-R, R), expand = FALSE)

# cells of Theta as tiles
theta_tiles <- function(da, dp, grid = TRUE) {
  geom_tile(width = da, height = dp, colour = if (grid) alpha("white", .35) else NA, linewidth = .08)
}

# colour maps
fill_traffic <- function(name, log = FALSE, limits = NULL) {
  if (log) scale_fill_viridis_c(name, option = "mako", direction = -1, trans = "log10", limits = limits,
                                oob = scales::squish, breaks = 10^(-6:0),
                                labels = parse(text = paste0("10^", -6:0)))
  else scale_fill_viridis_c(name, option = "mako", direction = -1, limits = limits)
}
fill_detect <- function(name, limits = c(0, 1)) {
  scale_fill_viridis_c(name, option = "rocket", direction = -1, limits = limits, oob = scales::squish,
                       breaks = scales::breaks_pretty(5))
}
# colour map for lines
colour_detect <- function(name, limits = c(0, 1)) {
  scale_colour_viridis_c(name, option = "rocket", direction = -1, end = .88, limits = limits, oob = scales::squish,
                         breaks = seq(0, 1, .25))
}

# the two lanes as dashed boxes
lane_boxes <- function(R) data.frame(region = c("lane 1", "lane 2"),
                                     a0 = c(0, 30), a1 = c(30, 70), p0 = c(-R, 0), p1 = c(0, R))
lane_layers <- function(R, colour = COL$lane, labels = TRUE) {
  b <- lane_boxes(R)
  l <- list(geom_rect(data = b, aes(xmin = a0, xmax = a1, ymin = p0, ymax = p1), inherit.aes = FALSE,
                      fill = NA, colour = colour, linetype = "22", linewidth = .35))
  if (labels) l <- c(l, list(annotate("text", x = c(28.5, 31.5), y = c(-R + .9, R - .9), label = b$region,
                                      hjust = c(1, 0), size = BASE_PT * .3, colour = colour)))
  l
}

passage_points <- function(pts, size = .9) {
  geom_point(data = pts, aes(alpha_deg, p_km), inherit.aes = FALSE, shape = 21, size = size,
             fill = "white", colour = "black", stroke = .25)
}

# sensor footprint in Theta: p = x cos(alpha) + y sin(alpha)
sinusoid <- function(x, y, id = 1, n = 361) {
  a <- seq(0, 180, length.out = n)
  data.frame(id = id, alpha_deg = a, p_km = x * cos(a * pi / 180) + y * sin(a * pi / 180))
}

# sensors: red numbered discs
sensor_layers <- function(s, size = 3.2) {
  list(geom_point(data = s, aes(x, y), inherit.aes = FALSE, shape = 21, size = size,
                  fill = COL$sensor, colour = "white", stroke = .5),
       geom_text(data = s, aes(x, y, label = m), inherit.aes = FALSE, colour = "white",
                 size = BASE_PT * .26, fontface = "bold"))
}

sensor_table <- function(cand, A) data.frame(m = seq_along(A), x = cand$x[A], y = cand$y[A])

# numbered disc per sensor on its sinusoid
sinusoid_labels <- function(s, alpha_at) {
  data.frame(m = s$m, x = alpha_at[s$m],
             y = s$x * cos(alpha_at[s$m] * pi / 180) + s$y * sin(alpha_at[s$m] * pi / 180))
}

# the disc O in the plane
disc_df <- function(R, n = 361) { th <- seq(0, 2 * pi, length.out = n); data.frame(x = R * cos(th), y = R * sin(th)) }

disc_layers <- function(R) {
  list(geom_path(data = disc_df(R), aes(x, y), inherit.aes = FALSE, colour = COL$disc, linewidth = .45),
       coord_equal(xlim = c(-R, R) * 1.03, ylim = c(-R, R) * 1.03, expand = FALSE),
       scale_x_continuous("x [km]", breaks = seq(-R, R, 5)),
       scale_y_continuous("y [km]", breaks = seq(-R, R, 5)))
}

# segment of each line inside the disc
segments_in_disc <- function(alpha_deg, p_km, R) {
  a <- alpha_deg * pi / 180; t <- sqrt(pmax(R^2 - p_km^2, 0))
  data.frame(x0 = p_km * cos(a) + t * sin(a), y0 = p_km * sin(a) - t * cos(a),
             x1 = p_km * cos(a) - t * sin(a), y1 = p_km * sin(a) + t * cos(a))
}

# extend candidate values to the rim (drawing only)
pad_disc <- function(d, cols, h, R) {
  xs <- seq(-R - h, R + h, by = h)
  pad <- expand.grid(x = xs, y = xs); pad <- pad[pad$x^2 + pad$y^2 > R^2 + 1e-9, ]
  near <- sapply(seq_len(nrow(pad)), function(i) which.min((d$x - pad$x[i])^2 + (d$y - pad$y[i])^2))
  out <- cbind(pad, d[near, cols, drop = FALSE]); rownames(out) <- NULL
  rbind(d[, c("x", "y", cols)], out)
}

# white mask outside the disc
disc_mask <- function(R, pad = 2) {
  sq <- data.frame(x = c(-1, 1, 1, -1) * (R + pad), y = c(-1, -1, 1, 1) * (R + pad), sub = 1)
  ci <- disc_df(R); ci$sub <- 2
  geom_polygon(data = rbind(sq, ci), aes(x, y, subgroup = sub), inherit.aes = FALSE, fill = "white", colour = NA)
}

# axis and legend labels
LAB <- list(
  lambda   = expression("E[\u03bb(" * l[k] * ") | x]"),
  lambda2  = expression(atop("E[\u03bb(" * l[k] * ") | x]", "per deg km day")),
  pi       = expression("\u03c0"[k]),
  gamma    = expression("\u03b3"[C] * "(l, a)"),
  thinned  = expression(atop("E[\u03bb(" * l[k] * ") | x] \u00b7 " * bar("\u03c0")[C], "per deg km day")),
  single   = expression("F({a}) / \u039b"[rate]),
  curve    = expression("F(" * A[m] * ") / \u039b"[rate]),
  detected = "P(detected)"
)

fmt <- function(x, d = 2) formatC(x, format = "f", digits = d)

# legend of a ggplot as a grob
legend_of <- function(p) {
  g <- ggplotGrob(p)
  idx <- which(grepl("^guide-box", g$layout$name) & !vapply(g$grobs, inherits, logical(1), "zeroGrob"))
  g$grobs[[idx[1]]]
}

# colour bar for base-graphics plots
colour_bar_base <- function(pal, zlim, label) {
  par(mar = c(4, .3, 4, 2.6))
  image(1, seq(zlim[1], zlim[2], length.out = length(pal)), t(seq_along(pal)), col = pal,
        axes = FALSE, xlab = "", ylab = "")
  axis(4, las = 1, cex.axis = .85, tck = -.25, mgp = c(3, .4, 0)); box(lwd = .6)
  mtext(label, side = 4, line = 1.7, cex = .85)
}

# observed passages in Theta
read_passages <- function(file = POINTS) {
  f <- read.csv(file)
  f[abs(f$p_km) <= R_KM, ]
}
