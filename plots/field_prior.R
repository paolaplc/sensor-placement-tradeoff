# Plots for field_prior.R (sourced by field_prior.R, not run on its own)
#
# Author: paolapolanco
# Input : results passed from field_prior.R to make_plots()
# Output: figures in the OUTPUT folder of field_prior.R

source("plots/plot_style.R")

BAYES_COL <- c(prior = "#8D99AE", likelihood = "#1F6FB2", posterior = "#D62828")
BAYES_LTY <- c(prior = "22", likelihood = "solid", posterior = "solid")
PRIOR_COL <- c("black", "#F4A261", "#E76F51", "#2A9D8F", "#1F6FB2", "#B5179E", "#8D99AE")

# facet labels
PAR_LAB <- c(beta = '"\u03b2  (range, model units)"', sigma = '"\u03c3"[u]~"(sd of the field)"')

prior_colours <- function() setNames(PRIOR_COL[seq_len(nrow(PRIORS))], PRIORS$name)

long_bayes <- function(curves) {
  # prior, likelihood, posterior in long form
  key <- paste(curves$name, curves$parameter)
  top <- tapply(pmax(curves$likelihood, curves$posterior, na.rm = TRUE), key, max, na.rm = TRUE) * 1.15
  d <- rbind(data.frame(curves[, c("name", "parameter", "x")], curve = "prior", y = curves$prior),
             data.frame(curves[, c("name", "parameter", "x")], curve = "likelihood", y = curves$likelihood),
             data.frame(curves[, c("name", "parameter", "x")], curve = "posterior", y = curves$posterior))
  k <- paste(d$name, d$parameter)
  d$y[d$y > top[k]] <- NA
  d$curve <- factor(d$curve, levels = names(BAYES_COL))
  d$name <- factor(d$name, levels = PRIORS$name)
  d$parameter <- factor(PAR_LAB[d$parameter], levels = PAR_LAB)
  d
}

bayes_layers <- function(xlab = NULL) {
  list(geom_line(aes(colour = curve, linetype = curve), linewidth = .55, na.rm = TRUE),
       scale_colour_manual(NULL, values = BAYES_COL),
       scale_linetype_manual(NULL, values = BAYES_LTY),
       scale_x_continuous(xlab, limits = c(0, NA), expand = expansion(mult = c(0, .02))),
       scale_y_continuous("density", limits = c(0, NA), expand = expansion(mult = c(0, .03))),
       theme_report(), legend_below)
}

plot_bayes_reference <- function(curves) {
  # prior, likelihood and posterior for the current prior
  d <- long_bayes(curves[curves$name == REFERENCE, ])
  p <- ggplot(d, aes(x, y)) + bayes_layers() +
    facet_wrap(~ parameter, scales = "free", labeller = label_parsed)
  save_fig(p, "fp1_prior_likelihood_posterior_current", h = 6.5)
}

plot_bayes_all <- function(curves) {
  # the same for every prior
  d <- long_bayes(curves)
  d$row <- factor(d$name, levels = PRIORS$name)
  p <- ggplot(d, aes(x, y)) + bayes_layers() +
    facet_grid(row ~ parameter, scales = "free", labeller = labeller(parameter = label_parsed)) +
    theme(strip.text.y = element_text(angle = 0, hjust = 0))
  save_fig(p, "fp2_prior_likelihood_posterior_all", h = 3 + 2.6 * nrow(PRIORS))
}

plot_prior_comparison <- function(priors_drawn, curves) {
  # priors, posteriors and likelihoods of all priors
  cols <- prior_colours()
  one <- function(d, par, y, ylab, xmax = NA) {
    d <- d[d$parameter == par & is.finite(d[[y]]), ]
    d$name <- factor(d$name, levels = PRIORS$name)
    xlab <- if (par == "beta") "\u03b2  [model units: 1 = 1 km = 10\u00b0]" else expression("\u03c3"[u])
    ggplot(d, aes(x, .data[[y]], colour = name)) + geom_line(linewidth = .5) +
      scale_colour_manual(NULL, values = cols) +
      scale_x_continuous(xlab, limits = c(0, xmax), expand = expansion(mult = c(0, .02))) +
      scale_y_continuous(ylab, expand = expansion(mult = c(0, .03))) +
      theme_report() + theme(legend.position = "none")
  }
  # priors (y-axis cut at 1.5)
  pa <- one(priors_drawn, "beta", "density", "prior density") + coord_cartesian(ylim = c(0, 1.5))
  pb <- one(priors_drawn, "sigma", "density", "prior density") + coord_cartesian(ylim = c(0, 1.5))
  xb <- max(curves$x[curves$parameter == "beta" & !is.na(curves$posterior)])
  xs <- max(curves$x[curves$parameter == "sigma" & !is.na(curves$posterior)])
  pc <- one(curves, "beta", "posterior", "posterior density", xb)
  pd <- one(curves, "sigma", "posterior", "posterior density", xs)
  pe <- one(curves, "beta", "likelihood", "likelihood (area 1)", xb)
  pf <- one(curves, "sigma", "likelihood", "likelihood (area 1)", xs)
  leg <- legend_of(pa + theme(legend.position = "bottom", legend.key.width = unit(.6, "cm")) +
                     guides(colour = guide_legend(nrow = 2)))
  body <- panels(list(pa, pb, pc, pd, pe, pf), nrow = 3)
  save_fig(plot_grid(body, leg, ncol = 1, rel_heights = c(1, .09)), "fp3_prior_comparison", h = 19)
}

plot_results <- function(summary_df) {
  # results per prior
  d <- summary_df
  d$name <- factor(d$name, levels = rev(PRIORS$name))
  ref <- d[d$name == REFERENCE, ]
  dot <- function(y, xlab) {
    ggplot(d, aes(.data[[y]], name, colour = name)) +
      geom_vline(xintercept = ref[[y]], linetype = "22", colour = "grey60", linewidth = .35) +
      geom_point(size = 2) +
      scale_colour_manual(values = prior_colours(), guide = "none") +
      scale_x_continuous(xlab) + scale_y_discrete(NULL) + theme_report()
  }
  a <- ggplot(d, aes(y = name, colour = name)) +
    geom_vline(xintercept = ref$beta_mean, linetype = "22", colour = "grey60", linewidth = .35) +
    geom_errorbarh(aes(xmin = beta_q025, xmax = beta_q975), height = .25, linewidth = .4) +
    geom_point(aes(x = beta_mean), size = 2) +
    scale_colour_manual(values = prior_colours(), guide = "none") +
    scale_x_continuous("\u03b2  (mean, 95% interval)") + scale_y_discrete(NULL) + theme_report()
  b <- ggplot(d, aes(y = name, colour = name)) +
    geom_vline(xintercept = ref$sigma_mean, linetype = "22", colour = "grey60", linewidth = .35) +
    geom_errorbarh(aes(xmin = sigma_q025, xmax = sigma_q975), height = .25, linewidth = .4) +
    geom_point(aes(x = sigma_mean), size = 2) +
    scale_colour_manual(values = prior_colours(), guide = "none") +
    scale_x_continuous(expression("\u03c3"[u] * "  (mean, 95% interval)")) + scale_y_discrete(NULL) +
    theme_report()
  lam <- dot("Lambda_bar", expression(bar("\u039b") * "  [passages per day]"))
  lane <- dot("P_lane1", "P(lane 1)")
  save_fig(panels(list(a, b, lam, lane), nrow = 2), "fp4_results_per_prior", h = 11)
}

plot_pi_ratio <- function(cells_all) {
  # log10 ratio of pi_k to the current prior
  d <- cells_all[cells_all$name != REFERENCE, ]
  d$name <- factor(d$name, levels = PRIORS$name[PRIORS$name != REFERENCE])
  lim <- max(abs(d$log10_ratio), na.rm = TRUE)
  p <- ggplot(d, aes(alpha_deg, p_km, fill = log10_ratio)) +
    theta_tiles(GRID_ALPHA, GRID_P, grid = FALSE) +
    scale_fill_distiller(expression(log[10] * "(" * "\u03c0"[k] * " / " * "\u03c0"[k]^current * ")"),
                         palette = "RdBu", direction = -1, limits = c(-lim, lim)) +
    lane_layers(R_KM, labels = FALSE) + passage_points(read_passages(), size = .5) +
    facet_wrap(~ name, ncol = 2) +
    scale_alpha_axis() + scale_p_axis(R_KM) + theta_coord(R_KM) + theme_report() + legend_bar_below
  save_fig(p, "fp5_pi_ratio_to_current", h = 4 + 4.2 * ceiling(nlevels(d$name) / 2))
}

plot_conjugate <- function(conj, n) {
  # conjugate Gamma-Poisson: prior, likelihood and posterior
  d <- rbind(data.frame(conj[, c("name", "x")], curve = "prior", y = conj$prior),
             data.frame(conj[, c("name", "x")], curve = "likelihood", y = conj$likelihood),
             data.frame(conj[, c("name", "x")], curve = "posterior", y = conj$posterior))
  d$curve <- factor(d$curve, levels = names(BAYES_COL))
  d$name <- factor(d$name, levels = CONJUGATE$name)
  p <- ggplot(d, aes(x, y)) + bayes_layers(expression("\u039b  [passages per day in \u0398]")) +
    geom_vline(xintercept = n / T_C, linetype = "22", colour = "grey50", linewidth = .3) +
    facet_wrap(~ name) + theme(panel.spacing = unit(.8, "cm"))
  save_fig(p, "fp6_conjugate_gamma_poisson", h = 6.5)
}

make_plots <- function(curves, priors_drawn, summary_df, cells_all, conj, n) {
  plot_bayes_reference(curves)                  # fp1_prior_likelihood_posterior_current
  plot_bayes_all(curves)                        # fp2_prior_likelihood_posterior_all
  plot_prior_comparison(priors_drawn, curves)   # fp3_prior_comparison
  plot_results(summary_df)                      # fp4_results_per_prior
  plot_pi_ratio(cells_all)                      # fp5_pi_ratio_to_current
  plot_conjugate(conj, n)                       # fp6_conjugate_gamma_poisson
}
