#!/usr/bin/env Rscript
# Field prior experiment: sensitivity of the LGCP to the prior
#
# Author: paolapolanco
# Input : trajectory_space/mapped_all_passages.csv
# Output: trajectory_space/field_prior/  (plots + csv)

packages <- c("INLA", "inlabru", "fmesher", "sf")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Run Inlacong/install_R_packages.R first. Missing: ",
                          paste(missing, collapse = ", "))
suppressPackageStartupMessages({
  library(INLA)
  library(inlabru)
  library(fmesher)
  library(sf)
})

# ============================================================
# SETTINGS
# ============================================================

script_dir <- function() {
  for (fr in rev(sys.frames())) if (!is.null(fr$ofile)) return(dirname(normalizePath(fr$ofile)))
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) return(dirname(normalizePath(sub("^--file=", "", a))))
  getwd()
}
setwd(script_dir())
source("plots/field_prior.R")

POINTS      <- "trajectory_space/mapped_all_passages.csv"
OUTPUT      <- "trajectory_space/field_prior"

R_KM        <- 10     # radius [km]
T_C         <- 1      # length of the AIS recording in days
ALPHA_SCALE <- 10     # 10 degrees count as 1 km

GRID_ALPHA <- 2.5     # Kim 2025 grid: 2.5 deg x 1 km
GRID_P     <- 1.0
N_SAMPLES  <- 10000   # posterior samples in predict() (as trajectory_space_lgcp.R)
SEED       <- 20261013

# priors compared (beta in model units)

PRIORS <- data.frame(
  name    = c("current", "beta0 = 2", "beta0 = 50", "sigma0 = 1", "PC weak", "PC strong", "lognormal"),
  type    = c("pc", "pc", "pc", "pc", "pc", "pc", "lognormal"),
  beta0   = c(10,   2,    50,   10,   1,    5,    4),
  p_beta  = c(.75,  .75,  .75,  .75,  .05,  .05,  NA),
  sigma0  = c(.1,   .1,   .1,   1,    5,    1,    1),
  p_sigma = c(.75,  .75,  .75,  .75,  .05,  .05,  NA),
  sd_log  = c(NA,   NA,   NA,   NA,   NA,   NA,   sqrt(10)),
  stringsAsFactors = FALSE
)
REFERENCE <- "current"

# conjugate Gamma-Poisson model for Lambda
CONJUGATE <- data.frame(name = c("weak Gamma(1, 0.01)", "informative Gamma(50, 0.5)"),
                        a = c(1, 50), b = c(.01, .5), stringsAsFactors = FALSE)

# lanes
in_lane1 <- function(alpha_deg, p_km) alpha_deg < 30 & p_km < 0
in_lane2 <- function(alpha_deg, p_km) alpha_deg >= 30 & alpha_deg < 70 & p_km > 0

dir.create(OUTPUT, recursive = TRUE, showWarnings = FALSE)


# ============================================================
# THEORY
# ============================================================

# PC prior densities

pc_range_density <- function(beta, beta0, p_beta) {
  l1 <- -log(p_beta) * beta0
  l1 * beta^(-2) * exp(-l1 / beta)
}
pc_range_cdf <- function(beta, beta0, p_beta) exp(log(p_beta) * beta0 / beta)

pc_sigma_density <- function(sigma, sigma0, p_sigma) {
  l2 <- -log(p_sigma) / sigma0
  l2 * exp(-l2 * sigma)
}
pc_sigma_cdf <- function(sigma, sigma0, p_sigma) 1 - exp(log(p_sigma) * sigma / sigma0)

# prior density and cdf of one prior
prior_density <- function(pr, parameter, x) {
  if (pr$type == "pc") {
    if (parameter == "beta") pc_range_density(x, pr$beta0, pr$p_beta)
    else pc_sigma_density(x, pr$sigma0, pr$p_sigma)
  } else {
    centre <- if (parameter == "beta") pr$beta0 else pr$sigma0
    dlnorm(x, log(centre), pr$sd_log)
  }
}
prior_cdf <- function(pr, parameter, x) {
  if (pr$type == "pc") {
    if (parameter == "beta") pc_range_cdf(x, pr$beta0, pr$p_beta)
    else pc_sigma_cdf(x, pr$sigma0, pr$p_sigma)
  } else {
    centre <- if (parameter == "beta") pr$beta0 else pr$sigma0
    plnorm(x, log(centre), pr$sd_log)
  }
}

make_field <- function(mesh, pr) {
  # Matern field with the prior pr
  if (pr$type == "pc") {
    return(inla.spde2.pcmatern(mesh, constr = TRUE,
                               prior.range = c(pr$beta0, pr$p_beta),
                               prior.sigma = c(pr$sigma0, pr$p_sigma)))
  }
  # lognormal prior on the field parameters

  kappa0 <- sqrt(8) / pr$beta0
  tau0   <- 1 / (sqrt(4 * pi) * kappa0 * pr$sigma0)
  inla.spde2.matern(mesh, alpha = 2, constr = TRUE,
                    B.tau   = cbind(log(tau0), -1, 1),
                    B.kappa = cbind(log(kappa0), 0, -1),
                    theta.prior.mean = c(0, 0),
                    theta.prior.prec = c(1, 1) / pr$sd_log^2)
}

fit_lgcp <- function(pts, theta, mesh, field) {
  # fit the LGCP
  cmp <- geometry ~ Intercept(1) + field(geometry, model = field)
  lgcp(cmp, data = pts, samplers = theta, domain = list(geometry = mesh),
       options = list(control.inla = list(strategy = "laplace",
                                          control.vb = list(enable = FALSE))))
}

hyper_marginals <- function(fit, pr) {
  # posterior marginals of beta and sigma_u
  m <- fit$marginals.hyperpar
  if (pr$type == "pc") {
    return(list(beta = m[["Range for field"]], sigma = m[["Stdev for field"]]))
  }
  t1 <- m[[grep("^Theta1", names(m))]]   # log(sigma_u / sigma0)
  t2 <- m[[grep("^Theta2", names(m))]]   # log(beta / beta0)
  list(beta  = inla.tmarginal(function(t) pr$beta0 * exp(t), t2),
       sigma = inla.tmarginal(function(t) pr$sigma0 * exp(t), t1))
}

prior_likelihood_posterior <- function(marg, pr, parameter, n = 400) {
  # posterior proportional to prior * likelihood
  
  lo <- inla.qmarginal(5e-4, marg); hi <- inla.qmarginal(1 - 5e-4, marg)
  x  <- seq(hi / n, 2.5 * hi, length.out = n)
  inside <- x >= lo & x <= hi
  post <- ifelse(inside, inla.dmarginal(pmin(pmax(x, lo), hi), marg), NA)
  prior <- prior_density(pr, parameter, x)
  lik <- post / prior
  dx <- diff(x)[1]
  lik <- lik / (sum(lik, na.rm = TRUE) * dx)
  data.frame(name = pr$name, parameter = parameter, x = x,
             prior = prior, likelihood = lik, posterior = post)
}

data_weight <- function(marg, pr) {
  # share of the information coming from the data (log scale)
  v_prior <- if (pr$type == "pc") pi^2 / 6 else pr$sd_log^2
  e1 <- inla.emarginal(function(x) log(x), marg)
  e2 <- inla.emarginal(function(x) log(x)^2, marg)
  1 - (e2 - e1^2) / v_prior
}

posterior_summary <- function(marg) {
  q <- inla.qmarginal(c(.025, .5, .975), marg)
  c(mean = inla.emarginal(identity, marg), q025 = q[1], median = q[2], q975 = q[3])
}

intensity_on_grid <- function(fit, grid, g) {
  # E[lambda | x] on the grid
  Z <- predict(fit, grid, ~ Intercept + field, n.samples = N_SAMPLES, seed = SEED)
  Z <- if (inherits(Z, "sf")) st_drop_geometry(Z) else as.data.frame(Z)
  lambda <- exp(Z$mean + Z$sd^2 / 2) / ALPHA_SCALE         # per deg km during the recording
  data.frame(alpha_deg = g$alpha_deg, p_km = g$p_km, m = Z$mean, s = Z$sd,
             lambda = lambda, pi = lambda / sum(lambda))
}

kim_quantities <- function(cells) {
  # quantities passed on to candidate_sensors.R and detection_matrix.R
  cell_area <- GRID_ALPHA * GRID_P
  l1 <- in_lane1(cells$alpha_deg, cells$p_km); l2 <- in_lane2(cells$alpha_deg, cells$p_km)
  c(Lambda_bar = sum(cells$lambda) * cell_area / T_C,
    P_lane1 = sum(cells$pi[l1]), P_lane2 = sum(cells$pi[l2]), P_rest = sum(cells$pi[!l1 & !l2]),
    pi_max = max(cells$pi))
}

conjugate_gamma_poisson <- function(n, a, b, name) {
  # conjugate Gamma-Poisson posterior for Lambda
  x <- seq(.5, 2 * n, length.out = 400)
  data.frame(name = name, x = x,
             prior = dgamma(x, a, b),
             likelihood = dgamma(x, n + 1, T_C),
             posterior = dgamma(x, a + n, b + T_C))
}


# ============================================================
# HELPERS
# ============================================================

to_model_coords <- function(alpha_deg, p_km) data.frame(u = alpha_deg / ALPHA_SCALE, v = p_km)

rectangle_sf <- function(x0, x1, y0, y1) {
  m <- rbind(c(x0, y0), c(x1, y0), c(x1, y1), c(x0, y1), c(x0, y0))
  st_sf(geometry = st_sfc(st_polygon(list(m))))
}

as_points_sf <- function(uv) st_as_sf(uv, coords = c("u", "v"))

# fixed windows for the prior plots
prior_curves <- function(pr) {
  xb <- seq(.05, 30, length.out = 600)
  xs <- seq(.01, 6, length.out = 600)
  rbind(data.frame(name = pr$name, parameter = "beta", x = xb, density = prior_density(pr, "beta", xb)),
        data.frame(name = pr$name, parameter = "sigma", x = xs, density = prior_density(pr, "sigma", xs)))
}


# ============================================================
# MAIN
# ============================================================

main <- function() {
  # data, Theta, mesh and grid as in trajectory_space_lgcp.R
  f <- read.csv(POINTS)
  keep <- abs(f$p_km) <= R_KM
  alpha_deg <- f$alpha_deg[keep]; p_km <- f$p_km[keep]
  n <- length(alpha_deg)
  pts <- as_points_sf(to_model_coords(alpha_deg, p_km))

  theta <- rectangle_sf(0, 180 / ALPHA_SCALE, -R_KM, R_KM)
  mesh <- fm_mesh_2d(loc.domain = unique(st_coordinates(theta)[, 1:2]),
                     max.edge = c(0.6, 3), offset = c(1, 4), cutoff = 0.15)

  a_mid <- seq(GRID_ALPHA / 2, 180 - GRID_ALPHA / 2, by = GRID_ALPHA)
  p_mid <- seq(-R_KM + GRID_P / 2, R_KM - GRID_P / 2, by = GRID_P)
  g <- expand.grid(alpha_deg = a_mid, p_km = p_mid)
  grid <- as_points_sf(to_model_coords(g$alpha_deg, g$p_km))

  curves <- list(); priors_drawn <- list(); cells_all <- list(); rows <- list()
  for (i in seq_len(nrow(PRIORS))) {
    pr <- PRIORS[i, ]
    message("Fitting prior ", i, "/", nrow(PRIORS), ": ", pr$name)
    fit <- fit_lgcp(pts, theta, mesh, make_field(mesh, pr))
    marg <- hyper_marginals(fit, pr)

    curves[[i]] <- rbind(prior_likelihood_posterior(marg$beta, pr, "beta"),
                         prior_likelihood_posterior(marg$sigma, pr, "sigma"))
    priors_drawn[[i]] <- prior_curves(pr)

    cells <- intensity_on_grid(fit, grid, g)
    cells$name <- pr$name
    cells_all[[i]] <- cells

    sb <- posterior_summary(marg$beta); ss <- posterior_summary(marg$sigma)
    rows[[i]] <- data.frame(
      name = pr$name, type = pr$type,
      beta0 = pr$beta0, p_beta = pr$p_beta, sigma0 = pr$sigma0, p_sigma = pr$p_sigma, sd_log = pr$sd_log,
      beta_mean = sb["mean"], beta_q025 = sb["q025"], beta_q975 = sb["q975"],
      sigma_mean = ss["mean"], sigma_q025 = ss["q025"], sigma_q975 = ss["q975"],
      # prior probability of the posterior 95% interval
      prior_mass_beta  = prior_cdf(pr, "beta", sb["q975"]) - prior_cdf(pr, "beta", sb["q025"]),
      prior_mass_sigma = prior_cdf(pr, "sigma", ss["q975"]) - prior_cdf(pr, "sigma", ss["q025"]),
      mu_mean = fit$summary.fixed["Intercept", "mean"],
      data_weight_beta = data_weight(marg$beta, pr), data_weight_sigma = data_weight(marg$sigma, pr),
      log_mlik = fit$mlik[1, 1],
      t(kim_quantities(cells)),
      row.names = NULL, check.names = FALSE)
  }
  curves <- do.call(rbind, curves)
  priors_drawn <- do.call(rbind, priors_drawn)
  cells_all <- do.call(rbind, cells_all)
  summary_df <- do.call(rbind, rows)

  # total variation distance to the reference prior
  ref <- cells_all[cells_all$name == REFERENCE, ]
  summary_df$tv_to_current <- sapply(summary_df$name, function(nm) {
    0.5 * sum(abs(cells_all$pi[cells_all$name == nm] - ref$pi))
  })
  cells_all$log10_ratio <- log10(cells_all$pi / ref$pi[match(paste(cells_all$alpha_deg, cells_all$p_km),
                                                            paste(ref$alpha_deg, ref$p_km))])

  # conjugate Gamma-Poisson model
  conj <- do.call(rbind, lapply(seq_len(nrow(CONJUGATE)), function(j)
    conjugate_gamma_poisson(n, CONJUGATE$a[j], CONJUGATE$b[j], CONJUGATE$name[j])))
  area_share <- function(lane) mean(lane(g$alpha_deg, g$p_km))
  conj_summary <- data.frame(name = CONJUGATE$name, a = CONJUGATE$a, b = CONJUGATE$b,
                             Lambda_post_mean = (CONJUGATE$a + n) / (CONJUGATE$b + T_C),
                             Lambda_q025 = qgamma(.025, CONJUGATE$a + n, CONJUGATE$b + T_C),
                             Lambda_q975 = qgamma(.975, CONJUGATE$a + n, CONJUGATE$b + T_C),
                             P_lane1 = area_share(in_lane1), P_lane2 = area_share(in_lane2))

  write.csv(summary_df, file.path(OUTPUT, "field_prior_summary.csv"), row.names = FALSE)
  write.csv(curves, file.path(OUTPUT, "prior_likelihood_posterior.csv"), row.names = FALSE)
  write.csv(priors_drawn, file.path(OUTPUT, "prior_curves.csv"), row.names = FALSE)
  write.csv(cells_all, file.path(OUTPUT, "field_prior_cells.csv"), row.names = FALSE)
  write.csv(conj, file.path(OUTPUT, "conjugate_curves.csv"), row.names = FALSE)
  write.csv(conj_summary, file.path(OUTPUT, "conjugate_summary.csv"), row.names = FALSE)

  make_plots(curves, priors_drawn, summary_df, cells_all, conj, n)

  cat(sprintf("Points in Theta: n = %d, T_c = %g day(s). Mesh: %d nodes\n\n", n, T_C, mesh$n))
  cat("Hyperparameters (posterior mean and 95% interval) and prior mass of that interval\n")
  for (r in seq_len(nrow(summary_df))) with(summary_df[r, ], cat(sprintf(
    "  %-11s beta %5.2f [%5.2f, %5.2f] (prior mass %.3f, data weight %.2f)   sigma_u %4.2f [%4.2f, %4.2f] (prior mass %.4f, data weight %.2f)   log mlik %7.2f\n",
    name, beta_mean, beta_q025, beta_q975, prior_mass_beta, data_weight_beta,
    sigma_mean, sigma_q025, sigma_q975, prior_mass_sigma, data_weight_sigma, log_mlik)))
  cat("\nWhat goes on to pi_k and the sensors\n")
  for (r in seq_len(nrow(summary_df))) with(summary_df[r, ], cat(sprintf(
    "  %-11s Lambda_bar %6.1f   P(lane 1) %.3f   P(lane 2) %.3f   P(rest) %.3f   max pi_k %.4f   TV to current %.3f\n",
    name, Lambda_bar, P_lane1, P_lane2, P_rest, pi_max, tv_to_current)))
  cat("\nConjugate Gamma-Poisson (constant intensity, no field)\n")
  cat("  posterior mean = w * prior mean + (1 - w) * n / T_c, with prior weight w = b / (b + T_c)\n")
  for (r in seq_len(nrow(conj_summary))) with(conj_summary[r, ], cat(sprintf(
    "  %-27s E[Lambda | n] = %5.1f [%5.1f, %5.1f]   prior weight w = %.3f   P(lane 1) %.3f   P(lane 2) %.3f (area shares)\n",
    name, Lambda_post_mean, Lambda_q025, Lambda_q975, b / (b + T_C), P_lane1, P_lane2)))
  cat("\nSaved plots and csv in", OUTPUT, "\n")
}

main()
