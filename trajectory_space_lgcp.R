#!/usr/bin/env Rscript
# Log-Gaussian Cox process (LGCP) for the points l_j = (alpha_j, p_j), fitted with INLA/inlabru
#
# Author: paolapolanco
# Input : trajectory_space/mapped_all_passages.csv, trajectory_space/csr_analysis/quadrat_counts.csv
# Output: trajectory_space/lgcp/  (plots + csv)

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
source("plots/trajectory_space_lgcp.R")


POINTS      <- "trajectory_space/mapped_all_passages.csv"
QUADRATS    <- "trajectory_space/csr_analysis/quadrat_counts.csv"
OUTPUT      <- "trajectory_space/lgcp"

R_KM        <- 10     # radius [km]
T_C         <- 1      # length of the AIS recording [days]
ALPHA_SCALE <- 10     # 10 deg count as 1 km

# PC priors: P(beta < BETA0) = P_BETA, P(sigma_u > SIGMA0) = P_SIGMA
BETA0   <- 10         # in model units
P_BETA  <- 0.75
SIGMA0  <- 0.1
P_SIGMA <- 0.75

GRID_ALPHA <- 2.5     # prediction grid [deg]
GRID_P     <- 1.0     # prediction grid [km]
N_SAMPLES  <- 10000   # posterior samples
SEED       <- 20261013

dir.create(OUTPUT, recursive = TRUE, showWarnings = FALSE)


# ============================================================
# THEORY 
# ============================================================

to_model_coords <- function(alpha_deg, p_km) {
  # scale alpha to model units (u = alpha / ALPHA_SCALE, v = p)
  data.frame(u = alpha_deg / ALPHA_SCALE, v = p_km)
}

make_matern <- function(mesh) {
  # Matern field with PC priors (sum-to-zero constraint)
  inla.spde2.pcmatern(mesh, constr = TRUE,
                    prior.range = c(BETA0, P_BETA),
                    prior.sigma = c(SIGMA0, P_SIGMA))
}

fit_lgcp <- function(pts, theta, mesh, matern) {
  # fit log lambda(l) = Intercept + field(l)
  cmp <- geometry ~ Intercept(1) + field(geometry, model = matern)
  # full Laplace approximation, no VB correction
  lgcp(cmp, data = pts, samplers = theta, domain = list(geometry = mesh),
       options = list(control.inla = list(strategy = "laplace",
                                          control.vb = list(enable = FALSE))))
}

predict_posterior <- function(fit, grid) {
  # posterior of lambda and Z on the grid
  lambda <- predict(fit, grid, ~ exp(Intercept + field),
                    n.samples = N_SAMPLES, seed = SEED)
  Z <- predict(fit, grid, ~ Intercept + field,
               n.samples = N_SAMPLES, seed = SEED)
  list(lambda = lambda, Z = Z)
}

to_physical_units <- function(lambda_mean, Z_mean, Z_sd) {
  # convert to per deg km and per day
  lambda <- lambda_mean / ALPHA_SCALE
  rate <- lambda / T_C
  lognormal <- exp(Z_mean + Z_sd^2 / 2) / ALPHA_SCALE
  list(lambda = lambda, rate = rate, lognormal = lognormal)
}


# ============================================================
# HELPERS 
# ============================================================

rectangle_sf <- function(x0, x1, y0, y1) {
  m <- rbind(c(x0, y0), c(x1, y0), c(x1, y1), c(x0, y1), c(x0, y0))
  st_sf(geometry = st_sfc(st_polygon(list(m))))
}

as_points_sf <- function(uv) st_as_sf(uv, coords = c("u", "v"))

as_table <- function(x) if (inherits(x, "sf")) st_drop_geometry(x) else as.data.frame(x)


# ============================================================
# MAIN
# ============================================================

main <- function() {
  # data: the points in Theta
  f <- read.csv(POINTS)
  keep <- abs(f$p_km) <= R_KM
  alpha_deg <- f$alpha_deg[keep]; p_km <- f$p_km[keep]
  n <- length(alpha_deg)
  pts_uv <- to_model_coords(alpha_deg, p_km)
  pts <- as_points_sf(pts_uv)

  # Theta and the mesh
  theta <- rectangle_sf(0, 180 / ALPHA_SCALE, -R_KM, R_KM)
  mesh <- fm_mesh_2d(
    loc.domain = unique(st_coordinates(theta)[, 1:2]),
    max.edge = c(0.6, 3), offset = c(1, 4), cutoff = 0.15
  )
  message("Mesh nodes: ", mesh$n)

  # model and fit
  matern <- make_matern(mesh)
  fit <- fit_lgcp(pts, theta, mesh, matern)

  # prediction grid
  a_mid <- seq(GRID_ALPHA / 2, 180 - GRID_ALPHA / 2, by = GRID_ALPHA)
  p_mid <- seq(-R_KM + GRID_P / 2, R_KM - GRID_P / 2, by = GRID_P)
  g <- expand.grid(alpha_deg = a_mid, p_km = p_mid)
  grid <- as_points_sf(to_model_coords(g$alpha_deg, g$p_km))

  post <- predict_posterior(fit, grid)
  lam <- as_table(post$lambda); Z <- as_table(post$Z)
  units_mean <- to_physical_units(lam$mean, Z$mean, Z$sd)
  units_q025 <- to_physical_units(lam$q0.025, Z$mean, Z$sd)
  units_q975 <- to_physical_units(lam$q0.975, Z$mean, Z$sd)
  units_sd   <- to_physical_units(lam$sd, Z$mean, Z$sd)
  units_q50  <- to_physical_units(lam$q0.5, Z$mean, Z$sd)

  grid_df <- data.frame(
    alpha_deg = g$alpha_deg, p_km = g$p_km,
    lambda_mean = units_mean$lambda, lambda_sd = units_sd$lambda,
    lambda_q025 = units_q025$lambda, lambda_median = units_q50$lambda, lambda_q975 = units_q975$lambda,
    rate_mean_per_day = units_mean$rate,
    Z_mean = Z$mean, Z_sd = Z$sd, lognormal = units_mean$lognormal
  )
  write.csv(grid_df, file.path(OUTPUT, "lgcp_intensity_grid.csv"), row.names = FALSE)

  hyper <- data.frame(parameter = rownames(fit$summary.hyperpar), fit$summary.hyperpar,
                      check.names = FALSE)
  write.csv(hyper, file.path(OUTPUT, "hyperparameters.csv"), row.names = FALSE)
  fixed <- fit$summary.fixed
  capture.output(summary(fit), file = file.path(OUTPUT, "model_summary.txt"))
  saveRDS(list(fit = fit, mesh = mesh), file.path(OUTPUT, "model.rds"))

  # plots
  quadrats <- read.csv(QUADRATS)
  make_plots(mesh, theta, pts_uv, grid_df, quadrats, alpha_deg, p_km, fit)

  # sanity check: integral of E[lambda] should be close to n
  cell_area <- GRID_ALPHA * GRID_P
  total <- sum(grid_df$lambda_mean) * cell_area
  i_max <- which.max(grid_df$lambda_mean)

  cat(sprintf("Points in Theta: n = %d, T_c = %g days\n", n, T_C))
  cat(sprintf("Mesh: %d nodes. Prediction grid: %d cells of %g deg x %g km\n",
              mesh$n, nrow(grid_df), GRID_ALPHA, GRID_P))
  cat(sprintf("Intercept mu: mean %.2f (95%%: %.2f to %.2f)\n",
              fixed["Intercept", "mean"], fixed["Intercept", "0.025quant"],
              fixed["Intercept", "0.975quant"]))
  for (r in seq_len(nrow(hyper))) {
    cat(sprintf("%s: mean %.3g (95%%: %.3g to %.3g)\n", hyper$parameter[r],
                hyper$mean[r], hyper[r, "0.025quant"], hyper[r, "0.975quant"]))
  }
  cat(sprintf("Integral of E[lambda] over Theta = %.1f (should be close to n = %d)\n", total, n))
  cat(sprintf("Max E[lambda] = %.3f per deg*km at alpha = %.2f deg, p = %.1f km (largest quadrat cell: %.3f)\n",
              grid_df$lambda_mean[i_max], grid_df$alpha_deg[i_max], grid_df$p_km[i_max],
              max(quadrats$lambda_hat)))
  cat(sprintf("Lognormal check: max relative difference formula vs samples = %.1f%%\n",
              100 * max(abs(grid_df$lognormal / grid_df$lambda_mean - 1))))
  cat("Saved plots and csv in", OUTPUT, "\n")
}

main()
