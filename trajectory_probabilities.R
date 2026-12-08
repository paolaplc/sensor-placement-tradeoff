#!/usr/bin/env Rscript
# Trajectory probabilities pi_k on the Kim 2025 grid (2.5 deg x 1 km cells)
#
# Author: paolapolanco
# Input : trajectory_space/lgcp/lgcp_intensity_grid.csv, trajectory_space/mapped_all_passages.csv
# Output: trajectory_space/probabilities/  (plots + csv)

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
source("plots/trajectory_probabilities.R")

GRID_CSV <- "trajectory_space/lgcp/lgcp_intensity_grid.csv"
POINTS   <- "trajectory_space/mapped_all_passages.csv"
OUTPUT   <- "trajectory_space/probabilities"

R_KM        <- 10     # radius [km]
D_ALPHA     <- 2.5    # cell width in alpha [deg]
D_P         <- 1.0    # cell height in p [km]
T_C         <- 1      # length of the AIS recording in days
ALPHA_SCALE <- 10     # 10 deg count as 1 km in the LGCP
MASS        <- 0.90   # probability mass for the top cells
N_SAMPLES   <- 10000  # posterior samples

# regions: lane 1, lane 2, rest
region_of <- function(alpha_deg, p_km) {
  ifelse(alpha_deg < 30 & p_km < 0, "lane 1",
         ifelse(alpha_deg >= 30 & alpha_deg < 70 & p_km > 0, "lane 2", "rest"))
}

dir.create(OUTPUT, recursive = TRUE, showWarnings = FALSE)
I_COLS <- round(180 / D_ALPHA)
J_ROWS <- round(2 * R_KM / D_P)


# ============================================================
# THEORY
# ============================================================

cell_index <- function(alpha_deg, p_km) {
  # index k of the cell containing (alpha, p)
  i <- floor(alpha_deg / D_ALPHA) + 1
  j <- pmin(floor((p_km + R_KM) / D_P) + 1, J_ROWS)
  (i - 1) * J_ROWS + j
}

cell_weights <- function(m, s, cell_area) {
  # cell weights w_k from the lognormal mean and median
  list(w     = exp(m + s^2 / 2) / ALPHA_SCALE * cell_area,
       w_med = exp(m)           / ALPHA_SCALE * cell_area)
}

normalise <- function(w) {
  # normalise to probabilities pi_k
 W <- sum(w)
 list(pi = w / W, W = W, rate = W / T_C)

}

empirical_pi <- function(k_points, K) {
  # empirical frequencies n_k / n
  tabulate(k_points, nbins = K) / length(k_points)
}

marginals <- function(pi) {
  # marginal probabilities
  P <- matrix(pi, nrow = J_ROWS)
  list(alpha = colSums(P), p = rowSums(P))
}

region_probabilities <- function(pi, group) {
  # region probabilities P(G = g)
  tapply(pi, group, sum)
}


# ============================================================
# HELPERS
# ============================================================

cells_for_mass <- function(pi, mass = MASS) {
  # smallest number of cells holding `mass`
  which(cumsum(sort(pi, decreasing = TRUE)) >= mass - 1e-12)[1]
}

grid_table <- function() {
  # cell centres in the order k
  i <- rep(seq_len(I_COLS), each = J_ROWS)
  j <- rep(seq_len(J_ROWS), times = I_COLS)
  data.frame(k = (i - 1) * J_ROWS + j, i = i, j = j,
             alpha_deg = (i - 0.5) * D_ALPHA, p_km = -R_KM + (j - 0.5) * D_P)
}

match_lgcp_grid <- function(cells, g5) {
  # reorder the LGCP grid to the order k
  key5 <- paste(round(g5$alpha_deg, 4), round(g5$p_km, 4))
  key  <- paste(round(cells$alpha_deg, 4), round(cells$p_km, 4))
  idx <- match(key, key5)
  if (anyNA(idx)) stop("The LGCP grid does not match the 2.5 deg x 1 km cells")
  g5[idx, ]
}


# ============================================================
# MAIN
# ============================================================

main <- function() {
  # LGCP grid, reordered to k = (i - 1) J + j
  cells <- grid_table()
  K <- nrow(cells)
  g5 <- match_lgcp_grid(cells, read.csv(GRID_CSV))
  cell_area <- D_ALPHA * D_P

  # model-based probabilities
  w <- cell_weights(g5$Z_mean, g5$Z_sd, cell_area)
  ratio <- normalise(w$w)
  med   <- normalise(w$w_med)
  cells$pi <- ratio$pi
  cells$pi_med <- med$pi
  cells$lambda_mean <- w$w / cell_area / T_C

  # empirical frequencies from the passages in Theta
  f <- read.csv(POINTS)
  pts <- f[abs(f$p_km) <= R_KM, c("alpha_deg", "p_km")]
  n <- nrow(pts)
  k_pts <- cell_index(pts$alpha_deg, pts$p_km)
  cells$pi_emp <- empirical_pi(k_pts, K)

  # marginals and region probabilities
  vecs <- list(ratio = cells$pi, med = cells$pi_med, emp = cells$pi_emp)
  mg <- lapply(vecs, marginals)
  cells$region <- region_of(cells$alpha_deg, cells$p_km)
  region_p <- sapply(vecs, region_probabilities, group = cells$region)

  # checks
  stopifnot(abs(sapply(vecs, sum) - 1) < 1e-9)
  stopifnot(all(cell_index(cells$alpha_deg, cells$p_km) == cells$k))
  stopifnot(abs(colSums(region_p) - 1) < 1e-9)
  stopifnot(abs(sum(cells$lambda_mean) * cell_area - ratio$rate) < 1e-9)

  # save
  write.csv(cells, file.path(OUTPUT, "trajectory_probabilities.csv"), row.names = FALSE)
  summary_tab <- data.frame(
    quantity = c("total (passages per day)", paste("P(", rownames(region_p), ")", sep = ""),
                 "largest pi_k", "cells holding 90%", "cells with pi_k > 0"),
    ratio  = c(ratio$rate, region_p[, "ratio"], max(cells$pi), cells_for_mass(cells$pi), sum(cells$pi > 0)),
    median = c(med$rate, region_p[, "med"], max(cells$pi_med), cells_for_mass(cells$pi_med), sum(cells$pi_med > 0)),
    frequencies = c(n / T_C, region_p[, "emp"], max(cells$pi_emp), cells_for_mass(cells$pi_emp), sum(cells$pi_emp > 0))
  )
  write.csv(summary_tab, file.path(OUTPUT, "summary.csv"), row.names = FALSE)

  # plots
  make_plots(cells, pts, mg)

  # print
  k_max <- which.max(cells$pi)
  cat(sprintf("Grid: I = %d, J = %d, K = %d cells of %g deg x %g km\n",
              I_COLS, J_ROWS, K, D_ALPHA, D_P))
  cat(sprintf("Passages in Theta: n = %d, T_c = %g days\n", n, T_C))
  cat(sprintf("Largest pi_k = %.3f at alpha = %.2f deg, p = %.1f km\n",
              cells$pi[k_max], cells$alpha_deg[k_max], cells$p_km[k_max]))
  cat(sprintf("Largest E[lambda | x] = %.3f passages per deg km per day\n", max(cells$lambda_mean)))
  print(format(summary_tab, digits = 3), row.names = FALSE)

  # check against Kim's Monte Carlo estimate
  cat(sprintf("Check: total %.1f (formula) vs %.1f (sample mean of %d samples), median ratio per cell %.3f\n",
              ratio$rate, sum(g5$lambda_mean) * cell_area / T_C, N_SAMPLES,
              median(cells$lambda_mean / g5$lambda_mean)))
  cat("Saved plots and csv in", OUTPUT, "\n")
}

main()
