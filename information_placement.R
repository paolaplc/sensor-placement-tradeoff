#!/usr/bin/env Rscript
# Sensor placement for trajectory identification (mutual information)
#
# Author: paolapolanco
# Input : trajectory_space/probabilities/trajectory_probabilities.csv, trajectory_space/sensors/greedy_ratio.csv,
#         trajectory_space/mapped_all_passages.csv
# Output: trajectory_space/information/  (plots + csv)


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
source("plots/information_placement.R")

PROB_CSV   <- "trajectory_space/probabilities/trajectory_probabilities.csv"
GREEDY_CSV <- "trajectory_space/sensors/greedy_ratio.csv"
POINTS     <- "trajectory_space/mapped_all_passages.csv"
OUTPUT     <- "trajectory_space/information"

R_KM      <- 10      # radius of the cable disc [km]
D_ALPHA   <- 2.5     # cell width in alpha [deg]
D_P       <- 1.0     # cell height in p [km]
H_KM      <- 0.5     # candidate grid spacing [km]
RHO       <- 0.95    # maximal detection probability
SIGMA_L   <- 0.9     # sensor length scale [km^2]
N_ALPHA   <- 5       # midpoints in alpha per cell
N_SUB_A   <- 5       # sub-cells per cell in alpha
N_SUB_P   <- 10      # sub-cells per cell in p
M_SENSORS <- 5       # number of sensors
SIGMA_CHECK <- c(0.05, 0.15, 0.9)   # length scales for the sensitivity check
NAMES <- c(info = "information placement", det = "detection placement")
EXAMPLES <- c(14, 25, 23)   # example passages in figure 09f

dir.create(OUTPUT, recursive = TRUE, showWarnings = FALSE)
deg2rad <- function(x) x * pi / 180


# ============================================================
# THEORY
# ============================================================

entropy <- function(p) {
  # entropy in nats
  -sum(xlogx(p))
}

binary_entropy <- function(q) {
  # binary entropy in nats
  -xlogx(q) - xlogx(1 - q)
}

joint_patterns <- function(prior, G) {
  # joint distribution of pattern b and cell L (independent given the cell)
  W <- matrix(prior, nrow = 1)
  for (i in seq_len(ncol(G))) W <- rbind(sweep(W, 2, 1 - G[, i], "*"), sweep(W, 2, G[, i], "*"))
  W
}

joint_patterns_lines <- function(quad, prior, A, cand) {
  # joint distribution of pattern b and cell L (independent given the line)
  a_rad <- deg2rad(quad$alpha_deg)
  Q <- matrix(1, 1, nrow(quad))
  for (j in A) {
    g <- drop(gamma_C(a_rad, quad$p_km, cand$x[j], cand$y[j]))
    Q <- rbind(sweep(Q, 2, 1 - g, "*"), sweep(Q, 2, g, "*"))
  }
  n <- N_SUB_A * N_SUB_P
  sweep(t(rowsum(t(Q), quad$k)) / n, 2, prior, "*")
}

mutual_information <- function(W) {
  # mutual information from W[b, k]

  H_L <- entropy(colSums(W))
  I <- entropy(rowSums(W)) + H_L - entropy(W)
  list(I = I, H_L = H_L, H_L_given_B = H_L - I)
}

greedy_information <- function(quad, prior, cand, M, block = 60) {
  # greedy on mutual information (sub-cell model)
  a_rad <- deg2rad(quad$alpha_deg); K <- length(prior); J <- nrow(cand); H_L <- entropy(prior)
  Q <- matrix(1, nrow(quad), 1)
  A <- integer(0); Iv <- numeric(0)
  for (m in seq_len(M)) {
    W <- rowsum(Q * quad$w, quad$k)
    P1 <- matrix(0, ncol(Q), J); S <- numeric(J)
    for (c0 in seq(1, K, by = block)) {
      ks <- c0:min(K, c0 + block - 1); rows <- which(quad$k %in% ks)
      G <- gamma_C(a_rad[rows], quad$p_km[rows], cand$x, cand$y)
      Qw <- Q[rows, , drop = FALSE] * quad$w[rows]; kk <- quad$k[rows]
      for (k in ks) {
        r <- which(kk == k)
        W1 <- crossprod(Qw[r, , drop = FALSE], G[r, , drop = FALSE])
        S <- S + colSums(xlogx(W1)) + colSums(xlogx(pmax(W[k, ] - W1, 0)))
        P1 <- P1 + W1
      }
    }
    P0 <- colSums(W) - P1
    I <- -colSums(xlogx(P1)) - colSums(xlogx(pmax(P0, 0))) + H_L + S
    I[A] <- -Inf
    j <- which.max(I)
    A <- c(A, j); Iv <- c(Iv, I[j])
    g <- drop(gamma_C(a_rad, quad$p_km, cand$x[j], cand$y[j]))
    Q <- cbind(Q * (1 - g), Q * g)
  }
  list(A = A, gain = diff(c(0, Iv)), I = Iv)
}

greedy_information_cells <- function(prior, Gamma, M) {
  # check: greedy of the cell-level model

  N <- drop(crossprod(binary_entropy(Gamma), prior))
  A <- integer(0); gain <- numeric(0)
  for (m in seq_len(M)) {
    W <- joint_patterns(prior, Gamma[, A, drop = FALSE])
    P_b <- rowSums(W)
    Q <- W %*% Gamma
    g <- colSums(P_b * binary_entropy(Q / P_b)) - N
    g[A] <- -Inf
    j <- which.max(g)
    A <- c(A, j); gain <- c(gain, g[j])
  }
  list(A = A, gain = gain, I = cumsum(gain))
}

line_errors <- function(a_hat, p_hat, alpha, p) {
  # errors between estimated and true lines

  d <- (outer(-a_hat, alpha, "+") + 90) %% 180 - 90
  s <- ifelse(a_hat + d < 0 | a_hat + d >= 180, -1, 1)
  list(alpha = abs(d), p = abs(sweep(s, 2, p, "*") - p_hat), sign = s)
}

line_estimate <- function(W, alpha_k, p_k, step = 0.25) {
  # reconstructed line after every pattern b
  post <- W / rowSums(W)
  grid <- seq(0, 180 - step, by = step)
  score <- post %*% t(line_errors(grid, rep(0, length(grid)), alpha_k, p_k)$alpha^2)
  a_hat <- grid[apply(score, 1, which.min)]
  s <- line_errors(a_hat, rep(0, length(a_hat)), alpha_k, p_k)$sign
  cbind(alpha = a_hat, p = rowSums(post * sweep(s, 2, p_k, "*")))
}

estimation_errors <- function(W, alpha_k, p_k, region, rows = seq_len(nrow(W))) {
  # how well the pattern tells where the vessel went
  Wr <- W[rows, , drop = FALSE]; Wr <- Wr / sum(Wr)
  est <- line_estimate(Wr, alpha_k, p_k)
  e <- line_errors(est[, "alpha"], est[, "p"], alpha_k, p_k)
  c(rmse_alpha = sqrt(sum(Wr * e$alpha^2)),
    rmse_p     = sqrt(sum(Wr * e$p^2)),
    err_cell   = 1 - sum(apply(Wr, 1, max)),
    err_region = 1 - sum(apply(region_sums(Wr, region), 1, max)))
}

redundancy <- function(I_single, I_set) {
  # redundancy R(A) = sum_j I(L; B_j) - I(L; B_A)
  sum(I_single) - I_set
}

identification <- function(W, alpha_k, p_k, region) {
  # identification of every cell k by the pattern b
  Lik <- sweep(W, 2, colSums(W), "/")
  est <- line_estimate(W, alpha_k, p_k)
  e <- line_errors(est[, "alpha"], est[, "p"], alpha_k, p_k)
  L_hat <- apply(W, 1, which.max)
  S <- region_sums(W, region)
  G_hat <- colnames(S)[apply(S, 1, which.max)]
  ok <- outer(G_hat, region, "==")
  sq_a <- Lik * e$alpha^2
  sq_p <- Lik * e$p^2
  P_det <- 1 - Lik[1, ]
  data.frame(ID = colSums(Lik * outer(L_hat, seq_len(ncol(W)), "==")),
             lane_ok = colSums(Lik * ok),
             lane_ok_detected = colSums(Lik[-1, , drop = FALSE] * ok[-1, , drop = FALSE]),
             e_alpha = sqrt(colSums(sq_a)), e_p = sqrt(colSums(sq_p)),
             e_alpha_detected = sqrt(colSums(sq_a[-1, , drop = FALSE]) / P_det),
             e_p_detected = sqrt(colSums(sq_p[-1, , drop = FALSE]) / P_det),
             P_detected = P_det)
}

pattern_probabilities <- function(G) {
  # probability of every pattern b for every row of G
  P <- matrix(1, nrow(G), 1)
  for (i in seq_len(ncol(G))) P <- cbind(P * (1 - G[, i]), P * G[, i])
  P
}

reconstruction <- function(W, alpha_k, p_k, region, P_line, alpha_true, p_true, k_true, region_true) {
  # reconstruct real passages from the sensor answers
  est <- line_estimate(W, alpha_k, p_k)
  e <- line_errors(est[-1, "alpha"], est[-1, "p"], alpha_true, p_true)
  L_hat <- apply(W, 1, which.max)
  S <- region_sums(W, region)
  G_hat <- colnames(S)[apply(S, 1, which.max)]
  Pd <- P_line[, -1, drop = FALSE]
  P_det <- rowSums(Pd)
  data.frame(P_detected = P_det,
             err_alpha = sqrt(rowSums(Pd * t(e$alpha)^2) / P_det),
             err_p     = sqrt(rowSums(Pd * t(e$p)^2) / P_det),
             cell_ok   = rowSums(Pd * outer(k_true, L_hat[-1], "==")) / P_det,
             lane_ok   = rowSums(Pd * outer(region_true, G_hat[-1], "==")) / P_det)
}


# ============================================================
# HELPERS 
# ============================================================

xlogx <- function(x) ifelse(!is.na(x) & x > 0, x * log(x), 0)

region_sums <- function(W, region) {
  # sum of W over each region
  g <- c("lane 1", "lane 2", "rest")
  matrix(sapply(g, function(r) rowSums(W[, region == r, drop = FALSE])), nrow = nrow(W),
         dimnames = list(NULL, g))
}

candidate_grid_h <- function(h, R) {
  # candidate grid
  x <- seq(-R, R, by = h); g <- expand.grid(x = x, y = x)
  g[g$x^2 + g$y^2 <= R^2 + 1e-9, ]
}

gamma_C <- function(alpha_rad, p, ax, ay) {
  # Kim's sensor model
  delta <- p - outer(cos(alpha_rad), ax) - outer(sin(alpha_rad), ay)
  RHO * exp(-delta^2 / SIGMA_L)
}

subcell_points <- function(cells, n_a = N_SUB_A, n_p = N_SUB_P) {
  # sub-cell centres
  da <- (seq_len(n_a) - (n_a + 1) / 2) * D_ALPHA / n_a
  dp <- (seq_len(n_p) - (n_p + 1) / 2) * D_P / n_p
  off <- expand.grid(da = da, dp = dp); n <- nrow(off)
  idx <- rep(seq_len(nrow(cells)), each = n)
  data.frame(k = cells$k[idx], alpha_deg = cells$alpha_deg[idx] + rep(off$da, nrow(cells)),
             p_km = cells$p_km[idx] + rep(off$dp, nrow(cells)), w = cells$pi[idx] / n)
}

detection_matrix <- function(cells, cand, n_alpha = N_ALPHA) {
  # detection matrix Gamma
  a_lo <- cells$alpha_deg - D_ALPHA / 2
  p_lo <- cells$p_km - D_P / 2; p_hi <- cells$p_km + D_P / 2
  s <- sqrt(SIGMA_L / 2); G <- 0
  for (i in seq_len(n_alpha)) {
    a_i <- deg2rad(a_lo + (i - 0.5) * D_ALPHA / n_alpha)
    c <- outer(cos(a_i), cand$x) + outer(sin(a_i), cand$y)
    G <- G + RHO * sqrt(pi * SIGMA_L) / (p_hi - p_lo) * (pnorm((p_hi - c) / s) - pnorm((p_lo - c) / s))
  }
  G / n_alpha
}

detect_subcells <- function(quad, A, cand) {
  # P(detected) of the set A
  a_rad <- deg2rad(quad$alpha_deg)
  miss <- rep(1, nrow(quad))
  for (j in A) miss <- miss * (1 - drop(gamma_C(a_rad, quad$p_km, cand$x[j], cand$y[j])))
  sum(quad$w * (1 - miss))
}

greedy_detection <- function(quad, cand, M, block = 200) {
  # greedy detection placement (for timing)
  a_rad <- deg2rad(quad$alpha_deg)
  blocks <- split(seq_len(nrow(cand)), ceiling(seq_len(nrow(cand)) / block))
  q <- rep(1, nrow(quad)); A <- integer(0)
  for (m in seq_len(M)) {
    g <- unlist(lapply(blocks, function(b)
      drop(crossprod(gamma_C(a_rad, quad$p_km, cand$x[b], cand$y[b]), quad$w * q))), use.names = FALSE)
    g[A] <- -Inf; j <- which.max(g); A <- c(A, j)
    q <- q * (1 - drop(gamma_C(a_rad, quad$p_km, cand$x[j], cand$y[j])))
  }
  A
}

which_candidate <- function(cand, x, y) {
  sapply(seq_along(x), function(i) which(abs(cand$x - x[i]) < 1e-9 & abs(cand$y - y[i]) < 1e-9))
}

cell_of_line <- function(cells, alpha_deg, p_km) {
  # index of the cell containing the line (alpha, p)
  i <- pmin(floor(alpha_deg / D_ALPHA), round(180 / D_ALPHA) - 1)
  j <- pmin(floor((p_km + R_KM) / D_P), round(2 * R_KM / D_P) - 1)
  match(paste(i, j), paste(round((cells$alpha_deg - D_ALPHA / 2) / D_ALPHA),
                           round((cells$p_km - D_P / 2 + R_KM) / D_P)))
}

secs <- function(t0) as.numeric(Sys.time() - t0, units = "secs")


# ============================================================
# MAIN
# ============================================================

evaluate_set <- function(name, A, prior, Gamma, cells, quad, cand, I_single, time_s) {
  # full evaluation of the set A
  W <- joint_patterns_lines(quad, prior, A, cand)
  mi <- mutual_information(W)
  all <- estimation_errors(W, cells$alpha_deg, cells$p_km, cells$region)
  det <- estimation_errors(W, cells$alpha_deg, cells$p_km, cells$region, rows = -1)
  data.frame(placement = name,
             sensors = paste(sprintf("(%g, %g)", cand$x[A], cand$y[A]), collapse = " "),
             I = mi$I, I_over_H = mi$I / mi$H_L, H_L_given_B = mi$H_L_given_B,
             effective_cells = exp(mi$H_L_given_B),
             P_detected = detect_subcells(quad, A, cand),
             rmse_alpha = all[["rmse_alpha"]], rmse_p = all[["rmse_p"]],
             rmse_alpha_detected = det[["rmse_alpha"]], rmse_p_detected = det[["rmse_p"]],
             err_cell = all[["err_cell"]], fano_bound = (mi$H_L_given_B - log(2)) / log(nrow(cells)),
             err_region_detected = det[["err_region"]],
             redundancy = redundancy(I_single[A], mi$I),
             I_cell_level = mutual_information(joint_patterns(prior, Gamma[, A, drop = FALSE]))$I,
             seconds = time_s)
}

main <- function() {
  cells <- read.csv(PROB_CSV)
  stopifnot(all(cells$k == seq_len(nrow(cells))))
  prior <- cells$pi
  cand <- candidate_grid_h(H_KM, R_KM)
  quad <- subcell_points(cells)
  Gamma <- detection_matrix(cells, cand)
  H_L <- entropy(prior)
  cat(sprintf("Cells K = %d, candidates J = %d; H(L) = %.3f nats = %.0f equally likely cells\n",
              nrow(cells), nrow(cand), H_L, exp(H_L)))

  # one sensor: I(L; B_j) for every candidate
  P1 <- drop(crossprod(Gamma, prior))
  I1 <- binary_entropy(P1) - drop(crossprod(binary_entropy(Gamma), prior))
  # check: same as the 2 x K joint distribution
  j_chk <- which.max(I1)
  stopifnot(abs(mutual_information(joint_patterns(prior, Gamma[, j_chk, drop = FALSE]))$I - I1[j_chk]) < 1e-10)
  write.csv(data.frame(x_km = cand$x, y_km = cand$y, I_single = I1, P_single = P1),
            file.path(OUTPUT, "single_sensor_information.csv"), row.names = FALSE)

  # greedy on the mutual information
  t0 <- Sys.time()
  gi <- greedy_information(quad, prior, cand, M_SENSORS)
  t_info <- secs(t0)
  # check: the greedy value is the mutual information of the chosen set
  stopifnot(abs(tail(gi$I, 1) - mutual_information(joint_patterns_lines(quad, prior, gi$A, cand))$I) < 1e-8)
  # check: greedy of the cell-level model
  gc <- greedy_information_cells(prior, Gamma, M_SENSORS)

  # detection greedy (Kim), timed
  t0 <- Sys.time()
  A_det <- greedy_detection(quad, cand, M_SENSORS)
  t_det <- secs(t0)
  g7 <- read.csv(GREEDY_CSV)
  stopifnot(all(A_det == which_candidate(cand, g7$x_km, g7$y_km)))

  # growing sets A_1, ..., A_M of both placements
  curves <- do.call(rbind, lapply(list(list(NAMES[["info"]], gi$A), list(NAMES[["det"]], A_det)),
    function(s) do.call(rbind, lapply(seq_len(M_SENSORS), function(m) {
      A <- s[[2]][seq_len(m)]
      data.frame(placement = s[[1]], m = m, x_km = cand$x[A[m]], y_km = cand$y[A[m]],
                 I = mutual_information(joint_patterns_lines(quad, prior, A, cand))$I,
                 I_single = I1[A[m]], P_detected = detect_subcells(quad, A, cand))
    }))))
  curves$I_over_H <- curves$I / H_L
  write.csv(curves, file.path(OUTPUT, "greedy_sets.csv"), row.names = FALSE)

  comp <- rbind(evaluate_set(NAMES[["info"]], gi$A, prior, Gamma, cells, quad, cand, I1, t_info),
                evaluate_set(NAMES[["det"]], A_det, prior, Gamma, cells, quad, cand, I1, t_det))
  write.csv(comp, file.path(OUTPUT, "comparison.csv"), row.names = FALSE)

  # identification of every cell by the two placements
  idf <- NULL
  for (nm in names(NAMES)) {
    A <- if (nm == "info") gi$A else A_det
    id <- identification(joint_patterns_lines(quad, prior, A, cand), cells$alpha_deg, cells$p_km, cells$region)
    # check: same numbers as comparison.csv
    row <- comp[comp$placement == NAMES[[nm]], ]
    stopifnot(abs(sum(prior * id$ID) - (1 - row$err_cell)) < 1e-8,
              abs(sqrt(sum(prior * id$e_p^2)) - row$rmse_p) < 1e-8,
              abs(sqrt(sum(prior * id$P_detected * id$e_p_detected^2, na.rm = TRUE) /
                       sum(prior * id$P_detected)) - row$rmse_p_detected) < 1e-8)
    idf <- rbind(idf, data.frame(placement = NAMES[[nm]], cells[, c("k", "alpha_deg", "p_km", "pi", "region")], id))
  }
  write.csv(idf, file.path(OUTPUT, "identification_cells.csv"), row.names = FALSE)
  id_sum <- NULL
  for (nm in unname(NAMES)) for (g in c("lane 1", "lane 2", "rest", "all")) {
    d <- idf[idf$placement == nm & (g == "all" | idf$region == g), ]
    w <- d$pi / sum(d$pi); wd <- w * d$P_detected / sum(w * d$P_detected)
    id_sum <- rbind(id_sum, data.frame(placement = nm, region = g, P_correct_cell = sum(w * d$ID),
                                       P_correct_lane = sum(w * d$lane_ok),
                                       P_correct_lane_if_detected = sum(w * d$lane_ok_detected) / sum(w * d$P_detected),
                                       rmse_alpha = sqrt(sum(w * d$e_alpha^2)), rmse_p = sqrt(sum(w * d$e_p^2)),
                                       rmse_p_if_detected = sqrt(sum(wd * d$e_p_detected^2, na.rm = TRUE))))
  }
  write.csv(id_sum, file.path(OUTPUT, "identification_regions.csv"), row.names = FALSE)

  # reconstruction of the observed passages
  f <- read.csv(POINTS)
  f <- f[abs(f$p_km) <= R_KM, ]
  f$k <- cell_of_line(cells, f$alpha_deg, f$p_km)
  stopifnot(!anyNA(f$k), all(abs(cells$alpha_deg[f$k] - f$alpha_deg) <= D_ALPHA / 2 + 1e-9),
            all(abs(cells$p_km[f$k] - f$p_km) <= D_P / 2 + 1e-9))
  f$region <- cells$region[f$k]
  rec <- NULL; rec_ex <- NULL; post_ex <- NULL; sen_ex <- NULL
  for (nm in names(NAMES)) {
    A <- if (nm == "info") gi$A else A_det
    W <- joint_patterns_lines(quad, prior, A, cand)
    est <- line_estimate(W, cells$alpha_deg, cells$p_km)
    P_line <- pattern_probabilities(gamma_C(deg2rad(f$alpha_deg), f$p_km, cand$x[A], cand$y[A]))
    stopifnot(max(abs(rowSums(P_line) - 1)) < 1e-10)
    r <- reconstruction(W, cells$alpha_deg, cells$p_km, cells$region, P_line, f$alpha_deg, f$p_km, f$k, f$region)
    rec <- rbind(rec, data.frame(placement = NAMES[[nm]], f[, c("passage_id", "alpha_deg", "p_km", "region")], r))
    # examples for figure 09f
    for (id in EXAMPLES) {
      n <- which(f$passage_id == id); b <- which.max(P_line[n, ])
      bits <- bitwAnd(b - 1, 2^(seq_along(A) - 1)) > 0
      post <- W[b, ] / sum(W[b, ])
      rec_ex <- rbind(rec_ex, data.frame(placement = NAMES[[nm]], passage_id = id, region = f$region[n],
                                         alpha_true = f$alpha_deg[n], p_true = f$p_km[n],
                                         detected_by = if (any(bits)) paste(which(bits), collapse = ", ") else "none",
                                         P_pattern = P_line[n, b], alpha_hat = est[b, "alpha"], p_hat = est[b, "p"]))
      post_ex <- rbind(post_ex, data.frame(placement = NAMES[[nm]], passage_id = id, k = cells$k,
                                           alpha_deg = cells$alpha_deg, p_km = cells$p_km, w = post))
      sen_ex <- rbind(sen_ex, data.frame(placement = NAMES[[nm]], passage_id = id, m = seq_along(A),
                                         x = cand$x[A], y = cand$y[A], detected = bits))
    }
  }
  rec_sum <- NULL
  for (nm in unname(NAMES)) for (g in c("lane 1", "lane 2", "rest", "all")) {
    d <- rec[rec$placement == nm & (g == "all" | rec$region == g), ]
    w <- d$P_detected / sum(d$P_detected)
    rec_sum <- rbind(rec_sum, data.frame(placement = nm, region = g, passages = nrow(d), P_detected = mean(d$P_detected),
                                         rmse_alpha_if_detected = sqrt(sum(w * d$err_alpha^2, na.rm = TRUE)),
                                         rmse_p_if_detected = sqrt(sum(w * d$err_p^2, na.rm = TRUE)),
                                         P_correct_cell_if_detected = sum(w * d$cell_ok, na.rm = TRUE),
                                         P_correct_lane_if_detected = sum(w * d$lane_ok, na.rm = TRUE)))
  }
  write.csv(rec, file.path(OUTPUT, "reconstruction_passages.csv"), row.names = FALSE)
  write.csv(rec_sum, file.path(OUTPUT, "reconstruction.csv"), row.names = FALSE)

  # paired Wilcoxon test of the per-passage errors
  ri <- rec[rec$placement == NAMES[["info"]], ]; rd <- rec[rec$placement == NAMES[["det"]], ]
  stopifnot(all(ri$passage_id == rd$passage_id))
  rec_test <- do.call(rbind, lapply(c("err_p", "err_alpha"), function(v) {
    data.frame(error = v, passages = nrow(ri), information_better = sum(ri[[v]] < rd[[v]]),
               median_information = median(ri[[v]]), median_detection = median(rd[[v]]),
               p_value = wilcox.test(ri[[v]], rd[[v]], paired = TRUE)$p.value)
  }))
  write.csv(rec_test, file.path(OUTPUT, "reconstruction_test.csv"), row.names = FALSE)

  # detection matrix columns of both placements (09g)
  gam_ex <- do.call(rbind, lapply(names(NAMES), function(nm) {
    A <- if (nm == "info") gi$A else A_det
    do.call(rbind, lapply(seq_along(A), function(m)
      data.frame(placement = NAMES[[nm]], m = m, sensor = sprintf("sensor %d at (%g, %g) km", m, cand$x[A[m]], cand$y[A[m]]),
                 alpha_deg = cells$alpha_deg, p_km = cells$p_km, Gamma = Gamma[, A[m]])))
  }))

  # sensitivity to sigma_l
  t0 <- Sys.time()
  sens <- NULL; sens_sets <- NULL
  for (s in SIGMA_CHECK) {
    old <- SIGMA_L; SIGMA_L <<- s
    same <- abs(s - old) < 1e-12
    G <- if (same) Gamma else detection_matrix(cells, cand)
    I1s <- binary_entropy(drop(crossprod(G, prior))) - drop(crossprod(binary_entropy(G), prior))
    A_i <- if (same) gi$A else greedy_information(quad, prior, cand, M_SENSORS)$A
    A_d <- if (same) A_det else greedy_detection(quad, cand, M_SENSORS)
    ev <- rbind(evaluate_set(NAMES[["info"]], A_i, prior, G, cells, quad, cand, I1s, NA),
                evaluate_set(NAMES[["det"]], A_d, prior, G, cells, quad, cand, I1s, NA))
    SIGMA_L <<- old
    sens <- rbind(sens, data.frame(sigma_l = s, d_half = sqrt(s * log(2)), ev[, names(ev) != "seconds"]))
    sens_sets <- rbind(sens_sets,
                       data.frame(sigma_l = s, placement = NAMES[["info"]], m = seq_along(A_i), x = cand$x[A_i], y = cand$y[A_i]),
                       data.frame(sigma_l = s, placement = NAMES[["det"]], m = seq_along(A_d), x = cand$x[A_d], y = cand$y[A_d]))
  }
  write.csv(sens, file.path(OUTPUT, "sensitivity_sigma.csv"), row.names = FALSE)
  cat(sprintf("Sensitivity analysis computed in %.1f s\n", secs(t0)))

  # plots
  make_plots(cells, cand, I1, gi$A, A_det, curves, sens, sens_sets, idf, rec_ex, post_ex, sen_ex, gam_ex)

  # print
  cat(sprintf("Best single sensor for information: (%g, %g) km, I(L; B_j) = %.3f nats (P(B_j = 1) = %.3f)\n",
              cand$x[j_chk], cand$y[j_chk], I1[j_chk], P1[j_chk]))
  cat(sprintf("Best single sensor for detection:   (%g, %g) km, I(L; B_j) = %.3f nats (P(B_j = 1) = %.3f)\n",
              cand$x[which.max(P1)], cand$y[which.max(P1)], I1[which.max(P1)], max(P1)))
  cat(sprintf("Greedy of the cell-level model: %s (%s the same set)\n",
              paste(sprintf("(%g, %g)", cand$x[gc$A], cand$y[gc$A]), collapse = " "),
              if (setequal(gc$A, gi$A)) "" else "NOT"))
  cat("\nGreedy sets (I in nats):\n")
  print(format(curves, digits = 3), row.names = FALSE)
  cat("\nComparison of the two placements with", M_SENSORS, "sensors:\n")
  for (i in seq_len(nrow(comp))) cat(sprintf("  %-*s %s\n", max(nchar(NAMES)), comp$placement[i], comp$sensors[i]))
  num <- comp[, !(names(comp) %in% c("placement", "sensors"))]
  print(data.frame(quantity = names(num), information = signif(unlist(num[1, ]), 3),
                   detection = signif(unlist(num[2, ]), 3)), row.names = FALSE)
  cat("\nIdentification of the trajectories (rmse in degrees and km):\n")
  print(cbind(id_sum[, 1:2], round(id_sum[, -(1:2)], 3)), row.names = FALSE)
  for (nm in unname(NAMES)) {
    d <- idf[idf$placement == nm, ]
    cat(sprintf("  %-*s cells ever identified: %d; cells with ID_k > 0.5: %d (%.1f %% of the passages)\n",
                max(nchar(NAMES)), nm, sum(d$ID > 1e-9), sum(d$ID > .5), 100 * sum(d$pi[d$ID > .5])))
  }
  cat("\nReconstruction of the", nrow(f), "observed passages from the sensor answers (rmse in degrees and km):\n")
  print(cbind(rec_sum[, 1:3], round(rec_sum[, -(1:3)], 3)), row.names = FALSE)
  cat("Paired comparison over the passages (errors if detected; p-value of the Wilcoxon signed-rank test):\n")
  print(cbind(rec_test[, 1:3], signif(rec_test[, -(1:3)], 3)), row.names = FALSE)
  cat("Examples (figure 09f):\n")
  print(cbind(rec_ex[, c("placement", "passage_id", "region", "detected_by")],
              round(rec_ex[, c("P_pattern", "alpha_true", "alpha_hat", "p_true", "p_hat")], 2)), row.names = FALSE)
  cat("\nSensitivity to sigma_l (I in nats; I_cell_level = the same set with the cell-level model):\n")
  print(format(sens[, c("sigma_l", "d_half", "placement", "I", "I_cell_level", "I_over_H", "P_detected",
                        "rmse_p_detected", "rmse_alpha_detected", "err_region_detected", "redundancy")], digits = 3),
        row.names = FALSE)
  for (i in seq_len(nrow(sens))) cat(sprintf("  sigma_l = %-4g %-*s %s\n", sens$sigma_l[i], max(nchar(NAMES)), sens$placement[i], sens$sensors[i]))
  cat("Saved plots and csv in", OUTPUT, "\n")
}

main()
