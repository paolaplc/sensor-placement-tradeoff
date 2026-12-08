#!/usr/bin/env Rscript
# Lane placement: sensor placement for identifying the lane
#
# Author: paolapolanco
# Input : trajectory_space/probabilities/trajectory_probabilities.csv, trajectory_space/sensors/summary.csv,
#         trajectory_space/sensors/greedy_ratio.csv, trajectory_space/information/greedy_sets.csv,
#         trajectory_space/mapped_all_passages.csv
# Output: trajectory_space/information/  (09m, 09n, 09o, 09p, 09q, 09r, 09s, lane_placement*.csv)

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
source("plots/lane_placement.R")

PROB_CSV    <- "trajectory_space/probabilities/trajectory_probabilities.csv"
SUMMARY_CSV <- "trajectory_space/sensors/summary.csv"
GREEDY_CSV  <- "trajectory_space/sensors/greedy_ratio.csv"
INFO_CSV    <- "trajectory_space/information/greedy_sets.csv"
POINTS      <- "trajectory_space/mapped_all_passages.csv"
OUTPUT      <- "trajectory_space/information"

R_KM      <- 10      # radius of the cable disc [km]
D_ALPHA   <- 2.5     # cell width in alpha [deg]
D_P       <- 1.0     # cell height in p [km]
H_KM      <- 0.5     # candidate grid spacing [km]
RHO       <- 0.95    # maximal detection probability
SIGMA_L   <- 0.9     # sensor length scale [km^2]
N_SUB_A   <- 5       # sub-cells per cell in alpha
N_SUB_P   <- 10      # sub-cells per cell in p
M_SENSORS <- 5       # number of sensors
ETA_LANE  <- seq(0, 1, by = 0.05)   # weights of the detection term
ETA_SHOW  <- c(0, 0.2, 0.5)         # lane placements printed per lane
ETA_KEY   <- 0.2                    # lane placement shown in 09p
REGIONS   <- c("lane 1", "lane 2", "rest")
NAMES <- c(det = "detection placement", info = "information placement", lane = "lane information placement")
lane_name <- function(eta) if (eta == 0) NAMES[["lane"]] else sprintf("lane information + detection, η = %g", eta)

dir.create(OUTPUT, recursive = TRUE, showWarnings = FALSE)
deg2rad <- function(x) x * pi / 180


# ============================================================
# THEORY
# ============================================================

entropy <- function(p) {
  # entropy in nats
  -sum(xlogx(p))
}

joint_patterns_lines <- function(quad, prior, A, cand) {
  # joint distribution W[b, k] (independent given the line)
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
  # mutual information I(L; B_A)
  H_L <- entropy(colSums(W))
  I <- entropy(rowSums(W)) + H_L - entropy(W)
  list(I = I, H_L = H_L, H_L_given_B = H_L - I)
}

lane_information <- function(W, region) {
  # lane information I(G; B_A)
  S <- region_sums(W, region)
  entropy(rowSums(S)) + entropy(colSums(S)) - entropy(S)
}

values_after_adding <- function(quad, prior, cand, A, Gb, region) {
  # V, I(L; B) and I(G; B) after adding each candidate j
 
  a_rad <- deg2rad(quad$alpha_deg); J <- nrow(cand)
  H_L <- entropy(prior); H_G <- entropy(tapply(prior, factor(region, REGIONS), sum))
  Q <- matrix(1, nrow(quad), 1)
  for (j in A) {
    g <- drop(gamma_C(a_rad, quad$p_km, cand$x[j], cand$y[j]))
    Q <- cbind(Q * (1 - g), Q * g)
  }
  W <- rowsum(Q * quad$w, quad$k)
  reg <- match(region, REGIONS)
  P1 <- matrix(0, ncol(Q), J); S <- numeric(J)
  P1g <- lapply(REGIONS, function(g) matrix(0, ncol(Q), J))
  for (b in seq_along(Gb$rows)) {
    rows <- Gb$rows[[b]]; G <- Gb$G[[b]]
    Qw <- Q[rows, , drop = FALSE] * quad$w[rows]; kk <- quad$k[rows]
    for (k in unique(kk)) {
      r <- which(kk == k)
      W1 <- crossprod(Qw[r, , drop = FALSE], G[r, , drop = FALSE])
      S <- S + colSums(xlogx(W1)) + colSums(xlogx(pmax(W[k, ] - W1, 0)))
      P1 <- P1 + W1
      P1g[[reg[k]]] <- P1g[[reg[k]]] + W1
    }
  }
  P0 <- colSums(W) - P1
  H_B <- -colSums(xlogx(P1)) - colSums(xlogx(pmax(P0, 0)))
  H_GB <- numeric(J)
  for (g in seq_along(REGIONS)) {
    Wg <- colSums(W[reg == g, , drop = FALSE])
    H_GB <- H_GB - colSums(xlogx(P1g[[g]])) - colSums(xlogx(pmax(Wg - P1g[[g]], 0)))
  }
  out <- list(V = 1 - P0[1, ], I = H_B + H_L + S, I_G = H_B + H_G - H_GB)
  lapply(out, function(x) { x[A] <- NA; x })
}

lane_objective <- function(V, I_G, H_G, eta) {
  # combined objective J_G(A)
  eta * V + (1 - eta) * I_G / H_G
}

greedy_lane <- function(quad, prior, cand, Gb, region, eta, M) {
  # greedy on J_G
  H_G <- entropy(tapply(prior, factor(region, REGIONS), sum))
  A <- integer(0)
  for (m in seq_len(M)) {
    v <- values_after_adding(quad, prior, cand, A, Gb, region)
    Jv <- lane_objective(v$V, v$I_G, H_G, eta)
    Jv[is.na(Jv)] <- -Inf
    A <- c(A, which.max(Jv))
  }
  A
}

detection_probability <- function(quad, A, cand) {
  # detection probability of the set A
  a_rad <- deg2rad(quad$alpha_deg)
  miss <- rep(1, nrow(quad))
  for (j in A) miss <- miss * (1 - drop(gamma_C(a_rad, quad$p_km, cand$x[j], cand$y[j])))
  sum(quad$w * (1 - miss))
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
  # RMSE and misclassification rates
  Wr <- W[rows, , drop = FALSE]; Wr <- Wr / sum(Wr)
  est <- line_estimate(Wr, alpha_k, p_k)
  e <- line_errors(est[, "alpha"], est[, "p"], alpha_k, p_k)
  c(rmse_alpha = sqrt(sum(Wr * e$alpha^2)),
    rmse_p     = sqrt(sum(Wr * e$p^2)),
    err_cell   = 1 - sum(apply(Wr, 1, max)),
    err_region = 1 - sum(apply(region_sums(Wr, region), 1, max)))
}

pattern_probabilities <- function(G) {
  # pattern probabilities P[n, b]
  P <- matrix(1, nrow(G), 1)
  for (i in seq_len(ncol(G))) P <- cbind(P * (1 - G[, i]), P * G[, i])
  P
}

reconstruction <- function(W, alpha_k, p_k, region, P_line, alpha_true, p_true, k_true, region_true) {
  # reconstruct the observed passages from the sensor answers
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


paired_tests <- function(passages, placements, keys) {
  # paired Wilcoxon tests against the detection placement
  det <- passages[passages$placement == NAMES[["det"]], ]
  keep <- placements[!duplicated(keys) & keys != keys[placements == NAMES[["det"]]]]
  out <- do.call(rbind, lapply(keep, function(nm) {
    p <- passages[passages$placement == nm, ]
    do.call(rbind, lapply(c(offset = "err_p", direction = "err_alpha"), function(v)
      data.frame(placement = nm, error = if (v == "err_p") "offset" else "direction",
                 smaller = sum(p[[v]] < det[[v]]), passages = nrow(p),
                 p_value = wilcox.test(p[[v]], det[[v]], paired = TRUE)$p.value)))
  }))
  out$significant <- out$p_value < 0.05 / nrow(out)
  out
}

# ============================================================
# HELPERS
# ============================================================

xlogx <- function(x) { y <- x * log(x); y[!(x > 0) | is.na(x)] <- 0; y }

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

gamma_blocks <- function(quad, cand, block = 60) {
  # gamma_C for all sub-cells and candidates, in blocks
  a_rad <- deg2rad(quad$alpha_deg)
  rows <- split(seq_len(nrow(quad)), (quad$k - 1) %/% block)
  list(rows = unname(rows), G = lapply(unname(rows), function(r) gamma_C(a_rad[r], quad$p_km[r], cand$x, cand$y)))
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

set_label <- function(cand, A) paste(sprintf("(%g, %g)", cand$x[A], cand$y[A]), collapse = " ")
secs <- function(t0) as.numeric(Sys.time() - t0, units = "secs")

# ============================================================
# MAIN
# ============================================================

evaluate_set <- function(name, A, prior, cells, quad, cand, f, Lambda_rate) {
  # evaluate the set A, split into lane and cell information
  W <- joint_patterns_lines(quad, prior, A, cand)
  mi <- mutual_information(W)
  I_G <- lane_information(W, cells$region)
  V <- detection_probability(quad, A, cand)
  det <- estimation_errors(W, cells$alpha_deg, cells$p_km, cells$region, rows = -1)
  P_line <- pattern_probabilities(gamma_C(deg2rad(f$alpha_deg), f$p_km, cand$x[A], cand$y[A]))
  r <- reconstruction(W, cells$alpha_deg, cells$p_km, cells$region, P_line, f$alpha_deg, f$p_km, f$k, f$region)
  observed <- function(keep) {
    d <- r[keep, ]; w <- d$P_detected / sum(d$P_detected)
    c(passages = nrow(d), P_detected = mean(d$P_detected), rmse_alpha = sqrt(sum(w * d$err_alpha^2)),
      rmse_p = sqrt(sum(w * d$err_p^2)), correct_cell = sum(w * d$cell_ok), correct_lane = sum(w * d$lane_ok))
  }
  by_lane <- do.call(rbind, lapply(c("lane 1", "lane 2", "all"), function(g)
    data.frame(placement = name, lane = g, t(observed(if (g == "all") rep(TRUE, nrow(f)) else f$region == g)))))
  all <- by_lane[by_lane$lane == "all", ]
  passages <- data.frame(placement = name, passage = seq_len(nrow(f)), region = f$region,
                         P_detected = r$P_detected, err_alpha = r$err_alpha, err_p = r$err_p)
  row <- data.frame(placement = name, sensors = set_label(cand, A), V = V, missed_per_day = Lambda_rate * (1 - V),
                    I = mi$I, I_lane = I_G, I_within_lane = mi$I - I_G,
                    P_correct_lane_if_detected = 1 - det[["err_region"]],
                    rmse_alpha_if_detected = det[["rmse_alpha"]], rmse_p_if_detected = det[["rmse_p"]],
                    obs_P_detected = all$P_detected, obs_rmse_alpha_if_detected = all$rmse_alpha,
                    obs_rmse_p_if_detected = all$rmse_p, obs_correct_cell_if_detected = all$correct_cell,
                    obs_correct_lane_if_detected = all$correct_lane)
  list(row = row, by_lane = by_lane, passages = passages)
}

main <- function() {
  cells <- read.csv(PROB_CSV)
  stopifnot(all(cells$k == seq_len(nrow(cells))), all(cells$region %in% REGIONS))
  prior <- cells$pi
  cand <- candidate_grid_h(H_KM, R_KM)
  quad <- subcell_points(cells)
  H_L <- entropy(prior); H_G <- entropy(tapply(prior, factor(cells$region, REGIONS), sum))
  s7 <- read.csv(SUMMARY_CSV)
  Lambda_rate <- s7$ratio[s7$quantity == "Lambda_rate (passages per day)"]
  f <- read.csv(POINTS)
  f <- f[abs(f$p_km) <= R_KM, ]
  f$k <- cell_of_line(cells, f$alpha_deg, f$p_km)
  stopifnot(!anyNA(f$k))
  f$region <- cells$region[f$k]
  cat(sprintf("Cells K = %d, candidates J = %d, H(L) = %.3f nats, H(G) = %.3f nats, Lambda_rate = %.1f passages per day\n",
              nrow(cells), nrow(cand), H_L, H_G, Lambda_rate))

  # detection and information placements
  g7 <- read.csv(GREEDY_CSV)
  gi <- read.csv(INFO_CSV); gi <- gi[gi$placement == NAMES[["info"]], ]
  sets <- list(which_candidate(cand, g7$x_km, g7$y_km), which_candidate(cand, gi$x_km, gi$y_km))
  names(sets) <- c(NAMES[["det"]], NAMES[["info"]])

  # greedy on J_G for every eta in ETA_LANE
  Gb <- gamma_blocks(quad, cand)
  t0 <- Sys.time()
  for (eta in ETA_LANE) sets[[lane_name(eta)]] <- greedy_lane(quad, prior, cand, Gb, cells$region, eta, M_SENSORS)
  t_greedy <- secs(t0) / length(ETA_LANE)

  # evaluation
  done <- list()
  ev <- lapply(names(sets), function(nm) {
    key <- paste(sort(sets[[nm]]), collapse = "-")
    if (is.null(done[[key]])) done[[key]] <<- evaluate_set(nm, sets[[nm]], prior, cells, quad, cand, f, Lambda_rate)
    e <- done[[key]]
    e$row$placement <- nm; e$row$sensors <- set_label(cand, sets[[nm]]); e$by_lane$placement <- nm
    e$passages$placement <- nm
    e
  })
  tab <- do.call(rbind, lapply(ev, `[[`, "row"))
  tab <- cbind(tab["placement"], eta = c(NA, NA, ETA_LANE), tab[-1])
  by_lane <- do.call(rbind, lapply(ev, `[[`, "by_lane"))
  passages <- do.call(rbind, lapply(ev, `[[`, "passages"))
  tests <- paired_tests(passages, names(sets), sapply(sets, function(A) paste(sort(A), collapse = "-")))
  sets_out <- do.call(rbind, lapply(names(sets), function(nm)
    data.frame(placement = nm, m = seq_along(sets[[nm]]), x_km = cand$x[sets[[nm]]], y_km = cand$y[sets[[nm]]])))
  # check: detection matches candidate_sensors.R
  if (abs(tab$V[1] - g7$P_detected[nrow(g7)]) > 1e-3) warning("V of the detection placement differs from greedy_ratio.csv")

  write.csv(tab, file.path(OUTPUT, "lane_placement.csv"), row.names = FALSE)
  write.csv(by_lane, file.path(OUTPUT, "lane_placement_by_lane.csv"), row.names = FALSE)
  write.csv(sets_out, file.path(OUTPUT, "lane_placement_sensors.csv"), row.names = FALSE)
  write.csv(passages, file.path(OUTPUT, "lane_placement_passages.csv"), row.names = FALSE)
  write.csv(tests, file.path(OUTPUT, "lane_placement_tests.csv"), row.names = FALSE)

  # plots
  shown <- c(NAMES[["det"]], NAMES[["info"]], sapply(ETA_SHOW, lane_name))
  make_plots(tab, by_lane, sets_out, shown, passages)

  # print
  cat(sprintf("Greedy on J_G: %.1f s per value of eta\n\n", t_greedy))
  cat("The placements (V = P(detected); information in nats: I = I_lane + I_within_lane):\n")
  print(cbind(tab[, c("placement", "sensors")], round(tab[, c("V", "missed_per_day", "I", "I_lane", "I_within_lane")], 4)),
        row.names = FALSE)
  cat("\nWhat the placements give (model: detected passages; obs: the observed passages if detected):\n")
  print(cbind(tab["placement"], round(tab[, c("P_correct_lane_if_detected", "rmse_alpha_if_detected", "rmse_p_if_detected",
                                              "obs_P_detected", "obs_rmse_alpha_if_detected", "obs_rmse_p_if_detected",
                                              "obs_correct_cell_if_detected", "obs_correct_lane_if_detected")], 3)),
        row.names = FALSE)
  cat("\nObserved passages per lane (if detected):\n")
  bl <- by_lane[by_lane$placement %in% shown, ]
  print(cbind(bl[, c("placement", "lane", "passages")], round(bl[, c("P_detected", "rmse_alpha", "rmse_p",
                                                                      "correct_cell", "correct_lane")], 3)),
        row.names = FALSE)
  cat(sprintf("\nPassage by passage against the detection placement (Wilcoxon signed-rank, Bonferroni level %.4f):\n",
              0.05 / nrow(tests)))
  print(data.frame(set = sub("lane information \\+ detection, ", "", tests$placement), error = tests$error,
                   smaller = sprintf("%d of %d", tests$smaller, tests$passages), p_value = signif(tests$p_value, 2),
                   significant = tests$significant), row.names = FALSE)
  cat("Saved plots and csv in", OUTPUT, "\n")
}

main()
