#!/usr/bin/env Rscript
# Candidate sensor locations and greedy placement of M sensors (Kim 2025)
#
# Author: paolapolanco
# Input : trajectory_space/probabilities/trajectory_probabilities.csv, trajectory_space/probabilities/summary.csv,
#         trajectory_space/mapped_all_passages.csv
# Output: trajectory_space/sensors/  (plots + csv)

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
source("plots/candidate_sensors.R")

PROB_CSV    <- "trajectory_space/probabilities/trajectory_probabilities.csv"
SUMMARY_CSV <- "trajectory_space/probabilities/summary.csv"
POINTS      <- "trajectory_space/mapped_all_passages.csv"
OUTPUT      <- "trajectory_space/sensors"

R_KM      <- 10      # radius of the cable disc [km]
D_ALPHA   <- 2.5     # cell width in alpha [deg]
D_P       <- 1.0     # cell height in p [km]
H_KM      <- 0.5     # candidate grid spacing [km]
M_SENSORS <- 5       # number of sensors M
RHO       <- 0.95    # maximal detection probability
SIGMA_L   <- 0.9     # sensor length scale [km^2]
N_SUB_A   <- 5       # sub-cells per cell in alpha
N_SUB_P   <- 10      # sub-cells per cell in p
H_CHECK   <- c(1, 0.5, 0.25)   # spacings for the resolution check
RUN_PAIRS <- TRUE    # exhaustive pair search to compare with greedy

dir.create(OUTPUT, recursive = TRUE, showWarnings = FALSE)
deg2rad <- function(x) x * pi / 180


# ============================================================
# THEORY 
# ============================================================

candidate_grid <- function(h, R) {
  # candidate grid inside the disc
 x <- seq(-R, R, by = h)
  g <- expand.grid(x = x, y = x)
  g[g$x^2 + g$y^2 <= R^2 + 1e-9, ]
}

gamma_C <- function(alpha_rad, p, ax, ay) {
  # Kim's sensor model: detection probability of line l by a sensor at (ax, ay)
  delta <- p - outer(cos(alpha_rad), ax) - outer(sin(alpha_rad), ay)
  RHO * exp(-delta^2 / SIGMA_L)
}

quadrature_points <- function(cells, pi_k, n_a, n_p) {
  # sub-cell quadrature points and weights
  da <- (seq_len(n_a) - (n_a + 1) / 2) * D_ALPHA / n_a
  dp <- (seq_len(n_p) - (n_p + 1) / 2) * D_P / n_p
  off <- expand.grid(da = da, dp = dp)
  n <- nrow(off)
  idx <- rep(seq_len(nrow(cells)), each = n)
  data.frame(k = cells$k[idx],
            alpha_deg = cells$alpha_deg[idx] + rep(off$da, nrow(cells)),
            p_km = cells$p_km[idx] + rep(off$dp, nrow(cells)),
            w = pi_k[idx] / n)
}

marginal_gains <- function(G, w, q, rate) {
  # marginal gain Delta_j(A) of every candidate
  rate * drop(crossprod(G, w * q))
}

greedy <- function(M, all_gains, gamma_of, S) {
  # greedy algorithm (Kim 2025, Algorithm 1)
  q <- rep(1, S); A <- integer(0); Fv <- numeric(0); gain <- numeric(0); Fcur <- 0
  for (m in seq_len(M)) {
    g <- all_gains(q)
    g[A] <- -Inf
    j <- which.max(g)
    A <- c(A, j); gain <- c(gain, g[j]); Fcur <- Fcur + g[j]; Fv <- c(Fv, Fcur)
    q <- q * (1 - gamma_of(j))
  }
  list(A = A, F = Fv, gain = gain, q = q, last_gains = all_gains(q))
}

objective <- function(q, w, rate) {
  # detection objective and approximate void probability
  Fv <- rate * sum(w * (1 - q))
  list(F = Fv, P = Fv / rate, missed = rate - Fv, log_nu_approx = -(rate - Fv))
}

online_bound <- function(F_A, gains_at_A, M) {
  # online (1 - 1/e) bound (Krause 2008)
 F_A + sum(sort(gains_at_A, decreasing = TRUE)[seq_len(M)])
}

pair_values <- function(F_single, C, rate) {
  # value of every pair of sensors
  P <- outer(F_single, F_single, "+") - rate * C
  diag(P) <- -Inf
  P
}


# ============================================================
# HELPERS 
# ============================================================

make_gain_functions <- function(quad, cand, rate, block = 200) {
  # gamma_C computed in blocks of candidates (too large to store)
  a_rad <- deg2rad(quad$alpha_deg)
  blocks <- split(seq_len(nrow(cand)), ceiling(seq_len(nrow(cand)) / block))
  list(
    all_gains = function(q) {
      unlist(lapply(blocks, function(b)
        marginal_gains(gamma_C(a_rad, quad$p_km, cand$x[b], cand$y[b]), quad$w, q, rate)),
        use.names = FALSE)
    },
    gamma_of = function(j) drop(gamma_C(a_rad, quad$p_km, cand$x[j], cand$y[j])),
    cross = function(keep) {

      G <- gamma_C(a_rad, quad$p_km, cand$x[keep], cand$y[keep])
      crossprod(G * quad$w, G)
    }
  )
}

run_greedy <- function(quad, cand, rate, M = M_SENSORS) {
  fn <- make_gain_functions(quad, cand, rate)
  single <- fn$all_gains(rep(1, nrow(quad)))
  gr <- greedy(M, fn$all_gains, fn$gamma_of, nrow(quad))
  list(fn = fn, single = single, gr = gr)
}

region_of <- function(alpha_deg, p_km) {
  ifelse(alpha_deg < 30 & p_km < 0, "lane 1",
         ifelse(alpha_deg >= 30 & alpha_deg < 70 & p_km > 0, "lane 2", "rest"))
}


# ============================================================
# MAIN
# ============================================================

main <- function() {
  cells <- read.csv(PROB_CSV)
  sm <- read.csv(SUMMARY_CSV)
  rates <- list(ratio = sm$ratio[1], median = sm$median[1])

  cand <- candidate_grid(H_KM, R_KM)
  J <- nrow(cand)
  quad <- list(ratio  = quadrature_points(cells, cells$pi, N_SUB_A, N_SUB_P),
               median = quadrature_points(cells, cells$pi_med, N_SUB_A, N_SUB_P))
  S <- nrow(quad$ratio)
  cat(sprintf("Candidates: J = %d (h = %g km, disc R = %g km); pi R^2 / h^2 = %.1f\n",
              J, H_KM, R_KM, pi * R_KM^2 / H_KM^2))
  cat(sprintf("Quadrature: S = %d points (%d sub-cells per cell)\n", S, N_SUB_A * N_SUB_P))
  stopifnot(abs(sum(quad$ratio$w) - 1) < 1e-9, abs(sum(quad$median$w) - 1) < 1e-9)

  # greedy for both summaries of trajectory_probabilities.R
  res <- lapply(names(quad), function(nm) {
    cat(sprintf("Greedy with the %s summary ...\n", nm))
    run_greedy(quad[[nm]], cand, rates[[nm]])
  })
  names(res) <- names(quad)

  out_tabs <- list(); bounds <- list()
  for (nm in names(res)) {
    gr <- res[[nm]]$gr; rate <- rates[[nm]]; q <- quad[[nm]]
    # check: F from the gains equals F evaluated directly
    ob <- objective(gr$q, q$w, rate)
    stopifnot(abs(ob$F - tail(gr$F, 1)) < 1e-8 * rate)
    # check: gains decrease
    stopifnot(all(diff(gr$gain) <= 1e-12))
    bounds[[nm]] <- online_bound(tail(gr$F, 1), gr$last_gains, M_SENSORS)
    obs <- lapply(seq_along(gr$A), function(m) {
      qm <- Reduce(`*`, lapply(gr$A[seq_len(m)], function(j) 1 - res[[nm]]$fn$gamma_of(j)))
      objective(qm, q$w, rate)
    })
    out_tabs[[nm]] <- data.frame(
      m = seq_along(gr$A), x_km = cand$x[gr$A], y_km = cand$y[gr$A], gain = gr$gain,
      F = gr$F, P_detected = sapply(obs, `[[`, "P"), missed = sapply(obs, `[[`, "missed"),
      log_nu_approx = sapply(obs, `[[`, "log_nu_approx"))
    write.csv(out_tabs[[nm]], file.path(OUTPUT, paste0("greedy_", nm, ".csv")), row.names = FALSE)

    # detection probability per region (lane 1, lane 2, rest)
    reg <- region_of(q$alpha_deg, q$p_km)
    reg_tab <- tapply(seq_len(S), reg, function(s) sum(q$w[s] * (1 - gr$q[s])) / sum(q$w[s]))
    out_tabs[[paste0(nm, "_regions")]] <- reg_tab
  }

  # single-sensor values
  single <- data.frame(x_km = cand$x, y_km = cand$y,
                       F_ratio = res$ratio$single, P_ratio = res$ratio$single / rates$ratio,
                       F_median = res$median$single, P_median = res$median$single / rates$median)
  write.csv(single, file.path(OUTPUT, "single_sensor_values.csv"), row.names = FALSE)

  # check 1: cell centres instead of sub-cells
  quad1 <- quadrature_points(cells, cells$pi, 1, 1)
  g1 <- run_greedy(quad1, cand, rates$ratio)$gr
  q_ref <- Reduce(`*`, lapply(g1$A, function(j) 1 - res$ratio$fn$gamma_of(j)))
  F_centre_true <- objective(q_ref, quad$ratio$w, rates$ratio)$F

  # check 2: exhaustive search over all pairs (M = 2)
  pair_txt <- NULL
  if (RUN_PAIRS) {
    s1 <- res$ratio$single
    keep <- which(s1 >= res$ratio$gr$F[2] - max(s1))
    C <- res$ratio$fn$cross(keep)
    P2 <- pair_values(s1[keep], C, rates$ratio)
    best <- keep[which(P2 == max(P2), arr.ind = TRUE)[1, ]]
    F2_greedy <- res$ratio$gr$F[2]
    pair_txt <- sprintf("Pairs (ratio, %d of %d candidates needed): best F = %.2f at (%g, %g) + (%g, %g); greedy F(A_2) = %.2f = %.1f %% of optimum",
                        length(keep), J, max(P2), cand$x[best[1]], cand$y[best[1]],
                        cand$x[best[2]], cand$y[best[2]], F2_greedy, 100 * F2_greedy / max(P2))
  }

  # check 3: resolution of the candidate grid
  res_h <- sapply(H_CHECK, function(h) {
    if (isTRUE(all.equal(h, H_KM))) return(c(h = h, J = J, F_M = tail(res$ratio$gr$F, 1)))
    cat(sprintf("Resolution check: greedy with h = %g km ...\n", h))
    ch <- candidate_grid(h, R_KM)
    g <- run_greedy(quad$ratio, ch, rates$ratio)$gr
    c(h = h, J = nrow(ch), F_M = tail(g$F, 1))
  })
  res_h <- as.data.frame(t(res_h))
  write.csv(res_h, file.path(OUTPUT, "resolution_check.csv"), row.names = FALSE)

  # summary
  summ <- data.frame(
    quantity = c("Lambda_rate (passages per day)", "J candidates", "S quadrature points",
                 "best single sensor x [km]", "best single sensor y [km]",
                 "best single F (per day)", "best single P(detected)",
                 "median single P(detected)",
                 sprintf("F(A_%d) (per day)", M_SENSORS), sprintf("P(detected), M = %d", M_SENSORS),
                 "P(detected | lane 1)", "P(detected | lane 2)", "P(detected | rest)",
                 "online bound on F(A*)", "greedy / bound"),
    ratio = c(rates$ratio, J, S, cand$x[which.max(single$F_ratio)], cand$y[which.max(single$F_ratio)],
              max(single$F_ratio), max(single$P_ratio), median(single$P_ratio),
              tail(res$ratio$gr$F, 1), tail(out_tabs$ratio$P_detected, 1),
              out_tabs$ratio_regions[c("lane 1", "lane 2", "rest")],
              bounds$ratio, tail(res$ratio$gr$F, 1) / bounds$ratio),
    median = c(rates$median, J, S, cand$x[which.max(single$F_median)], cand$y[which.max(single$F_median)],
               max(single$F_median), max(single$P_median), median(single$P_median),
               tail(res$median$gr$F, 1), tail(out_tabs$median$P_detected, 1),
               out_tabs$median_regions[c("lane 1", "lane 2", "rest")],
               bounds$median, tail(res$median$gr$F, 1) / bounds$median))
  write.csv(summ, file.path(OUTPUT, "summary.csv"), row.names = FALSE)

  # plots
  make_plots(cand, res$ratio, quad$ratio, cells, rates$ratio, bounds$ratio, out_tabs)

  # print
  for (nm in names(res)) {
    cat(sprintf("\nGreedy, %s (Lambda_rate = %.1f per day):\n", nm, rates[[nm]]))
    print(format(out_tabs[[nm]], digits = 3), row.names = FALSE)
    cat(sprintf("Detected per region: lane 1 %.2f, lane 2 %.2f, rest %.2f;  online bound F(A*) <= %.2f\n",
                out_tabs[[paste0(nm, "_regions")]]["lane 1"], out_tabs[[paste0(nm, "_regions")]]["lane 2"],
                out_tabs[[paste0(nm, "_regions")]]["rest"], bounds[[nm]]))
  }
  same <- length(intersect(res$ratio$gr$A, res$median$gr$A))
  cat(sprintf("\nSensors chosen by both summaries: %d of %d\n", same, M_SENSORS))
  cat(sprintf("Cell centres instead of sub-cells: F = %.2f (sub-cell greedy %.2f, loss %.1f %%)\n",
              F_centre_true, tail(res$ratio$gr$F, 1), 100 * (1 - F_centre_true / tail(res$ratio$gr$F, 1))))
  if (!is.null(pair_txt)) cat(pair_txt, "\n")
  cat("Resolution check (ratio):\n"); print(res_h, row.names = FALSE)
  cat("Saved plots and csv in", OUTPUT, "\n")
}

main()
