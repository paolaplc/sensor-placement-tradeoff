#!/usr/bin/env Rscript
# Combined placement: trade-off between detection and identification
#
# Author: paolapolanco
# Input : trajectory_space/probabilities/trajectory_probabilities.csv, trajectory_space/sensors/summary.csv,
#         trajectory_space/sensors/greedy_ratio.csv, trajectory_space/information/greedy_sets.csv,
#         trajectory_space/mapped_all_passages.csv
# Output: trajectory_space/information/  (09j, 09k, 09l, tradeoff_*.csv)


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
source("plots/combined_placement.R")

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
ETA       <- seq(0, 1, by = 0.05)        # weights of the detection term
SWAP_ETA  <- c(0, 0.25, 0.5, 0.75, 1)    # weights improved by swaps
TAU_SHARE <- c(0.97, 0.98, 0.99, 1)      # constraint levels for V(A)
N_RANDOM  <- 1000    # random sets for comparison
SEED      <- 1
NAMES <- c(info = "information placement", det = "detection placement", comb = "combined placement",
           bal = "balanced placement")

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
  # joint distribution W[b, k] = P(B_A = b, L = k)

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

detection_probability <- function(quad, A, cand) {
  # detection probability of the set A

  a_rad <- deg2rad(quad$alpha_deg)
  miss <- rep(1, nrow(quad))
  for (j in A) miss <- miss * (1 - drop(gamma_C(a_rad, quad$p_km, cand$x[j], cand$y[j])))
  sum(quad$w * (1 - miss))
}

values_after_adding <- function(quad, prior, cand, A, Gb) {
  # V(A + j) and I(L; B_{A + j}) for every candidate j

  a_rad <- deg2rad(quad$alpha_deg); K <- length(prior); J <- nrow(cand); H_L <- entropy(prior)
  Q <- matrix(1, nrow(quad), 1)
  for (j in A) {
    g <- drop(gamma_C(a_rad, quad$p_km, cand$x[j], cand$y[j]))
    Q <- cbind(Q * (1 - g), Q * g)
  }
  W <- rowsum(Q * quad$w, quad$k)
  P1 <- matrix(0, ncol(Q), J); S <- numeric(J)
  for (b in seq_along(Gb$rows)) {
    rows <- Gb$rows[[b]]; G <- Gb$G[[b]]
    Qw <- Q[rows, , drop = FALSE] * quad$w[rows]; kk <- quad$k[rows]
    for (k in unique(kk)) {
      r <- which(kk == k)
      W1 <- crossprod(Qw[r, , drop = FALSE], G[r, , drop = FALSE])
      S <- S + colSums(xlogx(W1)) + colSums(xlogx(pmax(W[k, ] - W1, 0)))
      P1 <- P1 + W1
    }
  }
  P0 <- colSums(W) - P1
  I <- -colSums(xlogx(P1)) - colSums(xlogx(pmax(P0, 0))) + H_L + S
  V <- 1 - P0[1, ]
  I[A] <- NA; V[A] <- NA
  list(V = V, I = I)
}

combined_objective <- function(V, I, H_L, eta) {
  # combined objective J(A) = eta V(A) + (1 - eta) I(L; B_A) / H(L)
  eta * V + (1 - eta) * I / H_L
}

greedy_combined <- function(values, eta, H_L, M) {
  # greedy on J

  A <- integer(0)
  for (m in seq_len(M)) {
    v <- values(A)
    Jv <- combined_objective(v$V, v$I, H_L, eta)
    Jv[is.na(Jv)] <- -Inf
    A <- c(A, which.max(Jv))
  }
  A
}

swap_neighbours <- function(values, A) {
  # all sets that differ from A in one sensor
  do.call(rbind, lapply(seq_along(A), function(i) {
    v <- values(A[-i])
    j <- setdiff(which(!is.na(v$V)), A)
    data.frame(out = i, j = j, V = v$V[j], I = v$I[j])
  }))
}

set_values <- function(values, A) {
  # V(A) and I(L; B_A) of the set A
  m <- length(A); v <- values(A[-m])
  c(V = v$V[A[m]], I = v$I[A[m]])
}

swap_search <- function(values, A, score) {
  # local search by single swaps
  
  swaps <- 0
  repeat {
    now <- set_values(values, A)
    nb <- swap_neighbours(values, A)
    s <- score(nb$V, nb$I)
    best <- which.max(s)
    if (!length(best) || s[best] <= score(now[["V"]], now[["I"]]) + 1e-12) break
    A[nb$out[best]] <- nb$j[best]
    swaps <- swaps + 1
  }
  list(A = A, swaps = swaps)
}

pareto_front <- function(V, I) {
  # non-dominated points
  o <- order(-V, -I)
  keep <- logical(length(V)); best_I <- -Inf
  for (i in o) if (I[i] > best_I + 1e-12) { keep[i] <- TRUE; best_I <- I[i] }
  keep
}

front_gaps <- function(V0, I0, V, I) {
  # distance from (V0, I0) to the best points

  c(gap_I = max(c(I0, I[V >= V0 - 1e-12])) - I0, gap_V = max(c(V0, V[I >= I0 - 1e-12])) - V0)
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
  # RMSE and misclassification rates of the reconstructed line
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

remember <- function(f) {
  # cache f(A) for every set A
  store <- new.env()
  key <- function(A) paste0("A", paste(sort(A), collapse = "-"))
  list(get = function(A) {
         k <- key(A)
         if (is.null(store[[k]])) store[[k]] <- c(list(B = sort(A)), f(A))
         store[[k]]
       },
       all = function() mget(ls(store), envir = store))
}

set_label <- function(cand, A) paste(sprintf("(%g, %g)", cand$x[A], cand$y[A]), collapse = " ")
eta_range <- function(e) if (min(e) == max(e)) sprintf("\u03b7 = %g", e[1]) else sprintf("\u03b7 = %g\u2013%g", min(e), max(e))
secs <- function(t0) as.numeric(Sys.time() - t0, units = "secs")


# ============================================================
# MAIN
# ============================================================

evaluate_set <- function(A, prior, cells, quad, cand, f, H_L, Lambda_rate) {
  # evaluate the set A in the model and on the observed passages
  W <- joint_patterns_lines(quad, prior, A, cand)
  mi <- mutual_information(W)
  V <- detection_probability(quad, A, cand)
  all <- estimation_errors(W, cells$alpha_deg, cells$p_km, cells$region)
  det <- estimation_errors(W, cells$alpha_deg, cells$p_km, cells$region, rows = -1)
  P_line <- pattern_probabilities(gamma_C(deg2rad(f$alpha_deg), f$p_km, cand$x[A], cand$y[A]))
  r <- reconstruction(W, cells$alpha_deg, cells$p_km, cells$region, P_line, f$alpha_deg, f$p_km, f$k, f$region)
  w <- r$P_detected / sum(r$P_detected)
  data.frame(sensors = set_label(cand, A), V = V, missed_per_day = Lambda_rate * (1 - V),
             I = mi$I, I_over_H = mi$I / H_L, P_correct_cell = 1 - all[["err_cell"]],
             P_correct_lane_if_detected = 1 - det[["err_region"]],
             rmse_alpha_if_detected = det[["rmse_alpha"]], rmse_p_if_detected = det[["rmse_p"]],
             obs_P_detected = mean(r$P_detected),
             obs_rmse_alpha_if_detected = sqrt(sum(w * r$err_alpha^2)),
             obs_rmse_p_if_detected = sqrt(sum(w * r$err_p^2)),
             obs_correct_cell_if_detected = sum(w * r$cell_ok),
             obs_correct_lane_if_detected = sum(w * r$lane_ok))
}

main <- function() {
  set.seed(SEED)
  cells <- read.csv(PROB_CSV)
  stopifnot(all(cells$k == seq_len(nrow(cells))))
  prior <- cells$pi
  cand <- candidate_grid_h(H_KM, R_KM)
  quad <- subcell_points(cells)
  H_L <- entropy(prior)
  s7 <- read.csv(SUMMARY_CSV)
  Lambda_rate <- s7$ratio[s7$quantity == "Lambda_rate (passages per day)"]
  f <- read.csv(POINTS)
  f <- f[abs(f$p_km) <= R_KM, ]
  f$k <- cell_of_line(cells, f$alpha_deg, f$p_km)
  stopifnot(!anyNA(f$k))
  f$region <- cells$region[f$k]
  cat(sprintf("Cells K = %d, candidates J = %d, H(L) = %.3f nats, Lambda_rate = %.1f passages per day\n",
              nrow(cells), nrow(cand), H_L, Lambda_rate))

  Gb <- gamma_blocks(quad, cand)
  values <- remember(function(A) values_after_adding(quad, prior, cand, A, Gb))

  # greedy on J for every eta
  t0 <- Sys.time()
  sets <- lapply(ETA, function(eta) greedy_combined(values$get, eta, H_L, M_SENSORS))
  t_greedy <- secs(t0)
  # checks: eta = 1 is the detection placement, eta = 0 the information placement
  g7 <- read.csv(GREEDY_CSV)
  stopifnot(all(sets[[length(ETA)]] == which_candidate(cand, g7$x_km, g7$y_km)))
  gi <- read.csv(INFO_CSV); gi <- gi[gi$placement == NAMES[["info"]], ]
  if (!all(sets[[1]] == which_candidate(cand, gi$x_km, gi$y_km)))
    warning("eta = 0 does not give the sensors of greedy_sets.csv; run information_placement.R again")

  # the value of every greedy set
  curve <- do.call(rbind, lapply(seq_along(ETA), function(i) {
    A <- sets[[i]]; v <- set_values(values$get, A)
    data.frame(eta = ETA[i], set = paste(sort(A), collapse = "-"), sensors = set_label(cand, A),
               V = v[["V"]], missed_per_day = Lambda_rate * (1 - v[["V"]]), I = v[["I"]], I_over_H = v[["I"]] / H_L,
               J = combined_objective(v[["V"]], v[["I"]], H_L, ETA[i]))
  }))

  # neighbours of the greedy sets
  ids <- unique(curve$set)
  cat(sprintf("Swaps around the %d distinct greedy sets, then a swap search for %d weights (the slow part):\n",
              length(ids), length(SWAP_ETA)))
  t0 <- Sys.time()
  nbs <- setNames(lapply(seq_along(ids), function(i) {
    nb <- swap_neighbours(values$get, sets[[match(ids[i], curve$set)]])
    cat(sprintf("  set %d of %d (%.0f s so far)\n", i, length(ids), secs(t0)))
    nb
  }), ids)
  # local search by swaps on J, starting from the greedy set of the same eta
  swp <- do.call(rbind, lapply(SWAP_ETA, function(eta) {
    i <- which.min(abs(ETA - eta))
    sw <- swap_search(values$get, sets[[i]], function(V, I) combined_objective(V, I, H_L, ETA[i]))
    vs <- set_values(values$get, sw$A)
    cat(sprintf("  eta = %.2f: %d swaps (%.0f s so far)\n", ETA[i], sw$swaps, secs(t0)))
    data.frame(eta = ETA[i], sensors = curve$sensors[i], V = curve$V[i], I = curve$I[i], J = curve$J[i],
               swaps = sw$swaps, sensors_after_swaps = set_label(cand, sw$A), V_after_swaps = vs[["V"]],
               I_after_swaps = vs[["I"]], J_after_swaps = combined_objective(vs[["V"]], vs[["I"]], H_L, ETA[i]))
  }))
  t_swap <- secs(t0)

  # constrained problem: max I subject to V >= tau
  every <- function() {
    e <- Filter(function(x) length(x$B) == M_SENSORS - 1, values$all())
    do.call(rbind, lapply(e, function(x) {
      j <- which(!is.na(x$V))
      data.frame(set = vapply(j, function(jj) paste(sort(c(x$B, jj)), collapse = "-"), ""), V = x$V[j], I = x$I[j])
    }))
  }
  V_best <- max(every()$V)
  t0 <- Sys.time()
  cons <- do.call(rbind, lapply(sort(TAU_SHARE, decreasing = TRUE), function(sh) {
    tau <- sh * V_best
    ok <- which(curve$V >= tau - 1e-12)
    g <- if (length(ok)) ok[which.max(curve$I[ok])] else NA_integer_
    e <- every(); e <- e[e$V >= tau - 1e-12, ]
    A0 <- as.integer(strsplit(e$set[which.max(e$I)], "-")[[1]])
    sw <- swap_search(values$get, A0, function(V, I) ifelse(V >= tau - 1e-12, I, -Inf))
    vs <- set_values(values$get, sw$A)
    data.frame(tau_share = sh, tau = tau, eta_of_greedy_set = curve$eta[g], V_greedy = curve$V[g], I_greedy = curve$I[g],
               swaps = sw$swaps, sensors = set_label(cand, sw$A),
               set = paste(sort(sw$A), collapse = "-"), V = vs[["V"]], I = vs[["I"]], I_over_H = vs[["I"]] / H_L)
  }))
  cons <- cons[order(cons$tau_share), ]
  t_cons <- secs(t0)

  # random sets of M sensors, for comparison
  t0 <- Sys.time()
  rnd <- do.call(rbind, lapply(seq_len(N_RANDOM), function(i) {
    A <- sample(nrow(cand), M_SENSORS)
    data.frame(set = paste(sort(A), collapse = "-"), V = detection_probability(quad, A, cand),
               I = mutual_information(joint_patterns_lines(quad, prior, A, cand))$I)
  }))
  t_rnd <- secs(t0)

  # all evaluated sets and the best trade-off curve
  ev <- every()
  ev <- ev[!duplicated(ev$set), ]
  pts <- rbind(data.frame(source = "swap", ev[, c("set", "V", "I")]), data.frame(source = "random", rnd))
  front <- pts[pareto_front(pts$V, pts$I), ]
  front <- front[order(front$V), ]
  I_best <- max(pts$I); V_best <- max(pts$V)
  # balanced placement
  b <- which.max(pmin(pts$V / V_best, pts$I / I_best))
  A_bal <- as.integer(strsplit(pts$set[b], "-")[[1]])
  nbs[[pts$set[b]]] <- swap_neighbours(values$get, A_bal)

  # distinct greedy sets and the balanced placement
  A_of <- c(lapply(setNames(ids, ids), function(s) sets[[match(s, curve$set)]]), setNames(list(A_bal), pts$set[b]))
  tab <- do.call(rbind, lapply(seq_along(A_of), function(i) {
    s <- names(A_of)[i]; A <- A_of[[i]]
    rows <- curve[curve$set == s, ]
    greedy <- i <= length(ids)
    ev_A <- evaluate_set(A, prior, cells, quad, cand, f, H_L, Lambda_rate)
    gap <- front_gaps(ev_A$V, ev_A$I, pts$V, pts$I)
    nb <- nbs[[s]]
    data.frame(id = i, name = if (greedy) eta_range(rows$eta) else NAMES[["bal"]],
               eta_min = if (greedy) min(rows$eta) else NA, eta_max = if (greedy) max(rows$eta) else NA,
               set = s, ev_A, V_share = ev_A$V / V_best, I_share = ev_A$I / I_best,
               dominated_by_a_swap = any(nb$V >= ev_A$V - 1e-12 & nb$I >= ev_A$I - 1e-12 &
                                         (nb$V > ev_A$V + 1e-12 | nb$I > ev_A$I + 1e-12)),
               gap_I = gap[["gap_I"]], gap_V = gap[["gap_V"]])
  }))
  tab$placement <- ifelse(is.na(tab$eta_min), NAMES[["bal"]],
                          ifelse(tab$eta_min == 0, NAMES[["info"]], ifelse(tab$eta_max == 1, NAMES[["det"]], NAMES[["comb"]])))
  # check: the evaluation gives the same V and I as the greedy computation
  g <- !is.na(tab$eta_min)
  stopifnot(max(abs(tab$V[g] - curve$V[match(tab$set[g], curve$set)])) < 1e-8,
            max(abs(tab$I[g] - curve$I[match(tab$set[g], curve$set)])) < 1e-8)
  bal <- nrow(tab)

  sets_out <- do.call(rbind, lapply(seq_len(nrow(tab)), function(i) {
    A <- A_of[[i]]
    data.frame(id = i, name = tab$name[i], placement = tab$placement[i], m = seq_along(A), x_km = cand$x[A], y_km = cand$y[A])
  }))
  write.csv(curve, file.path(OUTPUT, "tradeoff_eta.csv"), row.names = FALSE)
  write.csv(tab, file.path(OUTPUT, "tradeoff_sets.csv"), row.names = FALSE)
  write.csv(sets_out, file.path(OUTPUT, "tradeoff_sensors.csv"), row.names = FALSE)
  write.csv(swp, file.path(OUTPUT, "tradeoff_swaps.csv"), row.names = FALSE)
  write.csv(cons, file.path(OUTPUT, "tradeoff_constrained.csv"), row.names = FALSE)
  write.csv(front, file.path(OUTPUT, "tradeoff_front.csv"), row.names = FALSE)
  write.csv(rnd, file.path(OUTPUT, "tradeoff_random.csv"), row.names = FALSE)

  # plots
  make_plots(curve, tab, sets_out, pts, front, swp, cons, H_L, Lambda_rate, bal)

  # print
  cat(sprintf("Greedy for %d values of eta: %.1f s; swap search: %.1f s; constrained: %.1f s; %d random sets: %.1f s\n",
              length(ETA), t_greedy, t_swap, t_cons, N_RANDOM, t_rnd))
  cat(sprintf("Sets of %d sensors evaluated: %d (+ %d random). Best V found %.4f, best I found %.4f nats (I/H = %.4f)\n",
              M_SENSORS, nrow(ev), N_RANDOM, V_best, I_best, I_best / H_L))
  cat("\nGreedy on J for every eta (V = P(detected), I in nats):\n")
  print(cbind(curve[, c("eta", "sensors")], round(curve[, c("V", "missed_per_day", "I", "I_over_H", "J")], 4)), row.names = FALSE)
  cat("\nThe distinct greedy sets and the balanced placement (shares of the best V and I found; gaps to the best known curve):\n")
  print(cbind(tab[, c("id", "name", "sensors")], round(tab[, c("V", "missed_per_day", "I", "I_over_H", "V_share", "I_share",
                                                         "gap_V", "gap_I")], 4),
              dominated_by_a_swap = tab$dominated_by_a_swap), row.names = FALSE)
  cat("\nSwap search on J (local search from the greedy set of the same eta):\n")
  print(cbind(swp[, c("eta", "swaps")], round(swp[, c("V", "I", "J", "V_after_swaps", "I_after_swaps", "J_after_swaps")], 4),
              J_increase_percent = round(100 * (swp$J_after_swaps / swp$J - 1), 2), sensors_after_swaps = swp$sensors_after_swaps),
        row.names = FALSE)
  cat("\nWhat the sets give (model: all passages / detected passages; obs: the observed passages if detected):\n")
  print(cbind(tab[, c("id", "name")], round(tab[, c("P_correct_cell", "P_correct_lane_if_detected", "rmse_alpha_if_detected",
                                             "rmse_p_if_detected", "obs_P_detected", "obs_rmse_alpha_if_detected",
                                             "obs_rmse_p_if_detected", "obs_correct_cell_if_detected",
                                             "obs_correct_lane_if_detected")], 3)), row.names = FALSE)
  gb <- which.max(pmin(tab$V_share, tab$I_share)[g])
  cat(sprintf("\nGreedy set closest to the best of both goals: %s: %.1f %% of the best detection and %.1f %% of the best information\n",
              tab$name[gb], 100 * tab$V_share[gb], 100 * tab$I_share[gb]))
  cat(sprintf("Balanced placement (all evaluated sets): %s: %.1f %% of the best detection and %.1f %% of the best information\n",
              tab$sensors[bal], 100 * tab$V_share[bal], 100 * tab$I_share[bal]))
  i0 <- which(tab$eta_min == 0); i1 <- which(tab$eta_max == 1)
  cat(sprintf("From the detection to the information placement: %+.2f missed passages per day, %+.4f nats (%+.1f %%) of information\n",
              tab$missed_per_day[i0] - tab$missed_per_day[i1], tab$I[i0] - tab$I[i1], 100 * (tab$I[i0] / tab$I[i1] - 1)))
  cat(sprintf("%d random sets: V median %.3f, largest %.3f; I/H median %.3f, largest %.3f\n",
              N_RANDOM, median(rnd$V), max(rnd$V), median(rnd$I) / H_L, max(rnd$I) / H_L))
  cat("\nConstrained problem: max I subject to V >= tau (tau = share of the best V found):\n")
  cat("(greedy: the best greedy set of J with V >= tau, as in the theory chapter; V, I: after the swap search)\n")
  print(cbind(cons[, c("tau_share", "eta_of_greedy_set")], round(cons[, c("tau", "V_greedy", "I_greedy", "V", "I", "I_over_H")], 4),
              swaps = cons$swaps, sensors = cons$sensors), row.names = FALSE)
  cat("Saved plots and csv in", OUTPUT, "\n")
}

main()
