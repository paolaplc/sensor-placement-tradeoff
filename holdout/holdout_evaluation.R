#!/usr/bin/env Rscript
# Held-out evaluation: the placements of lane_placement.R tested on the passages of another day
#
# Author: paolapolanco
# Input : ../trajectory_space/probabilities/trajectory_probabilities.csv  (traffic model fitted on 18 Sep, unchanged)
#         ../trajectory_space/information/lane_placement_sensors.csv     (placements of lane_placement.R, unchanged)
#         ../trajectory_space/mapped_all_passages.csv                    (passages of the fit day, 18 Sep)
#         trajectory_space/mapped_all_passages.csv                       (passages of the held-out day, 16 Sep)
# Output: evaluation/  (holdout_evaluation*.csv, 10a, 10b, 10c)
#
# Nothing is refitted. The traffic model, the cell weights pi_k and the sensor sets stay as they are.
# Only the observed passages change: the passages of 16 Sep were never used to fit the model or to place sensors.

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

# the theory functions and settings of lane_placement.R (everything except main() and its file handling)
local({
  skip <- c("main", "script_dir")
  for (e in parse("../lane_placement.R", keep.source = FALSE)) {
    is_assign <- is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]])
    if (is_assign && !(as.character(e[[2]]) %in% skip)) eval(e, envir = globalenv())
  }
})

PROB_CSV    <- "../trajectory_space/probabilities/trajectory_probabilities.csv"
SENSORS_CSV <- "../trajectory_space/information/lane_placement_sensors.csv"
FIT_POINTS  <- "../trajectory_space/mapped_all_passages.csv"
TEST_POINTS <- "trajectory_space/mapped_all_passages.csv"
OUTPUT      <- "evaluation"
DAYS        <- c(fit = "fit day (18 Sep)", test = "held-out day (16 Sep)")
PLACEMENTS  <- c(NAMES[["det"]], NAMES[["info"]], NAMES[["lane"]], lane_name(ETA_KEY))

dir.create(OUTPUT, recursive = TRUE, showWarnings = FALSE)
source("plots/holdout_evaluation.R")


# ============================================================
# THEORY
# ============================================================

read_day <- function(file, cells) {
  # passages of one day as points (alpha, p) with their cell k and lane
  f <- read.csv(file)
  n_all <- nrow(f)
  f <- f[abs(f$p_km) <= R_KM, ]
  f$k <- cell_of_line(cells, f$alpha_deg, f$p_km)
  stopifnot(!anyNA(f$k))
  f$region <- cells$region[f$k]
  attr(f, "outside") <- n_all - nrow(f)
  f
}

evaluate_day <- function(A, f, cells, quad, cand) {
  # what the sensors in A say about each observed passage of one day
  W <- joint_patterns_lines(quad, cells$pi, A, cand)
  P_line <- pattern_probabilities(gamma_C(deg2rad(f$alpha_deg), f$p_km, cand$x[A], cand$y[A]))
  reconstruction(W, cells$alpha_deg, cells$p_km, cells$region, P_line, f$alpha_deg, f$p_km, f$k, f$region)
}

summarise_day <- function(r) {
  # share detected, share detected with the correct lane, and the errors if detected
  w <- r$P_detected / sum(r$P_detected)
  c(passages = nrow(r), P_detected = mean(r$P_detected),
    P_detected_correct_lane = mean(r$P_detected * r$lane_ok),
    correct_lane_if_detected = sum(w * r$lane_ok), correct_cell_if_detected = sum(w * r$cell_ok),
    rmse_p = sqrt(sum(w * r$err_p^2)), rmse_alpha = sqrt(sum(w * r$err_alpha^2)))
}


# ============================================================
# MAIN
# ============================================================

main <- function() {
  cells <- read.csv(PROB_CSV)
  stopifnot(all(cells$k == seq_len(nrow(cells))), all(cells$region %in% REGIONS))
  cand <- candidate_grid_h(H_KM, R_KM)
  quad <- subcell_points(cells)
  sensors <- read.csv(SENSORS_CSV)
  sets <- lapply(setNames(PLACEMENTS, PLACEMENTS), function(nm) {
    s <- sensors[sensors$placement == nm, ]
    if (!nrow(s)) stop("Placement not found in ", SENSORS_CSV, ": ", nm)
    which_candidate(cand, s$x_km, s$y_km)
  })
  days <- list(fit = read_day(FIT_POINTS, cells), test = read_day(TEST_POINTS, cells))

  # evaluation of every placement on both days
  per_passage <- list(); rows <- list(); lanes <- list()
  for (d in names(days)) for (nm in PLACEMENTS) {
    f <- days[[d]]
    r <- evaluate_day(sets[[nm]], f, cells, quad, cand)
    per_passage[[length(per_passage) + 1]] <- data.frame(day = DAYS[[d]], placement = nm, passage = seq_len(nrow(f)),
                                                         alpha_deg = f$alpha_deg, p_km = f$p_km, region = f$region, r)
    rows[[length(rows) + 1]] <- data.frame(day = DAYS[[d]], placement = nm, t(summarise_day(r)))
    for (g in c("lane 1", "lane 2", "rest")) if (any(f$region == g))
      lanes[[length(lanes) + 1]] <- data.frame(day = DAYS[[d]], placement = nm, lane = g,
                                               t(summarise_day(r[f$region == g, , drop = FALSE])))
  }
  tab <- do.call(rbind, rows); by_lane <- do.call(rbind, lanes); passages <- do.call(rbind, per_passage)

  # check: the fit day reproduces lane_placement.csv
  old <- read.csv(file.path(dirname(SENSORS_CSV), "lane_placement.csv"))
  old <- old[match(PLACEMENTS, old$placement), ]
  fit <- tab[tab$day == DAYS[["fit"]], ]
  if (max(abs(fit$P_detected - old$obs_P_detected), abs(fit$rmse_p - old$obs_rmse_p_if_detected)) > 1e-6)
    warning("The fit day does not reproduce lane_placement.csv. Was lane_placement.R rerun after the last LGCP fit?")

  # traffic per lane: observed share on each day against the model share
  model <- tapply(cells$pi, factor(cells$region, REGIONS), sum)
  traffic <- data.frame(lane = REGIONS, model_share = as.numeric(model),
                        fit_passages = as.numeric(table(factor(days$fit$region, REGIONS))),
                        test_passages = as.numeric(table(factor(days$test$region, REGIONS))))
  traffic$fit_share <- traffic$fit_passages / sum(traffic$fit_passages)
  traffic$test_share <- traffic$test_passages / sum(traffic$test_passages)

  # paired tests on the held-out day: eta = ETA_KEY against the detection placement
  tp <- passages[passages$day == DAYS[["test"]], ]
  a <- tp[tp$placement == NAMES[["det"]], ]; b <- tp[tp$placement == lane_name(ETA_KEY), ]
  tests <- do.call(rbind, lapply(c("err_p", "err_alpha"), function(v)
    data.frame(error = if (v == "err_p") "offset" else "direction", smaller = sum(b[[v]] < a[[v]]),
               passages = nrow(a), p_value = wilcox.test(b[[v]], a[[v]], paired = TRUE)$p.value)))

  write.csv(tab, file.path(OUTPUT, "holdout_evaluation.csv"), row.names = FALSE)
  write.csv(by_lane, file.path(OUTPUT, "holdout_evaluation_by_lane.csv"), row.names = FALSE)
  write.csv(passages, file.path(OUTPUT, "holdout_evaluation_passages.csv"), row.names = FALSE)
  write.csv(traffic, file.path(OUTPUT, "holdout_traffic.csv"), row.names = FALSE)
  write.csv(tests, file.path(OUTPUT, "holdout_tests.csv"), row.names = FALSE)

  make_plots(tab, days, sets, cand, passages)

  # print
  cat(sprintf("Passages inside the disc: fit day %d, held-out day %d (outside the disc: %d and %d)\n\n",
              nrow(days$fit), nrow(days$test), attr(days$fit, "outside"), attr(days$test, "outside")))
  cat("Traffic per lane (share of the passages; model = sum of pi_k from the fit day):\n")
  print(cbind(traffic["lane"], round(traffic[, c("model_share", "fit_share", "test_share")], 3),
              traffic[, c("fit_passages", "test_passages")]), row.names = FALSE)
  cat("\nThe placements on both days (observed passages; RMSE and correct lane if detected):\n")
  print(cbind(tab[, c("day", "placement")], round(tab[, c("P_detected", "P_detected_correct_lane",
                                                          "correct_lane_if_detected", "rmse_p", "rmse_alpha")], 3)),
        row.names = FALSE)
  cat(sprintf("\nHeld-out day, %s against the detection placement (Wilcoxon signed-rank):\n", lane_name(ETA_KEY)))
  print(data.frame(error = tests$error, smaller = sprintf("%d of %d", tests$smaller, tests$passages),
                   p_value = signif(tests$p_value, 2)), row.names = FALSE)
  cat("Saved plots and csv in", normalizePath(OUTPUT), "\n")
}

main()
