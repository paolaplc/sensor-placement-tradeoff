#!/bin/bash
# Held-out test on 16 Sep, from the raw data: clean, fit lines, map to (alpha, p), evaluate the placements of 18 Sep.
# Run from the repository folder, after run_all.sh:  bash holdout/run_holdout.sh
# Needs aisdk-2026-09-16.csv and D5_2024.tif in the repository folder. All output goes to holdout/.
set -e
export P7_NO_SHOW=1
export LC_ALL=en_US.UTF-8 LANG=en_US.UTF-8
cd "$(dirname "$0")/.."
python3 holdout/data_cleaning.py
python3 holdout/trajectory_fitting.py
python3 trajectory_space.py --fits holdout/trajectory_fitting/fitted_linear_trajectories.csv --out holdout/trajectory_space
Rscript holdout/holdout_evaluation.R
