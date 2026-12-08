#!/bin/bash
# Runs the whole analysis in order. From the repository folder:
#   bash run_all.sh             reproduce the paper: uses the fitted passages and the fitted traffic model in the repository
#   bash run_all.sh --refit     also fit the traffic model again (step 4)
#   bash run_all.sh --from-raw  also run steps 1 and 2 (needs the raw AIS files and the bathymetry, see README)
set -e
cd "$(dirname "$0")"
export P7_NO_SHOW=1                              # save figures without opening a window
export LC_ALL=en_US.UTF-8 LANG=en_US.UTF-8       # Greek letters in the R figures
FROM_RAW=0; REFIT=0
for arg in "$@"; do
  [ "$arg" = "--from-raw" ] && FROM_RAW=1
  [ "$arg" = "--refit" ] && REFIT=1
done

if [ $FROM_RAW = 1 ]; then
  python3 data_cleaning.py                       # 1  raw AIS -> passages
  python3 trajectory_fitting.py                  # 2  one line per passage
fi
python3 trajectory_space.py                      # 3  line -> point (alpha, p)
if [ $REFIT = 1 ]; then
  python3 trajectory_space_csr_analysis.py       #    quadrat counts used by step 4
  Rscript trajectory_space_lgcp.R                # 4  traffic model (LGCP, INLA); replaces the fit in the repository
fi
Rscript trajectory_probabilities.R               # 5  cell and lane probabilities
Rscript candidate_sensors.R                      # 6  detection placement
Rscript information_placement.R                  # 7  cell-information placement
Rscript combined_placement.R                     # 8  weighted objective for the cell
Rscript lane_placement.R                         # 9  lane information and weighted placement (main result)

# 10  held-out day: same model, same sensors, new passages
if [ $FROM_RAW = 1 ]; then
  python3 holdout/data_cleaning.py
  python3 holdout/trajectory_fitting.py
fi
python3 trajectory_space.py --fits holdout/trajectory_fitting/fitted_linear_trajectories.csv --out holdout/trajectory_space
Rscript holdout/holdout_evaluation.R
echo "Done. Results are in trajectory_space/ and holdout/evaluation/."
