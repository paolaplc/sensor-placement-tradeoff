# Sensor Placement Optimization: Trade-off Between Detection and Identification

Code for the paper and poster of the same name (SEMCON 2026, Mathematical Engineering, Aalborg University).
Project page: https://paolaplc.github.io/sensor-placement-tradeoff/

Where should a few underwater sensors be placed along a subsea cable? The placement that **detects** the most vessel passages is not the one that best **identifies** their trajectories. This repository reproduces that result from AIS data in the Kattegat.

![Detection placement and weighted placement](docs/key_result.png)

| | Detection placement | Weighted placement, η = 0.2 |
|---|---|---|
| Passages detected | 80 % | 73 % |
| Offset error (RMSE) | 1.60 km | 0.70 km |
| Orientation error (RMSE) | 11.7° | 3.9° |

## Run it

```sh
python3 -m pip install -r requirements.txt   # Python packages
Rscript install_R_packages.R                 # R packages
bash run_all.sh                              # reproduces the numbers of the paper, about 8 minutes
```

`run_all.sh` needs no download. It starts from two things that are in the repository: the fitted vessel passages (`trajectory_fitting/`) and the fitted traffic model (`trajectory_space/lgcp/lgcp_intensity_grid.csv`). Figures and tables are written to `trajectory_space/` and `holdout/evaluation/`.

| Command | What it does |
|---|---|
| `bash run_all.sh` | Reproduces the paper exactly, from the fitted traffic model |
| `bash run_all.sh --refit` | Also fits the traffic model again (step 4) |
| `bash run_all.sh --from-raw` | Also runs steps 1 and 2 from the raw data (see Data) |

**Fitting the traffic model again changes the numbers slightly.** INLA does not return exactly the same fit on every machine and version. In our test, the cell probabilities moved by about 1 %, and that was enough to move the weight at which the sensor at the lane crossing disappears from η = 0.2 to η = 0.25. The trade-off itself is the same. This is why the fit used in the paper is included.

## The steps

| Step | Script | What it does | Paper |
|---|---|---|---|
| 1 | `data_cleaning.py` | Raw AIS positions → cleaned vessel passages | II-A |
| 2 | `trajectory_fitting.py` | One straight line per passage (SVD) | II-A |
| 3 | `trajectory_space.py` | Each line → one point (α, p) | II-A |
| 4 | `trajectory_space_lgcp.R` | Traffic model: log-Gaussian Cox process, fitted with INLA (only with `--refit`) | II-B |
| 5 | `trajectory_probabilities.R` | Probability of each trajectory cell and lane | II-C |
| 6 | `candidate_sensors.R` | Detection placement (greedy) | III |
| 7 | `information_placement.R` | Placement that maximizes cell information | IV |
| 8 | `combined_placement.R` | Weighted objective for the cell, with swap search | V |
| 9 | `lane_placement.R` | Lane information and the weighted placement (**main result**) | V, VI |
| 10 | `holdout/holdout_evaluation.R` | The same placements tested on another day | VI-F |

`field_prior.R` repeats step 4 with other priors (sensitivity analysis, VI-F). It is not part of `run_all.sh`.

Steps 1 and 2 need the raw data (see below).

## How the code is organised

Every R script has the same four parts, marked by a banner:

| Part | Contains |
|---|---|
| `SETTINGS` | File names and the numbers of the experiment (radius, grid, number of sensors, ...) |
| `THEORY` | The mathematics of the paper: one function per formula |
| `HELPERS` | Reading files, grids and bookkeeping |
| `MAIN` | Runs the step and writes the results |

To check a formula, read the `THEORY` part of the script. Figure code is kept apart, in `plots/`, one file per script.

## Data

The analysis is built on Danish AIS data, which we do not redistribute. The repository contains only what we derived from it, with no vessel identifiers:

| In the repository | What it is |
|---|---|
| `trajectory_fitting/fitted_linear_trajectories.csv` | One fitted straight line per vessel passage, 18 Sep 2026. Vessels are numbered 1, 2, 3, ... |
| `holdout/trajectory_fitting/fitted_linear_trajectories.csv` | The same for the held-out day, 16 Sep 2026 |
| `trajectory_space/lgcp/lgcp_intensity_grid.csv` | The fitted traffic model used in the paper |

The raw data are available from their owners:

| Raw data | Source |
|---|---|
| `aisdk-2026-09-18.csv` and `aisdk-2026-09-16.csv`, 3 GB each | [Danish historical AIS data](http://aisdata.ais.dk/), Danish Maritime Authority and Danish Emergency Management Agency |
| Bathymetry, `D5_2024.tif` | [EMODnet Bathymetry](https://emodnet.ec.europa.eu/geoviewer/) |

To run steps 1 and 2, download the three raw files into this folder and use `bash run_all.sh --from-raw`.

## Authors

Paola Polanco, Mikkel Heide Hansen, Tobias Sehested Jagd, Asger Stahl Olsen and Adam Waldemar Tallinger.
7th semester, Mathematical Engineering, Aalborg University.

Supervisors: J. Eduardo Vera-Valdés, Jesper Liniger and Tanja Kortsen Bugajski.

The detection placement follows M. Kim, D. J. Stilwell, H. Yetkin and J. Jimenez, "Near-optimal sensor placement for detecting stochastic target trajectories in barrier coverage systems", IEEE SysCon, 2025.
