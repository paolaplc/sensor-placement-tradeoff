#!/usr/bin/env python3
"""
Fit one straight line to every vessel passage (total least squares).

Author: paolapolanco
Input : holdout/data_cleaning/AIS_passages_transition_checked.csv.gz
Output: holdout/trajectory_fitting/  (fitted_linear_trajectories.csv, residuals, plots)
"""

from pathlib import Path
import os
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))  # analysis/, for the plots package
import json

import numpy as np
import pandas as pd

from plots import trajectory_fitting as plots


# ------------------------------------------------------------
# Paths
# ------------------------------------------------------------

BASE_DIR = Path(__file__).resolve().parent  # holdout/

INPUT_FILE = (
    BASE_DIR
    / "data_cleaning"
    / "AIS_passages_transition_checked.csv.gz"
)

OUTPUT_DIR = BASE_DIR / "trajectory_fitting"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# ------------------------------------------------------------
# Load prepared AIS data
# ------------------------------------------------------------

data = pd.read_csv(INPUT_FILE, compression="gzip")


required_columns = [
    "MMSI",
    "Timestamp",
    "x_km",
    "y_km",
    "passage_id",
    "speed_subsegment_id",
    "requires_transition_review",
]

missing_columns = [c for c in required_columns if c not in data.columns]

if missing_columns:
    raise ValueError(f"Missing required columns: {missing_columns}")

data["Timestamp"] = pd.to_datetime(data["Timestamp"], errors="raise", utc=True)
if data[required_columns].isna().any().any():
    raise ValueError("Missing fitting inputs; do not silently remove observations.")
if not np.isfinite(data[["x_km", "y_km"]].to_numpy(dtype=float)).all():
    raise ValueError("Non-finite fitting coordinates.")
data = data.sort_values(["passage_id", "Timestamp"]).reset_index(drop=True)
config_file = INPUT_FILE.parent / "preparation_config.json"
if not config_file.exists():
    raise FileNotFoundError("Run the corrected data_cleaning.py first: preparation_config.json is missing.")
with config_file.open() as f:
    cleaning_config = json.load(f)


print()
print("LINEAR TRAJECTORY APPROXIMATION")
print("=" * 70)
print(f"AIS observations loaded: {len(data):,}")
print(f"Vessel passages loaded: {data['passage_id'].nunique():,}")
print(f"Unique vessels: {data['MMSI'].nunique():,}")


# ============================================================
# Fit one straight line a*x + b*y + c = 0 (a^2 + b^2 = 1) to one passage
# ============================================================

def fit_straight_line(passage):

    passage = passage.sort_values("Timestamp").copy()

    points = passage[["x_km", "y_km"]].to_numpy(dtype=float)
    n_points = len(points)

    if n_points < 2:
        raise ValueError("At least two points are required to fit a line.")

    # Centroid
    centroid = points.mean(axis=0)
    x_bar, y_bar = centroid

    # Center the observations
    centered = points - centroid

    # SVD
    _, singular_values, Vt = np.linalg.svd(centered, full_matrices=False)

    if len(singular_values) != 2 or singular_values[0] <= 0:
        raise ValueError("Cannot fit a unique line to coincident positions.")
    if np.isclose(singular_values[0], singular_values[1], rtol=1e-10, atol=0):
        raise ValueError("Principal direction is not unique: equal singular values.")

    # Main direction of the point cloud
    direction = Vt[0].copy()
    dir_x, dir_y = direction

    # Unit normal to the fitted line
    normal = np.array([-dir_y, dir_x])

    # fix SVD sign so that alpha is in [0, pi)

    alpha = np.mod(np.arctan2(normal[1], normal[0]), 2 * np.pi)

    if alpha >= np.pi:
        direction = -direction
        normal = -normal
        alpha -= np.pi

    dir_x, dir_y = direction
    line_a, line_b = normal

    # line equation a*x + b*y + c = 0
    line_c = -(normal @ centroid)

    # Perpendicular residuals
    signed_distance = points @ normal + line_c
    perpendicular_distance = np.abs(signed_distance)

    rmse_perpendicular_km = np.sqrt(np.mean(signed_distance**2))
    mean_perpendicular_km = np.mean(perpendicular_distance)
    max_perpendicular_km = np.max(perpendicular_distance)

    # Position of each AIS point along the fitted line
    along_line = centered @ direction
    t_min = along_line.min()
    t_max = along_line.max()
    observed_extent_km = t_max - t_min

    # Linearity diagnostic
    variance_values = singular_values**2
    total_variance = variance_values.sum()

    if total_variance > 0:
        linearity_ratio = variance_values[0] / total_variance
    else:
        linearity_ratio = np.nan

    # Slope/intercept form when line is not vertical
    if not np.isclose(dir_x, 0.0, atol=1e-10):
        slope_m = dir_y / dir_x
        intercept_b = y_bar - slope_m * x_bar
        vertical_x_km = np.nan
    else:
        slope_m = np.nan
        intercept_b = np.nan
        vertical_x_km = x_bar

    return {
        "passage_id": int(passage["passage_id"].iloc[0]),
        "MMSI": passage["MMSI"].iloc[0],
        "n_observations": n_points,
        "n_speed_subsegments": passage["speed_subsegment_id"].nunique(),

        "centroid_x_km": x_bar,
        "centroid_y_km": y_bar,

        "direction_x": dir_x,
        "direction_y": dir_y,

        "line_a": line_a,
        "line_b": line_b,
        "line_c": line_c,
        "normal_angle_rad": alpha,
        "signed_normal_offset_km": -line_c,
        "singular_value_1": singular_values[0],
        "singular_value_2": singular_values[1],

        "slope_m": slope_m,
        "intercept_b": intercept_b,
        "vertical_x_km": vertical_x_km,

        "rmse_perpendicular_km": rmse_perpendicular_km,
        "mean_perpendicular_km": mean_perpendicular_km,
        "max_perpendicular_km": max_perpendicular_km,

        "linearity_ratio": linearity_ratio,
        "observed_extent_km": observed_extent_km,

        "t_min": t_min,
        "t_max": t_max,
    }


# ============================================================
# Fit every passage
# ============================================================

def require_reviewed_transitions(data):
    """Refuse pooled fitting when transition validation remains unresolved."""
    if data.empty:
        raise ValueError("No observations available for line fitting.")
    review_flags = (
        data["requires_transition_review"].astype("string").str.strip().str.lower()
    )
    if not review_flags.isin(["true", "false"]).all():
        raise ValueError("Missing or invalid transition-review flags.")
    flagged_ids = data.loc[review_flags.eq("true"), "passage_id"].drop_duplicates().tolist()
    if flagged_ids:
        raise ValueError(
            f"{len(flagged_ids)} passages have unresolved transitions. "
            "Inspect unresolved_passage_transitions.csv before fitting. "
            f"First flagged passage IDs: {flagged_ids[:10]}"
        )


require_reviewed_transitions(data)

# Recompute transitions as a check
for passage_id, passage in data.groupby("passage_id", sort=False):
    if passage["MMSI"].nunique() != 1:
        raise ValueError(f"Passage {passage_id} mixes vessels.")
    if len(passage) < cleaning_config["minimum_points"]:
        raise ValueError(f"Passage {passage_id} has too few observations.")
    dt = passage["Timestamp"].diff().dt.total_seconds().to_numpy()[1:]
    distance = np.hypot(np.diff(passage["x_km"]), np.diff(passage["y_km"]))
    if np.any(dt <= 0) or np.any(dt > 60 * cleaning_config["time_gap_minutes"]):
        raise ValueError(f"Invalid time transitions in passage {passage_id}.")
    speeds = distance / (dt / 3600) / 1.852
    if not np.isfinite(speeds).all() or np.any(speeds > cleaning_config["speed_threshold_knots"]):
        raise ValueError(f"Unresolved speed transitions in passage {passage_id}.")

trajectory_rows = []

for passage_id, passage in data.groupby("passage_id", sort=False):
    trajectory_rows.append(fit_straight_line(passage))

trajectories = pd.DataFrame(trajectory_rows)


# ------------------------------------------------------------
# Save fitted trajectories
# ------------------------------------------------------------

TRAJECTORY_FILE = OUTPUT_DIR / "fitted_linear_trajectories.csv"
trajectories.to_csv(TRAJECTORY_FILE, index=False)


# ============================================================
# Line residual for every AIS observation
# ============================================================

trajectory_lookup = trajectories.set_index("passage_id")
data_with_residuals = []

for passage_id, passage in data.groupby("passage_id", sort=False):

    fit = trajectory_lookup.loc[passage_id]

    a = fit["line_a"]
    b = fit["line_b"]
    c = fit["line_c"]

    passage = passage.copy()

    passage["signed_line_residual_km"] = (
        a * passage["x_km"]
        + b * passage["y_km"]
        + c
    )

    passage["line_distance_km"] = np.abs(
        passage["signed_line_residual_km"]
    )

    data_with_residuals.append(passage)


data_with_residuals = pd.concat(data_with_residuals, ignore_index=True)

data_with_residuals.to_csv(
    OUTPUT_DIR / "AIS_passages_with_line_residuals.csv.gz",
    index=False,
    compression="gzip",
)

# ============================================================
# Plots
# ============================================================

plots.make_plots(data, trajectories, OUTPUT_DIR)


# ============================================================
# Results
# ============================================================

print()
print("LINEAR TRAJECTORY RESULTS")

print(f"Vessel passages fitted: {len(trajectories):,}")
print(f"Unique vessels: {trajectories['MMSI'].nunique():,}")
print(f"Median observations/trajectory: {trajectories['n_observations'].median():.1f}")
print(f"Median observed trajectory extent: {trajectories['observed_extent_km'].median():.2f} km")

print(
    f"Median orthogonal RMSE: "
    f"{trajectories['rmse_perpendicular_km'].median():.3f} km"
)

print(
    f"Mean orthogonal RMSE: "
    f"{trajectories['rmse_perpendicular_km'].mean():.3f} km"
)

print(
    f"Maximum orthogonal RMSE: "
    f"{trajectories['rmse_perpendicular_km'].max():.3f} km"
)

print(
    f"Median linearity ratio: "
    f"{trajectories['linearity_ratio'].median():.5f}"
)

print(
    f"Minimum linearity ratio: "
    f"{trajectories['linearity_ratio'].min():.5f}"
)
trajectories.sort_values("rmse_perpendicular_km", ascending=False).to_csv(
    OUTPUT_DIR / "line_fit_quality_ranked.csv", index=False)
