#!/usr/bin/env python3
"""
Map fitted passages (lines) to points l = (alpha, p) in trajectory space.

Author: paolapolanco
Input : trajectory_fitting/fitted_linear_trajectories.csv
Output: trajectory_space/  (mapped_all_passages.csv + plots)
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from plots import trajectory_space as plots

HERE = Path(__file__).resolve().parent
FITS = HERE / "trajectory_fitting/fitted_linear_trajectories.csv"
OUTPUT = HERE / "trajectory_space"


# ------------------------------------------------------------
# Line (a, b, c) -> canonical (alpha, p), alpha in [0, pi)
# ------------------------------------------------------------

def canonical(a, b, c):
    a, b, c = np.broadcast_arrays(*[np.asarray(x, float) for x in (a, b, c)])
    norm = np.hypot(a, b)
    if not np.isfinite([a, b, c]).all() or np.any(norm <= 0):
        raise ValueError("Invalid line coefficients.")
    angle = np.mod(np.arctan2(b, a), 2*np.pi)
    return np.mod(angle, np.pi), -c/norm*np.where(angle >= np.pi, -1, 1)


# ------------------------------------------------------------
# Map every passage to one point (alpha_j, p_j)
# ------------------------------------------------------------

def prepare(args):
    if not args.fits.is_file():
        raise FileNotFoundError(f"File not found: {args.fits}")
    f = pd.read_csv(args.fits).reset_index(drop=True)
    # the vessel column is "MMSI" straight after step 2, and the anonymous "vessel" number in the repository files
    vessel = "MMSI" if "MMSI" in f.columns else "vessel"
    required = ["passage_id", vessel, "line_a", "line_b", "line_c",
                "centroid_x_km", "centroid_y_km", "direction_x", "direction_y",
                "t_min", "t_max"]
    if set(required)-set(f.columns):
        raise ValueError(f"Missing columns: {sorted(set(required)-set(f.columns))}")
    if f.empty or f["passage_id"].duplicated().any() or not np.isfinite(f[required].to_numpy(float)).all():
        raise ValueError("Require finite inputs and one row per passage.")

    out = args.out
    out.mkdir(parents=True, exist_ok=True)

    alpha, p = canonical(f["line_a"], f["line_b"], f["line_c"])
    f["alpha_rad"], f["alpha_deg"], f["p_km"] = alpha, np.degrees(alpha), p

    # checks: centroid on the line, normal perpendicular to direction, sign invariance
    normal = np.column_stack((np.cos(alpha), np.sin(alpha)))
    center = f[["centroid_x_km", "centroid_y_km"]].to_numpy()
    direction = f[["direction_x", "direction_y"]].to_numpy()
    error = abs(np.sum(center*normal, axis=1)-p)
    a2, p2 = canonical(-f["line_a"], -f["line_b"], -f["line_c"])
    if error.max() > 1e-8 or np.max(abs(np.sum(normal*direction, axis=1))) > 1e-8:
        raise ValueError("Reconstructed lines disagree with stored centroids/directions.")
    if not (np.allclose(a2, alpha) and np.allclose(p2, p)):
        raise ValueError("Line mapping failed sign invariance.")

    f.to_csv(out/"mapped_all_passages.csv", index=False)
    plots.make_plots(f, out, R=args.radius)

    print(f"Passages mapped: {len(f)}  (unique vessels: {f[vessel].nunique()})")
    print(f"alpha range: {f['alpha_deg'].min():.1f} to {f['alpha_deg'].max():.1f} degrees")
    print(f"p range: {f['p_km'].min():.2f} to {f['p_km'].max():.2f} km")
    print(f"Round-trip max error: {error.max():.2e} km")
    print(f"Saved in: {out.resolve()}")


# ------------------------------------------------------------
# Run
# ------------------------------------------------------------

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fits", type=Path, default=FITS)
    parser.add_argument("--out", type=Path, default=OUTPUT)
    parser.add_argument("--radius", type=float, default=10.0,
                        help="radius R [km] of the circular area A used in the plots")
    args = parser.parse_args()
    prepare(args)
