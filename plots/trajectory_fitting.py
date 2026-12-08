#!/usr/bin/env python3
"""
Plots for trajectory_fitting.py (imported by trajectory_fitting.py).

Author: paolapolanco
Input : data passed from trajectory_fitting.py
Output: PNG figures in the output folder of trajectory_fitting.py
"""

import os

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle


# ============================================================
# Helper for plotting fitted line over observed passage extent
# ============================================================

def fitted_line_segment(trajectory):

    centroid = np.array([
        trajectory["centroid_x_km"],
        trajectory["centroid_y_km"],
    ])

    direction = np.array([
        trajectory["direction_x"],
        trajectory["direction_y"],
    ])

    t_values = np.array([
        trajectory["t_min"],
        trajectory["t_max"],
    ])

    return centroid + t_values[:, None] * direction


def make_plots(data, trajectories, OUTPUT_DIR):
    """13_AIS_passages_with_linear_fits, 14_estimated_linear_trajectories,
    15_linear_fit_RMSE_distribution, 16_trajectory_linearity_distribution"""
    # ============================================================
    # Plot 1 — AIS passages + fitted straight lines
    # ============================================================

    fig, ax = plt.subplots(figsize=(11, 10))

    # plot each speed subsegment separately
    for _, segment in data.groupby("speed_subsegment_id", sort=False):

        segment = segment.sort_values("Timestamp")

        ax.plot(
            segment["x_km"],
            segment["y_km"],
            linewidth=0.6,
            alpha=0.15,
        )

    # fitted line for each passage
    for _, trajectory in trajectories.iterrows():

        line = fitted_line_segment(trajectory)

        ax.plot(
            line[:, 0],
            line[:, 1],
            linewidth=1.2,
            alpha=0.8,
        )

    ax.axhline(0, linestyle="--", linewidth=0.8)
    ax.axvline(0, linestyle="--", linewidth=0.8)

    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("$x$ [km]")
    ax.set_ylabel("$y$ [km]")
    ax.set_title("AIS vessel passages and linear approximations")

    fig.tight_layout()

    fig.savefig(
        OUTPUT_DIR / "13_AIS_passages_with_linear_fits.png",
        dpi=300,
        bbox_inches="tight",
    )

    if os.environ.get("P7_NO_SHOW") != "1":
        plt.show()
    plt.close(fig)


    # ============================================================
    # Plot 2 — fitted trajectories only
    # ============================================================

    fig, ax = plt.subplots(figsize=(11, 10))

    for _, trajectory in trajectories.iterrows():

        line = fitted_line_segment(trajectory)

        ax.plot(
            line[:, 0],
            line[:, 1],
            linewidth=1.0,
            alpha=0.65,
        )

    AOI_RADIUS_KM = 10.0

    circle = Circle(
        (0, 0),
        AOI_RADIUS_KM,
        fill=False,
        edgecolor="red",
        linewidth=3,
        label="Area of interest",
    )

    ax.add_patch(circle)

    ax.axhline(0, linestyle="--", linewidth=0.8)
    ax.axvline(0, linestyle="--", linewidth=0.8)

    ax.set_xlim(-10, 10)
    ax.set_ylim(-10, 10)

    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("$x$ [km]")
    ax.set_ylabel("$y$ [km]")
    ax.set_title("Estimated linear vessel trajectories")
    ax.legend()

    fig.tight_layout()

    fig.savefig(
        OUTPUT_DIR / "14_estimated_linear_trajectories.png",
        dpi=300,
        bbox_inches="tight",
    )

    if os.environ.get("P7_NO_SHOW") != "1":
        plt.show()

    plt.close(fig)

    # ============================================================
    # Plot 3 — line-fit RMSE
    # ============================================================

    fig, ax = plt.subplots(figsize=(9, 5))

    ax.hist(
        trajectories["rmse_perpendicular_km"],
        bins=25,
        edgecolor="black",
    )

    ax.set_xlabel("Orthogonal line-fit RMSE [km]")
    ax.set_ylabel("Number of vessel passages")
    ax.set_title("Straight-line approximation error")

    fig.tight_layout()

    fig.savefig(
        OUTPUT_DIR / "15_linear_fit_RMSE_distribution.png",
        dpi=300,
        bbox_inches="tight",
    )

    if os.environ.get("P7_NO_SHOW") != "1":
        plt.show()
    plt.close(fig)


    # ============================================================
    # Plot 4 — linearity ratio
    # ============================================================

    fig, ax = plt.subplots(figsize=(9, 5))

    ax.hist(
        trajectories["linearity_ratio"],
        bins=25,
        edgecolor="black",
    )

    ax.set_xlabel("Linearity ratio")
    ax.set_ylabel("Number of vessel passages")
    ax.set_title("Linearity of prepared vessel passages")

    fig.tight_layout()

    fig.savefig(
        OUTPUT_DIR / "16_trajectory_linearity_distribution.png",
        dpi=300,
        bbox_inches="tight",
    )

    if os.environ.get("P7_NO_SHOW") != "1":
        plt.show()
    plt.close(fig)
