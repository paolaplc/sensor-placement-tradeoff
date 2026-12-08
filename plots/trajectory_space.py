#!/usr/bin/env python3
"""
Plots for trajectory_space.py (imported by trajectory_space.py).

Author: paolapolanco
Input : data passed from trajectory_space.py
Output: PNG figures in the output folder of trajectory_space.py
"""

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Arc, Circle, Rectangle


# no windows, only PNG files
STYLE = {"figure.dpi": 120, "savefig.dpi": 220,
         "axes.spines.top": False, "axes.spines.right": False}


# lanes in the representation space: (alpha from, alpha to [deg], p from, p to [units of R])
LANES = [(0, 30, -1, 0), (30, 70, 0, 1)]
# where the lane names are written in the inertial space [units of R]
LANE_LABELS_XY = [(-0.75, -0.25), (0.45, 0.45)]


def use_style():
    matplotlib.use("Agg")
    plt.rcParams.update(STYLE)


def save(fig, out, name):
    fig.tight_layout()
    fig.savefig(out/f"{name}.png", bbox_inches="tight")
    plt.close(fig)


def chord_in_circle(alpha, p, R):
    """Segment of the line (alpha, p) inside the circle |r| <= R (None if it misses)."""
    if abs(p) > R:
        return None
    eta = np.array([np.cos(alpha), np.sin(alpha)])
    d = np.array([np.sin(alpha), -np.cos(alpha)])
    half = np.sqrt(R**2 - p**2)
    return np.array([p*eta - half*d, p*eta + half*d])


def make_plots(f, out, R=10.0, example_id=None, labelled_ids=None):
    """01a_one_line_to_one_point, 01b_lines_to_points"""
    use_style()
    alpha, p = f["alpha_rad"].to_numpy(), f["p_km"].to_numpy()
    eta = np.column_stack((np.cos(alpha), np.sin(alpha)))

    # --------------------------------------------------------
    # Figure A (like Kim Fig. 1): one passage q_j and its point l_j
    # --------------------------------------------------------
    if example_id is None:
        # pick an easy-to-read example passage
        along = np.abs(f["direction_x"]*f["centroid_x_km"] + f["direction_y"]*f["centroid_y_km"])
        ok = (f["p_km"].abs().between(R/5, 0.7*R) & (along < 0.8*R)
              & f["alpha_rad"].between(np.radians(35), np.radians(145)))
        pool = along[ok] if ok.any() else along
        example_id = f.loc[pool.idxmax(), "passage_id"]
    j = f.index[f["passage_id"] == example_id][0]
    a_j, p_j = alpha[j], p[j]
    eta_j = eta[j]
    r_bar = f.loc[j, ["centroid_x_km", "centroid_y_km"]].to_numpy(float)
    d_j = f.loc[j, ["direction_x", "direction_y"]].to_numpy(float)
    foot = p_j*eta_j                                   # closest point to O

    fig, ax = plt.subplots(1, 2, figsize=(13, 5.8))

    # Inertial space
    s = np.linspace(-1.6*R, 1.6*R, 2)
    full = foot + s[:, None]*np.array([np.sin(a_j), -np.cos(a_j)])
    ax[0].plot(*full.T, color="tab:blue", lw=1, ls="--", alpha=.6, label="fitted line $q_j$")
    observed = r_bar + np.array([f.loc[j, "t_min"], f.loc[j, "t_max"]])[:, None]*d_j
    ax[0].plot(*observed.T, color="tab:blue", lw=3, label="observed passage")
    ax[0].plot(*r_bar, "o", color="0.3", ms=6)
    ax[0].annotate(r"$\bar r_j$", r_bar, xytext=(-18, -16), textcoords="offset points")
    ax[0].annotate("", r_bar + 0.2*R*d_j, r_bar, arrowprops=dict(arrowstyle="-|>", color="tab:green", lw=2))
    ax[0].annotate(r"$d_j$", r_bar + 0.2*R*d_j, xytext=(6, -12), textcoords="offset points", color="tab:green")
    ax[0].plot([0, foot[0]], [0, foot[1]], color="tab:orange", ls=":", lw=2,
               label=fr"$|p_j|$ = {abs(p_j):.2f} km")
    ax[0].plot(*foot, "o", color="tab:orange", ms=6)
    ax[0].annotate(r"$p_j\eta_j$", foot, xytext=(6, 6), textcoords="offset points", color="tab:orange")
    L = 0.25*R                                          # length of the drawn eta_j
    ax[0].annotate("", L*eta_j, (0, 0), arrowprops=dict(arrowstyle="-|>", color="tab:red", lw=2))
    ax[0].annotate(r"$\eta_j$", L*eta_j, xytext=(4, 4), textcoords="offset points", color="tab:red")
    ax[0].add_patch(Arc((0, 0), 0.3*R, 0.3*R, theta1=0, theta2=np.degrees(a_j), color="tab:red"))
    ax[0].annotate(fr"$\alpha_j$ = {np.degrees(a_j):.1f}$^\circ$",
                   0.17*R*np.array([np.cos(a_j/2), np.sin(a_j/2)]), color="tab:red")
    ax[0].axhline(0, color="0.6", lw=.8)
    ax[0].axvline(0, color="0.6", lw=.8)
    ax[0].set(xlim=(-1.1*R, 1.1*R), ylim=(-1.1*R, 1.1*R), aspect="equal",
              xlabel="$x$ [km]", ylabel="$y$ [km]",
              title=f"Inertial space: passage {example_id}")
    ax[0].legend(loc="lower left", fontsize=8)

    # Representation space
    ax[1].axhline(0, color="0.6", lw=.8)
    ax[1].plot([np.degrees(a_j)]*2, [0, p_j], color="tab:orange", ls=":", lw=2)
    ax[1].plot([0, np.degrees(a_j)], [p_j]*2, color="tab:red", ls=":", lw=1.5)
    ax[1].plot(np.degrees(a_j), p_j, "o", color="tab:purple", ms=10)
    ax[1].annotate(fr"$l_j = ({np.degrees(a_j):.1f}^\circ,\ {p_j:.2f}$ km$)$",
                   (np.degrees(a_j), p_j), xytext=(10, 10), textcoords="offset points")
    ax[1].set(xlim=(0, 180), ylim=(-1.1*R, 1.1*R), xticks=range(0, 181, 30),
              xlabel=r"$\alpha$ [degrees]", ylabel="$p$ [km]",
              title=r"Representation space $C$: one line = one point")
    save(fig, out, "01a_one_line_to_one_point")

    # --------------------------------------------------------
    # Figure B (like Kim Fig. 2): all passages, lines -> points
    # --------------------------------------------------------
    hits = np.abs(p) <= R
    colors = plt.cm.twilight(alpha/np.pi)               # same colour = same alpha
    if labelled_ids is None:
        labelled_ids = f.loc[hits, "passage_id"].sample(min(4, hits.sum()), random_state=1).tolist()

    fig, ax = plt.subplots(1, 2, figsize=(13, 5.8))
    for a in ax:                                        # full frame, as in the other paper figures
        a.spines[["top", "right"]].set_visible(True)
    ax[0].add_patch(Circle((0, 0), R, fill=False, color="crimson", lw=2.5, label=f"$O$ (R = {R:g} km)"))
    for i in np.flatnonzero(hits):
        seg = chord_in_circle(alpha[i], p[i], R)
        ax[0].plot(*seg.T, color=colors[i], lw=1.1, alpha=.85)
    ax[0].plot(0, 0, "k+", ms=10)
    ax[0].set(xlim=(-1.15*R, 1.15*R), ylim=(-1.15*R, 1.15*R), aspect="equal",
              xlabel="$x$ [km]", ylabel="$y$ [km]")
    ax[0].legend(loc="lower left", fontsize=8)

    ax[1].add_patch(Rectangle((0, -R), 180, 2*R, fill=False, color="crimson", lw=2.5,
                              label=r"$\Theta = [0^\circ, 180^\circ) \times [-R, R]$"))
    ax[1].scatter(np.degrees(alpha[hits]), p[hits], c=colors[hits], s=28, edgecolor="k", lw=.3)
    ax[1].set(xlim=(-5, 185), ylim=(-1.3*R, 1.3*R), xticks=range(0, 181, 30),
              xlabel=r"$\alpha$ [degrees]", ylabel="$p$ [km]")
    ax[1].legend(loc="lower left", fontsize=8)

    fig.tight_layout()
    fig.savefig(out/"01b_lines_to_points.png", bbox_inches="tight")

    # same figure with the two lanes marked (01c)
    for (a0, a1, p0, p1), name in zip(LANES, ("lane 1", "lane 2")):
        ax[1].add_patch(Rectangle((a0, p0*R), a1-a0, (p1-p0)*R, fill=False, color="k", ls="--", lw=1.2))
        ax[1].annotate(name, (a1, p1*R if p1 > 0 else p0*R), xytext=(4, -12 if p1 > 0 else 4),
                       textcoords="offset points", fontsize=9)
    for (x, y), name in zip(LANE_LABELS_XY, ("lane 1", "lane 2")):
        ax[0].annotate(name, (x*R, y*R), fontsize=9, ha="center",
                       bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="0.5", lw=.6))
    save(fig, out, "01c_lines_to_points_lanes")

    print(f"Plots: {hits.sum()} of {len(f)} lines cross the circle of radius {R:g} km; "
          f"{(~hits).sum()} have |p| > R and are not drawn.")
