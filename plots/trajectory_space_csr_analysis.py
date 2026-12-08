#!/usr/bin/env python3
"""
Plots for trajectory_space_csr_analysis.py (imported by trajectory_space_csr_analysis.py).

Author: paolapolanco
Input : data passed from trajectory_space_csr_analysis.py
Output: PNG figures in the output folder of trajectory_space_csr_analysis.py
"""

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle


# no windows, only PNG files
STYLE = {"figure.dpi": 120, "savefig.dpi": 220,
         "axes.spines.top": False, "axes.spines.right": False}


def use_style():
    matplotlib.use("Agg")
    plt.rcParams.update(STYLE)


def save(fig, out, name):
    fig.tight_layout()
    fig.savefig(out/f"{name}.png", bbox_inches="tight")
    plt.close(fig)


def draw_grid(ax, a_edges, p_edges, counts, R):
    for a in a_edges:
        ax.axvline(a, color="0.75", lw=.6)
    for q in p_edges:
        ax.axhline(q, color="0.75", lw=.6)
    for i in range(len(a_edges) - 1):
        for k in range(len(p_edges) - 1):
            ax.text(a_edges[i] + 2, p_edges[k + 1] - 0.35, int(counts[i, k]),
                    fontsize=7, va="top", color="0.25")
    ax.add_patch(Rectangle((0, -R), 180, 2*R, fill=False, color="crimson", lw=2))
    ax.set(xlim=(-3, 183), ylim=(-1.1*R, 1.1*R), xticks=range(0, 181, 30),
           xlabel=r"$\alpha$ [degrees]", ylabel="$p$ [km]")


def make_plots(alpha_deg, p, a_edges, p_edges, counts, lambda_hat, R,
               X2_obs, X2_sim, p_value, lam_bar, a_s, p_s, c_s, X2_s, out):
    """02a_quadrat_counts_and_intensity, 02b_observed_vs_csr, 02c_csr_test"""
    use_style()
    # 02a: data with quadrat counts, and the grid estimate of lambda
    fig, ax = plt.subplots(1, 2, figsize=(13, 5.4))
    draw_grid(ax[0], a_edges, p_edges, counts, R)
    ax[0].scatter(alpha_deg, p, s=16, color="tab:blue", edgecolor="k", lw=.3, zorder=3)
    ax[0].set_title(f"Observed pattern: {len(p)} points, counts $N(B_i)$ per cell")
    im = ax[1].pcolormesh(a_edges, p_edges, lambda_hat.T, cmap="Purples", shading="flat")
    ax[1].add_patch(Rectangle((0, -R), 180, 2*R, fill=False, color="crimson", lw=2))
    ax[1].set(xlim=(-3, 183), ylim=(-1.1*R, 1.1*R), xticks=range(0, 181, 30),
              xlabel=r"$\alpha$ [degrees]", ylabel="$p$ [km]",
              title=r"Grid estimate $\hat\lambda = N(B_i)/|B_i|$")
    fig.colorbar(im, ax=ax[1], label=r"points per (deg$\cdot$km)")
    save(fig, out, "02a_quadrat_counts_and_intensity")

    # 02b: data next to one CSR pattern with the same average intensity
    fig, ax = plt.subplots(1, 2, figsize=(13, 5.4), sharey=True)
    draw_grid(ax[0], a_edges, p_edges, counts, R)
    ax[0].scatter(alpha_deg, p, s=16, color="tab:blue", edgecolor="k", lw=.3, zorder=3)
    ax[0].set_title(f"Observed: $X^2$ = {X2_obs:.0f}")
    draw_grid(ax[1], a_edges, p_edges, c_s, R)
    ax[1].scatter(a_s, p_s, s=16, color="tab:gray", edgecolor="k", lw=.3, zorder=3)
    ax[1].set_title(f"One CSR realisation ($\\bar\\lambda$ = {lam_bar:.3f}): "
                    f"$X^2$ = {X2_s:.0f}")
    save(fig, out, "02b_observed_vs_csr")

    # 02c: distribution of X^2 under CSR, with the observed value
    m = counts.size
    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    ax.hist(X2_sim, bins=40, color="tab:gray", alpha=.8,
            label=f"$X^2$ of {len(X2_sim)} CSR simulations")
    ax.axvline(np.quantile(X2_sim, .95), color="k", ls="--",
               label=f"95% of CSR below {np.quantile(X2_sim, .95):.1f}")
    ax.axvline(X2_obs, color="crimson", lw=2.5, label=f"observed $X^2$ = {X2_obs:.0f}")
    ax.set(xlabel="$X^2$", ylabel="number of simulations",
           title=f"Quadrat test of CSR ({m} cells): p-value = {p_value:.3f}")
    ax.legend(fontsize=8)
    save(fig, out, "02c_csr_test")
