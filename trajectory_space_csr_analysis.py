#!/usr/bin/env python3
"""
The points l_j = (alpha_j, p_j) as a spatial point process: quadrat counts and CSR test.

Author: paolapolanco
Input : trajectory_space/mapped_all_passages.csv
Output: trajectory_space/csr_analysis/  (plots + quadrat_counts.csv)
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from plots import trajectory_space_csr_analysis as plots

HERE = Path(__file__).resolve().parent
POINTS = HERE / "trajectory_space/mapped_all_passages.csv"
OUTPUT = HERE / "trajectory_space/csr_analysis"


# ============================================================
# THEORY
# ============================================================

def quadrat_counts(alpha_deg, p, a_edges, p_edges):
    """Number of points in each quadrat cell."""
    counts, _, _ = np.histogram2d(alpha_deg, p, bins = [a_edges, p_edges])
    return counts


def intensity_grid(counts, cell_area, T_c):
    """Grid estimate of the intensity (per deg km, and per day)."""
    lambda_hat = counts /cell_area
    rate = lambda_hat / T_c
    return lambda_hat, rate


def quadrat_statistic(counts):
    """Chi-square dispersion statistic X^2."""
    n_bar = counts.mean()
    X2 = np.sum((counts-n_bar)**2 / n_bar)
    return X2


def simulate_csr(lam, R, rng):
    """Simulate one homogeneous Poisson process on Theta."""
    area = 180* 2*R
    N= rng.poisson(lam*area)
    alpha_deg = rng.uniform(0,180, N)
    p = rng.uniform(-R, R, N)
    return alpha_deg, p


def simulate_csr_given_n(n, R, rng):
    """Simulate CSR with exactly n points."""
    alpha_deg = rng.uniform(0, 180, n)
    p = rng.uniform(-R, R, n)
    return alpha_deg, p


def csr_test(alpha_deg, p, a_edges, p_edges, R, n_sim=999, seed=1):
    """Monte Carlo CSR test conditional on N = n."""
    rng = np.random.default_rng(seed)
    n = len(alpha_deg)
    lam_bar = n / (180 * 2*R)
    X2_obs = quadrat_statistic(quadrat_counts(alpha_deg, p, a_edges, p_edges))
    X2_sim = np.empty(n_sim)
    for k in range(n_sim):
        a_s, p_s = simulate_csr_given_n(n, R, rng)
        X2_sim[k] = quadrat_statistic(quadrat_counts(a_s, p_s, a_edges, p_edges))
    p_value = (1 + np.sum(X2_sim >= X2_obs)) / (n_sim + 1)
    return X2_obs, X2_sim, p_value, lam_bar


# ============================================================
# MAIN
# ============================================================

def main(args):
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    f = pd.read_csv(args.points)
    alpha_deg, p = f["alpha_deg"].to_numpy(), f["p_km"].to_numpy()
    R = args.radius
    keep = np.abs(p) <= R
    alpha_deg, p = alpha_deg[keep], p[keep]

    a_edges = np.arange(0, 180 + 1e-9, args.cell_alpha)
    p_edges = np.arange(-R, R + 1e-9, args.cell_p)
    cell_area = args.cell_alpha * args.cell_p

    counts = quadrat_counts(alpha_deg, p, a_edges, p_edges)
    lambda_hat, rate = intensity_grid(counts, cell_area, args.days)
    X2_obs, X2_sim, p_value, lam_bar = csr_test(alpha_deg, p, a_edges, p_edges, R,
                                                n_sim=args.n_sim)

    # table of cells
    A, P = np.meshgrid(a_edges[:-1], p_edges[:-1], indexing="ij")
    pd.DataFrame({"alpha_from_deg": A.ravel(), "p_from_km": P.ravel(),
                  "count": counts.ravel(), "lambda_hat": lambda_hat.ravel(),
                  "per_day": rate.ravel()}).to_csv(out / "quadrat_counts.csv", index=False)

    # one CSR realisation for plot 02b
    rng = np.random.default_rng(7)
    a_s, p_s = simulate_csr(lam_bar, R, rng)
    c_s = quadrat_counts(a_s, p_s, a_edges, p_edges)
    X2_s = quadrat_statistic(c_s)

    plots.make_plots(alpha_deg, p, a_edges, p_edges, counts, lambda_hat, R,
                     X2_obs, X2_sim, p_value, lam_bar, a_s, p_s, c_s, X2_s, out)

    m, n = counts.size, int(counts.sum())
    print(f"Points in Theta: n = {n} of {len(f)} (R = {R:g} km), T_c = {args.days:g} days")
    print(f"Cells: m = {m} of {args.cell_alpha:g} deg x {args.cell_p:g} km = {cell_area:g} deg*km")
    print(f"Average intensity lambda_bar = n/|Theta| = {lam_bar:.4f} per deg*km "
          f"({n/args.days:.2f} passages per day in Theta)")
    print(f"Largest cell: {int(counts.max())} points (CSR expects n_bar = {n/m:.2f})")
    print(f"Empty cells: observed {int((counts == 0).sum())}, "
          f"CSR expects m*exp(-n_bar) = {m*np.exp(-n/m):.2f}")
    print(f"Quadrat statistic X^2 = {X2_obs:.1f}; 95% of CSR simulations below "
          f"{np.quantile(X2_sim, .95):.1f}; Monte Carlo p-value = {p_value:.4f}")
    print(f"Saved plots and quadrat_counts.csv in {out}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--points", type=Path, default=POINTS)
    parser.add_argument("--out", type=Path, default=OUTPUT)
    parser.add_argument("--radius", type=float, default=10.0, help="R in km (Theta = [0,180) x [-R,R])")
    parser.add_argument("--cell-alpha", type=float, default=30.0, help="cell width in degrees")
    parser.add_argument("--cell-p", type=float, default=5.0, help="cell height in km")
    parser.add_argument("--days", type=float, default=1.0, help="T_c: length of the AIS recording in days")
    parser.add_argument("--n-sim", type=int, default=999, help="number of CSR simulations")
    main(parser.parse_args())
