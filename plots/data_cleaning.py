#!/usr/bin/env python3
"""
Plots for data_cleaning.py (imported by data_cleaning.py).

Author: paolapolanco
Input : data passed from data_cleaning.py
Output: PNG figures in the output folder of data_cleaning.py
"""

import os

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import patheffects
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, LogNorm
from matplotlib.patches import Rectangle


# Reference locations (only drawn on the maps)
GRENAA = {"name": "Grenaa Harbour", "lat": 56 + 24.4 / 60, "lon": 10 + 55.5 / 60,}
ANHOLT_POLYGON = np.array([[11.128343, 56.703337], [11.188792, 56.702290], [11.325395, 56.571238], [11.170009, 56.500005],])
ANHOLT_CENTER = {"lon": ANHOLT_POLYGON[:, 0].mean(), "lat": ANHOLT_POLYGON[:, 1].mean(),}

# Fine grid for exploratory traffic heat map
HEATMAP_DEG = 0.001
HEATMAP_SMOOTH_KM = 0.25        # Gaussian smoothing width [km]
HEATMAP_MIN_DENSITY = 3         # min AIS messages per km² shown

# Settings of data_cleaning.py, filled in by setup()
OUTPUT_DIR = PARENT = CANDIDATE = GRID_DEG = N_LAT = N_LON = TIME_GAP = BATHYMETRY_FILE = None


def setup(**settings):
    """Give the plots the settings of data_cleaning.py (OUTPUT_DIR, PARENT, CANDIDATE, ...)."""
    global CANDIDATE_LAT, CANDIDATE_LON, lat_edges, lon_edges
    globals().update(settings)
    CANDIDATE_LAT = (CANDIDATE["lat_min"] + CANDIDATE["lat_max"]) / 2
    CANDIDATE_LON = (CANDIDATE["lon_min"] + CANDIDATE["lon_max"]) / 2
    # coarse grid lines
    lat_edges = (PARENT["lat_min"] + np.arange(N_LAT + 1) * GRID_DEG)
    lon_edges = (PARENT["lon_min"] + np.arange(N_LON + 1) * GRID_DEG)

def save_plot(fig, filename,):
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / filename, dpi=220,)
    if os.environ.get("P7_NO_SHOW") != "1":
        plt.show()
    plt.close(fig)
    plt.close(fig)

def draw_reference_locations(ax):
    ax.scatter(GRENAA["lon"], GRENAA["lat"], marker="*", s=160, edgecolor="black", linewidth=0.8, zorder=20, label="Grenaa Harbour",)
    polygon = np.vstack([ANHOLT_POLYGON, ANHOLT_POLYGON[0],])
    ax.plot(polygon[:, 0], polygon[:, 1], linewidth=2, zorder=19, label="Anholt Offshore Wind Farm",)
    ax.scatter(ANHOLT_CENTER["lon"], ANHOLT_CENTER["lat"], marker="x", s=80, linewidth=2, zorder=20,)

def draw_candidate_region(ax):
    box = Rectangle(
        (CANDIDATE["lon_min"], CANDIDATE["lat_min"],),
        CANDIDATE["lon_max"]
        - CANDIDATE["lon_min"],
        CANDIDATE["lat_max"]
        - CANDIDATE["lat_min"],
        fill=False,
        linewidth=3,
        linestyle="--",
        label="Selected ~20 × 20 km region",
        zorder=25,
    )
    ax.add_patch(box)
    ax.scatter(CANDIDATE_LON, CANDIDATE_LAT, s=70, zorder=26, label="Candidate centre",)

def draw_grid(ax):
    for lon in lon_edges:
        ax.axvline(lon, linewidth=0.25, alpha=0.25,)
    for lat in lat_edges:
        ax.axhline(lat, linewidth=0.25, alpha=0.25,)

def plot_vessel_tracks(ax, data, alpha=0.25, linewidth=0.45,):
    for _, vessel in data.groupby("MMSI", sort=False,):
        vessel = (vessel.sort_values("Timestamp").copy())
        segment_id = (vessel["Timestamp"].diff().gt(TIME_GAP).cumsum())
        for _, segment in vessel.groupby(segment_id, sort=False,):
            if len(segment) < 2:
                continue
            ax.plot(segment["Longitude"], segment["Latitude"], linewidth=linewidth, alpha=alpha,)

def format_parent_map(ax, title,):
    ax.set_xlim(PARENT["lon_min"], PARENT["lon_max"],)
    ax.set_ylim(PARENT["lat_min"], PARENT["lat_max"],)
    ax.set_xlabel("Longitude [degrees]")
    ax.set_ylabel("Latitude [degrees]")
    ax.set_title(title)
    ax.legend(loc="upper left")


def region(regional, candidate_data):
    """00_traffic_heatmap, 01_message_density_grid, 02_unique_mmsi_grid, 03_vessel_tracks, 04_candidate_tracks"""
    from scipy.ndimage import gaussian_filter
    import rasterio
    from rasterio.windows import from_bounds
    # ============================================================
    # Fine traffic heat map
    # ============================================================
    heat_lat_edges = np.arange(PARENT["lat_min"], PARENT["lat_max"] + HEATMAP_DEG, HEATMAP_DEG,)
    heat_lon_edges = np.arange(PARENT["lon_min"], PARENT["lon_max"] + HEATMAP_DEG, HEATMAP_DEG,)
    heatmap_counts, _, _ = (np.histogram2d(regional["Latitude"], regional["Longitude"], bins=[heat_lat_edges, heat_lon_edges,],))

    # Gaussian smoothing, then messages per km²
    mid_lat = np.deg2rad((PARENT["lat_min"] + PARENT["lat_max"]) / 2)
    cell_km_lat = HEATMAP_DEG * 111.32
    cell_km_lon = HEATMAP_DEG * 111.32 * np.cos(mid_lat)
    smoothed = gaussian_filter(heatmap_counts, sigma=(HEATMAP_SMOOTH_KM / cell_km_lat, HEATMAP_SMOOTH_KM / cell_km_lon,),)
    density = smoothed / (cell_km_lat * cell_km_lon)

    # land mask: no depth value in the bathymetry
    with rasterio.open(BATHYMETRY_FILE) as src:
        land_window = from_bounds(PARENT["lon_min"], PARENT["lat_min"], PARENT["lon_max"], PARENT["lat_max"], transform=src.transform,)
        land = src.read(1, window=land_window, masked=True,).mask
        land_left, land_bottom, land_right, land_top = rasterio.transform.array_bounds(*land.shape, src.window_transform(land_window),)

    # colour ramp from sea colour to red
    sea_colour = "#2c5f8f"
    density_cmap = LinearSegmentedColormap.from_list("traffic", [(0.0, sea_colour), (0.12, "#4f8cc0"), (0.25, "#8fc1de"), (0.5, "#fff3a8"), (0.72, "#fdc35a"), (0.86, "#f07a32"), (0.95, "#d7301f"), (1.0, "#8b0a1a"),],)
    # cap the colour scale at the 99.5th percentile
    colour_min = HEATMAP_MIN_DENSITY
    colour_max = np.percentile(density[density >= colour_min], 99.5)
    density_cmap.set_under(sea_colour)
    outline = [patheffects.withStroke(linewidth=3, foreground="black",)]
    fig, ax = plt.subplots(figsize=(14, 9))
    ax.set_facecolor(sea_colour)
    image = ax.imshow(density, origin="lower", extent=(heat_lon_edges[0], heat_lon_edges[-1], heat_lat_edges[0], heat_lat_edges[-1]), cmap=density_cmap, norm=LogNorm(vmin=colour_min, vmax=colour_max, clip=True,), interpolation="bilinear", zorder=1,)
    ax.imshow(np.ma.masked_where(~land, land), extent=(land_left, land_right, land_bottom, land_top), cmap=ListedColormap(["#bdbdbd"]), interpolation="nearest", zorder=2,)

    # Selected region (white box)
    ax.add_patch(Rectangle((CANDIDATE["lon_min"], CANDIDATE["lat_min"],), CANDIDATE["lon_max"] - CANDIDATE["lon_min"], CANDIDATE["lat_max"] - CANDIDATE["lat_min"], fill=False, edgecolor="white", linewidth=2.5, zorder=5,))
    ax.text(CANDIDATE["lon_min"] + 0.01, CANDIDATE["lat_max"] + 0.008, "Selected region", color="white", fontsize=12, fontweight="bold", va="bottom", zorder=6, path_effects=outline,)

    # Anholt Offshore Wind Farm (polygon outline)
    polygon = np.vstack([ANHOLT_POLYGON, ANHOLT_POLYGON[0],])
    ax.plot(polygon[:, 0], polygon[:, 1], color="white", linewidth=2, linestyle="--", zorder=5,)
    ax.text(ANHOLT_POLYGON[:, 0].max() + 0.02, ANHOLT_CENTER["lat"], "Anholt Offshore\nWind Farm", color="white", fontsize=11, fontweight="bold", va="center", zorder=6, path_effects=outline,)

    # Grenaa Harbour
    ax.scatter(GRENAA["lon"], GRENAA["lat"], marker="*", s=260, color="white", edgecolor="black", linewidth=1, zorder=7,)
    ax.text(GRENAA["lon"] + 0.03, GRENAA["lat"] - 0.012, "Grenaa Harbour", color="white", fontsize=11, fontweight="bold", va="top", zorder=7, path_effects=outline,)

    ax.set_xlim(PARENT["lon_min"], PARENT["lon_max"],)
    ax.set_ylim(PARENT["lat_min"], PARENT["lat_max"],)
    # correct the aspect ratio for latitude
    ax.set_aspect(1 / np.cos(np.deg2rad((PARENT["lat_min"] + PARENT["lat_max"]) / 2)))
    ax.set_xlabel("Longitude [degrees]")
    ax.set_ylabel("Latitude [degrees]")
    cbar = fig.colorbar(image, ax=ax, shrink=0.8, extend="max",)
    cbar.set_label(f"AIS messages per km² (Gaussian smoothing, σ = {HEATMAP_SMOOTH_KM} km; log scale)")
    save_plot(fig, "00_traffic_heatmap.png",)

    # ============================================================
    # Coarse grid statistics
    # ============================================================
    message_counts = np.zeros((N_LAT, N_LON,), dtype=np.int64,)
    unique_mmsi_counts = np.zeros((N_LAT, N_LON,), dtype=int,)
    for (i, j), group in regional.groupby(["lat_idx", "lon_idx",]):
        message_counts[i, j] = len(group)
        unique_mmsi_counts[i, j] = (group["MMSI"].nunique())

    # ============================================================
    # Plot 1 — AIS message density
    # ============================================================
    fig, ax = plt.subplots(figsize=(13, 10))
    mesh = ax.pcolormesh(lon_edges, lat_edges, np.log1p(message_counts), shading="flat",)
    draw_grid(ax)
    draw_reference_locations(ax)
    format_parent_map(ax, ("AIS observations density\n" f"{GRID_DEG}° × {GRID_DEG}° grid"),)
    cbar = fig.colorbar(mesh, ax=ax,)
    cbar.set_label("log(1 + AIS observations)")
    save_plot(fig, "01_message_density_grid.png",)

    # ============================================================
    # Plot 2 — Unique vessels
    # ============================================================
    fig, ax = plt.subplots(figsize=(13, 10))
    mesh = ax.pcolormesh(lon_edges, lat_edges, unique_mmsi_counts, shading="flat",)
    draw_grid(ax)
    draw_reference_locations(ax)
    format_parent_map(ax, ("Unique vessels per grid cell\n" f"{GRID_DEG}° × {GRID_DEG}° grid"),)
    cbar = fig.colorbar(mesh, ax=ax,)
    cbar.set_label("Unique MMSIs")
    save_plot(fig, "02_unique_mmsi_grid.png",)

    # ============================================================
    # Plot 3 — AIS vessel tracks
    # ============================================================
    fig, ax = plt.subplots(figsize=(13, 10))
    plot_vessel_tracks(ax, regional, alpha=0.18,)
    draw_reference_locations(ax)
    draw_candidate_region(ax)
    format_parent_map(ax, "AIS vessel tracks and selected study region",)
    save_plot(fig, "03_vessel_tracks.png",)

    # ============================================================
    # Plot 4 — Candidate region only
    # ============================================================
    fig, ax = plt.subplots(figsize=(11, 10))
    plot_vessel_tracks(ax, candidate_data, alpha=0.30,)
    ax.set_xlim(CANDIDATE["lon_min"], CANDIDATE["lon_max"],)
    ax.set_ylim(CANDIDATE["lat_min"], CANDIDATE["lat_max"],)
    ax.set_xlabel("Longitude [degrees]")
    ax.set_ylabel("Latitude [degrees]")
    ax.set_title("AIS vessel tracks inside selected study region")
    save_plot(fig, "04_candidate_tracks.png",)


def cable(candidate_data, CABLE, CABLE_CENTER, water_depth, N_CABLE_SAMPLES):
    """05_bathymetry_simulated_cable, 06_cable_depth_profile"""
    import rasterio
    from rasterio.windows import from_bounds
    from rasterio.warp import transform_bounds
    # ============================================================
    # Read bathymetry
    # ============================================================
    with rasterio.open(BATHYMETRY_FILE) as src:
        source_crs = src.crs
        if source_crs is None:
            raise ValueError("Bathymetry raster has no coordinate reference system.")

        if (source_crs is not None and source_crs.to_epsg() != 4326):
            raster_bounds = transform_bounds("EPSG:4326", source_crs, CANDIDATE["lon_min"], CANDIDATE["lat_min"], CANDIDATE["lon_max"], CANDIDATE["lat_max"],)
        else:
            raster_bounds = (CANDIDATE["lon_min"], CANDIDATE["lat_min"], CANDIDATE["lon_max"], CANDIDATE["lat_max"],)
        window = from_bounds(*raster_bounds, transform=src.transform,)
        bathy = src.read(1, window=window, masked=True,)
        bathy_transform = (src.window_transform(window))

    # ============================================================
    # Bathymetry plotting extent
    # ============================================================
    height, width = bathy.shape
    left, bottom, right, top = (rasterio.transform.array_bounds(height, width, bathy_transform,))

    # convert bounds back if raster is not WGS84
    if (source_crs is not None and source_crs.to_epsg() != 4326):
        display_bounds = transform_bounds(source_crs, "EPSG:4326", left, bottom, right, top,)
        left, bottom, right, top = (display_bounds)

    # ============================================================
    # Plot 5 — Bathymetry + AIS tracks + cable
    # ============================================================
    fig, ax = plt.subplots(figsize=(12, 10))
    image = ax.imshow(bathy, extent=[left, right, bottom, top,], origin="upper", aspect="auto", alpha=0.75,)
    cbar = fig.colorbar(image, ax=ax,)
    cbar.set_label("Seabed elevation [m]")
    plot_vessel_tracks(ax, candidate_data, alpha=0.20,)
    ax.plot([CABLE["lon_1"], CABLE["lon_2"],], [CABLE["lat_1"], CABLE["lat_2"],], linewidth=4, label="Simulated subsea cable", zorder=20,)
    ax.scatter([CABLE["lon_1"], CABLE["lon_2"],], [CABLE["lat_1"], CABLE["lat_2"],], s=60, zorder=21,)
    ax.scatter(CABLE_CENTER["lon"], CABLE_CENTER["lat"], marker="x", s=110, linewidth=2.5, zorder=22, label="Cable centre",)
    ax.set_xlim(CANDIDATE["lon_min"], CANDIDATE["lon_max"],)
    ax.set_ylim(CANDIDATE["lat_min"], CANDIDATE["lat_max"],)
    ax.set_xlabel("Longitude [degrees]")
    ax.set_ylabel("Latitude [degrees]")
    ax.set_title("AIS vessel tracks, bathymetry and simulated subsea cable")
    ax.legend(loc="upper left")
    save_plot(fig, "05_bathymetry_simulated_cable.png",)

    # ============================================================
    # Plot 6 — Cable depth profile
    # ============================================================
    valid = np.isfinite(water_depth)
    s = np.linspace(0, 1, N_CABLE_SAMPLES,)
    fig, ax = plt.subplots(figsize=(10, 5))
    ax.plot(s[valid], water_depth[valid], linewidth=2,)
    ax.set_xlabel("Relative position along cable")
    ax.set_ylabel("Water depth [m]")
    ax.set_title("Bathymetry along simulated subsea cable")
    ax.grid(alpha=0.2)
    save_plot(fig, "06_cable_depth_profile.png",)


def coordinates(candidate_data, E1, N1, E2, N2, E_c, N_c, x1, y1, x2, y2):
    """07_projected_EN_coordinates, 08_local_xy_coordinates"""
    # ============================================================
    # Plot 7 — Projected Easting/Northing coordinates
    # ============================================================
    fig, ax = plt.subplots(figsize=(11, 10))
    for _, vessel in candidate_data.groupby("MMSI", sort=False,):
        vessel = (vessel.sort_values("Timestamp").copy())
        segment_id = (vessel["Timestamp"].diff().gt(TIME_GAP).cumsum())
        for _, segment in vessel.groupby(segment_id, sort=False,):
            if len(segment) < 2:
                continue
            ax.plot(segment["E_m"] / 1000, segment["N_m"] / 1000, linewidth=0.45, alpha=0.25,)

    ax.plot([E1 / 1000, E2 / 1000,], [N1 / 1000, N2 / 1000,], linewidth=4, label="Simulated subsea cable",)
    ax.scatter(E_c / 1000, N_c / 1000, marker="x", s=100, linewidth=2, label="Cable centre",)
    ax.set_aspect("equal", adjustable="box",)
    ax.set_xlabel("Easting [km]")
    ax.set_ylabel("Northing [km]")
    ax.set_title("AIS tracks in projected coordinates")
    ax.legend()
    save_plot(fig, "07_projected_EN_coordinates.png",)

    # ============================================================
    # Plot 8 — Cable-aligned coordinate system
    # ============================================================
    fig, ax = plt.subplots(figsize=(11, 10))
    for _, vessel in candidate_data.groupby("MMSI", sort=False,):
        vessel = (vessel.sort_values("Timestamp").copy())
        segment_id = (vessel["Timestamp"].diff().gt(TIME_GAP).cumsum())
        for _, segment in vessel.groupby(segment_id, sort=False,):
            if len(segment) < 2:
                continue
            ax.plot(segment["x_km"], segment["y_km"], linewidth=0.45, alpha=0.25,)

    ax.plot([x1, x2,], [y1, y2,], linewidth=4, label="Simulated subsea cable",)
    ax.scatter(0, 0, marker="x", s=100, linewidth=2, label="Cable centre / origin",)
    ax.axhline(0, linewidth=1, linestyle="--",)
    ax.axvline(0, linewidth=1, linestyle="--",)
    limit = max(np.abs(candidate_data["x_km"]).max(),  np.abs(candidate_data["y_km"]).max(),)
    ax.set_xlim(-limit, limit,)
    ax.set_ylim(-limit, limit,)
    ax.set_aspect("equal", adjustable="box",)
    ax.set_xlabel("$x$ [km]")
    ax.set_ylabel("$y$ [km]")
    ax.set_title("AIS tracks in cable-aligned coordinate system")
    ax.legend()
    save_plot(fig, "08_local_xy_coordinates.png",)


def time_gaps(time_gap_analysis, time_gap_sensitivity):
    """time_gap_distribution, time_gap_threshold_sensitivity, time_gap_vs_distance"""
    # ============================================================
    # Plot 1 — time-gap distribution
    # ============================================================

    plot_gaps = time_gap_analysis.loc[
        time_gap_analysis["dt_minutes"] <= 120,
        "dt_minutes"
    ]

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.hist(plot_gaps, bins=np.arange(0, 121, 1), edgecolor="black")
    ax.set_yscale("log")
    ax.set_xlabel("Time between consecutive AIS observations [min]")
    ax.set_ylabel("Number of transitions")
    ax.set_title("Distribution of consecutive AIS time gaps")
    save_plot(fig, "time_gap_distribution.png")


    # ============================================================
    # Plot 2 — passage count sensitivity
    # ============================================================

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.plot(
        time_gap_sensitivity["time_gap_threshold_min"],
        time_gap_sensitivity["resulting_passages"],
        marker="o"
    )
    ax.set_xlabel("Time-gap threshold [min]")
    ax.set_ylabel("Resulting number of vessel passages")
    ax.set_title("Sensitivity of vessel passages to time-gap threshold")
    save_plot(fig, "time_gap_threshold_sensitivity.png")


    # ============================================================
    # Plot 3 — time gap versus spatial separation
    # ============================================================

    plot_gap_distance = time_gap_analysis[
        (time_gap_analysis["dt_minutes"] <= 120)
        & np.isfinite(time_gap_analysis["gap_distance_km"])
    ]

    fig, ax = plt.subplots(figsize=(8, 6))
    ax.scatter(
        plot_gap_distance["dt_minutes"],
        plot_gap_distance["gap_distance_km"],
        s=15,
        alpha=0.4
    )
    ax.set_xlabel("Time between consecutive AIS observations [min]")
    ax.set_ylabel("Spatial separation [km]")
    ax.set_title("Time gap and spatial separation between AIS observations")
    save_plot(fig, "time_gap_vs_distance.png")


def speed(speed_analysis, comparison, borderline, ship_type_summary, SPEED_JUMP_KNOTS):
    """speed_analysis_30_40_knots_vs_SOG, speed_analysis_above_30_by_ship_type,
    speed_analysis_implied_and_SOG_distribution, speed_analysis_implied_speed_zoom,
    speed_analysis_implied_vs_SOG"""
    # 30–40 knot cases against SOG

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.scatter(borderline["mean_SOG_knots"], borderline["implied_speed_knots"], s=25, alpha=0.6)
    ax.plot([0, 40], [0, 40], linestyle="--", linewidth=1)
    ax.set_xlim(0, 40)
    ax.set_ylim(28, 42)
    ax.set_xlabel("Reported SOG [knots]")
    ax.set_ylabel("Implied point-to-point speed [knots]")
    ax.set_title("Transitions with implied speed between 30 and 40 knots")
    save_plot(fig, "speed_analysis_30_40_knots_vs_SOG.png")

    # ============================================================
    # Plot — percentage of transitions above 30 knots by vessel type
    # ============================================================

    plot_types = ship_type_summary[ship_type_summary["transitions"] >= 30].copy()

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.bar(plot_types["Ship type"], plot_types["pct_above_30"])
    ax.set_xlabel("Vessel type")
    ax.set_ylabel("Transitions above 30 knots [%]")
    ax.set_title("Implied-speed anomalies by vessel type")
    ax.tick_params(axis="x", rotation=45)
    save_plot(fig, "speed_analysis_above_30_by_ship_type.png")

    # ============================================================
    # Plot 1 — implied speed compared with reported SOG
    # ============================================================
    plot_implied = speed_analysis.loc[speed_analysis["implied_speed_knots"] <= 120, "implied_speed_knots"]
    plot_sog = speed_analysis.loc[speed_analysis["mean_SOG_knots"] <= 120, "mean_SOG_knots"].dropna()

    bins = np.arange(0, 122, 2)

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.hist(plot_implied, bins=bins, histtype="step", linewidth=2, label="Implied speed")
    ax.hist(plot_sog, bins=bins, histtype="step", linewidth=2, label="Reported SOG")
    ax.axvline(SPEED_JUMP_KNOTS, linestyle="--", linewidth=2, label=f"{SPEED_JUMP_KNOTS:.0f}-knot threshold")
    ax.set_yscale("log")
    ax.set_xlim(0, 120)
    ax.set_xlabel("Speed [knots]")
    ax.set_ylabel("Number of transitions (log scale)")
    ax.set_title("Implied speed compared with reported SOG")
    ax.legend()
    save_plot(fig, "speed_analysis_implied_and_SOG_distribution.png")
    # ============================================================
    # Plot 2 — zoom on normal speed range
    # ============================================================
    normal_range = speed_analysis.loc[speed_analysis["implied_speed_knots"] <= 60, "implied_speed_knots"]
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.hist(normal_range, bins=60, edgecolor="black")
    ax.set_xlabel("Implied point-to-point speed [knots]")
    ax.set_ylabel("Number of transitions")
    ax.set_title("Implied AIS speed distribution: 0–60 knots")
    save_plot(fig, "speed_analysis_implied_speed_zoom.png")

    # ============================================================
    # Plot 3 — implied speed versus reported SOG
    # ============================================================
    plot_comparison = comparison[(comparison["implied_speed_knots"] <= 100) & (comparison["mean_SOG_knots"] <= 100)]
    fig, ax = plt.subplots(figsize=(7, 7))
    ax.hexbin(plot_comparison["mean_SOG_knots"], plot_comparison["implied_speed_knots"], gridsize=50, mincnt=1)
    ax.plot([0, 100], [0, 100], linestyle="--", linewidth=1)
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.set_xlabel("Reported SOG [knots]")
    ax.set_ylabel("Implied point-to-point speed [knots]")
    ax.set_title("Implied speed compared with reported SOG")
    save_plot(fig, "speed_analysis_implied_vs_SOG.png")


def prepared(clean_passages, final_passage_summary, subsegment_summary, finite_final_speeds,
             x1, y1, x2, y2, MIN_DISPLACEMENT_KM, SPEED_JUMP_KNOTS):
    """09_prepared_AIS_passages, 10_passage_point_distribution,
    11_subsegment_displacement_distribution, 12_final_passage_speed_distribution"""
    # ============================================================
    # 13. Plot — prepared AIS observations
    # ============================================================
    fig, ax = plt.subplots(figsize=(11, 10))
    for _, segment in clean_passages.groupby("speed_subsegment_id", sort=False,):
        segment = (segment.sort_values("Timestamp"))
        ax.plot(segment["x_km"], segment["y_km"], linewidth=0.7, alpha=0.35,)

    # Cable
    ax.plot([x1, x2,], [y1, y2,], linewidth=4, label="Simulated subsea cable",)

    # Origin
    ax.scatter(0, 0, marker="x", s=100, linewidth=2, label="Cable centre / origin",)
    ax.axhline(0, linewidth=0.8, linestyle="--",)
    ax.axvline(0, linewidth=0.8, linestyle="--",)
    ax.set_aspect("equal", adjustable="box",)
    ax.set_xlabel("$x$ [km]")
    ax.set_ylabel("$y$ [km]")
    ax.set_title("Prepared AIS vessel passages")
    ax.legend()
    save_plot(fig, "09_prepared_AIS_passages.png",)

    # ============================================================
    # 14. Plot — observations per ORIGINAL vessel passage
    # ============================================================
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.hist(final_passage_summary["n_observations"], bins=30, edgecolor="black",)
    ax.set_xlabel("AIS observations per vessel passage")
    ax.set_ylabel("Number of vessel passages")
    ax.set_title("Observations per prepared vessel passage")
    save_plot(fig, "10_passage_point_distribution.png",)

    # ============================================================
    # 15. Plot — displacement of retained speed subsegments
    # ============================================================
    retained_displacement = subsegment_summary.loc[subsegment_summary["retained_subsegment"], "displacement_km"]
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.hist(retained_displacement, bins=30, edgecolor="black")
    ax.axvline(MIN_DISPLACEMENT_KM, linestyle="--", linewidth=2, label=(f"Minimum = " f"{MIN_DISPLACEMENT_KM:.2f} km"),)
    ax.set_xlabel("Subsegment start-to-end displacement [km]")
    ax.set_ylabel("Number of speed subsegments")
    ax.set_title("AIS subsegment displacement distribution")
    ax.legend()
    save_plot(fig, "11_subsegment_displacement_distribution.png",)

    # ============================================================
    # 16. Plot — maximum implied speed after preparation
    # ============================================================
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.hist(finite_final_speeds, bins=30, edgecolor="black",)
    ax.axvline(SPEED_JUMP_KNOTS, linestyle="--", linewidth=2, label=(f"Jump threshold = " f"{SPEED_JUMP_KNOTS:.0f} knots"),)
    ax.set_xlabel("Maximum implied point-to-point speed [knots]")
    ax.set_ylabel("Number of retained subsegments")
    ax.set_title("Maximum implied speed after preparation")
    ax.legend()
    save_plot(fig, "12_final_passage_speed_distribution.png",)
