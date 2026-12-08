#!/usr/bin/env python3
"""
AIS data cleaning: study region, cable-aligned coordinates and vessel passages.

Author: paolapolanco
Input : ../aisdk-2026-09-16.csv, ../D5_2024.tif (bathymetry)  [held-out day, same settings as data_cleaning.py]
Output: holdout/data_cleaning/  (AIS_passages_transition_checked.csv.gz, summaries, audit files, plots)
"""

from pathlib import Path
import os
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))  # analysis/, for the plots package
import json
import numpy as np
import pandas as pd
from pyproj import Transformer
import rasterio

from plots import data_cleaning as plots

# ============================================================
# Settings
# ============================================================
BASE_DIR = Path(__file__).resolve().parent          # holdout/
ANALYSIS_DIR = BASE_DIR.parent                       # analysis/ (raw data, bathymetry, plots)
REPLAY_FILE = os.environ.get("P7_LOCAL_COORDINATES_FILE")
FILE = ANALYSIS_DIR / "aisdk-2026-09-16.csv"
BATHYMETRY_FILE = ANALYSIS_DIR / "D5_2024.tif"
OUTPUT_DIR = BASE_DIR / "data_cleaning"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True,)

# ============================================================
# Exploratory region
# ============================================================
PARENT = {"lat_min": 56.30, "lat_max": 56.85, "lon_min": 10.80, "lon_max": 12.10,}

# ============================================================
# Selected study region
# ============================================================
CANDIDATE = {"lat_min": 56.49, "lat_max": 56.71, "lon_min": 11.65, "lon_max": 12.05,}

# keep the disc of radius SELECTION_RADIUS_KM around the cable centre
SELECTION_RADIUS_KM = 12.0

# ============================================================
# Grid settings
# ============================================================

# Coarse grid for numerical summaries
GRID_DEG = 0.1

CHUNK_SIZE = 500_000
TIME_GAP = pd.Timedelta(minutes=30)
USECOLS = ["# Timestamp", "MMSI", "Latitude", "Longitude", "SOG", "COG", "Heading", "Navigational status", "Ship type", "Name",]

# ============================================================
# Coarse grid
# ============================================================
N_LAT = int(np.ceil((PARENT["lat_max"] - PARENT["lat_min"]) / GRID_DEG))
N_LON = int(np.ceil((PARENT["lon_max"] - PARENT["lon_min"]) / GRID_DEG))

plots.setup(OUTPUT_DIR=OUTPUT_DIR, PARENT=PARENT, CANDIDATE=CANDIDATE, GRID_DEG=GRID_DEG,
            N_LAT=N_LAT, N_LON=N_LON, TIME_GAP=TIME_GAP, BATHYMETRY_FILE=BATHYMETRY_FILE)

# ============================================================
# Data functions
# ============================================================

def normalize_columns(df):
    df = df.copy()
    df.columns = (df.columns.str.replace("\ufeff", "", regex=False,).str.strip())
    return df.rename(columns={"# Timestamp": "Timestamp",})

def clean_chunk(df):
    df = df.copy()
    df["Latitude"] = pd.to_numeric(df["Latitude"], errors="coerce",)
    df["Longitude"] = pd.to_numeric(df["Longitude"], errors="coerce",)
    df["MMSI"] = (df["MMSI"].astype("string").str.strip())
    df = df.dropna(subset=["MMSI", "Latitude", "Longitude",])
    df = df[df["Latitude"].between(-90, 90,) & df["Longitude"].between(-180, 180,)].copy()
    return df

def select_parent_region(df):
    return df[
        df["Latitude"].between(PARENT["lat_min"], PARENT["lat_max"], inclusive="left",)
        &
        df["Longitude"].between(PARENT["lon_min"], PARENT["lon_max"], inclusive="left",)
    ].copy()

def select_candidate_region(df):
    return df[df["Latitude"].between(CANDIDATE["lat_min"], CANDIDATE["lat_max"],) & df["Longitude"].between(CANDIDATE["lon_min"], CANDIDATE["lon_max"],)].copy()

def add_grid_indices(df):
    df = df.copy()
    df["lat_idx"] = np.floor((df["Latitude"] - PARENT["lat_min"]) / GRID_DEG).astype(int)
    df["lon_idx"] = np.floor((df["Longitude"] - PARENT["lon_min"]) / GRID_DEG).astype(int)
    return df[df["lat_idx"].between(0, N_LAT - 1,) & df["lon_idx"].between(0, N_LON - 1,)].copy()

# ============================================================
# Read AIS data
# ============================================================
if not REPLAY_FILE:
    regional_parts = []
    reader = pd.read_csv(FILE, usecols=USECOLS, chunksize=CHUNK_SIZE, low_memory=False,)
    for chunk in reader:
        chunk = normalize_columns(chunk)
        chunk = clean_chunk(chunk)
        chunk = select_parent_region(chunk)
        if chunk.empty:
            continue
        chunk["Timestamp"] = pd.to_datetime(chunk["Timestamp"], format="%d/%m/%Y %H:%M:%S", errors="coerce", utc=True,)
        chunk = chunk.dropna(subset=["Timestamp"])
        if chunk.empty:
            continue
        chunk = add_grid_indices(chunk)
        regional_parts.append(chunk)

    if not regional_parts:
        raise ValueError("No AIS observations found in the parent region.")

    regional = (pd.concat(regional_parts, ignore_index=True,).sort_values(["MMSI", "Timestamp",]).reset_index(drop=True))
    candidate_data = select_candidate_region(regional)

    # plots 00-04
    plots.region(regional, candidate_data)

    # ============================================================
    # Save regional AIS data
    # ============================================================
    regional.to_csv(OUTPUT_DIR / "parent_region_AIS.csv.gz", index=False, compression="gzip",)
    candidate_data.to_csv(OUTPUT_DIR / "candidate_region_AIS.csv.gz", index=False, compression="gzip",)
    print()
    print("STUDY REGION")
    print(f"Parent region: " f"{len(regional):,} observations | " f"{regional['MMSI'].nunique()} vessels")
    print(f"Candidate region: " f"{len(candidate_data):,} observations | " f"{candidate_data['MMSI'].nunique()} vessels")
    print(f"Latitude: " f"{CANDIDATE['lat_min']:.4f} " f"to " f"{CANDIDATE['lat_max']:.4f}")
    print(f"Longitude: " f"{CANDIDATE['lon_min']:.4f} " f"to " f"{CANDIDATE['lon_max']:.4f}")

    # ============================================================
    # Simulated seabed infrastructure
    # ============================================================

    # synthetic subsea cable (lat/lon)
    CABLE = {"lat_1": 56.665, "lon_1": 11.735,  "lat_2": 56.535, "lon_2": 11.965,}
    CABLE_CENTER = {"lat": (CABLE["lat_1"] + CABLE["lat_2"]) / 2,  "lon": (CABLE["lon_1"] + CABLE["lon_2"]) / 2,}

    # ============================================================
    # Bathymetry file
    # ============================================================
    if not BATHYMETRY_FILE.exists():
        raise FileNotFoundError(f"Bathymetry file not found:\n" f"{BATHYMETRY_FILE}")

    # ============================================================
    # Sample bathymetry along cable
    # ============================================================
    N_CABLE_SAMPLES = 200
    cable_lons = np.linspace(CABLE["lon_1"], CABLE["lon_2"], N_CABLE_SAMPLES,)
    cable_lats = np.linspace(CABLE["lat_1"], CABLE["lat_2"], N_CABLE_SAMPLES,)
    with rasterio.open(BATHYMETRY_FILE) as src:
        if (src.crs is not None and src.crs.to_epsg() != 4326):
            cable_transformer = (Transformer.from_crs("EPSG:4326", src.crs, always_xy=True,))
            cable_x, cable_y = cable_transformer.transform(cable_lons, cable_lats)
        else:
            cable_x = cable_lons
            cable_y = cable_lats
        sampled_depths = np.ma.array(list(src.sample(zip(cable_x, cable_y), masked=True)))[:, 0].astype(float).filled(np.nan)

    sampled_depths = (sampled_depths.astype(float))
    sampled_depths[~np.isfinite(sampled_depths)] = np.nan
    if not np.isfinite(sampled_depths).any():
        raise ValueError("No valid bathymetry samples along the cable.")
    if np.nanmedian(sampled_depths) < 0:
        water_depth = (-sampled_depths)

    else:
        water_depth = (sampled_depths)

    # plots 05-06
    plots.cable(candidate_data, CABLE, CABLE_CENTER, water_depth, N_CABLE_SAMPLES)
    valid = np.isfinite(water_depth)

    # ============================================================
    # simulated cable
    # ============================================================
    cable_data = pd.DataFrame({
        "point": ["endpoint_1", "centre", "endpoint_2",],
        "Latitude": [CABLE["lat_1"], CABLE_CENTER["lat"], CABLE["lat_2"],],
        "Longitude": [CABLE["lon_1"], CABLE_CENTER["lon"], CABLE["lon_2"],],
    })
    cable_data.to_csv(OUTPUT_DIR / "simulated_subsea_cable.csv", index=False,)
    print()
    print("SIMULATED INFRASTRUCTURE")
    print(f"Cable: " f"({CABLE['lat_1']:.4f}, " f"{CABLE['lon_1']:.4f}) " f"→ " f"({CABLE['lat_2']:.4f}, " f"{CABLE['lon_2']:.4f})")
    print(f"Centre: " f"({CABLE_CENTER['lat']:.4f}, " f"{CABLE_CENTER['lon']:.4f})")
    if valid.any():
        print(f"Depth along cable: " f"{np.nanmin(water_depth):.1f}–" f"{np.nanmax(water_depth):.1f} m " f"(mean " f"{np.nanmean(water_depth):.1f} m)")

    # ============================================================
    # Coordinate transformation
    # ============================================================
    transformer = Transformer.from_crs("EPSG:4326", "EPSG:32632", always_xy=True,)

    # ============================================================
    # Project AIS observations
    # ============================================================
    candidate_data = (candidate_data.copy())
    candidate_data["E_m"], candidate_data["N_m"] = transformer.transform(candidate_data["Longitude"].to_numpy(),  candidate_data["Latitude"].to_numpy(),)

    # ============================================================
    # Project cable endpoints
    # ============================================================
    E1, N1 = transformer.transform(CABLE["lon_1"], CABLE["lat_1"],)
    E2, N2 = transformer.transform(CABLE["lon_2"], CABLE["lat_2"],)

    # ============================================================
    # Cable centre
    # ============================================================
    E_c = (E1 + E2) / 2
    N_c = (N1 + N2) / 2

    # ============================================================
    # Cable length
    # ============================================================
    dE = E2 - E1
    dN = N2 - N1
    CABLE_LENGTH_M = np.sqrt(dE**2 + dN**2)
    CABLE_LENGTH_KM = (CABLE_LENGTH_M / 1000)

    # ============================================================
    # Cable orientation
    # ============================================================
    theta = np.arctan2(dN, dE,)
    theta_deg = np.degrees(theta)
    cos_theta = np.cos(theta)
    sin_theta = np.sin(theta)

    # ============================================================
    # Translate AIS coordinates to cable centre
    # ============================================================
    E_shift = (candidate_data["E_m"].to_numpy() - E_c)
    N_shift = (candidate_data["N_m"].to_numpy() - N_c)

    # ============================================================
    # Rotate so cable lies on x-axis
    # ============================================================
    candidate_data["x_m"] = (cos_theta * E_shift + sin_theta * N_shift)
    candidate_data["y_m"] = (-sin_theta * E_shift + cos_theta * N_shift)
    candidate_data["x_km"] = (candidate_data["x_m"] / 1000)
    candidate_data["y_km"] = (candidate_data["y_m"] / 1000)

    # ============================================================
    # Transform cable endpoints to local coordinates
    # ============================================================

    def EN_to_local(E, N,):
        E_local = E - E_c
        N_local = N - N_c
        x = (cos_theta * E_local + sin_theta * N_local)
        y = (-sin_theta * E_local + cos_theta * N_local)
        return x, y

    x1, y1 = EN_to_local(E1, N1,)
    x2, y2 = EN_to_local(E2, N2,)
    x1 /= 1000
    y1 /= 1000
    x2 /= 1000
    y2 /= 1000

    # plots 07-08
    plots.coordinates(candidate_data, E1, N1, E2, N2, E_c, N_c, x1, y1, x2, y2)

    # ============================================================
    # Save transformed AIS data
    # ============================================================
    candidate_data.to_csv(OUTPUT_DIR / "candidate_region_local_coordinates.csv.gz", index=False, compression="gzip",)
    print()
    print("COORDINATE SYSTEM")
    print(f"Cable length: " f"{CABLE_LENGTH_KM:.2f} km")
    print(f"Cable orientation: " f"{theta_deg:.2f} degrees")
    print(f"Cable centre UTM: " f"E = {E_c:.1f} m, " f"N = {N_c:.1f} m")
    print(f"Local endpoint 1: " f"({x1:.3f}, " f"{y1:.3f}) km")
    print(f"Local endpoint 2: " f"({x2:.3f}, " f"{y2:.3f}) km")

else:
    candidate_data = pd.read_csv(REPLAY_FILE, dtype={"MMSI": "string"})
    candidate_data["Timestamp"] = pd.to_datetime(candidate_data["Timestamp"], errors="raise", utc=True)
    # recreate the cable geometry without the bathymetry raster
    transformer = Transformer.from_crs("EPSG:4326", "EPSG:32632", always_xy=True)
    E1, N1 = transformer.transform(11.735, 56.665)
    E2, N2 = transformer.transform(11.965, 56.535)
    CABLE_LENGTH_KM = np.hypot(E2-E1, N2-N1) / 1000
    x1, x2 = -CABLE_LENGTH_KM / 2, CABLE_LENGTH_KM / 2
    y1 = y2 = 0.0
    print("Using supplied cable-aligned observations:", REPLAY_FILE)

# keep the disc of radius SELECTION_RADIUS_KM around the cable centre
in_disc = np.hypot(candidate_data["x_km"], candidate_data["y_km"]) <= SELECTION_RADIUS_KM
print(f"Observations in the {SELECTION_RADIUS_KM:g} km disc: {int(in_disc.sum()):,} of {len(candidate_data):,} in the rectangle")
candidate_data = candidate_data.loc[in_disc].copy()


# ============================================================
# Parameters
# ============================================================

MIN_POINTS = 5

MIN_DISPLACEMENT_KM = 0.5

SPEED_JUMP_KNOTS = 30.0

SPEED_SENSITIVITY_KNOTS = [20.0, 25.0, 30.0, 35.0, 40.0, 50.0, 60.0, 80.0]

# ============================================================
# Helper — implied point-to-point speed
# ============================================================

def implied_speed_knots(segment):
    segment = (segment.sort_values("Timestamp").reset_index(drop=True))
    if len(segment) < 2:
        return np.array([], dtype=float,)
    x = (segment["x_km"].to_numpy())
    y = (segment["y_km"].to_numpy())
    distance_km = np.hypot(np.diff(x), np.diff(y),)
    dt_hours = (segment["Timestamp"].diff().dt.total_seconds().to_numpy()[1:] / 3600)
    speed_knots = np.full(len(distance_km), np.inf, dtype=float,)
    valid = (np.isfinite(distance_km) & np.isfinite(dt_hours) & (dt_hours > 0))
    speed_knots[valid] = (distance_km[valid] / dt_hours[valid] / 1.852)
    return speed_knots

# ============================================================
# Helper — implied speed if one middle point is removed
# ============================================================

def bridge_speed_knots(segment, i,):
    p_prev = (segment.iloc[i - 1])
    p_next = (segment.iloc[i + 1])
    distance_km = np.hypot(p_next["x_km"] - p_prev["x_km"],  p_next["y_km"] - p_prev["y_km"],)
    dt_hours = ((p_next["Timestamp"] - p_prev["Timestamp"]).total_seconds() / 3600)
    if (not np.isfinite(distance_km) or dt_hours <= 0):
        return np.inf
    return (distance_km / dt_hours / 1.852)

# ============================================================
# Helper — clean speed anomalies inside one vessel passage

# ============================================================

def clean_speed_anomalies(segment, speed_threshold_knots,):
    work = (segment.sort_values("Timestamp").copy().reset_index(drop=True))
    removed_points = []

    # --------------------------------------------------------
    # Remove isolated position spikes
    # --------------------------------------------------------
    while len(work) >= 3:
        speeds = implied_speed_knots(work)
        point_removed = False
        for i in range(1, len(work) - 1,):
            speed_before = (speeds[i - 1])
            speed_after = (speeds[i])

            # both sides of the middle point are implausible
            if (speed_before > speed_threshold_knots and speed_after > speed_threshold_knots):
                bridge_speed = (bridge_speed_knots(work, i,))

                # previous -> next is plausible: isolated bad position
                if (bridge_speed <= speed_threshold_knots
                    and work.iloc[i + 1]["Timestamp"] - work.iloc[i - 1]["Timestamp"] <= TIME_GAP):
                    removed = (work.iloc[i].copy())
                    removed["removal_reason"] = ("isolated_position_spike")
                    removed["speed_before_knots"] = speed_before
                    removed["speed_after_knots"] = speed_after
                    removed["bridge_speed_knots"] = bridge_speed
                    removed_points.append(removed)
                    work = (work.drop(index=work.index[i]).reset_index(drop=True))
                    point_removed = True
                    break

        # removing one point may reveal another anomaly
        if not point_removed:
            break

    # --------------------------------------------------------
    # Split at remaining above-threshold transitions
    # --------------------------------------------------------
    if len(work) < 2:
        return ([work], removed_points, 0,)
    speeds = implied_speed_knots(work)
    bad_edges = np.where(speeds > speed_threshold_knots)[0]
    split_positions = (bad_edges + 1).tolist()
    boundaries = ([0] + split_positions + [len(work)])
    pieces = []
    for start, end in zip(boundaries[:-1], boundaries[1:],):
        piece = (work.iloc[start:end].copy().reset_index(drop=True))
        if not piece.empty:
            pieces.append(piece)
    n_speed_splits = len(split_positions)
    return (pieces, removed_points, n_speed_splits,)

# ============================================================
# 1. Start from all observations in the selected study region
# ============================================================
prepared_data = (candidate_data.copy().sort_values(["MMSI", "Timestamp",]).reset_index(drop=True))

# preserve original row identity
prepared_data["source_record_id"] = np.arange(len(prepared_data))
prepared_data["SOG_raw"] = prepared_data["SOG"]
prepared_data["SOG"] = pd.to_numeric(prepared_data["SOG"], errors="coerce")
invalid_sog = (
    ~np.isfinite(prepared_data["SOG"])
    | (prepared_data["SOG"] < 0)
    | (prepared_data["SOG"] > 102.2)
)
prepared_data.loc[invalid_sog, "SOG"] = np.nan
n_input_observations = len(prepared_data)
if prepared_data.empty:
    raise ValueError("No observations in the selected region.")
if prepared_data[["MMSI", "Timestamp"]].isna().any().any():
    raise ValueError("Missing MMSI or timestamp in candidate observations.")
if not np.isfinite(prepared_data[["Latitude", "Longitude", "x_km", "y_km"]].to_numpy(dtype=float)).all():
    raise ValueError("Non-finite candidate coordinates.")

# ============================================================
# 2. Remove exact duplicate AIS observations
# ============================================================
n_before_duplicates = len(prepared_data)
duplicate_mask = prepared_data.duplicated(["MMSI", "Timestamp", "Latitude", "Longitude"], keep="first")
prepared_data.loc[duplicate_mask].to_csv(OUTPUT_DIR / "removed_duplicate_records.csv.gz", index=False, compression="gzip")
prepared_data = (prepared_data.drop_duplicates(subset=["MMSI", "Timestamp", "Latitude", "Longitude",], keep="first",).reset_index(drop=True))
n_exact_duplicates_removed = (n_before_duplicates - len(prepared_data))

# ============================================================
# 3. Remove conflicting same-timestamp observations
# ============================================================
timestamp_counts = (prepared_data.groupby(["MMSI", "Timestamp",]).size())
bad_timestamp_keys = (timestamp_counts[timestamp_counts > 1].index)
if len(bad_timestamp_keys) > 0:
    record_keys = (pd.MultiIndex.from_frame(prepared_data[["MMSI", "Timestamp",]]))
    inconsistent_mask = (record_keys.isin(bad_timestamp_keys))
    inconsistent_timestamp_rows = (prepared_data[inconsistent_mask].copy())
    inconsistent_timestamp_rows["removal_reason"] = ("conflicting_same_timestamp")
    n_inconsistent_timestamp_rows = int(inconsistent_mask.sum())
    prepared_data = (prepared_data[~inconsistent_mask].copy().reset_index(drop=True))

else:
    inconsistent_timestamp_rows = (prepared_data.iloc[0:0].copy())
    inconsistent_timestamp_rows["removal_reason"] = pd.Series(dtype="string")
    n_inconsistent_timestamp_rows = 0

# ============================================================
# 4. Sort observations chronologically for each vessel
# ============================================================
prepared_data = (prepared_data.sort_values(["MMSI", "Timestamp",]).reset_index(drop=True))


# ============================================================
# TIME-GAP ANALYSIS BEFORE CHOOSING A PASSAGE THRESHOLD

# ============================================================

TIME_GAP_CANDIDATES_MIN = [1, 2, 5, 10, 15, 20, 30, 45, 60, 90, 120]

time_gap_analysis = prepared_data.copy()
time_gap_analysis["Ship type"] = time_gap_analysis["Ship type"].fillna("Unknown")

g = time_gap_analysis.groupby("MMSI", sort=False)

time_gap_analysis["prev_time"] = g["Timestamp"].shift(1)
time_gap_analysis["prev_x_km"] = g["x_km"].shift(1)
time_gap_analysis["prev_y_km"] = g["y_km"].shift(1)

time_gap_analysis["dt_minutes"] = (
    time_gap_analysis["Timestamp"] - time_gap_analysis["prev_time"]
).dt.total_seconds() / 60

time_gap_analysis["gap_distance_km"] = np.hypot(
    time_gap_analysis["x_km"] - time_gap_analysis["prev_x_km"],
    time_gap_analysis["y_km"] - time_gap_analysis["prev_y_km"]
)

time_gap_analysis = time_gap_analysis[
    (time_gap_analysis["dt_minutes"] > 0)
    & np.isfinite(time_gap_analysis["dt_minutes"])
].copy()


# ============================================================
# Numerical time-gap summary
# ============================================================

gap_quantiles = [0.50, 0.90, 0.95, 0.99, 0.995, 0.999]

print()
print("TIME-GAP ANALYSIS")
print("=" * 70)
print(f"Consecutive same-vessel transitions: {len(time_gap_analysis):,}")

print("\nTime-gap quantiles [minutes]")
print(time_gap_analysis["dt_minutes"].quantile(gap_quantiles).round(3).to_string())

print()
print(f"Minimum time gap: {time_gap_analysis['dt_minutes'].min():.3f} min")
print(f"Median time gap: {time_gap_analysis['dt_minutes'].median():.3f} min")
print(f"Maximum time gap: {time_gap_analysis['dt_minutes'].max():.2f} min")


# ============================================================
# Passage-threshold sensitivity
# ============================================================

n_mmsi_before_passage_split = prepared_data["MMSI"].nunique()
time_gap_sensitivity_rows = []

for threshold in TIME_GAP_CANDIDATES_MIN:
    n_large_gaps = int((time_gap_analysis["dt_minutes"] > threshold).sum())
    n_passages = n_mmsi_before_passage_split + n_large_gaps

    time_gap_sensitivity_rows.append({
        "time_gap_threshold_min": threshold,
        "gaps_above_threshold": n_large_gaps,
        "resulting_passages": n_passages,
        "pct_transitions_above_threshold": 100 * n_large_gaps / len(time_gap_analysis) if len(time_gap_analysis) else 0.0
    })

time_gap_sensitivity = pd.DataFrame(time_gap_sensitivity_rows)

print()
print("TIME-GAP THRESHOLD SENSITIVITY")
print("-" * 70)
print(time_gap_sensitivity.round(3).to_string(index=False))


# ============================================================
# Distribution of gap sizes
# ============================================================

gap_bins = [0, 0.5, 1, 2, 5, 10, 15, 30, 60, 120, np.inf]
gap_labels = [
    "0–0.5",
    "0.5–1",
    "1–2",
    "2–5",
    "5–10",
    "10–15",
    "15–30",
    "30–60",
    "60–120",
    ">120"
]

time_gap_analysis["gap_group"] = pd.cut(
    time_gap_analysis["dt_minutes"],
    bins=gap_bins,
    labels=gap_labels,
    right=True
)

gap_group_summary = (
    time_gap_analysis["gap_group"]
    .value_counts(sort=False)
    .rename("transitions")
    .reset_index()
)

print()
print("TIME-GAP DISTRIBUTION")
print("-" * 70)
print(gap_group_summary.to_string(index=False))


# ============================================================
# Time gaps by vessel type
# ============================================================

time_gap_by_ship_type = (
    time_gap_analysis.groupby("Ship type")
    .agg(
        transitions=("dt_minutes", "size"),
        median_gap_min=("dt_minutes", "median"),
        p95_gap_min=("dt_minutes", lambda x: x.quantile(0.95)),
        p99_gap_min=("dt_minutes", lambda x: x.quantile(0.99)),
        max_gap_min=("dt_minutes", "max")
    )
    .sort_values("transitions", ascending=False)
)

print()
print("TIME GAPS BY VESSEL TYPE")
print("-" * 70)
print(time_gap_by_ship_type.round(3).to_string())


# ============================================================
# Inspect all relatively large gaps
# ============================================================

large_gaps = time_gap_analysis[
    time_gap_analysis["dt_minutes"] > 10
].copy()

large_gaps = large_gaps[
    ["MMSI", "Ship type", "prev_time", "Timestamp", "dt_minutes", "gap_distance_km"]
].sort_values("dt_minutes", ascending=False)

print()
print("TRANSITIONS WITH TIME GAP > 10 MINUTES")
print("-" * 70)
print(large_gaps.round({"dt_minutes": 2, "gap_distance_km": 2}).to_string(index=False))


# plots: time gaps
plots.time_gaps(time_gap_analysis, time_gap_sensitivity)


# ============================================================
# Save time-gap analysis
# ============================================================

time_gap_analysis.to_csv(
    OUTPUT_DIR / "time_gap_analysis.csv.gz",
    index=False,
    compression="gzip"
)

time_gap_sensitivity.to_csv(
    OUTPUT_DIR / "time_gap_threshold_sensitivity.csv",
    index=False
)

time_gap_by_ship_type.to_csv(
    OUTPUT_DIR / "time_gap_by_ship_type.csv"
)

large_gaps.to_csv(
    OUTPUT_DIR / "large_time_gaps.csv",
    index=False
)


# ============================================================
# 5. Define ORIGINAL vessel passages
# ============================================================
prepared_data["new_passage"] = (prepared_data.groupby("MMSI")["Timestamp"].diff().gt(TIME_GAP))
prepared_data["passage_local_id"] = (prepared_data.groupby("MMSI")["new_passage"].cumsum().fillna(0).astype(int))
prepared_data["passage_id"] = (prepared_data.groupby(["MMSI", "passage_local_id",], sort=False,).ngroup() + 1)
n_initial_passages = (prepared_data["passage_id"].nunique())

# ============================================================
# Collapse consecutive runs of exactly repeated positions.
# ============================================================
previous = prepared_data.groupby("passage_id", sort=False)
same_position = (
    prepared_data["Latitude"].eq(previous["Latitude"].shift(1))
    & prepared_data["Longitude"].eq(previous["Longitude"].shift(1))
)
dt = previous["Timestamp"].diff()
new_position_run = (
    ~same_position | dt.isna() | dt.gt(TIME_GAP) | dt.le(pd.Timedelta(0))
)
prepared_data["position_run_id"] = new_position_run.cumsum()
runs = prepared_data.groupby("position_run_id", sort=False)
prepared_data["position_run_last_time"] = runs["Timestamp"].transform("max")
prepared_data["position_run_n_reports"] = runs["Timestamp"].transform("size")
repeated_position_rows = prepared_data.loc[~new_position_run].copy()
repeated_position_rows["removal_reason"] = "consecutive_identical_position_run"
repeated_position_rows.to_csv(
    OUTPUT_DIR / "collapsed_repeated_position_reports.csv.gz",
    index=False, compression="gzip",
)
n_repeated_positions_collapsed = len(repeated_position_rows)
prepared_data = prepared_data.loc[new_position_run].copy().reset_index(drop=True)
print(f"Consecutive repeated-position reports collapsed: {n_repeated_positions_collapsed:,}")
# transitions are timed from the first report of a run

# ============================================================
# SPEED ANALYSIS BEFORE CHOOSING A JUMP THRESHOLD
# ============================================================
speed_analysis = prepared_data.copy()
speed_analysis["SOG"] = pd.to_numeric(speed_analysis["SOG"], errors="coerce")

# SOG = 102.3 means not available
speed_analysis.loc[(speed_analysis["SOG"] < 0) | (speed_analysis["SOG"] > 102.2), "SOG"] = np.nan
g = speed_analysis.groupby("passage_id", sort=False)
speed_analysis["prev_time"] = g["Timestamp"].shift(1)
speed_analysis["prev_x_km"] = g["x_km"].shift(1)
speed_analysis["prev_y_km"] = g["y_km"].shift(1)
speed_analysis["prev_SOG"] = g["SOG"].shift(1)
speed_analysis["dt_minutes"] = (speed_analysis["Timestamp"] - speed_analysis["prev_time"]).dt.total_seconds() / 60
speed_analysis["distance_km"] = np.hypot(speed_analysis["x_km"] - speed_analysis["prev_x_km"], speed_analysis["y_km"] - speed_analysis["prev_y_km"])
speed_analysis["implied_speed_knots"] = (speed_analysis["distance_km"] / (speed_analysis["dt_minutes"] / 60) / 1.852)

# mean reported SOG at the two endpoints
speed_analysis["mean_SOG_knots"] = (speed_analysis["SOG"] + speed_analysis["prev_SOG"]) / 2

# keep transitions that could belong to one passage
speed_analysis = speed_analysis[
    (speed_analysis["dt_minutes"] > 0)
    & (speed_analysis["dt_minutes"] <= TIME_GAP.total_seconds() / 60)
    & np.isfinite(speed_analysis["implied_speed_knots"])
].copy()

speed_analysis["Ship type"] = speed_analysis["Ship type"].fillna("Unknown")

# ============================================================
# Numerical summary
# ============================================================
print()
print("IMPLIED SPEED ANALYSIS")
print("=" * 70)
print(f"Transitions analysed: {len(speed_analysis):,}")
quantiles = [0.50, 0.90, 0.95, 0.99, 0.995, 0.999]
print("\nImplied speed quantiles [knots]")
print(speed_analysis["implied_speed_knots"].quantile(quantiles).to_string())
print("\nReported SOG quantiles [knots]")
print(speed_analysis["SOG"].dropna().quantile(quantiles).to_string())
thresholds = [20, 30, 40, 50, 60, 80]
print("\nTransitions above possible thresholds")
for threshold in thresholds:
    n = (speed_analysis["implied_speed_knots"] > threshold).sum()
    pct = 100 * n / len(speed_analysis) if len(speed_analysis) else 0.0
    print(f">{threshold:2d} knots: {n:6,d} ({pct:.3f}%)")

# ============================================================
# Compare implied speed with reported SOG
# ============================================================
comparison = speed_analysis.dropna(subset=["mean_SOG_knots"]).copy()
comparison["speed_difference_knots"] = comparison["implied_speed_knots"] - comparison["mean_SOG_knots"]
print()
print("IMPLIED SPEED VS REPORTED SOG")
print("-" * 70)
print(f"Transitions with SOG available: {len(comparison):,}")
print(f"Median implied speed: {comparison['implied_speed_knots'].median():.2f} knots")
print(f"Median reported SOG: {comparison['mean_SOG_knots'].median():.2f} knots")
print(f"Median absolute difference: {comparison['speed_difference_knots'].abs().median():.2f} knots")
print(f"Correlation: {comparison[['implied_speed_knots', 'mean_SOG_knots']].corr().iloc[0,1]:.3f}")


# ============================================================
# Check borderline transitions: 30–40 knots
# ============================================================

borderline = comparison[
    (comparison["implied_speed_knots"] > 30)
    & (comparison["implied_speed_knots"] <= 40)
].copy()

borderline["speed_difference_knots"] = (
    borderline["implied_speed_knots"] - borderline["mean_SOG_knots"]
)

print()
print("30–40 KNOT TRANSITIONS")
print("-" * 70)
print(f"Transitions: {len(borderline)}")
print(f"Median implied speed: {borderline['implied_speed_knots'].median():.2f} knots")
print(f"Median reported SOG: {borderline['mean_SOG_knots'].median():.2f} knots")
print(f"Maximum reported SOG: {borderline['mean_SOG_knots'].max():.2f} knots")
print(f"Median implied-SOG difference: {borderline['speed_difference_knots'].median():.2f} knots")
print(f"Transitions with SOG >= 25 knots: {(borderline['mean_SOG_knots'] >= 25).sum()}")

print()
print("30–40 KNOT TRANSITIONS BY VESSEL TYPE")
print(
    borderline.groupby("Ship type")
    .agg(
        transitions=("implied_speed_knots", "size"),
        median_implied_speed=("implied_speed_knots", "median"),
        median_SOG=("mean_SOG_knots", "median"),
        max_SOG=("mean_SOG_knots", "max")
    )
    .round(2)
    .to_string()
)


borderline.to_csv(
    OUTPUT_DIR / "speed_analysis_30_40_knots.csv",
    index=False
)


# ============================================================
# SOG availability
# ============================================================

sog_all = pd.to_numeric(prepared_data["SOG"], errors="coerce")
valid_sog = sog_all.notna() & (sog_all >= 0) & (sog_all <= 102.2)

n_sog_available = int(valid_sog.sum())
n_sog_missing = int((~valid_sog).sum())
sog_available_pct = 100 * n_sog_available / len(prepared_data)
sog_missing_pct = 100 * n_sog_missing / len(prepared_data)

n_transition_sog_available = int(speed_analysis["mean_SOG_knots"].notna().sum())
n_transition_sog_missing = len(speed_analysis) - n_transition_sog_available
transition_sog_available_pct = 100 * n_transition_sog_available / len(speed_analysis)

print()
print("SOG AVAILABILITY")
print("-" * 70)
print(f"AIS observations after duplicate/conflict removal: {len(prepared_data):,}")
print(f"Observations with valid SOG: {n_sog_available:,} ({sog_available_pct:.2f}%)")
print(f"Observations with missing/invalid SOG: {n_sog_missing:,} ({sog_missing_pct:.2f}%)")
print(f"Transitions analysed: {len(speed_analysis):,}")
print(f"Transitions with SOG at both endpoints: {n_transition_sog_available:,} ({transition_sog_available_pct:.2f}%)")
print(f"Transitions missing SOG at one or both endpoints: {n_transition_sog_missing:,}")


# ============================================================
# Vessel-type speed and SOG analysis
# ============================================================

ship_type_rows = []

for ship_type, group in speed_analysis.groupby("Ship type"):
    n_transitions = len(group)
    n_vessels = group["MMSI"].nunique()
    sog_available = group["mean_SOG_knots"].notna().sum()
    sog_missing = n_transitions - sog_available
    above_30 = (group["implied_speed_knots"] > 30).sum()

    ship_type_rows.append({
        "Ship type": ship_type,
        "unique_vessels": n_vessels,
        "transitions": n_transitions,
        "SOG_available": int(sog_available),
        "SOG_missing": int(sog_missing),
        "SOG_coverage_pct": 100 * sog_available / n_transitions,
        "median_implied_speed": group["implied_speed_knots"].median(),
        "p95_implied_speed": group["implied_speed_knots"].quantile(0.95),
        "p99_implied_speed": group["implied_speed_knots"].quantile(0.99),
        "median_SOG": group["mean_SOG_knots"].median(),
        "transitions_above_30": int(above_30),
        "pct_above_30": 100 * above_30 / n_transitions
    })

ship_type_summary = pd.DataFrame(ship_type_rows).sort_values("transitions", ascending=False)

print()
print("VESSEL-TYPE SPEED AND SOG SUMMARY")
print("-" * 70)
print(ship_type_summary.round(2).to_string(index=False))


# ============================================================
# Vessel types among transitions above 30 knots
# ============================================================

above_30 = speed_analysis[speed_analysis["implied_speed_knots"] > 30].copy()

above_30_type_summary = (
    above_30.groupby("Ship type")
    .agg(
        transitions=("implied_speed_knots", "size"),
        unique_vessels=("MMSI", "nunique"),
        median_implied_speed=("implied_speed_knots", "median"),
        median_SOG=("mean_SOG_knots", "median"),
        max_SOG=("mean_SOG_knots", "max")
    )
    .sort_values("transitions", ascending=False)
)

print()
print("TRANSITIONS ABOVE 30 KNOTS BY VESSEL TYPE")
print("-" * 70)
print(above_30_type_summary.round(2).to_string())


# ============================================================
# Save vessel-type analysis
# ============================================================

ship_type_summary.to_csv(OUTPUT_DIR / "speed_by_ship_type.csv", index=False)
above_30_type_summary.to_csv(OUTPUT_DIR / "speed_above_30_by_ship_type.csv")

# plots: speed analysis
plots.speed(speed_analysis, comparison, borderline, ship_type_summary, SPEED_JUMP_KNOTS)

# ============================================================
# Save analysis
# ============================================================
speed_analysis.to_csv(OUTPUT_DIR / "speed_threshold_analysis.csv.gz", index=False, compression="gzip")


# ============================================================
# 6. Speed-threshold sensitivity BEFORE speed cleaning
# ============================================================
raw_speed_values = []
for _, segment in prepared_data.groupby("passage_id", sort=False,):
    speeds = implied_speed_knots(segment)
    finite = speeds[np.isfinite(speeds)]
    if len(finite) > 0:
        raw_speed_values.extend(finite.tolist())

raw_speed_values = np.array(raw_speed_values, dtype=float,)
speed_sensitivity_rows = []
for threshold in (SPEED_SENSITIVITY_KNOTS):
    n_bad_edges = int((raw_speed_values > threshold).sum())
    speed_sensitivity_rows.append({"speed_threshold_knots": threshold,  "transitions_above_threshold": n_bad_edges,})

speed_sensitivity = pd.DataFrame(speed_sensitivity_rows)

# ============================================================
# 7. Handle AIS speed anomalies
# ============================================================
speed_clean_parts = []
isolated_outlier_rows = []
n_speed_splits = 0
next_speed_subsegment_id = 1
for passage_id, segment in prepared_data.groupby("passage_id", sort=False,):
    (pieces, removed, splits,) = clean_speed_anomalies(segment, SPEED_JUMP_KNOTS,)
    isolated_outlier_rows.extend(removed)
    n_speed_splits += splits
    for piece in pieces:
        piece = (piece.copy())

        # original passage stays unchanged
        piece["passage_id"] = passage_id

        # internal quality-control piece
        piece["speed_subsegment_id"] = (next_speed_subsegment_id)
        next_speed_subsegment_id += 1
        speed_clean_parts.append(piece)

if not speed_clean_parts:
    raise ValueError("No AIS observations remained " "after speed-anomaly handling.")

segmented_data = pd.concat(speed_clean_parts, ignore_index=True,)
n_speed_subsegments = (segmented_data["speed_subsegment_id"].nunique())

# ============================================================
# 8. Audit table — isolated bad positions
# ============================================================
if isolated_outlier_rows:
    isolated_outliers = pd.DataFrame(isolated_outlier_rows)

else:
    isolated_outliers = (prepared_data.iloc[0:0].copy())
    isolated_outliers["removal_reason"] = pd.Series(dtype="string")

n_isolated_outliers_removed = len(isolated_outliers)

# ============================================================
# 9. Evaluate the speed-created subsegments
# ============================================================
subsegment_rows = []
for (speed_subsegment_id, segment) in segmented_data.groupby("speed_subsegment_id", sort=False,):
    segment = (segment.sort_values("Timestamp").copy())
    passage_id = int(segment["passage_id"].iloc[0])
    mmsi = (segment["MMSI"].iloc[0])
    n_points = len(segment)
    duration_minutes = ((segment["Timestamp"].iloc[-1] - segment["Timestamp"].iloc[0]).total_seconds() / 60)
    x = (segment["x_km"].to_numpy())
    y = (segment["y_km"].to_numpy())
    if n_points >= 2:
        step_distance_km = np.hypot(np.diff(x), np.diff(y),)
        total_distance_km = (step_distance_km.sum())
        displacement_km = np.hypot(x[-1] - x[0], y[-1] - y[0],)
        speeds = implied_speed_knots(segment)
        finite_speeds = speeds[np.isfinite(speeds)]
        if len(finite_speeds) > 0:
            max_speed_knots = (finite_speeds.max())
        else:
            max_speed_knots = np.nan
    else:
        total_distance_km = 0.0
        displacement_km = 0.0
        max_speed_knots = np.nan
    enough_points = (n_points >= MIN_POINTS)
    enough_movement = (displacement_km >= MIN_DISPLACEMENT_KM)
    retained_subsegment = (enough_points and enough_movement)
    subsegment_rows.append({
        "speed_subsegment_id":
            int(speed_subsegment_id),
        "passage_id":
            passage_id,
        "MMSI":
            mmsi,
        "n_points":
            n_points,
        "duration_minutes":
            duration_minutes,
        "total_distance_km":
            total_distance_km,
        "displacement_km":
            displacement_km,
        "max_implied_speed_knots":
            max_speed_knots,
        "enough_points":
            enough_points,
        "enough_movement":
            enough_movement,
        "retained_subsegment":
            retained_subsegment,
    })

subsegment_summary = pd.DataFrame(subsegment_rows)

# ============================================================
# 10. Remove only small/degenerate speed fragments
# ============================================================
accepted_speed_subsegment_ids = (subsegment_summary.loc[subsegment_summary["retained_subsegment"], "speed_subsegment_id",].to_numpy())
clean_passages = (
    segmented_data[segmented_data["speed_subsegment_id"].isin(accepted_speed_subsegment_ids)]
    .copy()
    .sort_values(["passage_id", "speed_subsegment_id", "Timestamp",])
    .reset_index(drop=True)
)
n_retained_subsegments = (clean_passages["speed_subsegment_id"].nunique())
n_rejected_subsegments = (n_speed_subsegments - n_retained_subsegments)

# ============================================================
# 11. FINAL vessel-passage summary
# ============================================================
def audit_final_transitions(clean_passages, speed_threshold_knots, time_gap):
    """Check every consecutive retained pair within each original passage."""
    if clean_passages.empty:
        raise ValueError("No retained passages remain for final validation.")
    parts = []
    for passage_id, passage in clean_passages.groupby("passage_id", sort=False):
        passage = passage.sort_values("Timestamp").copy()
        passage["previous_source_record_id"] = passage["source_record_id"].shift(1)
        passage["previous_time"] = passage["Timestamp"].shift(1)
        passage["previous_x_km"] = passage["x_km"].shift(1)
        passage["previous_y_km"] = passage["y_km"].shift(1)
        passage["previous_SOG"] = passage["SOG"].shift(1)
        passage["dt_seconds"] = (
            passage["Timestamp"] - passage["previous_time"]
        ).dt.total_seconds()
        passage["distance_km"] = np.hypot(
            passage["x_km"].diff(), passage["y_km"].diff()
        )
        passage["implied_speed_knots"] = (
            passage["distance_km"] / (passage["dt_seconds"] / 3600) / 1.852
        )
        passage["crosses_subsegment_boundary"] = (
            passage["speed_subsegment_id"]
            != passage["speed_subsegment_id"].shift(1)
        )
        transitions = passage.iloc[1:].copy()
        transitions["invalid_transition"] = (
            (transitions["dt_seconds"] <= 0)
            | ~np.isfinite(transitions["implied_speed_knots"])
        )
        transitions["above_speed_threshold"] = (
            transitions["implied_speed_knots"] > speed_threshold_knots
        )
        transitions["above_time_gap_threshold"] = (
            transitions["dt_seconds"] > time_gap.total_seconds()
        )
        transitions["requires_review"] = (
            transitions["invalid_transition"]
            | transitions["above_speed_threshold"]
            | transitions["above_time_gap_threshold"]
        )
        parts.append(transitions)
    transitions = pd.concat(parts, ignore_index=True)
    review = transitions.loc[transitions["requires_review"]].copy()
    flagged_ids = set(review["passage_id"])
    result = clean_passages.copy()
    result["requires_transition_review"] = result["passage_id"].isin(flagged_ids)
    return result, transitions, review


clean_passages, final_transitions, review_transitions = audit_final_transitions(
    clean_passages, SPEED_JUMP_KNOTS, TIME_GAP
)
review_passage_ids = set(review_transitions["passage_id"])
final_transitions.to_csv(
    OUTPUT_DIR / "final_passage_transition_audit.csv.gz",
    index=False, compression="gzip",
)
review_transitions.to_csv(
    OUTPUT_DIR / "unresolved_passage_transitions.csv", index=False,
)
print(
    f"Passages requiring transition review: {len(review_passage_ids)} / "
    f"{clean_passages['passage_id'].nunique()}"
)

# check of the timing rule
run_seconds = (clean_passages["position_run_last_time"] - clean_passages["Timestamp"]).dt.total_seconds()
repeated = clean_passages["position_run_n_reports"] > 1
lowest_run_sog = clean_passages.loc[repeated, "SOG"].min()
print(f"Repeated-position runs in kept passages: {int(repeated.sum()):,}; longest {run_seconds.max():.0f} s; "
      f"lowest SOG in these runs {lowest_run_sog:.1f} kn")
if run_seconds.max() > 60 or lowest_run_sog < 1:
    print("WARNING: a kept run is long or the ship is not moving; time its transitions "
          "from position_run_last_time instead of Timestamp.")

final_passage_rows = []
for passage_id, passage in clean_passages.groupby("passage_id", sort=False,):
    passage = (passage.sort_values("Timestamp").copy())
    mmsi = (passage["MMSI"].iloc[0])
    n_observations = len(passage)
    n_subsegments = (passage["speed_subsegment_id"].nunique())
    start_time = (passage["Timestamp"].min())
    end_time = (passage["Timestamp"].max())
    duration_minutes = ((end_time - start_time).total_seconds() / 60)

    # --------------------------------------------------------
    # Start-to-end displacement of the passage
    # --------------------------------------------------------
    first_point = (passage.iloc[0])
    last_point = (passage.iloc[-1])
    start_end_displacement_km = np.hypot(last_point["x_km"] - first_point["x_km"],  last_point["y_km"] - first_point["y_km"],)

    # --------------------------------------------------------
    # Total observed distance (not across speed-jump gaps)
    # --------------------------------------------------------
    observed_distance_km = 0.0
    passage_speed_values = []
    for _, subsegment in passage.groupby("speed_subsegment_id", sort=False,):
        subsegment = (subsegment.sort_values("Timestamp"))
        x = (subsegment["x_km"].to_numpy())
        y = (subsegment["y_km"].to_numpy())
        if len(subsegment) >= 2:
            observed_distance_km += (np.hypot(np.diff(x), np.diff(y),).sum())
            speeds = implied_speed_knots(subsegment)
            finite = speeds[np.isfinite(speeds)]
            if len(finite) > 0:
                passage_speed_values.extend(finite.tolist())
    if passage_speed_values:
        max_implied_speed_knots = max(passage_speed_values)
    else:
        max_implied_speed_knots = np.nan
    final_passage_rows.append({
        "passage_id":
            int(passage_id),
        "MMSI":
            mmsi,
        "n_observations":
            n_observations,
        "n_speed_subsegments":
            n_subsegments,
        "start_time":
            start_time,
        "end_time":
            end_time,
        "duration_minutes":
            duration_minutes,
        "start_end_displacement_km":
            start_end_displacement_km,
        "observed_distance_km":
            observed_distance_km,
        "max_within_subsegment_speed_knots":
            max_implied_speed_knots,
        "max_pooled_speed_knots":
            final_transitions.loc[
                final_transitions["passage_id"] == passage_id,
                "implied_speed_knots",
            ].max(),
        "requires_transition_review":
            passage_id in review_passage_ids,
        "contains_speed_gap":
            (n_subsegments > 1),
    })

final_passage_summary = pd.DataFrame(final_passage_rows)
n_final_passages = (final_passage_summary["passage_id"].nunique())
n_final_vessels = (final_passage_summary["MMSI"].nunique())

# ============================================================
# 12. Displacement-threshold sensitivity
# ============================================================
displacement_thresholds = [0.0, 0.25, 0.5, 1.0, 2.0,]
displacement_sensitivity_rows = []
for threshold in (displacement_thresholds):
    keep = (subsegment_summary["enough_points"] & (subsegment_summary["displacement_km"] >= threshold))
    displacement_sensitivity_rows.append({
        "minimum_displacement_km":
            threshold,
        "subsegments_retained":
            int(keep.sum()),
        "original_passages_represented":
            int(subsegment_summary.loc[keep, "passage_id",].nunique()),
        "unique_vessels_represented":
            int(subsegment_summary.loc[keep, "MMSI",].nunique()),
    })

displacement_sensitivity = pd.DataFrame(displacement_sensitivity_rows)

# ============================================================
# 13-16. Maximum implied speed inside the retained subsegments
# ============================================================
finite_final_speeds = (
    subsegment_summary.loc[subsegment_summary["retained_subsegment"], "max_implied_speed_knots",]
    .replace([np.inf, -np.inf,], np.nan,)
    .dropna()
)

# plots 09-12
plots.prepared(clean_passages, final_passage_summary, subsegment_summary, finite_final_speeds,
               x1, y1, x2, y2, MIN_DISPLACEMENT_KM, SPEED_JUMP_KNOTS)

# ============================================================
# 17. Results
# ============================================================
n_too_few_points = int((~subsegment_summary["enough_points"]).sum())
n_too_little_movement = int((~subsegment_summary["enough_movement"]).sum())
n_passages_with_speed_gaps = int(final_passage_summary["contains_speed_gap"].sum())
print()
print("AIS DATA PREPARATION")
print("=" * 70)
print(f"Input observations: " f"{n_input_observations:,}")
print(f"Exact duplicate rows removed: " f"{n_exact_duplicates_removed:,}")
print(f"Conflicting same-timestamp rows removed: " f"{n_inconsistent_timestamp_rows:,}")
print(f"Original time-gap vessel passages: " f"{n_initial_passages:,}")
print(f"Isolated position spikes removed: " f"{n_isolated_outliers_removed:,}")
print(f"Speed jumps used as internal split points: " f"{n_speed_splits:,}")
print(f"Speed subsegments created: " f"{n_speed_subsegments:,}")
print(f"Retained speed subsegments: " f"{n_retained_subsegments:,}")
print(f"Rejected small/degenerate subsegments: " f"{n_rejected_subsegments:,}")
print(f"Final vessel passages retained: " f"{n_final_passages:,}")
print(f"Unique vessels retained: " f"{n_final_vessels:,}")
print(f"Final AIS observations retained: " f"{len(clean_passages):,}")
print(f"Passages containing >=1 speed gap: " f"{n_passages_with_speed_gaps:,}")

# ============================================================
# Passage quality
# ============================================================
print()
print("FINAL VESSEL-PASSAGE QUALITY")
print("-" * 70)
print(f"Median observations/passage: " f"{final_passage_summary['n_observations'].median():.1f}")
print(f"Median passage duration: " f"{final_passage_summary['duration_minutes'].median():.1f} min")
print(f"Median start-to-end displacement: " f"{final_passage_summary['start_end_displacement_km'].median():.2f} km")
print(f"Median speed subsegments/passage: " f"{final_passage_summary['n_speed_subsegments'].median():.1f}")
if len(finite_final_speeds) > 0:
    print(f"Maximum implied speed within retained " f"subsegments: " f"{finite_final_speeds.max():.2f} knots")

# ============================================================
# Rejection summary
# ============================================================
print()
print("SUBSEGMENT REJECTION COUNTS")
print("-" * 70)
print(f"Too few observations: " f"{n_too_few_points}")
print(f"Too little displacement: " f"{n_too_little_movement}")

# ============================================================
# Sensitivity tables
# ============================================================
print()
print("SPEED-THRESHOLD SENSITIVITY")
print(speed_sensitivity.to_string(index=False))
print()
print("SUBSEGMENT DISPLACEMENT SENSITIVITY")
print(displacement_sensitivity.to_string(index=False))

# ============================================================
# 18. SAVE FINAL PREPARED DATASET
# ============================================================
FINAL_CLEAN_DATASET = (OUTPUT_DIR / "prepared_AIS_passages_for_trajectory_fitting.csv.gz")
clean_passages.to_csv(FINAL_CLEAN_DATASET, index=False, compression="gzip",)

# ============================================================
# Save final ORIGINAL vessel-passage summary
# ============================================================
final_passage_summary.to_csv(OUTPUT_DIR / "prepared_AIS_passage_summary.csv", index=False,)

# ============================================================
# Save speed-subsegment diagnostic summary
# ============================================================
subsegment_summary.to_csv(OUTPUT_DIR / "data_preparation_subsegment_summary.csv", index=False,)

# ============================================================
# Save sensitivity analyses
# ============================================================
speed_sensitivity.to_csv(OUTPUT_DIR / "data_preparation_speed_sensitivity.csv", index=False,)
displacement_sensitivity.to_csv(OUTPUT_DIR / "data_preparation_displacement_sensitivity.csv", index=False,)

# ============================================================
# Save audit files
# ============================================================
isolated_outliers.to_csv(OUTPUT_DIR / "removed_isolated_position_outliers.csv", index=False,)
inconsistent_timestamp_rows.to_csv(OUTPUT_DIR / "removed_conflicting_timestamp_rows.csv", index=False,)

# ============================================================
# Save overall preparation summary
# ============================================================
preparation_summary = pd.DataFrame({
    "metric": [
        "input_observations",
        "exact_duplicates_removed",
        "repeated_position_reports_collapsed",
        "conflicting_timestamp_rows_removed",
        "original_time_gap_passages",
        "isolated_position_spikes_removed",
        "speed_jump_split_points",
        "speed_subsegments_created",
        "speed_subsegments_retained",
        "final_vessel_passages",
        "unique_vessels_retained",
        "final_observations",
        "passages_with_speed_gaps",
    ],
    "value": [
        n_input_observations,
        n_exact_duplicates_removed,
        n_repeated_positions_collapsed,
        n_inconsistent_timestamp_rows,
        n_initial_passages,
        n_isolated_outliers_removed,
        n_speed_splits,
        n_speed_subsegments,
        n_retained_subsegments,
        n_final_passages,
        n_final_vessels,
        len(clean_passages),
        n_passages_with_speed_gaps,
    ],
})
preparation_summary.to_csv(OUTPUT_DIR / "data_preparation_summary.csv", index=False,)

# ============================================================
# Separate unresolved passages from the fitting input
# ============================================================
review_observations = clean_passages.loc[
    clean_passages["requires_transition_review"]
].copy()
transition_checked = clean_passages.loc[
    ~clean_passages["requires_transition_review"]
].copy()
review_observations.to_csv(
    OUTPUT_DIR / "AIS_passages_requiring_review.csv.gz",
    index=False, compression="gzip",
)
transition_checked.to_csv(
    OUTPUT_DIR / "AIS_passages_transition_checked.csv.gz",
    index=False, compression="gzip",
)
status = final_passage_summary.copy()
status["fitting_status"] = np.where(
    status["requires_transition_review"], "withheld_pending_review", "transition_checked"
)
status.to_csv(OUTPUT_DIR / "passage_fitting_status.csv", index=False)
print("\nFITTING INPUT SELECTION")
print(f"Repeated-position reports collapsed: {n_repeated_positions_collapsed:,}")
print(f"Passages withheld pending review: {len(review_passage_ids):,}")
print(f"Passages exported for fitting: {transition_checked['passage_id'].nunique():,}")
print(f"Observations exported for fitting: {len(transition_checked):,}")
print("Review exclusions before interpreting fitted traffic intensities.")

# final-fitting summaries
fitting_summary = status.loc[status["fitting_status"].eq("transition_checked")].copy()
fitting_summary.to_csv(OUTPUT_DIR / "final_fitting_passage_summary.csv", index=False)
metrics = {
    "input_observations": n_input_observations,
    "duplicate_records_removed": n_exact_duplicates_removed,
    "conflicting_rows_removed": n_inconsistent_timestamp_rows,
    "repeated_reports_collapsed": n_repeated_positions_collapsed,
    "spikes_removed": n_isolated_outliers_removed,
    "observations_rejected_in_subsegments": len(prepared_data) - n_isolated_outliers_removed - len(clean_passages),
    "observations_withheld": len(review_observations),
    "fitting_observations": len(transition_checked),
    "fitting_passages": transition_checked["passage_id"].nunique(),
    "fitting_vessels": transition_checked["MMSI"].nunique(),
    "median_observations_per_passage": fitting_summary["n_observations"].median(),
    "median_duration_minutes": fitting_summary["duration_minutes"].median(),
    "median_displacement_km": fitting_summary["start_end_displacement_km"].median(),
    "maximum_consecutive_speed_knots": fitting_summary["max_pooled_speed_knots"].max(),
}
pd.DataFrame(list(metrics.items()), columns=["metric", "value"]).to_csv(OUTPUT_DIR / "final_fitting_summary.csv", index=False)
accounted = sum(metrics[k] for k in ["duplicate_records_removed", "conflicting_rows_removed", "repeated_reports_collapsed", "spikes_removed", "observations_rejected_in_subsegments", "observations_withheld", "fitting_observations"])
if accounted != n_input_observations:
    raise RuntimeError("Observation accounting failed.")
with (OUTPUT_DIR / "preparation_config.json").open("w") as f:
    json.dump({"time_gap_minutes": TIME_GAP.total_seconds()/60, "speed_threshold_knots": SPEED_JUMP_KNOTS, "minimum_points": MIN_POINTS, "minimum_displacement_km": MIN_DISPLACEMENT_KM, "repeated_positions": "first report per consecutive run within original passage", "passages_defined_before_collapsing": True}, f, indent=2)
