"""Sliding test analysis used by the Streamlit dashboard.

The functions reproduce the processing in notebooks/PVA_Sliding_Analysis.ipynb
(position reconstruction, valley-based cycles, 10-90 % stroke trimming,
16 position bins, matched-stroke COF and the shared/reversing decomposition),
so the dashboard shows the same numbers as the notebook and the report.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.signal import find_peaks

COLUMNS = ["Fx", "Fz", "Tm", "Z", "Y", "X", "V1", "V2", "V3", "T", "Ff", "COF"]
NUMBER_OF_BINS = 16
LOWER_FRACTION = 0.10
UPPER_FRACTION = 0.90
PHASE_EDGES = [0, 200, 1470, 2740, np.inf]
PHASE_NAMES = ["Startup", "Early", "Middle", "Late"]


# ------------------------------------------------------------------ loading
def read_settings(source) -> dict:
    """Parse the nine header lines of the workbook (radius, velocity, set force, ...)."""
    header = pd.read_excel(source, header=None, nrows=9, usecols="A")[0].dropna().astype(str)
    settings = {}
    for line in header:
        key, _, value = line.partition("=") if "=" in line else line.partition(":")
        settings[key.strip()] = value.strip()
    return settings


def load_data(source) -> pd.DataFrame:
    """Measurements start on Excel row 14 (same call as the notebook)."""
    data = pd.read_excel(source, header=None, skiprows=13, nrows=117917, usecols="A:L")
    data.columns = COLUMNS
    return data


# ------------------------------------------------------------------ processing
def reconstruct_position(data: pd.DataFrame):
    """Sliding speed v = V2 * 2*pi*X / 60 (V2 in rev/min) and the notebook's position update."""
    radius = data["X"].iloc[0]
    time = data["T"].to_numpy()
    velocity = data["V2"].to_numpy() * radius * 2 * np.pi / 60
    time_step = np.diff(time, prepend=time[0])
    velocity_change = np.diff(velocity, prepend=velocity[0])
    position = np.cumsum(time_step * velocity + velocity_change * time_step / 2)
    return time, velocity, time_step, position


def split_cycles(position: np.ndarray, samples: np.ndarray):
    """Valley-to-valley cycles; the final valley interval is omitted; short cycles are zero padded."""
    _, peaks = find_peaks(-position, plateau_size=(1, None))
    valleys = peaks["left_edges"]
    cycle_starts, cycle_ends = valleys[:-2], valleys[1:-1]
    cycle_length = max(np.diff(cycle_ends, prepend=cycle_starts[0] - 1))
    cycles = []
    for start, end in zip(cycle_starts, cycle_ends):
        cycle = samples[start:end + 1]
        cycles.append(np.pad(cycle, ((0, cycle_length - len(cycle)), (0, 0))))
    return cycles, cycle_starts, cycle_ends, valleys


def split_strokes(cycle: np.ndarray):
    """Split at maximum position and keep 10-90 % of the rounded stroke length."""
    cycle = cycle.copy()
    cycle[:, 2] -= cycle[0, 2]
    turning_point = cycle[:, 2].argmax()
    forward = cycle[:turning_point + 1]
    reverse = cycle[turning_point:]
    stroke_length = np.floor(forward[:, 2].max() + 0.5)
    low, high = LOWER_FRACTION * stroke_length, UPPER_FRACTION * stroke_length
    f0 = np.flatnonzero(forward[:, 2] < low)[-1] + 1
    f1 = np.flatnonzero(forward[:, 2] > high)[0]
    r0 = np.flatnonzero(reverse[:, 2] > high)[-1] + 1
    r1 = np.flatnonzero(reverse[:, 2] < low)[0]
    return forward[f0:f1], reverse[r0:r1], low, high


def average_forces(stroke: np.ndarray, bin_edges: np.ndarray) -> np.ndarray:
    forces = np.full((len(bin_edges) - 1, 2), np.nan)
    for i, (left, right) in enumerate(zip(bin_edges[:-1], bin_edges[1:])):
        in_bin = (stroke[:, 2] > left) & (stroke[:, 2] < right)
        if in_bin.any():
            forces[i] = stroke[in_bin, :2].mean(axis=0)
    return forces


def analyse(data: pd.DataFrame) -> dict:
    """Run the full sliding analysis and return everything the dashboard needs."""
    time, velocity, time_step, position = reconstruct_position(data)
    samples = np.column_stack((data["Fx"], data["Fz"], position))
    cycles, cycle_starts, cycle_ends, valleys = split_cycles(position, samples)

    rows, fx_f, fz_f, fx_r, fz_r, strokes = [], [], [], [], [], []
    for k, cycle in enumerate(cycles):
        fwd, rev, low, high = split_strokes(cycle)
        edges = np.linspace(low, high, NUMBER_OF_BINS + 1)
        ff, fr = average_forces(fwd, edges), average_forces(rev, edges)
        fx_f.append(ff[:, 0]); fz_f.append(ff[:, 1]); fx_r.append(fr[:, 0]); fz_r.append(fr[:, 1])
        strokes.append((fwd, rev))
        rows.append({
            "cycle": k + 1,
            "t_mid": (time[cycle_starts[k]] + time[cycle_ends[k]]) / 2,
            "cycle_cof": np.mean((fr[:, 0] - ff[:, 0]) / (fr[:, 1] + ff[:, 1])),
            "fx_fwd": fwd[:, 0].mean(), "fx_rev": rev[:, 0].mean(),
            "fz_fwd": fwd[:, 1].mean(), "fz_rev": rev[:, 1].mean(),
            "cof_raw_fwd": (np.abs(fwd[:, 0]) / fwd[:, 1]).mean(),
            "cof_raw_rev": (np.abs(rev[:, 0]) / rev[:, 1]).mean(),
            "z_mean": data["Z"].iloc[cycle_starts[k]:cycle_ends[k] + 1].mean(),
        })
    cyc = pd.DataFrame(rows)
    cyc["offset"] = (cyc.fx_fwd + cyc.fx_rev) / 2           # shared component c
    cyc["friction"] = (cyc.fx_rev - cyc.fx_fwd) / 2          # reversing component
    cyc["mu_fwd"] = -(cyc.fx_fwd - cyc.offset) / cyc.fz_fwd   # centered COF
    cyc["mu_rev"] = (cyc.fx_rev - cyc.offset) / cyc.fz_rev
    cyc["fz_gap"] = cyc.fz_fwd - cyc.fz_rev
    cyc["phase"] = pd.cut(cyc.t_mid, PHASE_EDGES, labels=PHASE_NAMES)
    slide_mm = np.cumsum(np.abs(velocity) * time_step)
    cyc["sliding_m"] = slide_mm[cycle_ends] / 1000

    bins = {k: np.array(v) for k, v in
            {"fx_f": fx_f, "fz_f": fz_f, "fx_r": fx_r, "fz_r": fz_r}.items()}   # each (98, 16)
    centres = (edges[:-1] + edges[1:]) / 2
    c_off = cyc.offset.to_numpy()[:, None]
    bins["mu_f"] = -(bins["fx_f"] - c_off) / bins["fz_f"]
    bins["mu_r"] = (bins["fx_r"] - c_off) / bins["fz_r"]

    return {"cyc": cyc, "bins": bins, "centres": centres, "cycles": cycles, "strokes": strokes,
            "cycle_starts": cycle_starts, "cycle_ends": cycle_ends, "samples": samples,
            "valleys": valleys, "time": time}


def window_means(data: pd.DataFrame, seconds: int = 30) -> pd.DataFrame:
    """Complete time windows of the instrument COF (as in the notebook)."""
    group = (data["T"] // seconds).astype(int)
    complete = group < int(data["T"].max() // seconds)
    return data.loc[complete].groupby(group[complete]).agg(time=("T", "mean"), cof=("COF", "mean"))
