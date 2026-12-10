"""
Helpers shared by the simulation scripts (drago/, simulations/) and the
plotting scripts (plot_programs/): project paths, loading the reaction system,
growth-rate fits, trajectory down-sampling and safe pickling.
"""
import multiprocessing as mp
import os
import pickle

import numpy as np

from src.gilles import (
    build_matrices,
    get_non_volume_species_indices,
    obtain_species,
    read_reaction_file,
)

PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(PROJECT_ROOT, "data_archive")
FIG_DIR = os.path.join(PROJECT_ROOT, "figures")
EXAMPLES_DIR = os.path.join(PROJECT_ROOT, "examples")

AB_INDEX = 4  # Index of the seed / catalyst species AB in reactions_autocat.txt


# =============================================================================
# REACTION SYSTEM
# =============================================================================
def load_system(reaction_file="reactions_autocat.txt", V_init=1000.0, initial_conc=None):
    """
    Reads examples/<reaction_file> and builds the initial state used in the
    paper: the food species and AB (indices 0-4) at concentration 1, the rest
    empty. ``initial_conc`` ({species index: concentration}) overrides that,
    e.g. {4: 10} for [AB]_0 = 10.

    Returns a dict with the arguments gillespieProtocell needs (m, k_types, c,
    c_reactants, abundances_init, V_init) plus species and vol_idx.
    """
    reactions, header = read_reaction_file(os.path.join(EXAMPLES_DIR, reaction_file))
    species = obtain_species(reactions)
    c, c_reactants = build_matrices(reactions, species, header)
    k_types = reactions[:, -1]

    abundances_init = np.zeros((1, len(species)))
    abundances_init[0, :5] = V_init
    for idx, conc in (initial_conc or {}).items():
        abundances_init[0, idx] = conc * V_init

    vol_idx = np.setdiff1d(np.arange(len(species)), get_non_volume_species_indices(k_types, c))
    return {
        "species": species,
        "m": reactions.shape[0],
        "k_types": k_types,
        "c": c,
        "c_reactants": c_reactants,
        "abundances_init": abundances_init,
        "V_init": float(V_init),
        "vol_idx": vol_idx,
    }


def rate_constants(n=8, overrides=None):
    """[1.0] * n with the given {0-based index: value} replaced."""
    k = [1.0] * n
    for idx, val in (overrides or {}).items():
        k[idx] = val
    return k


# =============================================================================
# GROWTH-RATE FITS
# =============================================================================
# Stored with every sweep result, so runs fitted with another method are never
# mixed when a checkpoint is resumed.
FIT_METHOD = "time_tail_0.2"


def fit_growth_rate(times, volumes, burn_in_fraction=0.2, n_samples=1000):
    """
    Exponential fit ln V = ln V0 + alpha t over the last (1 - burn_in_fraction)
    of the run's TIME. Returns (alpha, V0, R^2).

    V is piecewise constant between Gillespie events, so ln V is sampled at
    n_samples uniform times in the window: every stretch of time weighs the
    same in the fit, however many events it holds. (A cut-off by event number
    would start the fit at very different times in fast and slow runs.)
    """
    times = np.asarray(times, dtype=float)
    volumes = np.asarray(volumes, dtype=float)
    if len(volumes) < 10 or not times[-1] > times[0]:
        return 0.0, float(volumes[0]) if len(volumes) > 0 else 1.0, 0.0

    t_start = times[0] + burn_in_fraction * (times[-1] - times[0])
    t_sub = np.linspace(t_start, times[-1], n_samples)
    v_sub = volumes[np.searchsorted(times, t_sub, side="right") - 1]
    keep = v_sub > 0
    if keep.sum() < 2:
        return 0.0, float(volumes[0]), 0.0
    return _linear_fit(t_sub[keep], np.log(v_sub[keep]))


def fit_growth_rate_events(times, volumes, burn_in_fraction=0.2):
    """
    Older fit used by the [AB]_0 (catalyst) sweep: discards the first
    burn_in_fraction of the EVENTS and fits all remaining events.
    Returns (alpha, V0, R^2).
    """
    times = np.asarray(times, dtype=float)
    volumes = np.asarray(volumes, dtype=float)
    if len(volumes) < 10:
        return 0.0, float(volumes[0]) if len(volumes) > 0 else 1.0, 0.0
    start = int(len(volumes) * burn_in_fraction)
    if len(volumes) - start < 2:
        return 0.0, float(volumes[0]), 0.0
    return _linear_fit(times[start:], np.log(volumes[start:]))


def _linear_fit(t, log_v):
    alpha, log_v0 = np.polyfit(t, log_v, 1)
    ss_res = np.sum((log_v - (log_v0 + alpha * t)) ** 2)
    ss_tot = np.sum((log_v - np.mean(log_v)) ** 2)
    r2 = 1.0 - ss_res / ss_tot if ss_tot != 0 else 0.0
    return float(alpha), float(np.exp(log_v0)), float(r2)


# =============================================================================
# TRAJECTORIES
# =============================================================================
def downsample_array(arr, factor):
    """Every factor-th row (axis 0), always keeping the last one."""
    if len(arr) <= 1 or factor <= 1:
        return arr
    downsampled = arr[::factor]
    if (len(arr) - 1) % factor != 0:
        downsampled = np.concatenate([downsampled, arr[-1:]], axis=0)
    return downsampled


def thin_to_points(arr, max_points):
    """At most max_points evenly spaced samples, always keeping the last one."""
    if len(arr) <= max_points:
        return arr
    idx = np.unique(np.linspace(0, len(arr) - 1, max_points).round().astype(int))
    return arr[idx]


def run_label(k_custom=None, c_custom=None):
    """File-name label of a single run, e.g. {0: 1e4, 2: 1e-5}, {4: 10} -> '0-10000.0_2-1e-05_4-10'."""
    parts = [f"{idx}-{val}" for d in (k_custom, c_custom) if d for idx, val in d.items()]
    return "_".join(parts)


# =============================================================================
# FILES AND CORES
# =============================================================================
def load_pickle(path):
    with open(path, "rb") as f:
        return pickle.load(f)


def atomic_pickle_dump(data, filepath):
    """Writes to a temporary file and renames it, so a crash never leaves a corrupt file."""
    tmp_path = f"{filepath}.tmp"
    with open(tmp_path, "wb") as f:
        pickle.dump(data, f, protocol=pickle.HIGHEST_PROTOCOL)
    os.replace(tmp_path, filepath)


def get_allocated_cores():
    """Cores given by Slurm (SLURM_CPUS_PER_TASK), else the CPU affinity, else n_cpus - 1."""
    slurm_cpus = os.environ.get("SLURM_CPUS_PER_TASK")
    if slurm_cpus is not None:
        return max(1, int(slurm_cpus))
    if hasattr(os, "sched_getaffinity"):
        return max(1, len(os.sched_getaffinity(0)))
    return max(1, mp.cpu_count() - 1)
