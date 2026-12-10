"""
Sweep of the initial catalyst concentration [AB]_0 (0.5 to 10, 20 values) of
the autocatalytic protocell (examples/reactions_autocat.txt), with Gillespie
replicates at each value. k2 (reaction 2) is set with --k2; every other k is 1.
Runs on Drago (Slurm) or locally.

Output files in data_archive/ (label = k2, written as in the existing files:
'1' for k2 = 1, '100.0', '0.01'):

  catalyst_sweep_summary{label}.pkl   read by plot_programs/plot_initialAB_sweep.py
      catalyst_concentrations (20,), catalyst_species_name,
      alpha_matrix, r2_matrix (20, reps), alpha_mean, alpha_std (20,),
      trajectories {condition index: [replicate dicts with times, volumes, ...]},
      k, V_init
  checkpoint_catalyst_alphas{label}.pkl, checkpoint_catalyst_trajectories{label}.pkl
      checkpoints keyed (condition index, replicate); the sweep resumes from them

alpha is fitted with src.common.fit_growth_rate_events (last 80% of the
events), as in the existing summaries.

Example
-------
  python drago/catalyst_sweep.py --k2 100 --reps 25
"""
import os

# One BLAS thread per worker; must be set before numpy is imported
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import multiprocessing as mp
import sys
import time
from functools import partial

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.common import (
    AB_INDEX,
    DATA_DIR,
    atomic_pickle_dump,
    downsample_array,
    fit_growth_rate_events,
    get_allocated_cores,
    load_pickle,
    load_system,
)
from src.gilles import gillespieProtocell

CATALYST_CONCENTRATIONS = np.linspace(0.5, 10, 20)
TRAJ_DOWNSAMPLE = 20  # Every 20th event of each trajectory is saved
V_INIT = 1000.0


def k_label(k2):
    """File-name label of k2: '1' for 1.0 (values below 10 that are whole numbers), else str(k2)."""
    return str(int(k2)) if k2 == int(k2) and k2 < 10 else str(k2)


def worker_task(task, cfg):
    """One run: task = (condition index, [AB]_0, replicate)."""
    c_idx, c_val, rep_id = task
    system = cfg["system"]
    abundances_init = system["abundances_init"].copy()
    abundances_init[0, AB_INDEX] = c_val * system["V_init"]

    try:
        _, t, v = gillespieProtocell(
            abundances_init=abundances_init,
            m=system["m"],
            k_types=system["k_types"],
            k=cfg["k"],
            c=system["c"],
            V_init=system["V_init"],
            iterations=cfg["iterations"],
            c_reactants=system["c_reactants"],
            threshold=None,
        )
    except Exception:
        return c_idx, rep_id, 0.0, 0.0, None

    alpha, v0_fit, r2 = fit_growth_rate_events(t, v, burn_in_fraction=0.2)
    trajectory = {
        "c_val": c_val,
        "rep_id": rep_id,
        "times": downsample_array(t, TRAJ_DOWNSAMPLE),
        "volumes": downsample_array(v, TRAJ_DOWNSAMPLE),
        "alpha": alpha,
        "v0_fit": v0_fit,
        "r2": r2,
    }
    return c_idx, rep_id, alpha, r2, trajectory


def build_summary(alphas, trajectories, n_reps, k, species_name):
    n_cond = len(CATALYST_CONCENTRATIONS)
    alpha_matrix = np.zeros((n_cond, n_reps))
    r2_matrix = np.zeros((n_cond, n_reps))
    for (c_idx, rep), (alpha, r2) in alphas.items():
        if c_idx < n_cond and rep < n_reps:
            alpha_matrix[c_idx, rep] = alpha
            r2_matrix[c_idx, rep] = r2

    by_condition = {c_idx: [] for c_idx in range(n_cond)}
    for (c_idx, rep), traj in sorted(trajectories.items()):
        if c_idx < n_cond and rep < n_reps:
            by_condition[c_idx].append(traj)

    return {
        "catalyst_concentrations": CATALYST_CONCENTRATIONS,
        "catalyst_species_name": species_name,
        "alpha_matrix": alpha_matrix,
        "alpha_mean": np.mean(alpha_matrix, axis=1),
        "alpha_std": np.std(alpha_matrix, axis=1),
        "r2_matrix": r2_matrix,
        "trajectories": by_condition,
        "k": k,
        "V_init": V_INIT,
    }


def main():
    parser = argparse.ArgumentParser(description="Initial catalyst [AB]_0 sweep (Gillespie)")
    parser.add_argument("--k2", type=float, default=1e2, help="k2, rate constant of reaction 2")
    parser.add_argument("--reps", type=int, default=25, help="Replicates per [AB]_0 value")
    parser.add_argument("--iters", type=int, default=int(1e6), help="Max Gillespie events per run")
    args = parser.parse_args()

    system = load_system(V_init=V_INIT)
    k = [1.0] * 8
    k[1] = args.k2
    cfg = {"system": system, "k": k, "iterations": args.iters}

    os.makedirs(DATA_DIR, exist_ok=True)
    label = k_label(args.k2)
    alpha_file = os.path.join(DATA_DIR, f"checkpoint_catalyst_alphas{label}.pkl")
    traj_file = os.path.join(DATA_DIR, f"checkpoint_catalyst_trajectories{label}.pkl")
    summary_file = os.path.join(DATA_DIR, f"catalyst_sweep_summary{label}.pkl")

    alphas = load_pickle(alpha_file) if os.path.exists(alpha_file) else {}
    trajectories = load_pickle(traj_file) if os.path.exists(traj_file) else {}
    print(f"Loaded {len(alphas)} alphas and {len(trajectories)} trajectories from checkpoints.",
          flush=True)

    tasks = [
        (c_idx, float(c_val), rep)
        for c_idx, c_val in enumerate(CATALYST_CONCENTRATIONS)
        for rep in range(args.reps)
        if (c_idx, rep) not in alphas or (c_idx, rep) not in trajectories
    ]

    if tasks:
        num_cores = get_allocated_cores()
        print(f"Running {len(tasks)} simulations on {num_cores} cores...", flush=True)
        start_time = time.time()
        with mp.Pool(processes=num_cores) as pool:
            results = pool.imap_unordered(partial(worker_task, cfg=cfg), tasks, chunksize=1)
            for i, (c_idx, rep, alpha, r2, trajectory) in enumerate(results, 1):
                alphas[(c_idx, rep)] = (alpha, r2)
                if trajectory is not None:
                    trajectories[(c_idx, rep)] = trajectory
                if i % 5 == 0 or i == len(tasks):
                    atomic_pickle_dump(alphas, alpha_file)
                    atomic_pickle_dump(trajectories, traj_file)
                    print(f"Progress: {i}/{len(tasks)} ({i / len(tasks) * 100:.1f}%)", flush=True)
        print(f"Done in {(time.time() - start_time) / 60:.2f} minutes.", flush=True)
    else:
        print("All runs already completed in the checkpoints.", flush=True)

    summary = build_summary(alphas, trajectories, args.reps, k, system["species"][AB_INDEX])
    atomic_pickle_dump(summary, summary_file)
    print(f"Saved summary to: {summary_file}", flush=True)


if __name__ == "__main__":
    mp.freeze_support()
    main()
