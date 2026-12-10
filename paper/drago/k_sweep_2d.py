"""
2D sweep of two rate constants (by default k1 and k3) of the autocatalytic
protocell (examples/reactions_autocat.txt), with Gillespie replicates at every
grid point. Runs on Drago (Slurm) or locally.

Each axis takes npoints log-spaced values from 1e-5 to 1e5; every other k is 1.
Initial state: food at concentration 1, [AB]_0 = --ab0, volume --vinit.

Output files in data_archive/, with prefix = sweep_k{ky}_k{kx}{trynum}
(grids are indexed [i_ky, i_kx], i.e. [k1, k3] by default):

  alpha_{prefix}.pkl, alpha_std_{prefix}.pkl, r2_{prefix}.pkl
        mean alpha, its SD across replicates and mean R^2 per grid point
  k_vals_{prefix}.pkl
        swept k values
  prueba_{prefix}_time_tail_0.2.pkl   (checkpoint)
        {(row, col, rep): (alpha, r2)} for every run; the sweep resumes from it
  outcomes_{prefix}.pkl
        {(row, col, rep): how the run ended}: stop = 'extinct' | 'iterations' |
        'converged', t_end, V_end, V_min, n_vol_end, n_events, alpha, r2
  k3_trajectories_{prefix}.pkl
        full (down-sampled) trajectories of the runs with k3 = 1
  volumes_{prefix}.pkl
        log-resampled volume trajectories of the runs with 0.1 < k3 < 100

alpha is fitted over the last 80% of each run's time (src.common.fit_growth_rate).

Examples
--------
  python drago/k_sweep_2d.py --npoints 11 --reps 25 --ab0 10 --trynum highconc
  python drago/k_sweep_2d.py --npoints 11 --ab0 10 --vinit 500 --trynum highconc_lowvol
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
    FIT_METHOD,
    atomic_pickle_dump,
    downsample_array,
    fit_growth_rate,
    get_allocated_cores,
    load_pickle,
    load_system,
)
from src.gilles import calculate_a, gillespieProtocell

K3_INDEX = 2
VOLUME_K3_RANGE = (1e-1, 1e2)  # Volume trajectories are saved for lo < k3 < hi
TRAJ_DOWNSAMPLE = 20  # Every 20th event of the k3 = 1 trajectories is saved


# =============================================================================
# ONE RUN
# =============================================================================
def k3_value(k_y, k_x, k_y_idx, k_x_idx):
    """k3 of a grid point, or None if k3 is not one of the swept constants."""
    if k_y_idx == K3_INDEX:
        return k_y
    if k_x_idx == K3_INDEX:
        return k_x
    return None


def run_outcome(abundances, times, volumes, k, system, iterations):
    """
    How a run ended, read from its last state:
      'extinct'     no reaction can fire any more (total propensity 0)
      'iterations'  the iteration limit was reached
      'converged'   the concentration-SD convergence criterion stopped it
    plus its final time, volume and number of volume molecules, the smallest
    volume reached and the number of events.
    """
    last = abundances[-1]
    keep = system["k_types"] != "4"  # Same reactions as in gillespieProtocell
    k_types, c_reactants = system["k_types"][keep], system["c_reactants"][keep]
    a, h = np.zeros(len(k_types)), np.zeros(len(k_types))
    for i in range(len(k_types)):
        calculate_a(a, i, k_types, last, c_reactants, h, k, volumes[-1])

    if np.sum(a) == 0:
        stop = "extinct"
    elif len(times) >= iterations + 1:
        stop = "iterations"
    else:
        stop = "converged"

    return {
        "stop": stop,
        "t_end": float(times[-1]),
        "V_end": float(volumes[-1]),
        "V_min": float(np.min(volumes)),
        "n_vol_end": float(np.sum(last[system["vol_idx"]])),
        "n_events": int(len(times) - 1),
    }


def resample_volume(times, volumes, n_points):
    """
    V on a log-spaced time grid (plus t = 0) from the first event to the end of
    the run, taking the volume of the last event before each grid time. Stored
    as float32 to keep the file small.
    """
    times = np.asarray(times, dtype=float)
    volumes = np.asarray(volumes, dtype=float)
    positive = times[times > 0]
    if positive.size == 0:
        return times.astype(np.float32), volumes.astype(np.float32)
    t_grid = np.concatenate([[0.0], np.logspace(np.log10(positive[0]), np.log10(times[-1]), n_points)])
    idx = np.searchsorted(times, t_grid, side="right") - 1
    return t_grid.astype(np.float32), volumes[np.clip(idx, 0, None)].astype(np.float32)


def worker_task(task, cfg):
    """
    One Gillespie run. Returns (key, alpha, r2, trajectory, outcome, volume):
      trajectory  down-sampled full trajectory if save_traj (k3 = 1), else None
      outcome     how the run ended (run_outcome)
      volume      log-resampled V(t) if save_volume, else None
    """
    key, k_y, k_x, save_traj, save_volume = task
    system = cfg["system"]
    k = [1.0] * 8
    k[cfg["k_y_idx"]] = k_y
    k[cfg["k_x_idx"]] = k_x

    try:
        a, t, v = gillespieProtocell(
            abundances_init=system["abundances_init"],
            m=system["m"],
            k_types=system["k_types"],
            k=k,
            c=system["c"],
            V_init=system["V_init"],
            iterations=cfg["iterations"],
            c_reactants=system["c_reactants"],
            threshold=None,
        )
    except Exception as exc:
        outcome = {"stop": "error", "error": repr(exc), "fit_method": FIT_METHOD}
        return key, 0.0, 0.0, None, outcome, None

    alpha, v0_fit, r2 = fit_growth_rate(t, v, burn_in_fraction=0.2)
    point = {"k_y_val": k_y, "k_x_val": k_x}

    trajectory = None
    if save_traj:
        t_ds = downsample_array(t, TRAJ_DOWNSAMPLE)
        v_ds = downsample_array(v, TRAJ_DOWNSAMPLE)
        concs = downsample_array(a, TRAJ_DOWNSAMPLE) / v_ds[:, np.newaxis]
        trajectory = {
            "row_idx": key[0], "col_idx": key[1], "rep_id": key[2], **point,
            "times": t_ds, "volumes": v_ds, "concentrations": concs,
            "total_concentration": np.sum(concs, axis=1),
            "alpha": alpha, "v0_fit": v0_fit, "r2": r2, "fit_method": FIT_METHOD,
        }

    outcome = run_outcome(a, t, v, k, system, cfg["iterations"])
    outcome.update(alpha=alpha, r2=r2, fit_method=FIT_METHOD)

    volume = None
    if save_volume:
        t_rs, v_rs = resample_volume(t, v, cfg["volume_points"])
        volume = {**point, "times": t_rs, "volumes": v_rs, **outcome}

    return key, alpha, r2, trajectory, outcome, volume


# =============================================================================
# CHECKPOINTS AND OUTPUT
# =============================================================================
def load_same_fit(path, label):
    """Loads a {(row, col, rep): dict} file, dropping entries fitted with another method."""
    if not os.path.exists(path):
        return {}
    data = load_pickle(path)
    kept = {key: val for key, val in data.items()
            if isinstance(val, dict) and val.get("fit_method") == FIT_METHOD}
    dropped = len(data) - len(kept)
    print(f"Loaded {len(kept)} {label} from checkpoint"
          + (f" (discarded {dropped} from another fit method)." if dropped else "."), flush=True)
    return kept


def save_grids(completed, n_points, prefix, k_vals):
    """Mean alpha, SD of alpha and mean R^2 per grid point, plus the k values."""
    alphas = {}
    r2s = {}
    for (r, c, _), (alpha, r2) in completed.items():
        if r < n_points and c < n_points:
            alphas.setdefault((r, c), []).append(alpha)
            r2s.setdefault((r, c), []).append(r2)

    shape = (n_points, n_points)
    alpha_grid, r2_grid = np.zeros(shape), np.zeros(shape)
    alpha_std_grid = np.full(shape, np.nan)  # NaN where fewer than 2 replicates
    for cell, values in alphas.items():
        alpha_grid[cell] = np.mean(values)
        r2_grid[cell] = np.mean(r2s[cell])
        if len(values) > 1:
            alpha_std_grid[cell] = np.std(values, ddof=1)

    for name, data in (("alpha", alpha_grid), ("alpha_std", alpha_std_grid),
                       ("r2", r2_grid), ("k_vals", k_vals)):
        path = os.path.join(DATA_DIR, f"{name}_{prefix}.pkl")
        atomic_pickle_dump(data, path)
        print(f"Saved: {path}", flush=True)


# =============================================================================
# MAIN
# =============================================================================
def main():
    parser = argparse.ArgumentParser(description="2D rate-constant sweep (Gillespie)")
    parser.add_argument("--ky", type=int, default=0, help="0-based index of the Y-axis k (default 0: k1)")
    parser.add_argument("--kx", type=int, default=2, help="0-based index of the X-axis k (default 2: k3)")
    parser.add_argument("--ab0", type=float, default=1.0, help="Initial [AB]_0 concentration")
    parser.add_argument("--vinit", type=float, default=1000.0, help="Initial volume")
    parser.add_argument("--npoints", type=int, default=101,
                        help="Grid points per axis from 1e-5 to 1e5 (11, 21, 101... hit whole decades)")
    parser.add_argument("--reps", type=int, default=25, help="Replicates per grid point")
    parser.add_argument("--iters", type=int, default=int(1e6), help="Max Gillespie events per run")
    parser.add_argument("--trynum", type=str, default="", help="Suffix of the output file names")
    parser.add_argument("--volpoints", type=int, default=400,
                        help="Log-spaced time points per saved volume trajectory")
    args = parser.parse_args()

    system = load_system(V_init=args.vinit, initial_conc={AB_INDEX: args.ab0})
    cfg = {
        "system": system,
        "iterations": args.iters,
        "k_y_idx": args.ky,
        "k_x_idx": args.kx,
        "volume_points": args.volpoints,
    }
    k_vals = np.logspace(-5, 5, args.npoints)

    os.makedirs(DATA_DIR, exist_ok=True)
    prefix = f"sweep_k{args.ky}_k{args.kx}{args.trynum}"
    # The fit method is part of the checkpoint name, so a checkpoint made with
    # another fit is never resumed
    checkpoint_file = os.path.join(DATA_DIR, f"prueba_{prefix}_{FIT_METHOD}.pkl")
    traj_file = os.path.join(DATA_DIR, f"k3_trajectories_{prefix}.pkl")
    outcomes_file = os.path.join(DATA_DIR, f"outcomes_{prefix}.pkl")
    volumes_file = os.path.join(DATA_DIR, f"volumes_{prefix}.pkl")

    completed = load_pickle(checkpoint_file) if os.path.exists(checkpoint_file) else {}
    print(f"Loaded {len(completed)} completed runs from checkpoint.", flush=True)
    trajectories = load_same_fit(traj_file, "k3 = 1 trajectories")
    outcomes = load_same_fit(outcomes_file, "run outcomes")
    volumes = load_same_fit(volumes_file, "volume trajectories")

    # A run is repeated if any of its results is missing; it then replaces all
    # of them, so alpha, trajectory, outcome and volume come from the same run
    tasks = []
    lo, hi = VOLUME_K3_RANGE
    for r, k_y in enumerate(k_vals):
        for c, k_x in enumerate(k_vals):
            k3 = k3_value(k_y, k_x, args.ky, args.kx)
            save_traj = k3 is not None and bool(np.isclose(k3, 1.0))
            save_volume = k3 is not None and bool(lo * (1 + 1e-9) < k3 < hi * (1 - 1e-9))
            for rep in range(args.reps):
                key = (r, c, rep)
                if (key not in completed or key not in outcomes
                        or (save_traj and key not in trajectories)
                        or (save_volume and key not in volumes)):
                    tasks.append((key, float(k_y), float(k_x), save_traj, save_volume))

    if tasks:
        num_cores = get_allocated_cores()
        print(f"Running {len(tasks)} simulations on {num_cores} cores...", flush=True)
        start_time = time.time()
        chunksize = max(1, min(10, len(tasks) // (num_cores * 2)))
        volume_every = max(50, len(tasks) // 100)  # The volume file is large: write it less often

        with mp.Pool(processes=num_cores) as pool:
            results = pool.imap_unordered(partial(worker_task, cfg=cfg), tasks, chunksize=chunksize)
            for i, (key, alpha, r2, trajectory, outcome, volume) in enumerate(results, 1):
                completed[key] = (alpha, r2)
                outcomes[key] = outcome
                if trajectory is not None:
                    trajectories[key] = trajectory
                if volume is not None:
                    volumes[key] = volume

                last = i == len(tasks)
                if i % 50 == 0 or last:
                    print(f"Progress: {i}/{len(tasks)} ({i / len(tasks) * 100:.1f}%)", flush=True)
                    atomic_pickle_dump(completed, checkpoint_file)
                    atomic_pickle_dump(outcomes, outcomes_file)
                    if trajectories:
                        atomic_pickle_dump(trajectories, traj_file)
                if (i % volume_every == 0 or last) and volumes:
                    atomic_pickle_dump(volumes, volumes_file)

        print(f"Done in {(time.time() - start_time) / 60:.2f} minutes.", flush=True)

    save_grids(completed, len(k_vals), prefix, k_vals)

    if trajectories:
        print(f"Saved {len(trajectories)} k3 = 1 trajectories to: {traj_file}", flush=True)
    stops = [o.get("stop") for o in outcomes.values()]
    print(f"Saved {len(outcomes)} run outcomes to: {outcomes_file} ("
          + ", ".join(f"{s}: {stops.count(s)}" for s in sorted(set(stops))) + ")", flush=True)
    if volumes:
        print(f"Saved {len(volumes)} volume trajectories with {lo:g} < k3 < {hi:g} to: {volumes_file}",
              flush=True)


if __name__ == "__main__":
    mp.freeze_support()
    main()
