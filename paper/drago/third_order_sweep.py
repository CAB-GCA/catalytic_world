"""
Sweep of the effective rate k_eff = k1 k3 / k2 = k1^T comparing the intermediate
(multi-step) model with the third-order model.

For every k_eff both models are simulated with the Gillespie algorithm, in two regimes:

* equivalent: the intermediate model satisfies the rapid-equilibrium conditions.
    trap = k1 / k2       fraction of catalyst held in the intermediate (small)
    sep  = k2 / k3       how much faster unbinding is than product formation (large)
  giving k3 = k_eff / trap, k2 = sep * k3, k1 = trap * k2 (same for k5, k6, k7).
  The paper example (k1 = 1e4, k2 = 1e7, k3 = 1e3) is k_eff = 1, trap = 1e-3, sep = 1e4.

* nonequivalent: k1 = k2 = k5 = k6 = 1 and k3 = k7 = k_eff, so the intermediate steps
  are not in rapid equilibrium. At k_eff = 1 every constant equals 1.

In both regimes k4 = k8 = k2^T = k4^T = k_diss, and k1^T = k3^T = k_eff.
The food concentrations are 1 (A0 = V_init), so trap = k1 / k2.

Each run stops at t_max = t_scale / max(k_eff, k_diss), at the convergence criterion
of the k sweep, or at --iters events, whichever comes first. alpha and R^2 of every run
come from src.common.fit_growth_rate, exactly as in the k sweep (log(V) sampled at
uniform times over the last 80% of the run's time). As an extra check, the summary also
fits alpha over a window shared by both models and all replicates (alpha_common).

Cost: each product formed in the equivalent regime takes about 2 * sep extra
binding/unbinding events, so the number of iterations needed grows with sep.
"""

import os

# One BLAS thread per worker; must be set before numpy is imported
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
from functools import partial
import multiprocessing as mp
import random
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.common import (
    AB_INDEX,
    DATA_DIR,
    FIT_METHOD,
    atomic_pickle_dump,
    fit_growth_rate,
    get_allocated_cores,
    load_pickle,
    load_system,
    thin_to_points,
)
from src.gilles import gillespieProtocell

MODEL_FILES = {
    "intermediate": "reactions_autocat.txt",
    "third_order": "third_order.txt",
}
REGIMES = ("equivalent", "nonequivalent")


def fit_alpha_window(times, volumes, t_start, t_stop):
    """Exponential growth rate fitted to log(V) between t_start and t_stop."""
    mask = (times >= t_start) & (times <= t_stop)
    if mask.sum() < 5:
        return np.nan
    return float(np.polyfit(times[mask], np.log(volumes[mask]), 1)[0])


def rate_constants(regime, k_eff, trap, sep, k_diss):
    """Rate constants of both models for one k_eff value."""
    if regime == "equivalent":
        k3 = k_eff / trap
        k2 = sep * k3
        k1 = trap * k2
    elif regime == "nonequivalent":
        k1, k2, k3 = 1.0, 1.0, k_eff
    else:
        raise ValueError(f"Unknown regime: {regime}")

    k_intermediate = [k1, k2, k3, k_diss, k1, k2, k3, k_diss]
    k_third_order = [k_eff, k_diss, k_eff, k_diss]
    assert np.isclose(k1 * k3 / k2, k_eff)
    return k_intermediate, k_third_order


def load_model(file_name, V_init, ab0):
    """Reaction system of one model, with the k-sweep initial state (food at 1, [AB]_0 = ab0)."""
    model = load_system(file_name, V_init, initial_conc={AB_INDEX: ab0})
    if list(model["species"][:5]) != ["a", "b", "c", "d", "ab"]:
        raise ValueError(f"Unexpected species order in {file_name}: {list(model['species'])}")
    return model


def worker_task(task, models, sim_config):
    """Runs one simulation: (regime, model, k_idx, rep, k_eff, k)."""
    regime, model_name, k_idx, rep, k_eff, k = task
    model = models[model_name]

    # Independent, reproducible random stream per task
    random.seed(f"{sim_config['seed']}-{regime}-{model_name}-{k_idx}-{rep}")

    try:
        _, t, v = gillespieProtocell(
            abundances_init=model["abundances_init"],
            m=model["m"],
            k_types=model["k_types"],
            k=k,
            c=model["c"],
            V_init=sim_config["V_init"],
            iterations=sim_config["iterations"],
            c_reactants=model["c_reactants"],
            threshold=sim_config["threshold"],
            time_limit=sim_config["t_scale"] / max(k_eff, sim_config["k_diss"]),
        )
    except Exception as exc:  # Keep the sweep running; the failure is recorded
        return task, {"error": repr(exc)}

    alpha, v0_fit, r2 = fit_growth_rate(t, v, burn_in_fraction=0.2)
    n_points = sim_config["traj_points"]
    return task, {
        "regime": regime,
        "model": model_name,
        "k_eff": k_eff,
        "k": list(k),
        "rep_id": rep,
        "alpha": alpha,
        "v0_fit": v0_fit,
        "r2": r2,
        "n_events": len(t) - 1,
        "t_end": float(t[-1]),
        "times": thin_to_points(t, n_points),
        "volumes": thin_to_points(v, n_points),
    }


def main():
    parser = argparse.ArgumentParser(
        description="Intermediate vs third-order model: k_eff sweep on Drago HPC"
    )
    parser.add_argument("--regime", choices=[*REGIMES, "both"], default="both")
    parser.add_argument("--keff-min", type=float, default=1e-3, help="Smallest k_eff = k1^T")
    parser.add_argument("--keff-max", type=float, default=10.0, help="Largest k_eff = k1^T")
    parser.add_argument("--npoints", type=int, default=17, help="k_eff values, log-spaced")
    parser.add_argument("--trap", type=float, default=1e-2,
                        help="Equivalent regime: k1[A]/k2, fraction held in the intermediate")
    parser.add_argument("--sep", type=float, default=1e2,
                        help="Equivalent regime: k2/k3, separation of the fast equilibrium")
    parser.add_argument("--k-diss", type=float, default=1.0,
                        help="k4 = k8 = k2^T = k4^T (product dissociation)")
    parser.add_argument("--t-scale", type=float, default=5.0,
                        help="Runs stop at t = t_scale / max(k_eff, k_diss)")
    parser.add_argument("--ab0", type=float, default=1.0, help="Initial [AB]")
    parser.add_argument("--reps", type=int, default=20, help="Replicates per k_eff and model")
    parser.add_argument("--iters", type=int, default=int(2e6), help="Max Gillespie iterations per run")
    parser.add_argument("--traj-points", type=int, default=2000,
                        help="Points stored per trajectory (all replicates are kept)")
    parser.add_argument("--seed", type=int, default=0, help="Base random seed")
    parser.add_argument("--cores", type=int, default=None, help="Override the detected core count")
    parser.add_argument("--trynum", type=str, default="", help="Optional suffix for output filenames")
    args = parser.parse_args()

    regimes = list(REGIMES) if args.regime == "both" else [args.regime]
    k_eff_values = np.logspace(np.log10(args.keff_min), np.log10(args.keff_max), args.npoints)

    V_init = 1000.0
    models = {name: load_model(f, V_init, args.ab0) for name, f in MODEL_FILES.items()}
    sim_config = {
        "V_init": V_init,
        "iterations": args.iters,
        "threshold": None,  # Same convergence stop as the k sweep
        "traj_points": args.traj_points,
        "seed": args.seed,
        "t_scale": args.t_scale,
        "k_diss": args.k_diss,
    }

    # Settings that change results: a checkpoint is only reused if they match
    run_settings = {
        "k_eff_values": k_eff_values.tolist(),
        "trap": args.trap,
        "sep": args.sep,
        "k_diss": args.k_diss,
        "t_scale": args.t_scale,
        "ab0": args.ab0,
        "iters": args.iters,
        "seed": args.seed,
        "V_init": V_init,
        "fit_method": FIT_METHOD,
    }

    # --- CHECKPOINT ---
    os.makedirs(DATA_DIR, exist_ok=True)
    prefix = f"third_order_sweep{args.trynum}"
    checkpoint_file = os.path.join(DATA_DIR, f"checkpoint_{prefix}.pkl")
    summary_file = os.path.join(DATA_DIR, f"{prefix}.pkl")

    completed = {}
    if os.path.exists(checkpoint_file):
        saved = load_pickle(checkpoint_file)
        if saved.get("settings") != run_settings:
            raise SystemExit(
                f"{checkpoint_file} was made with different settings:\n"
                f"  saved: {saved.get('settings')}\n  now:   {run_settings}\n"
                "Use another --trynum or delete the checkpoint."
            )
        completed = saved["runs"]
        print(f"Loaded {len(completed)} completed runs from checkpoint.", flush=True)

    # --- TASKS ---
    k_table = {}
    tasks = []
    for regime in regimes:
        for k_idx, k_eff in enumerate(k_eff_values):
            k_int, k_third = rate_constants(regime, k_eff, args.trap, args.sep, args.k_diss)
            k_table[(regime, k_idx)] = {"intermediate": k_int, "third_order": k_third}
            for model_name in MODEL_FILES:
                k = k_int if model_name == "intermediate" else k_third
                for rep in range(args.reps):
                    key = (regime, model_name, k_idx, rep)
                    if key not in completed or "error" in completed[key]:
                        tasks.append((regime, model_name, k_idx, rep, float(k_eff), k))

    # Long intermediate runs first so they do not finish last on a single core
    tasks.sort(key=lambda task: task[1] != "intermediate")

    # --- RUN ---
    if tasks:
        num_cores = args.cores or get_allocated_cores()
        print(f"Running {len(tasks)} simulations on {num_cores} cores...", flush=True)
        start_time = time.time()
        worker_fn = partial(worker_task, models=models, sim_config=sim_config)

        with mp.Pool(processes=num_cores) as pool:
            for i, (task, result) in enumerate(
                pool.imap_unordered(worker_fn, tasks, chunksize=1), 1
            ):
                completed[task[:4]] = result
                if "error" in result:
                    print(f"Run {task[:4]} failed: {result['error']}", flush=True)
                if i % 20 == 0 or i == len(tasks):
                    atomic_pickle_dump({"settings": run_settings, "runs": completed}, checkpoint_file)
                    print(f"Progress: {i}/{len(tasks)} ({i / len(tasks) * 100:.1f}%)", flush=True)

        print(f"Done in {(time.time() - start_time) / 60:.2f} minutes.", flush=True)
    else:
        print("All runs already completed in checkpoint.", flush=True)

    # --- SUMMARY FOR PLOTTING ---
    n_k = len(k_eff_values)
    summary = {"k_eff": k_eff_values, "settings": run_settings, "regimes": {}}
    for regime in regimes:
        reg = {
            "k_intermediate": np.array([k_table[(regime, i)]["intermediate"] for i in range(n_k)]),
            "k_third_order": np.array([k_table[(regime, i)]["third_order"] for i in range(n_k)]),
        }
        for model_name in MODEL_FILES:
            alpha = np.full((n_k, args.reps), np.nan)
            r2 = np.full((n_k, args.reps), np.nan)
            n_events = np.zeros((n_k, args.reps), dtype=int)
            trajectories = {i: [] for i in range(n_k)}
            for i in range(n_k):
                for rep in range(args.reps):
                    run = completed.get((regime, model_name, i, rep))
                    if run is None or "error" in run:
                        continue
                    alpha[i, rep] = run["alpha"]
                    r2[i, rep] = run["r2"]
                    n_events[i, rep] = run["n_events"]
                    trajectories[i].append(run)
            reg[model_name] = {
                "alpha": alpha,
                "alpha_mean": np.nanmean(alpha, axis=1),
                "alpha_std": np.nanstd(alpha, axis=1),
                "r2": r2,
                "n_events": n_events,
                "hit_iteration_cap": n_events >= args.iters,
                "trajectories": trajectories,
            }

        # Shared fit window per k_eff: both models, all replicates, until the earliest stop
        t_common = np.full(n_k, np.nan)
        for i in range(n_k):
            runs = reg["intermediate"]["trajectories"][i] + reg["third_order"]["trajectories"][i]
            if runs:
                t_common[i] = min(run["t_end"] for run in runs)
        reg["t_common"] = t_common
        for model_name in MODEL_FILES:
            alpha_common = np.full((n_k, args.reps), np.nan)
            for i in range(n_k):
                for run in reg[model_name]["trajectories"][i]:
                    alpha_common[i, run["rep_id"]] = fit_alpha_window(
                        run["times"], run["volumes"], 0.2 * t_common[i], t_common[i]
                    )
            reg[model_name]["alpha_common"] = alpha_common
            reg[model_name]["alpha_common_mean"] = np.nanmean(alpha_common, axis=1)
            reg[model_name]["alpha_common_std"] = np.nanstd(alpha_common, axis=1)

        summary["regimes"][regime] = reg

    atomic_pickle_dump(summary, summary_file)
    print(f"Saved summary to: {summary_file}", flush=True)

    for regime in regimes:
        reg = summary["regimes"][regime]
        print(f"\n{regime}: k_eff, alpha intermediate, alpha third order (k-sweep fit)")
        for i, k_eff in enumerate(k_eff_values):
            print(
                f"  {k_eff:9.3g}  {reg['intermediate']['alpha_mean'][i]: .4f}"
                f"  {reg['third_order']['alpha_mean'][i]: .4f}"
            )
        capped = int(reg["intermediate"]["hit_iteration_cap"].sum())
        if capped:
            print(f"  WARNING: {capped} intermediate runs hit the iteration cap (--iters).")


if __name__ == "__main__":
    mp.freeze_support()
    main()
