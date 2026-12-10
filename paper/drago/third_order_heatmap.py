"""
2D sweep comparing the intermediate (multi-step) model with the third-order model,
for a heatmap of delta_alpha = alpha_exact - alpha_3 (intermediate minus third order).

Axes
----
* K  = k1 / k2  (binding constant of the catalyst intermediate; K [A] is the fraction of
  catalyst trapped in the intermediate, and food concentrations are 1, so trap = K)
* k3            (product formation from the intermediate)

k2 is fixed (--k2), so k1 = K k2 and the k3 axis also measures how fast product formation
is compared with unbinding (rapid equilibrium needs k3 << k2). The same values are used
for the second half of the cycle (k5 = k1, k6 = k2, k7 = k3) and k4 = k8 = k_diss.

The third-order constants always follow the equivalence equations:
    k1^T = k3^T = k1 k3 / k2 = K k3 = k_eff,    k2^T = k4^T = k4 = k_diss.

Methods (--method)
------------------
* ode: deterministic rate equations of both reaction files (same propensity conventions as
  the Gillespie code, food concentration held constant, volume proportional to the summed
  non-food species). Noise-free and cheap. Two values per cell:
    - alpha_asym:   growth rate once the concentrations reach steady state
    - alpha_window: the k-sweep fit applied to the ODE run from t = 0 to
                    T = t_scale / max(k_eff, k_diss)
* gillespie: --reps stochastic replicates per model and cell, each stopped at the same T
  (or earlier, by the k-sweep convergence criterion or --iters). alpha and R^2 of every run
  come from src.common.fit_growth_rate, exactly as in the k sweep: log(V) sampled at
  uniform times over the last 80% of that run's time and fitted with a straight line.
  delta is reported with its standard error.
* both: runs both; the ODE is then also refitted over each model's median Gillespie run
  length (ode/*/alpha_on_gillespie_window), so the two methods can be compared cell by cell.

The ODE solver is a small adaptive Rosenbrock (ROS2) integrator written with numpy, so the
stiff fast-equilibrium cells need no extra dependency.

Output: data_archive/third_order_heatmap{trynum}.pkl. Arrays are indexed [i_K, j_k3].
Gillespie runs are checkpointed in data_archive/checkpoint_third_order_heatmap{trynum}.pkl.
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
import warnings

import numpy as np

current_dir = os.path.dirname(os.path.abspath(__file__))
for path in (os.path.dirname(current_dir), current_dir):
    if path not in sys.path:
        sys.path.insert(0, path)

from src.common import (
    DATA_DIR,
    FIT_METHOD,
    atomic_pickle_dump,
    fit_growth_rate,
    get_allocated_cores,
    load_pickle,
)
from src.gilles import gillespieProtocell, get_non_volume_species_indices
from third_order_sweep import MODEL_FILES, load_model

MODELS = tuple(MODEL_FILES)  # ("intermediate", "third_order")


# --------------------------------------------------------------------------------------
# Rate constants
# --------------------------------------------------------------------------------------
def rate_constants(K, k3, k2, k_diss):
    """Rate constants of both models for one grid cell."""
    k1 = K * k2
    k_eff = k1 * k3 / k2
    k_intermediate = [k1, k2, k3, k_diss, k1, k2, k3, k_diss]
    k_third_order = [k_eff, k_diss, k_eff, k_diss]
    return k_intermediate, k_third_order, k_eff


# --------------------------------------------------------------------------------------
# Deterministic model
# --------------------------------------------------------------------------------------
class RateEquations:
    """
    Rate equations equivalent to gillespieProtocell in the large-volume limit.

    State y = [concentrations of the volume species, log V]. A reaction with reactant
    concentrations x proceeds at k * prod(x) per unit volume (all propensity types reduce
    to this; type 2 carries the factor 1/2). Food concentrations stay at their initial values.
    """

    def __init__(self, model, k, V_init):
        k_types = model["k_types"]
        c, c_reactants = model["c"], model["c_reactants"]
        food_idx = get_non_volume_species_indices(k_types, c)
        self.vol_idx = np.setdiff1d(np.arange(c.shape[1]), food_idx)

        keep = k_types != "4"
        self.c_vol = c[keep][:, self.vol_idx]
        self.c_reactants = c_reactants[keep]
        self.k = np.asarray(k, dtype=float) * np.where(k_types[keep] == "2", 0.5, 1.0)
        if len(self.k) != self.c_reactants.shape[0]:
            raise ValueError(f"Expected {self.c_reactants.shape[0]} rate constants, got {len(k)}.")

        x0 = model["abundances_init"][0] / V_init
        self.x_full = x0.copy()
        self.x0_vol = x0[self.vol_idx]
        self.total = self.x0_vol.sum()  # Summed volume-species concentration (conserved)

    def fluxes(self, x_vol):
        self.x_full[self.vol_idx] = np.maximum(x_vol, 0.0)
        rates = self.k * np.prod(self.x_full ** self.c_reactants, axis=1)
        return rates @ self.c_vol  # Production per unit volume of each volume species

    def rhs(self, y):
        F = self.fluxes(y[:-1])
        alpha = F.sum() / self.total
        return np.append(F - y[:-1] * alpha, alpha)

    def alpha(self, y):
        return self.fluxes(y[:-1]).sum() / self.total

    def project(self, y):
        """Restores the conserved sum of the volume-species concentrations."""
        y = y.copy()
        y[:-1] = np.maximum(y[:-1], 0.0)
        y[:-1] *= self.total / y[:-1].sum()
        return y


def _jacobian(f, y, f0):
    n = len(y)
    J = np.empty((n, n))
    for i in range(n):
        dy = 1e-8 * max(1.0, abs(y[i]))
        y_step = y.copy()
        y_step[i] += dy
        J[:, i] = (f(y_step) - f0) / dy
    return J


def integrate_ros2(f, y0, t0, t1, rtol=1e-6, atol=1e-10, h_max=np.inf, max_steps=200000,
                   project=None):
    """
    Adaptive second-order Rosenbrock method (L-stable, suited to stiff systems).
    project, if given, maps each accepted state back onto the conserved manifold.
    Returns the accepted times and states, including t0 and t1.
    """
    gamma = 1.0 + 1.0 / np.sqrt(2.0)
    n = len(y0)
    eye = np.eye(n)
    t, y = t0, np.array(y0, dtype=float)
    f0 = f(y)
    h = min(h_max, (t1 - t0) * 1e-4)
    ts, ys = [t], [y.copy()]

    for _ in range(max_steps):
        if t >= t1:
            break
        h = min(h, t1 - t, h_max)
        J = _jacobian(f, y, f0)
        M = eye - gamma * h * J
        k1 = np.linalg.solve(M, f0)
        k2 = np.linalg.solve(M, f(y + h * k1) - 2.0 * k1)
        y_new = y + h * (1.5 * k1 + 0.5 * k2)
        err_vec = 0.5 * h * (k1 + k2)
        scale = atol + rtol * np.maximum(np.abs(y), np.abs(y_new))
        err = np.sqrt(np.mean((err_vec / scale) ** 2))
        if err <= 1.0 and np.all(np.isfinite(y_new)):
            t, y = t + h, (project(y_new) if project is not None else y_new)
            f0 = f(y)
            ts.append(t)
            ys.append(y.copy())
        factor = 5.0 if err == 0 else min(5.0, max(0.2, 0.9 * err ** -0.5))
        h *= factor
    else:
        raise RuntimeError(f"ROS2 did not reach t = {t1} in {max_steps} steps (t = {t}).")

    return np.array(ts), np.array(ys)


def _fit_log_volume(ts, log_v, T, n_dense=5000):
    """
    k-sweep fit (fit_growth_rate) of an ODE run from 0 to T. The solver steps are
    interpolated onto a dense uniform grid first, because fit_growth_rate reads V as a
    step function between points, as it is between Gillespie events.
    """
    t_dense = np.linspace(0.0, T, n_dense)
    v_dense = np.exp(np.interp(t_dense, ts, log_v))
    alpha, _, _ = fit_growth_rate(t_dense, v_dense, burn_in_fraction=0.2)
    return alpha


def ode_window_alpha(model, k, V_init, T):
    """k-sweep alpha of the ODE run from 0 to T."""
    eq = RateEquations(model, k, V_init)
    y0 = np.append(eq.x0_vol, np.log(V_init))
    ts, ys = integrate_ros2(eq.rhs, y0, 0.0, T, h_max=T / 200, project=eq.project)
    return _fit_log_volume(ts, ys[:, -1], T)


def ode_alphas(model, k, V_init, T, tol=1e-9, max_chunks=60):
    """
    k-sweep alpha of the run from 0 to T, then integration in chunks of doubling length until the
    concentrations stop changing. Returns (alpha_window, alpha_asym, converged, residual).
    """
    eq = RateEquations(model, k, V_init)
    y0 = np.append(eq.x0_vol, np.log(V_init))
    ts, ys = integrate_ros2(eq.rhs, y0, 0.0, T, h_max=T / 200, project=eq.project)
    alpha_window = _fit_log_volume(ts, ys[:, -1], T)

    y, t, chunk = ys[-1].copy(), T, T
    for _ in range(max_chunks):
        y[-1] = 0.0  # log V is not needed for the steady state; keep it bounded
        rhs = eq.rhs(y)
        residual = float(np.max(np.abs(rhs[:-1])))
        if residual < tol * max(1.0, abs(rhs[-1])):
            return alpha_window, float(rhs[-1]), True, residual
        _, ys = integrate_ros2(eq.rhs, y, t, t + chunk, project=eq.project)
        y, t = ys[-1].copy(), t + chunk
        chunk *= 2.0
    return alpha_window, float(eq.alpha(y)), False, residual


def ode_cell(task, models, cfg):
    """Both ODE values for one model in one cell: (model_name, i, j, k, k_eff)."""
    model_name, i, j, k, k_eff = task
    model = models[model_name]
    T = cfg["t_scale"] / max(k_eff, cfg["k_diss"])
    try:
        alpha_window, alpha_asym, converged, residual = ode_alphas(model, k, cfg["V_init"], T)
    except Exception as exc:
        return task, {"error": repr(exc)}
    return task, {
        "alpha_window": alpha_window,
        "alpha_asym": alpha_asym,
        "converged": converged,
        "residual": residual,
        "T": T,
    }


def ode_refit_cell(task, models, cfg):
    """k-sweep alpha of an ODE run from 0 to a given T: (model_name, i, j, k, T)."""
    model_name, i, j, k, T = task
    try:
        return task, ode_window_alpha(models[model_name], k, cfg["V_init"], T)
    except Exception as exc:
        return task, np.nan


# --------------------------------------------------------------------------------------
# Stochastic model
# --------------------------------------------------------------------------------------
def thin_trajectory(t, v, max_points):
    """
    Keeps about max_points samples for storage: half evenly spaced in event index and half
    evenly spaced in log time. alpha is fitted before thinning, on the full trajectory.
    """
    if len(t) <= max_points:
        return t, v
    half = max_points // 2
    idx = np.linspace(0, len(t) - 1, half).round().astype(int)
    if t[-1] > 0 and t[1] > 0:
        t_log = np.geomspace(t[1], t[-1], half)
        idx = np.union1d(idx, np.searchsorted(t, t_log).clip(0, len(t) - 1))
    return t[idx], v[idx]


def gillespie_task(task, models, cfg):
    """One stochastic run: (model_name, i, j, rep, k, k_eff)."""
    model_name, i, j, rep, k, k_eff = task
    model = models[model_name]
    random.seed(f"{cfg['seed']}-{model_name}-{i}-{j}-{rep}")
    try:
        _, t, v = gillespieProtocell(
            abundances_init=model["abundances_init"],
            m=model["m"],
            k_types=model["k_types"],
            k=k,
            c=model["c"],
            V_init=cfg["V_init"],
            iterations=cfg["iterations"],
            c_reactants=model["c_reactants"],
            threshold=None,
            time_limit=cfg["t_scale"] / max(k_eff, cfg["k_diss"]),
        )
    except Exception as exc:
        return task, {"error": repr(exc)}
    alpha, v0_fit, r2 = fit_growth_rate(t, v, burn_in_fraction=0.2)
    times, volumes = thin_trajectory(t, v, cfg["traj_points"])
    return task, {
        "rep_id": rep,
        "alpha": alpha,
        "v0_fit": v0_fit,
        "r2": r2,
        "fit_method": FIT_METHOD,
        "n_events": len(t) - 1,
        "t_end": float(t[-1]),
        "times": times,
        "volumes": volumes,
    }


def run_pool(worker, tasks, num_cores, on_result, label, report_every):
    print(f"Running {len(tasks)} {label} on {num_cores} cores...", flush=True)
    start = time.time()
    with mp.Pool(processes=num_cores) as pool:
        for n, (task, result) in enumerate(pool.imap_unordered(worker, tasks, chunksize=1), 1):
            on_result(task, result)
            if n % report_every == 0 or n == len(tasks):
                print(f"  {label}: {n}/{len(tasks)} ({n / len(tasks) * 100:.1f}%)", flush=True)
    print(f"  {label} done in {(time.time() - start) / 60:.2f} minutes.", flush=True)


# --------------------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(
        description="Intermediate vs third-order model: 2D (K, k3) sweep of alpha differences"
    )
    parser.add_argument("--method", choices=["ode", "gillespie", "both"], default="ode")
    parser.add_argument("--K-min", type=float, default=1e-3, help="Smallest K = k1/k2")
    parser.add_argument("--K-max", type=float, default=1e1, help="Largest K = k1/k2")
    parser.add_argument("--n-K", type=int, default=13, help="K values, log-spaced")
    parser.add_argument("--k3-min", type=float, default=1e-2, help="Smallest k3")
    parser.add_argument("--k3-max", type=float, default=1e3, help="Largest k3")
    parser.add_argument("--n-k3", type=int, default=16, help="k3 values, log-spaced")
    parser.add_argument("--k2", type=float, default=1e2, help="Fixed unbinding rate k2 = k6")
    parser.add_argument("--k-diss", type=float, default=1.0,
                        help="k4 = k8 = k2^T = k4^T (product dissociation)")
    parser.add_argument("--t-scale", type=float, default=5.0,
                        help="Fit window ends at T = t_scale / max(k_eff, k_diss)")
    parser.add_argument("--ab0", type=float, default=1.0, help="Initial [AB]")
    parser.add_argument("--reps", type=int, default=10, help="Gillespie replicates per model and cell")
    parser.add_argument("--iters", type=int, default=int(1e6), help="Max Gillespie iterations per run")
    parser.add_argument("--traj-points", type=int, default=600,
                        help="Points stored per Gillespie trajectory (checkpoint only)")
    parser.add_argument("--seed", type=int, default=0, help="Base random seed")
    parser.add_argument("--cores", type=int, default=None, help="Override the detected core count")
    parser.add_argument("--trynum", type=str, default="", help="Optional suffix for output filenames")
    args = parser.parse_args()

    V_init = 1000.0
    K_values = np.logspace(np.log10(args.K_min), np.log10(args.K_max), args.n_K)
    k3_values = np.logspace(np.log10(args.k3_min), np.log10(args.k3_max), args.n_k3)
    n_K, n_k3 = len(K_values), len(k3_values)
    num_cores = args.cores or get_allocated_cores()

    models = {name: load_model(f, V_init, args.ab0) for name, f in MODEL_FILES.items()}
    cfg = {
        "V_init": V_init,
        "iterations": args.iters,
        "traj_points": args.traj_points,
        "seed": args.seed,
        "t_scale": args.t_scale,
        "k_diss": args.k_diss,
    }

    k_int = np.zeros((n_K, n_k3, 8))
    k_third = np.zeros((n_K, n_k3, 4))
    k_eff = np.zeros((n_K, n_k3))
    for i, K in enumerate(K_values):
        for j, k3 in enumerate(k3_values):
            k_int[i, j], k_third[i, j], k_eff[i, j] = rate_constants(K, k3, args.k2, args.k_diss)
    k_of = {"intermediate": k_int, "third_order": k_third}

    os.makedirs(DATA_DIR, exist_ok=True)
    prefix = f"third_order_heatmap{args.trynum}"
    summary_file = os.path.join(DATA_DIR, f"{prefix}.pkl")
    checkpoint_file = os.path.join(DATA_DIR, f"checkpoint_{prefix}.pkl")

    summary = {
        "K": K_values,
        "k3": k3_values,
        "k2": args.k2,
        "k_diss": args.k_diss,
        "k_eff": k_eff,
        "trap": K_values[:, None] * np.ones((1, n_k3)),  # K [A], with [A] = 1
        "sep": args.k2 / k3_values[None, :] * np.ones((n_K, 1)),  # k2 / k3
        "k_intermediate": k_int,
        "k_third_order": k_third,
        "t_window": args.t_scale / np.maximum(k_eff, args.k_diss),
        "settings": vars(args) | {"V_init": V_init},
        "index_order": "[i_K, j_k3]",
    }

    # --- ODE ---
    if args.method in ("ode", "both"):
        ode = {m: {key: np.full((n_K, n_k3), np.nan) for key in ("alpha_window", "alpha_asym")}
               for m in MODELS}
        for m in MODELS:
            ode[m]["converged"] = np.zeros((n_K, n_k3), dtype=bool)
        failures = []

        def store_ode(task, result):
            m, i, j = task[:3]
            if "error" in result:
                failures.append((task[:3], result["error"]))
                return
            ode[m]["alpha_window"][i, j] = result["alpha_window"]
            ode[m]["alpha_asym"][i, j] = result["alpha_asym"]
            ode[m]["converged"][i, j] = result["converged"]

        tasks = [(m, i, j, list(k_of[m][i, j]), float(k_eff[i, j]))
                 for m in MODELS for i in range(n_K) for j in range(n_k3)]
        run_pool(partial(ode_cell, models=models, cfg=cfg), tasks, num_cores, store_ode,
                 "ODE solves", report_every=max(1, len(tasks) // 10))
        for cell, error in failures:
            print(f"  ODE failed at {cell}: {error}", flush=True)
        for m in MODELS:
            n_bad = int((~ode[m]["converged"]).sum())
            if n_bad:
                print(f"  WARNING: {n_bad} {m} ODE cells did not reach steady state.", flush=True)

        ode["delta_window"] = ode["intermediate"]["alpha_window"] - ode["third_order"]["alpha_window"]
        ode["delta_asym"] = ode["intermediate"]["alpha_asym"] - ode["third_order"]["alpha_asym"]
        # Relative to |alpha_3|: alpha itself spans many decades across the map
        with np.errstate(divide="ignore", invalid="ignore"):
            ode["rel_delta_window"] = ode["delta_window"] / np.abs(ode["third_order"]["alpha_window"])
            ode["rel_delta_asym"] = ode["delta_asym"] / np.abs(ode["third_order"]["alpha_asym"])
        summary["ode"] = ode

    # --- GILLESPIE ---
    if args.method in ("gillespie", "both"):
        run_settings = {
            key: summary["settings"][key]
            for key in ("K_min", "K_max", "n_K", "k3_min", "k3_max", "n_k3", "k2", "k_diss",
                        "t_scale", "ab0", "iters", "seed", "traj_points", "V_init")
        }
        run_settings["fit_method"] = FIT_METHOD  # Old checkpoints with another fit are refused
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
            print(f"Loaded {len(completed)} completed Gillespie runs from checkpoint.", flush=True)

        tasks = []
        for m in MODELS:
            for i in range(n_K):
                for j in range(n_k3):
                    for rep in range(args.reps):
                        key = (m, i, j, rep)
                        if key not in completed or "error" in completed[key]:
                            tasks.append((m, i, j, rep, list(k_of[m][i, j]), float(k_eff[i, j])))
        # Expensive cells first (fast unbinding relative to product formation)
        tasks.sort(key=lambda task: -(task[0] == "intermediate") * args.k2 / k3_values[task[2]])

        if tasks:
            n_done = [0]

            def store_run(task, result):
                completed[task[:4]] = result
                if "error" in result:
                    print(f"  Run {task[:4]} failed: {result['error']}", flush=True)
                n_done[0] += 1
                if n_done[0] % 50 == 0 or n_done[0] == len(tasks):
                    atomic_pickle_dump({"settings": run_settings, "runs": completed}, checkpoint_file)

            run_pool(partial(gillespie_task, models=models, cfg=cfg), tasks, num_cores, store_run,
                     "Gillespie runs", report_every=max(1, len(tasks) // 20))
        else:
            print("All Gillespie runs already completed in checkpoint.", flush=True)

        shape = (n_K, n_k3, args.reps)
        gil = {m: {"alpha": np.full(shape, np.nan),
                   "r2": np.full(shape, np.nan),
                   "n_events": np.zeros(shape, dtype=int),
                   "t_end": np.full(shape, np.nan)}
               for m in MODELS}
        for (m, i, j, rep), r in completed.items():
            if "error" in r or rep >= args.reps:
                continue
            gil[m]["alpha"][i, j, rep] = r["alpha"]
            gil[m]["r2"][i, j, rep] = r["r2"]
            gil[m]["n_events"][i, j, rep] = r["n_events"]
            gil[m]["t_end"][i, j, rep] = r["t_end"]

        for m in MODELS:
            a = gil[m]["alpha"]
            gil[m]["n_valid"] = np.sum(np.isfinite(a), axis=2)
            with warnings.catch_warnings():  # Cells without valid runs stay NaN
                warnings.simplefilter("ignore", RuntimeWarning)
                gil[m]["alpha_mean"] = np.nanmean(a, axis=2)
                gil[m]["alpha_std"] = np.nanstd(a, axis=2, ddof=1)
                gil[m]["r2_mean"] = np.nanmean(gil[m]["r2"], axis=2)
                gil[m]["t_end_median"] = np.nanmedian(gil[m]["t_end"], axis=2)
            gil[m]["hit_iteration_cap"] = gil[m]["n_events"] >= args.iters
        sem = np.sqrt(sum(gil[m]["alpha_std"] ** 2 / np.maximum(gil[m]["n_valid"], 1) for m in MODELS))
        gil["fit_method"] = FIT_METHOD
        gil["delta_mean"] = gil["intermediate"]["alpha_mean"] - gil["third_order"]["alpha_mean"]
        gil["delta_sem"] = sem
        with np.errstate(divide="ignore", invalid="ignore"):
            gil["rel_delta_mean"] = gil["delta_mean"] / np.abs(gil["third_order"]["alpha_mean"])
        gil["significant"] = np.abs(gil["delta_mean"]) > 2 * sem  # About 95% confidence
        summary["gillespie"] = gil

        capped = int(gil["intermediate"]["hit_iteration_cap"].sum())
        if capped:
            print(f"  NOTE: {capped} intermediate runs hit --iters before T; their alpha is "
                  "fitted over a shorter run (see gillespie/*/t_end).", flush=True)

        # ODE refitted over each model's median Gillespie run length (like-for-like check)
        if args.method == "both":
            for m in MODELS:
                summary["ode"][m]["alpha_on_gillespie_window"] = np.full((n_K, n_k3), np.nan)

            def store_refit(task, alpha):
                m, i, j = task[:3]
                summary["ode"][m]["alpha_on_gillespie_window"][i, j] = alpha

            t_run = {m: gil[m]["t_end_median"] for m in MODELS}
            tasks = [(m, i, j, list(k_of[m][i, j]), float(t_run[m][i, j]))
                     for m in MODELS for i in range(n_K) for j in range(n_k3)
                     if np.isfinite(t_run[m][i, j]) and t_run[m][i, j] > 0]
            run_pool(partial(ode_refit_cell, models=models, cfg=cfg), tasks, num_cores,
                     store_refit, "ODE refits", report_every=max(1, len(tasks) // 5))
            summary["ode"]["delta_on_gillespie_window"] = (
                summary["ode"]["intermediate"]["alpha_on_gillespie_window"]
                - summary["ode"]["third_order"]["alpha_on_gillespie_window"]
            )

    atomic_pickle_dump(summary, summary_file)
    print(f"Saved summary to: {summary_file}", flush=True)

    # --- Short report: the smallest and largest K rows ---
    for i in (0, n_K - 1):
        print(f"\nK = {K_values[i]:.3g}:  k3, k_eff, delta alpha", flush=True)
        for j in range(n_k3):
            line = f"  k3 = {k3_values[j]:9.3g}  k_eff = {k_eff[i, j]:9.3g}"
            if "ode" in summary:
                line += (f"  ODE window {summary['ode']['delta_window'][i, j]: .4g}"
                         f"  asym {summary['ode']['delta_asym'][i, j]: .4g}")
            if "gillespie" in summary:
                g = summary["gillespie"]
                line += f"  Gillespie {g['delta_mean'][i, j]: .4g} +- {g['delta_sem'][i, j]:.2g}"
            print(line, flush=True)


if __name__ == "__main__":
    mp.freeze_support()
    main()
