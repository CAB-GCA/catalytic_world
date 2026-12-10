"""
Single runs of the autocatalytic protocell (examples/reactions_autocat.txt):
one Gillespie trajectory and, optionally, the deterministic (ODE) trajectory
of the same system. Plot them with plot_programs/plot_time_ev.py.

Output files in data_archive/:
  trajectory_<label>.pkl       stochastic run
  trajectory_<label>_det.pkl   deterministic run
where <label> lists the changed constants and concentrations, e.g.
k_custom = {0: 1e4, 2: 1e-5}, c_custom = {4: 10} -> '0-10000.0_2-1e-05_4-10'.

Each file holds: times, volumes, concentrations (N / V, one column per
species), total_concentration (summed volume species), species, k, and the
growth-rate fit alpha, v0_fit, r2 (last 80% of the run's time).

Indices are 0-based: k_custom {0: ...} is k1, {2: ...} is k3; c_custom
{4: ...} is [AB]_0 (species order a, b, c, d, ab, cd, acd, cab).
"""
import os
import pickle
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.common import DATA_DIR, fit_growth_rate, load_system, rate_constants, run_label
from src.gilles import deterministicProtocell, gillespieProtocell

FIRST_VOLUME_SPECIES = 4  # Columns from 'ab' on are the volume species


def save_run(times, volumes, concentrations, species, k, output_filename, label):
    """Fits alpha, prints a short report and saves the trajectory to data_archive/."""
    alpha, v0_fit, r2 = fit_growth_rate(times, volumes, burn_in_fraction=0.2)
    print(f"{label}: {len(times)} time points, final volume {volumes[-1]:.6g}")
    print(f"{label}: alpha = {alpha:.4e} t^-1, R^2 = {r2:.4f}")

    data = {
        "times": times,
        "volumes": volumes,
        "concentrations": concentrations,
        "total_concentration": np.sum(concentrations[:, FIRST_VOLUME_SPECIES:], axis=1),
        "species": species,
        "k": k,
        "alpha": alpha,
        "v0_fit": v0_fit,
        "r2": r2,
    }
    os.makedirs(DATA_DIR, exist_ok=True)
    out_path = os.path.join(DATA_DIR, output_filename)
    with open(out_path, "wb") as f:
        pickle.dump(data, f)
    print(f"Saved {label.lower()} trajectory to: {out_path}")
    return out_path


def deterministic_filename(output_filename):
    """'name.pkl' -> 'name_det.pkl'."""
    base, ext = os.path.splitext(output_filename)
    return f"{base}_det{ext or '.pkl'}"


def run_stochastic(
    k_custom=None,
    c_custom=None,
    V_init=1000.0,
    iterations=int(1e6),
    time_limit=10000.0,
    threshold=False,
    output_filename=None,
    run_deterministic=True,
    det_time_factor=100.0,
):
    """
    One Gillespie run, saved as trajectory_<label>.pkl.

    k_custom, c_custom : {index: value} changes to the rate constants (all 1
        by default) and initial concentrations (food and AB at 1).
    time_limit : the run stops at this time (or after ``iterations`` events,
        or when the cell goes extinct).
    threshold : convergence stop of gillespieProtocell (False: never stop early).
    run_deterministic : also run the ODE of the same system, up to
        det_time_factor times the final stochastic time, and save it as *_det.pkl.
    """
    system = load_system(V_init=V_init, initial_conc=c_custom)
    k = rate_constants(8, k_custom)
    output_filename = output_filename or f"trajectory_{run_label(k_custom, c_custom)}.pkl"

    print("Running stochastic simulation...")
    abundances, times, volumes = gillespieProtocell(
        abundances_init=system["abundances_init"],
        m=system["m"],
        k_types=system["k_types"],
        k=k,
        c=system["c"],
        V_init=V_init,
        iterations=iterations,
        c_reactants=system["c_reactants"],
        threshold=threshold,
        time_limit=time_limit,
    )
    concentrations = abundances / volumes[:, np.newaxis]
    out_path = save_run(times, volumes, concentrations, system["species"], k,
                        output_filename, "Stochastic")

    if run_deterministic:
        run_deterministic_ode(
            k_custom=k_custom,
            c_custom=c_custom,
            V_init=V_init,
            t_end=float(times[-1]) * det_time_factor,
            output_filename=deterministic_filename(output_filename),
        )
    return out_path


def run_deterministic_ode(
    k_custom=None,
    c_custom=None,
    V_init=1000.0,
    t_end=10000.0,
    output_filename=None,
    n_points=10000,
    rtol=1e-8,
    atol=1e-12,
):
    """Deterministic (ODE) run up to t_end, saved as trajectory_<label>_det.pkl."""
    system = load_system(V_init=V_init, initial_conc=c_custom)
    k = rate_constants(8, k_custom)
    output_filename = output_filename or f"trajectory_{run_label(k_custom, c_custom)}_det.pkl"

    print(f"Running deterministic simulation up to t = {t_end:.4g}...")
    concentrations, times, volumes = deterministicProtocell(
        abundances_init=system["abundances_init"],
        k_types=system["k_types"],
        k=k,
        c=system["c"],
        V_init=V_init,
        c_reactants=system["c_reactants"],
        t_end=t_end,
        n_points=n_points,
        rtol=rtol,
        atol=atol,
    )
    return save_run(times, volumes, concentrations, system["species"], k,
                    output_filename, "Deterministic")


if __name__ == "__main__":
    run_stochastic(
        k_custom={0: 1e4, 2: 1e-5},  # k1 = 1e4, k3 = 1e-5
        c_custom={4: 10},  # [AB]_0 = 10
        V_init=500.0,
        iterations=int(2e6),
    )
