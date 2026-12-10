"""
Protocell simulation core: reaction files, stochastic (Gillespie) and
deterministic (ODE) simulation of a growing protocell.

Reaction files (examples/*.txt)
-------------------------------
CSV with a header such as ``r1,r2,p1,p2,ktype``: reactant columns start with
'r', product columns with 'p', and the last column is the reaction type:

    type  propensity a = k * h      meaning
    '1'   k * N                     first order:  X -> ...
    '2'   k * N (N - 1) / (2 V)     second order: X + X -> ...
    '3'   k * N1 N2 / V             second order: X + Y -> ...
    '4'   (food inflow)             removed from the simulation: the food
                                    species it produces is held at constant
                                    concentration instead
    '5'   k * N1 N2 N3 / V^2        third order:  X + Y + Z -> ...

Species are sorted by name length, so for reactions_autocat.txt the order is
a, b, c, d (food) followed by ab, cd, acd, cab.

Volume
------
The volume is proportional to the total number of molecules of the non-food
("volume") species: V = sum(N_vol) / rho, where rho = sum(N_vol(0)) / V_init
stays fixed. The growth rate alpha is the slope of ln V against time.

The rate constants ``k`` are given for the non-food reactions only, in the
order they appear in the reaction file.
"""
import math
from random import random

import numpy as np
from numpy.linalg import matrix_rank
from scipy.integrate import solve_ivp

FOOD_REACTION_TYPE = "4"


# =============================================================================
# REACTION NETWORK
# =============================================================================
def read_reaction_file(file_name: str):
    """Reads a reaction CSV; returns (reactions as a string array, header)."""
    with open(file_name, "r") as f:
        lines = [line.strip().split(",") for line in f if line.strip()]
    header = lines[0]
    reactions = np.array(lines[1:])
    return reactions, header


def obtain_species(reactions):
    """Unique species names, sorted by name length (food species first)."""
    species = reactions[:, :-1]
    species = species[species != ""]
    return np.array(sorted(np.unique(species), key=len))


def build_matrices(reactions, species, header):
    """
    Returns (c, c_reactants), both of shape (n_reactions, n_species):
      c            net stoichiometry (products - reactants);
      c_reactants  number of molecules of each species consumed.
    """
    m, n_species = reactions.shape[0], len(species)
    c = np.zeros((m, n_species))
    c_reactants = np.zeros((m, n_species))
    species_idx = {sp: idx for idx, sp in enumerate(species)}

    for i, reaction in enumerate(reactions):
        for j, col_name in enumerate(header):
            sp = reaction[j]
            if sp in species_idx:
                idx = species_idx[sp]
                if col_name.startswith("r"):
                    c[i, idx] -= 1
                    c_reactants[i, idx] += 1
                elif col_name.startswith("p"):
                    c[i, idx] += 1
    return c, c_reactants


def check_thermodynamics(reactions, species, header):
    """True if the non-food reactions have rank >= half their number."""
    non_food_reactions = reactions[reactions[:, -1] != FOOD_REACTION_TYPE]
    c_wo_food, _ = build_matrices(non_food_reactions, species, header)
    return matrix_rank(c_wo_food) >= (c_wo_food.shape[0] / 2)


def get_non_volume_species_indices(k_types, c):
    """Indices of the food species (those produced by type '4' reactions)."""
    type_4_rows = np.where(k_types == FOOD_REACTION_TYPE)[0]
    if len(type_4_rows) == 0:
        return np.array([], dtype=int)
    product_cols = np.where(c[type_4_rows, :] > 0)[1]
    return np.unique(product_cols)


def calculate_a(a, i, k_types, abundance, c_reactants, h, k, V):
    """
    Updates, in place, the combinatorial factor h[i] and the propensity
    a[i] = k[i] h[i] of reaction i (see the table in the module docstring).
    Returns a.
    """
    k_type = k_types[i]
    if k_type == "1":
        h[i] = abundance[c_reactants[i] == 1][0]
    elif k_type == "2":
        x = abundance[c_reactants[i] == 2][0]
        h[i] = 0.5 * x * (x - 1) / V
    elif k_type == "3":
        h[i] = np.prod(abundance[c_reactants[i] == 1]) / V
    elif k_type == "4":
        h[i] = V
    elif k_type == "5":
        h[i] = np.prod(abundance[c_reactants[i] == 1]) / (V**2)

    a[i] = h[i] * k[i]
    return a


def threshold_function(V: float, margin: float = 0.5) -> float:
    """Default convergence threshold on the SD of the concentrations."""
    return (0.374 * (V**-0.93)) * (1 + margin)


def _drop_food_reactions(k_types, c, c_reactants):
    """Removes the type '4' reactions (food is held at constant concentration)."""
    keep = k_types != FOOD_REACTION_TYPE
    return k_types[keep], c[keep], c_reactants[keep]


# =============================================================================
# STOCHASTIC SIMULATION
# =============================================================================
def gillespieProtocell(
    abundances_init,
    m,
    k_types,
    k,
    c,
    V_init,
    iterations,
    c_reactants,
    threshold=None,
    time_limit=None,
):
    """
    Gillespie simulation of a growing protocell.

    Parameters
    ----------
    abundances_init : (1, n_species) array of initial molecule numbers.
    m : number of reactions in the file (kept for compatibility; the food
        reactions are removed internally).
    k_types, c, c_reactants : reaction types and matrices (build_matrices).
    k : rate constants of the non-food reactions.
    V_init : initial volume.
    iterations : maximum number of reaction events.
    threshold : convergence stop on the concentrations. Every 500 events
        after the first 2000, the largest SD of the volume-species
        concentrations over the last 500 events is compared with it; ten
        checks in a row below it stop the run.
          None   threshold_function(V_init) (default)
          float  that value (0 never stops the run)
          False  no convergence check
    time_limit : if given, the run stops as soon as time >= time_limit.

    The run also stops when no reaction can fire (total propensity 0, the
    cell is extinct) or after ``iterations`` events.

    Returns
    -------
    abundances : (n_events + 1, n_species) molecule numbers
    times : (n_events + 1,) event times
    volumes : (n_events + 1,) volumes
    """
    iterations = int(iterations)
    num_species = abundances_init.shape[1]

    abundances = np.zeros((iterations + 1, num_species))
    abundances[0] = abundances_init[0]
    times = np.zeros(iterations + 1)
    volumes = np.zeros(iterations + 1)
    volumes[0] = float(V_init)

    if threshold is None:
        threshold = threshold_function(V_init)

    non_vol_idx = get_non_volume_species_indices(k_types, c)
    vol_idx = np.setdiff1d(np.arange(num_species), non_vol_idx)

    rho = np.sum(abundances[0, vol_idx]) / volumes[0]  # Volume molecules per unit volume
    if non_vol_idx.size > 0:
        food_conc = abundances[0, non_vol_idx] / volumes[0]

    k_types, c, c_reactants = _drop_food_reactions(k_types, c, c_reactants)
    m = c.shape[0]
    if m != len(k):
        raise ValueError(f"Expected {m} rate constants, got {len(k)}.")

    h = np.zeros(m)
    a = np.zeros(m)
    n_converged_checks = 0

    for n in range(iterations):
        abundance = abundances[n]
        V_curr = volumes[n]

        for i in range(m):
            calculate_a(a, i, k_types, abundance, c_reactants, h, k, V_curr)

        a0 = np.sum(a)
        if a0 == 0:  # Extinct: no reaction can fire
            return abundances[: n + 1], times[: n + 1], volumes[: n + 1]

        # Waiting time and reaction chosen (two uniform random numbers)
        tau = (1.0 / a0) * math.log(1.0 / random())
        mu = np.searchsorted(np.cumsum(a), random() * a0)

        next_abundance = abundance + c[mu]
        n_vol = np.sum(next_abundance[vol_idx])
        new_V = max(n_vol / rho, 1e-6) if n_vol > 0 else 1e-6

        if non_vol_idx.size > 0:  # Food follows the volume at constant concentration
            next_abundance[non_vol_idx] = np.round(food_conc * new_V)

        abundances[n + 1] = next_abundance
        times[n + 1] = times[n] + tau
        volumes[n + 1] = new_V

        if time_limit is not None and times[n + 1] >= time_limit:
            return abundances[: n + 2], times[: n + 2], volumes[: n + 2]

        if threshold is not False and n > 2000 and n % 500 == 0:
            conc_window = abundances[n - 500 : n, vol_idx] / volumes[n - 500 : n, None]
            if np.max(np.std(conc_window, axis=0)) < threshold:
                n_converged_checks += 1
                if n_converged_checks == 10:
                    return abundances[: n + 2], times[: n + 2], volumes[: n + 2]
            else:
                n_converged_checks = 0

    return abundances, times, volumes


# =============================================================================
# DETERMINISTIC SIMULATION
# =============================================================================
def deterministicProtocell(
    abundances_init,
    k_types,
    k,
    c,
    V_init,
    c_reactants,
    t_end,
    n_points=10000,
    rtol=1e-8,
    atol=1e-12,
    t_eval=None,
    return_log_volume=False,
):
    """
    Deterministic (mean-field ODE) counterpart of gillespieProtocell,
    integrated with LSODA from t = 0 to t_end.

    Same propensities as calculate_a in the large-number limit
    (type '2': N (N - 1) -> N^2), food at constant concentration and
    V = sum(N_vol) / rho. The state integrated is (concentrations x of the
    volume species, ln V), which neither overflows under exponential growth
    nor underflows when the cell shrinks:

        dN/dt   = c^T a(N, V)
        dlnV/dt = sum(dN_vol/dt) / sum(N_vol)
        dx/dt   = (dN/dt) / V - x dlnV/dt

    Returns
    -------
    concentrations : (n_times, n_species) array, N / V
    times : evenly spaced on [0, t_end] (n_points), or the given t_eval
    volumes : V, or ln V if return_log_volume (V over/underflows in long runs)
    """
    num_species = abundances_init.shape[1]

    non_vol_idx = get_non_volume_species_indices(k_types, c)
    vol_idx = np.setdiff1d(np.arange(num_species), non_vol_idx)

    conc_init = abundances_init[0] / V_init
    food_conc = conc_init[non_vol_idx]

    k_types, c, c_reactants = _drop_food_reactions(k_types, c, c_reactants)
    k = np.asarray(k, dtype=float)
    if c.shape[0] != len(k):
        raise ValueError(f"Expected {c.shape[0]} rate constants, got {len(k)}.")
    unknown = set(k_types) - {"1", "2", "3", "5"}
    if unknown:
        raise ValueError(f"Unknown reaction type(s) {sorted(unknown)}")

    # Reaction rate per unit volume, r = a / V, in concentrations x = N / V:
    #   type 1: k x    type 2: k x^2 / 2    type 3: k x1 x2    type 5: k x1 x2 x3 / V
    coef = k * np.where(k_types == "2", 0.5, 1.0)
    v_power = np.where(k_types == "5", 1.0, 0.0)  # Rate divided by V**v_power
    cT = c.T

    def rhs(t, y):
        x_vol = y[:-1]
        x = np.empty(num_species)
        x[vol_idx] = x_vol
        x[non_vol_idx] = food_conc
        # V**-v_power computed from ln V, so it does not under/overflow
        rates = coef * np.prod(x ** c_reactants, axis=1) * np.exp(-v_power * y[-1])
        dN_over_V = cT @ rates
        # Dividing by sum(x_vol) (rather than by the constant rho it equals)
        # conserves the total concentration exactly; otherwise numerical errors
        # in it grow like exp(|alpha| t) whenever the cell shrinks.
        dlnV = np.sum(dN_over_V[vol_idx]) / np.sum(x_vol)
        dx_vol = dN_over_V[vol_idx] - x_vol * dlnV
        return np.append(dx_vol, dlnV)

    y0 = np.append(conc_init[vol_idx], np.log(V_init))
    if t_eval is None:
        t_eval = np.linspace(0.0, t_end, n_points)

    sol = solve_ivp(rhs, (0.0, t_end), y0, method="LSODA", t_eval=t_eval, rtol=rtol, atol=atol)
    if not sol.success:
        print(f"Warning: ODE solver did not succeed: {sol.message}")

    times = sol.t
    volumes = sol.y[-1].copy() if return_log_volume else np.exp(sol.y[-1])
    concentrations = np.empty((len(times), num_species))
    concentrations[:, vol_idx] = sol.y[:-1].T
    concentrations[:, non_vol_idx] = food_conc
    return concentrations, times, volumes
