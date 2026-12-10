"""
Growth-rate heatmap (k1 on X, k3 on Y) from the deterministic (ODE) model.

Deterministic counterpart of panel 1 of alpha_subplots.py, with the same
system as the stochastic sweep drago/k_sweep_2d.py (reactions_autocat.txt,
V_init = 1000, [AB]_0 = ab0, all other k = 1).

For each grid point the ODE is integrated on a log-spaced time grid until
the concentrations reach their steady state (at most up to t_max), and two
quantities are stored:

  alpha    asymptotic growth rate, the slope of ln V over the last decade of
           time (the concentrations have reached their steady state there).
  N_relax  number of volume molecules (rho * V) when the concentrations first
           come within 1 % of their steady state, i.e. at the end of the
           initial transient. A deterministic run never goes extinct, but if
           N_relax is only a few molecules a stochastic cell will usually die
           during the transient. It is stored in the cache, not plotted.

Results are cached in data_archive/alpha_det_sweep_k0_k2<tag>.pkl, so
re-plotting does not recompute; the figure is saved as
figures/alpha_heatmap_det_sweep_k0_k2<tag>.png.

Example
-------
  python plot_programs/alpha_heatmap_det.py --npoints 101 --ab0 1 --vinit 500 --tag 2
"""
import argparse
import multiprocessing as mp
import os
import sys
from functools import partial

import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns

current_dir = os.path.dirname(os.path.abspath(__file__))
for path in (os.path.dirname(current_dir), current_dir):
    if path not in sys.path:
        sys.path.insert(0, path)

from src.common import AB_INDEX, DATA_DIR, FIG_DIR, atomic_pickle_dump, load_pickle, load_system
from src.gilles import deterministicProtocell
# Same colours, axes and colorbar as the stochastic heatmap
from alpha_subplots import ZERO_COLOR, alpha_rgba, draw_split_colorbar, heatmap_axes


# =============================================================================
# COMPUTATION
# =============================================================================
def analyse_run(t, conc, log_v, vol_idx, relax_tol):
    """alpha, N_relax, t_relax and convergence of one ODE solution (None if invalid)."""
    x_vol = conc[:, vol_idx]
    rho = x_vol[0].sum()  # Volume molecules per unit volume (constant)
    # The model conserves the total concentration of volume species; if the
    # numerical solution does not, it is discarded
    if np.max(np.abs(x_vol.sum(axis=1) - rho)) > 1e-6 * rho:
        return None

    # Asymptotic alpha: slope of ln V over the last decade of time
    i0 = int(np.searchsorted(t, t[-1] / 10))
    alpha = (log_v[-1] - log_v[i0]) / (t[-1] - t[i0])

    # Converged if the concentrations no longer move over that decade
    scale = np.linalg.norm(x_vol[-1])
    converged = bool(np.linalg.norm(x_vol[-1] - x_vol[i0]) <= 1e-6 * scale)

    # End of the transient: from here on the concentrations stay within
    # relax_tol of their final (steady-state) values
    dev = np.linalg.norm(x_vol - x_vol[-1], axis=1) / scale
    outside = np.flatnonzero(dev >= relax_tol)
    i_relax = outside[-1] + 1 if outside.size else 0
    n_relax = rho * np.exp(log_v[i_relax])
    return float(alpha), float(n_relax), float(t[i_relax]), converged


def run_point(task, system, t_max, points_per_decade, relax_tol, k_y_idx, k_x_idx):
    """
    One grid point; returns (row, col, alpha, N_relax, t_relax, converged).

    The run is integrated up to t_end = 10^3 and, while the concentrations
    have not reached their steady state, again up to 10x longer, until
    t_max, so fast cells are not integrated far past convergence.
    """
    row, col, k_y, k_x = task
    k = [1.0] * 8
    k[k_y_idx] = k_y
    k[k_x_idx] = k_x

    result = None
    for t_end in 10.0 ** np.arange(3, np.ceil(np.log10(t_max)) + 1):
        n_t = int(points_per_decade * (np.log10(t_end) + 3)) + 1
        t_eval = np.concatenate([[0.0], np.logspace(-3, np.log10(t_end), n_t)])
        conc, t, log_v = deterministicProtocell(
            abundances_init=system['abundances_init'],
            k_types=system['k_types'],
            k=k,
            c=system['c'],
            V_init=system['V_init'],
            c_reactants=system['c_reactants'],
            t_end=t_end,
            t_eval=t_eval,
            return_log_volume=True,
        )
        if len(t) < len(t_eval):
            break  # Solver failed; keep the last good (shorter) run
        attempt = analyse_run(t, conc, log_v, system['vol_idx'], relax_tol)
        if attempt is None:
            break
        result = attempt
        if result[3]:  # Converged
            break

    if result is None:
        return row, col, np.nan, np.nan, np.nan, False
    return (row, col) + result


def compute_grid(
    k_exps, V_init=1000.0, ab0=10.0, t_max=1e8, points_per_decade=100, relax_tol=0.01,
    k_y_idx=0, k_x_idx=2, processes=None,
):
    """Grids indexed [k_y, k_x] (default [k1, k3]), as the stochastic sweep."""
    system = load_system(V_init=V_init, initial_conc={AB_INDEX: ab0})  # As drago/k_sweep_2d.py
    k_vals = 10.0 ** np.asarray(k_exps, dtype=float)
    tasks = [(r, c, ky, kx) for r, ky in enumerate(k_vals) for c, kx in enumerate(k_vals)]

    shape = (len(k_vals), len(k_vals))
    out = {name: np.full(shape, np.nan) for name in ('alpha', 'n_relax', 't_relax')}
    out['converged'] = np.zeros(shape, dtype=bool)

    worker = partial(run_point, system=system, t_max=t_max,
                     points_per_decade=points_per_decade, relax_tol=relax_tol,
                     k_y_idx=k_y_idx, k_x_idx=k_x_idx)
    processes = processes or max(1, mp.cpu_count() - 1)
    with mp.Pool(processes) as pool:
        for i, (r, c, alpha, n_relax, t_relax, conv) in enumerate(
            pool.imap_unordered(worker, tasks, chunksize=8), 1
        ):
            out['alpha'][r, c] = alpha
            out['n_relax'][r, c] = n_relax
            out['t_relax'][r, c] = t_relax
            out['converged'][r, c] = conv
            if i % 200 == 0 or i == len(tasks):
                print(f'  {i}/{len(tasks)} ODE runs done', flush=True)

    out.update(k_vals=k_vals, V_init=V_init, ab0=ab0, t_max=t_max,
               relax_tol=relax_tol, k_y_idx=k_y_idx, k_x_idx=k_x_idx)
    return out


def load_or_compute(cache_path, force=False, **kwargs):
    """Reuses the cache only if it was made with the same parameters."""
    if os.path.exists(cache_path) and not force:
        data = load_pickle(cache_path)
        same = np.allclose(np.log10(data['k_vals']), kwargs['k_exps']) and all(
            np.isclose(data[key], kwargs[key])
            for key in ('V_init', 'ab0', 't_max', 'relax_tol')
        )
        if same:
            print(f'Loaded cached deterministic grid: {cache_path}')
            return data
        print('Cached grid was made with other parameters; recomputing.')

    print(f'Running {len(kwargs["k_exps"]) ** 2} ODE runs...')
    data = compute_grid(**kwargs)
    atomic_pickle_dump(data, cache_path)
    print(f'Saved deterministic grid: {cache_path}')
    return data


# =============================================================================
# FIGURE
# =============================================================================
def plot_det_heatmap(
    data,
    out_png,
    linthresh=1e-9,  # |alpha| below this is drawn as zero
    k3_marks=None,  # log10(k1) values to mark with 'x' along k3 = 1
    font_scale=5,
    base_fontsize=18,
):
    # Stored as [k1, k3]; image rows = k3 (Y), columns = k1 (X)
    alpha_grid = data['alpha'].T
    exponents = np.log10(data['k_vals'])
    n_points = len(exponents)

    if not np.all(data['converged']):
        print(f'WARNING: {np.sum(~data["converged"])} grid points did not reach a '
              f'steady state by t = {data["t_max"]:g}; their alpha is approximate.')

    sns.set_theme(style='ticks', context='paper', font_scale=font_scale)
    fs_tick, fs_label = base_fontsize, base_fontsize + 3
    fig, ax = plt.subplots(figsize=(6.2, 4.6), dpi=300)

    rgba, scales = alpha_rgba(alpha_grid, 'symlog', linthresh)  # Grey: failed runs
    ax.imshow(rgba, origin='lower', extent=(0, n_points, 0, n_points),
              interpolation='nearest', aspect='equal')

    if k3_marks:
        k3_row = int(np.argmin(np.abs(exponents)))
        cols = [int(np.argmin(np.abs(exponents - e))) for e in k3_marks]
        ax.scatter([c + 0.5 for c in cols], [k3_row + 0.5] * len(cols), marker='x', s=55,
                   color='white', linewidths=2.0, zorder=5,
                   path_effects=[pe.withStroke(linewidth=3.5, foreground='black')])

    heatmap_axes(ax, exponents, fs_tick, fs_label)
    ax.set_title('Deterministic model', fontsize=fs_tick + 1)
    draw_split_colorbar(
        ax, [1.04, 0.0, 0.05, 1.0], scales['pos_cmap'], scales['pos_norm'],
        scales['neg_cmap'], scales['neg_norm'], ZERO_COLOR,
        has_negative=scales['has_negative'],
        label=r'Growth rate $\alpha$', tick_size=fs_tick, label_size=fs_label,
    )

    os.makedirs(os.path.dirname(out_png), exist_ok=True)
    fig.savefig(out_png, bbox_inches='tight', dpi=300)
    print(f'Saved deterministic heatmap to:\n - {out_png}')
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description='Deterministic alpha heatmap (k1 vs k3)')
    parser.add_argument('--npoints', type=int, default=101, help='Grid points per axis')
    parser.add_argument('--kmin', type=float, default=-5, help='log10 of the smallest k')
    parser.add_argument('--kmax', type=float, default=5, help='log10 of the largest k')
    parser.add_argument('--ab0', type=float, default=1.0, help='Initial [AB]_0 concentration')
    parser.add_argument('--vinit', type=float, default=500.0, help='Initial volume')
    parser.add_argument('--tmax', type=float, default=1e10, help='Integration time')
    parser.add_argument('--force', action='store_true', help='Recompute even if cached')
    parser.add_argument('--tag', type=str, default='2', help='Suffix of the cache and figure names')
    args = parser.parse_args()

    k_exps = np.linspace(args.kmin, args.kmax, args.npoints)
    cache = os.path.join(DATA_DIR, f'alpha_det_sweep_k0_k2{args.tag}.pkl')
    data = load_or_compute(
        cache, force=args.force, k_exps=k_exps, V_init=args.vinit, ab0=args.ab0,
        t_max=args.tmax,
        relax_tol=0.01,
    )
    plot_det_heatmap(
        data,
        out_png=os.path.join(FIG_DIR, f'alpha_heatmap_det_sweep_k0_k2{args.tag}.png'),
        k3_marks=(5, 3, 1, 0, -1, -2, -3, -5),
    )


if __name__ == '__main__':
    mp.freeze_support()
    main()
