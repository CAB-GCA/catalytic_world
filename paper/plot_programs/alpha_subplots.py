"""
Three-panel figure of a k1-k3 sweep made by drago/k_sweep_2d.py:

  1. heatmap of the growth rate alpha (k1 on X, k3 on Y), on a symlog or log
     colour scale with a separate square for alpha = 0;
  2. alpha and R^2 along the k3 = 1 row;
  3. volume trajectories at k3 = 1 for a few k1 values (log volume, linear time).

Reads data_archive/*_sweep_k0_k2<trynum>.pkl; saves
figures/k_sweep_composite_column_sweep_k0_k2<trynum>[_log][_median].png.
The settings are in the __main__ block at the end.
"""
import os
import sys
import warnings

import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.cm import ScalarMappable
from matplotlib.colors import ListedColormap, LogNorm, to_rgba
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, NullLocator

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.common import DATA_DIR, FIG_DIR, load_pickle

ZERO_COLOR = 'black'     # Cells with |alpha| < linthresh (and alpha <= 0 in 'log')
NO_DATA_COLOR = '0.75'   # Cells without any run


# =============================================================================
# SMALL HELPERS
# =============================================================================
def decade_ticks(low: float, high: float, step: int = 3) -> np.ndarray:
    """Powers of ten in [low, high] whose exponent is a multiple of step."""
    first, last = int(np.ceil(np.log10(low))), int(np.floor(np.log10(high)))
    exps = [e for e in range(first, last + 1) if e % step == 0]
    if not exps and last >= first:
        exps = [last]
    return 10.0 ** np.array(exps, dtype=float)


def power_label(value: float, sign: str = '') -> str:
    return f'${sign}10^{{{int(round(np.log10(value)))}}}$'


def draw_split_colorbar(
    ax, rect, pos_cmap, pos_norm, neg_cmap, neg_norm, zero_color,
    has_negative, label, tick_size, label_size, min_ticks=5, label_offset=0.47,
    zero_label='$0$',
):
    """
    Stacked colorbar in an inset of ax: positive log scale on top, a separate
    square for zero in the middle and, if has_negative, the negative log scale
    below it (magnitude growing downwards).
    """
    x, y, width, height = rect
    zero_h, gap = 0.06 * height, 0.012 * height
    n_gaps = 2 if has_negative else 1
    free_h = height - zero_h - n_gaps * gap

    pos_decades = np.log10(pos_norm.vmax / pos_norm.vmin)
    neg_decades = np.log10(neg_norm.vmax / neg_norm.vmin) if has_negative else 0.0
    neg_h = (
        free_h * max(neg_decades / (pos_decades + neg_decades), 0.2)
        if has_negative else 0.0
    )
    pos_h = free_h - neg_h

    y_zero = y + neg_h + (gap if has_negative else 0.0)
    y_pos = y_zero + zero_h + gap

    # Widest decade spacing that still labels at least min_ticks values (zero not
    # counted). Ticks start one decade above linthresh to stay clear of the 0 label.
    norms = [pos_norm, neg_norm] if has_negative else [pos_norm]
    tick_step = next(
        (
            step for step in (3, 2)
            if sum(len(decade_ticks(n.vmin * 10, n.vmax, step)) for n in norms) >= min_ticks
        ),
        1,
    )

    def add_segment(y0, seg_h, cmap, norm, sign):
        seg_ax = ax.inset_axes([x, y0, width, seg_h])
        cb = ax.figure.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=seg_ax)
        ticks = decade_ticks(norm.vmin * 10, norm.vmax, tick_step)
        cb.set_ticks(ticks, labels=[power_label(v, sign) for v in ticks])
        cb.minorticks_off()
        cb.ax.tick_params(labelsize=tick_size)
        cb.outline.set_linewidth(0.8)
        return cb

    add_segment(y_pos, pos_h, pos_cmap, pos_norm, '')

    zero_ax = ax.inset_axes([x, y_zero, width, zero_h])
    zero_ax.set_facecolor(zero_color)
    zero_ax.set_xticks([])
    zero_ax.set_ylim(0, 1)
    zero_ax.yaxis.tick_right()
    zero_ax.set_yticks([0.5], labels=[zero_label])
    zero_ax.tick_params(axis='y', labelsize=tick_size)
    for spine in zero_ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(0.8)

    if has_negative:
        neg_cb = add_segment(y, neg_h, neg_cmap, neg_norm, '-')
        neg_cb.ax.invert_yaxis()  # Magnitude grows away from the zero square

    ax.text(
        x + width + label_offset, y + height / 2, label, rotation=270,
        ha='center', va='center', fontsize=label_size, transform=ax.transAxes,
    )


# =============================================================================
# DATA LOADING
# =============================================================================
def load_k_exponents(sim_prefix: str, n_points: int) -> np.ndarray:
    """log10 of the swept k values, from k_vals_{prefix}.pkl (old sweeps: 10^-5 to 10^7)."""
    k_path = os.path.join(DATA_DIR, f'k_vals_{sim_prefix}.pkl')
    if os.path.exists(k_path):
        k_saved = np.asarray(load_pickle(k_path), dtype=float)
        if len(k_saved) == n_points:
            return np.log10(k_saved)
    print(f'WARNING: k grid of {sim_prefix} not found; assuming 10^-5 to 10^7.')
    return np.linspace(-5, 7, n_points)


def load_replicates(sim_prefix: str, grid_shape: tuple):
    """
    alpha and R^2 of every replicate, from the checkpoint of drago/k_sweep_2d.py
    (keys (row, col, rep) -> (alpha, r2)). Two arrays of shape
    grid_shape + (n_reps,), NaN where a run is missing; None if not found.
    """
    names = sorted(
        f for f in os.listdir(DATA_DIR)
        if f.startswith(f'prueba_{sim_prefix}_') or f == f'prueba_{sim_prefix}.pkl'
    )
    for name in names:
        entries = [
            (key, val) for key, val in load_pickle(os.path.join(DATA_DIR, name)).items()
            if isinstance(key, tuple) and len(key) == 3
            and isinstance(val, tuple) and len(val) == 2
        ]
        if not entries:
            continue
        n_reps = max(key[2] for key, _ in entries) + 1
        alpha = np.full(tuple(grid_shape) + (n_reps,), np.nan)
        r2 = np.full_like(alpha, np.nan)
        for (r, c, rep), (a, q) in entries:
            if r < grid_shape[0] and c < grid_shape[1]:
                alpha[r, c, rep], r2[r, c, rep] = a, q
        print(f'Loaded per-replicate alpha and R^2 from: {name} ({n_reps} replicates)')
        return alpha, r2
    return None


def load_grids(sim_prefix: str, alpha_stat: str):
    """
    alpha and R^2 grids as [k3, k1] (image rows = k3). 'mean' uses the stored
    grids; 'median' the median over the replicates of the checkpoint.
    """
    alpha_raw = load_pickle(os.path.join(DATA_DIR, f'alpha_{sim_prefix}.pkl'))
    r2_path = os.path.join(DATA_DIR, f'r2_{sim_prefix}.pkl')
    r2_raw = load_pickle(r2_path) if os.path.exists(r2_path) else np.full_like(alpha_raw, np.nan)

    if alpha_stat == 'median':
        reps = load_replicates(sim_prefix, alpha_raw.shape)
        if reps is None:
            print(f"WARNING: no per-replicate checkpoint for {sim_prefix}; using the mean.")
            alpha_stat = 'mean'
        else:
            with warnings.catch_warnings():  # Cells without runs give NaN
                warnings.simplefilter('ignore', RuntimeWarning)
                alpha_raw = np.nanmedian(reps[0], axis=-1)
                r2_raw = np.nanmedian(reps[1], axis=-1)
    elif alpha_stat != 'mean':
        raise ValueError(f"alpha_stat must be 'mean' or 'median', not {alpha_stat!r}")

    # Sweeps are stored as [k1, k3]; the heatmap needs rows = k3
    return np.asarray(alpha_raw).T, np.asarray(r2_raw).T, alpha_stat


def load_k3_trajectories(sim_prefix: str, k_vals: np.ndarray) -> dict:
    """Trajectories saved at k3 = 1, grouped by k1 grid index."""
    trajs = {c: [] for c in range(len(k_vals))}
    path = os.path.join(DATA_DIR, f'k3_trajectories_{sim_prefix}.pkl')
    if not os.path.exists(path):
        print(f'WARNING: no k3 = 1 trajectories ({path}).')
        return trajs
    for tr in load_pickle(path).values():
        if (isinstance(tr, dict) and np.isclose(tr.get('k_x_val', np.nan), 1.0)
                and len(tr['times']) > 5):
            trajs[int(np.argmin(np.abs(k_vals - tr['k_y_val'])))].append(tr)
    return trajs


# =============================================================================
# PANELS
# =============================================================================
def alpha_rgba(alpha_grid, scale_type, linthresh):
    """
    RGBA image of alpha and the colour scales for its colorbar.
      symlog: log scale for alpha > 0 and for alpha < 0, |alpha| < linthresh black.
      log:    log scale for alpha > 0 only; alpha < linthresh (zero and every
              negative value) black.
    """
    base_cmap = plt.get_cmap('icefire')
    pos_cmap = ListedColormap(base_cmap(np.linspace(0.5, 1.0, 256)))
    neg_cmap = ListedColormap(base_cmap(np.linspace(0.5, 0.0, 256)))
    max_val, min_val = np.nanmax(alpha_grid), np.nanmin(alpha_grid)
    pos_norm = LogNorm(vmin=linthresh, vmax=max(max_val, linthresh * 10))
    neg_norm = LogNorm(vmin=linthresh, vmax=max(-min_val, linthresh * 10))

    pos_cells = alpha_grid >= linthresh
    if scale_type == 'symlog':
        neg_cells = alpha_grid <= -linthresh
    elif scale_type == 'log':
        neg_cells = np.zeros_like(pos_cells)
    else:
        raise ValueError(f"scale_type must be 'symlog' or 'log', not {scale_type!r}")

    rgba = np.zeros(alpha_grid.shape + (4,))
    rgba[pos_cells] = pos_cmap(pos_norm(alpha_grid[pos_cells]))
    rgba[neg_cells] = neg_cmap(neg_norm(-alpha_grid[neg_cells]))
    rgba[np.isfinite(alpha_grid) & ~pos_cells & ~neg_cells] = to_rgba(ZERO_COLOR)
    rgba[~np.isfinite(alpha_grid)] = to_rgba(NO_DATA_COLOR)
    scales = dict(pos_cmap=pos_cmap, pos_norm=pos_norm, neg_cmap=neg_cmap,
                  neg_norm=neg_norm, has_negative=bool(np.any(neg_cells)))
    return rgba, scales


def heatmap_axes(ax, exponents, fs_tick, fs_label):
    """Decade ticks (at most three labelled), axis labels and spines of a k1-k3 map."""
    n_points = len(exponents)
    decades = np.arange(int(np.ceil(exponents[0] - 1e-9)), int(np.floor(exponents[-1] + 1e-9)) + 1)
    minor = np.interp(decades, exponents, np.arange(n_points)) + 0.5
    labelled = decades[:: max(1, int(np.ceil((len(decades) - 1) / 2)))]
    major = np.interp(labelled, exponents, np.arange(n_points)) + 0.5
    labels = [f'$10^{{{e}}}$' for e in labelled]

    ax.set_xlim(0, n_points)
    ax.set_ylim(0, n_points)
    ax.set_xticks(major, labels=labels, fontsize=fs_tick)
    ax.set_yticks(major, labels=labels, fontsize=fs_tick)
    ax.set_xticks(minor, minor=True)
    ax.set_yticks(minor, minor=True)
    ax.set_xlabel(r'$k_1$', fontsize=fs_label, labelpad=5)
    ax.set_ylabel(r'$k_3$', fontsize=fs_label, labelpad=5)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(0.8)
    return labelled


def draw_alpha_heatmap(ax, alpha_grid, exponents, scale_type, linthresh,
                       marked_cols, k3_row, fs_tick, fs_label):
    n_points = len(exponents)
    rgba, scales = alpha_rgba(alpha_grid, scale_type, linthresh)
    ax.imshow(rgba, origin='lower', extent=(0, n_points, 0, n_points),
              interpolation='nearest', aspect='equal')

    # 'x' on the k3 = 1 conditions shown in panel 3
    if marked_cols:
        ax.scatter(
            [c + 0.5 for c in marked_cols], [k3_row + 0.5] * len(marked_cols),
            marker='x', s=55, color='white', linewidths=2.0, zorder=5,
            path_effects=[pe.withStroke(linewidth=3.5, foreground='black')],
        )

    labelled = heatmap_axes(ax, exponents, fs_tick, fs_label)
    draw_split_colorbar(
        ax, [1.04, 0.0, 0.05, 1.0], scales['pos_cmap'], scales['pos_norm'],
        scales['neg_cmap'], scales['neg_norm'], ZERO_COLOR,
        has_negative=scales['has_negative'],
        label=r'Growth rate $\alpha$', tick_size=fs_tick, label_size=fs_label,
        zero_label='$0$' if scale_type == 'symlog' else r'$\leq 0$',
    )
    return labelled


def draw_k3_slice(ax, k_vals, alpha_slice, r2_slice, decade_exps, fs_tick, fs_label):
    """alpha (left axis) and R^2 (right axis) along k3 = 1."""
    color_alpha, color_r2 = '#1f77b4', '#d62728'
    ax_r2 = ax.twinx()
    ax.plot(k_vals, alpha_slice, marker='o', markersize=5, linewidth=2.0,
            color=color_alpha, zorder=3)
    ax_r2.plot(k_vals, r2_slice, marker='s', markersize=4.5, linestyle='', color=color_r2)

    ax.set_xscale('log')
    ax.set_xlim(k_vals[0], k_vals[-1])
    ax.margins(x=0.02)
    ticks = 10.0 ** decade_exps.astype(float)
    ax.set_xticks(ticks, labels=[power_label(v) for v in ticks])
    ax.set_xlabel(r'$k_1$ ($k_3 = 1$)', fontsize=fs_label, labelpad=5)
    ax.set_ylabel(r'Growth rate $\alpha$', color=color_alpha, fontsize=fs_label, labelpad=5)
    ax_r2.set_ylabel(r'$R^2$', color=color_r2, fontsize=fs_label, labelpad=26, rotation=270)
    ax.tick_params(axis='y', which='both', colors=color_alpha, labelsize=fs_tick)
    ax.tick_params(axis='x', which='both', labelsize=fs_tick)
    ax_r2.tick_params(axis='y', which='both', colors=color_r2, labelsize=fs_tick)
    ax_r2.set_ylim(-0.05, 1.05)


def draw_trajectories(ax, cols, k_vals, trajs_k3, n_interp_points, show_fit,
                      fit_tail_fraction, time_max, fs_tick, fs_label, fs_legend):
    """
    Mean log V (+/- 1 s.d.) of the replicates of each k1 at k3 = 1, on a linear
    time axis from 0 to time_max:
      'auto'       growing conditions (median V_end > V_0) usually stop early, at
                   the iteration limit. The volume axis ends where the lowest of
                   their curves ends, and the time axis where the first run of
                   any other (non-growing) condition ends;
      'first_end'  the end of the first run to finish among all the replicates;
      a number     that time;
      None         the longest run.
    """
    # Replicates of each condition and whether it grows
    reps_by_col, growing = {}, {}
    for col in cols:
        reps = [
            (np.asarray(tr['times'], dtype=float), np.asarray(tr['volumes'], dtype=float))
            for tr in trajs_k3[col]
        ]
        reps = [(t, v) for t, v in reps if len(t) >= 5 and t[-1] > 0]
        if reps:
            reps_by_col[col] = reps
            growing[col] = np.median(
                [np.log(max(v[-1], 1e-300) / v[0]) for _, v in reps]
            ) > 0

    auto_axes = time_max == 'auto'
    all_ends = [t[-1] for reps in reps_by_col.values() for t, _ in reps]
    if time_max == 'first_end':
        time_max = min(all_ends) if all_ends else None
    elif auto_axes:
        other_ends = [t[-1] for col, reps in reps_by_col.items() if not growing[col]
                      for t, _ in reps]
        time_max = min(other_ends) if other_ends else (max(all_ends) if all_ends else None)

    conditions = []  # (col, label, times, mean log V, sd log V, fit line or None)
    t_hi_all = 0.0
    for col, reps in reps_by_col.items():
        t_end = max(t[-1] for t, _ in reps)
        if time_max is not None:
            t_end = min(t_end, time_max)
        t_grid = np.linspace(0.0, t_end, n_interp_points)

        log_v = np.full((len(reps), n_interp_points), np.nan)
        for i, (t_arr, v_arr) in enumerate(reps):
            inside = t_grid <= t_arr[-1]
            # V is piecewise constant between Gillespie events
            idx = np.searchsorted(t_arr, t_grid[inside], side='right') - 1
            v_vals = v_arr[np.clip(idx, 0, None)]
            log_v[i, inside] = np.where(v_vals > 0, np.log(np.maximum(v_vals, 1e-300)), np.nan)

        # Only where at least half the replicates are still running
        enough = np.sum(np.isfinite(log_v), axis=0) >= max(1, len(reps) // 2)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            mean_lv = np.where(enough, np.nanmean(log_v, axis=0), np.nan)
            sd_lv = np.where(enough, np.nanstd(log_v, axis=0), np.nan)

        fit_line = None
        if show_fit:
            # Same rule as the sweep (src.common.fit_growth_rate): fit log V at uniform times over
            # the last fit_tail_fraction of each replicate's run, then average
            alphas, intercepts = [], []
            for t_arr, v_arr in reps:
                t0 = t_arr[0] + (1 - fit_tail_fraction) * (t_arr[-1] - t_arr[0])
                ts = np.linspace(t0, t_arr[-1], 1000)
                vs = v_arr[np.searchsorted(t_arr, ts, side='right') - 1]
                ok = vs > 0
                if ok.sum() >= 2:
                    a, b = np.polyfit(ts[ok], np.log(vs[ok]), 1)
                    alphas.append(a)
                    intercepts.append(b)
            if alphas:
                t_fit_end = min(np.median([t[-1] for t, _ in reps]), t_end)
                t_fit = np.linspace((1 - fit_tail_fraction) * t_fit_end, t_fit_end, 100)
                fit_line = (t_fit, np.exp(np.mean(intercepts) + np.mean(alphas) * t_fit))

        label = f'$10^{{{round(float(np.log10(k_vals[col])), 2) + 0.0:g}}}$'
        conditions.append((col, label, t_grid, mean_lv, sd_lv, fit_line))
        t_hi_all = max(t_hi_all, t_end)

    if not conditions:
        ax.text(0.5, 0.5, 'No $k_3=1$ trajectory data', ha='center', va='center',
                fontsize=fs_legend, color='gray', transform=ax.transAxes)
        return

    palette = sns.color_palette('turbo', n_colors=len(conditions))
    v_lo, v_hi = np.inf, -np.inf
    growing_ends = []  # Volume at the end of each growing curve
    for color, (col, label, t_grid, mean_lv, sd_lv, fit_line) in zip(palette, conditions):
        ax.plot(t_grid, np.exp(mean_lv), color=color, linewidth=1.6, label=label, zorder=3)
        ax.fill_between(t_grid, np.exp(mean_lv - sd_lv), np.exp(mean_lv + sd_lv),
                        color=color, alpha=0.2, linewidth=0, zorder=2)
        if fit_line is not None:
            ax.plot(*fit_line, color='black', linestyle='--', linewidth=1.0, zorder=4)
        finite = np.isfinite(mean_lv)
        if np.any(finite):
            v_lo = min(v_lo, np.exp(np.min(mean_lv[finite])))
            v_hi = max(v_hi, np.exp(np.max(mean_lv[finite])))
            if growing[col]:
                growing_ends.append(np.exp(mean_lv[finite][-1]))

    ax.set_yscale('log')
    if auto_axes and growing_ends:
        # Faster-growing curves leave through the top of the panel
        v_hi = min(growing_ends)
        ax.set_ylim(top=v_hi)
    ax.set_xlim(0, time_max if time_max is not None else t_hi_all)
    ax.margins(y=0)
    if auto_axes and growing_ends:
        ax.set_ylim(top=v_hi)  # margins() reset the limits
    ax.xaxis.set_major_locator(MaxNLocator(nbins=3))
    ax.ticklabel_format(axis='x', style='sci', scilimits=(-3, 3), useMathText=True)
    ax.xaxis.get_offset_text().set_fontsize(fs_tick)
    if 0 < v_lo < v_hi:
        # Labels only at the powers of ten inside the plotted range
        ticks = 10.0 ** np.arange(int(np.ceil(np.log10(v_lo * 0.95))), int(np.ceil(np.log10(v_hi))))
        ax.set_yticks(ticks, labels=[power_label(v) for v in ticks])
        ax.yaxis.set_minor_locator(NullLocator())
    ax.set_xlabel('Time', fontsize=fs_label, labelpad=5)
    ax.set_ylabel('Volume', fontsize=fs_label, labelpad=5)
    ax.tick_params(axis='both', which='both', labelsize=fs_tick)

    # Largest k1 first, matching the vertical order of the curves
    handles, labels = ax.get_legend_handles_labels()
    handles, labels = handles[::-1], labels[::-1]
    if show_fit:
        handles.append(Line2D([0], [0], color='black', linestyle='--', linewidth=1.0))
        labels.append('fit')
    ax.legend(handles=handles, labels=labels, title=r'$k_1$', title_fontsize=fs_legend,
              fontsize=fs_legend, bbox_to_anchor=(1.02, 0.5), loc='center left',
              frameon=False, labelspacing=0.18, borderaxespad=0.0, handlelength=1.2)


# =============================================================================
# FIGURE
# =============================================================================
def plot_k_sweep_composite(
    trynum: str = '',
    scale_type: str = 'symlog',  # 'symlog' (alpha > 0 and < 0) or 'log' (alpha > 0 only)
    linthresh: float = 1e-9,  # |alpha| below this is drawn as zero
    alpha_stat: str = 'median',  # Replicate summary: 'median' or 'mean'
    k_exp_range: tuple = (-5, 5),  # Plotted k1 and k3 range, as log10 exponents
    k1_traj_exponents: tuple = None,  # log10(k1) values shown in panel 3 (grid points)
    n_traj: int = 5,  # Equispaced k1 values in panel 3 if k1_traj_exponents is None
    show_fit: bool = False,  # Panel 3: dashed exponential fit
    fit_tail_fraction: float = 0.8,  # Fit window as in drago/k_sweep_2d.py
    time_max='auto',  # Panel 3 axes: 'auto', 'first_end', a time, or None (see draw_trajectories)
    n_interp_points: int = 400,  # Time points per trajectory in panel 3
    print_alpha_grid: bool = False,
    print_every: int = 1,  # Print every n-th row and column of the grid
    font_scale: float = 5,
    base_fontsize: float = 18,  # Tick labels; axis labels and legends scale from it
):
    sim_prefix = f'sweep_k0_k2{trynum}'
    alpha_grid, r2_grid, alpha_stat = load_grids(sim_prefix, alpha_stat)
    exponents = load_k_exponents(sim_prefix, alpha_grid.shape[0])
    k_vals = 10.0 ** exponents
    trajs_k3 = load_k3_trajectories(sim_prefix, k_vals)

    # Crop to the requested k range (trajectories re-indexed to the cropped grid)
    keep = np.flatnonzero(
        (exponents >= k_exp_range[0] - 1e-9) & (exponents <= k_exp_range[1] + 1e-9)
    )
    if keep.size == 0:
        raise ValueError(f'No grid points inside k_exp_range={k_exp_range}')
    alpha_grid = alpha_grid[np.ix_(keep, keep)]
    r2_grid = r2_grid[np.ix_(keep, keep)]
    trajs_k3 = {new: trajs_k3[old] for new, old in enumerate(keep)}
    exponents, k_vals = exponents[keep], k_vals[keep]
    n_points = keep.size
    k3_row = int(np.argmin(np.abs(exponents)))

    if print_alpha_grid:
        step = max(1, int(print_every))
        rows = np.arange(n_points - 1, -1, -step)  # Largest k3 on top, as in the map
        cols = np.arange(0, n_points, step)
        df = pd.DataFrame(alpha_grid[np.ix_(rows, cols)],
                          index=[f'{e:g}' for e in exponents[rows]],
                          columns=[f'{e:g}' for e in exponents[cols]])
        df.index.name = 'log10 k3 \\ log10 k1'
        with pd.option_context('display.width', 250, 'display.max_columns', None,
                               'display.max_rows', None, 'display.float_format', '{:.3g}'.format):
            print(f'\nAlpha grid ({alpha_stat}) of {sim_prefix} (every {step} point(s)):\n{df}\n')

    # k1 values of panel 3, marked with 'x' on the heatmap
    if k1_traj_exponents is not None:
        cols = []
        for target in k1_traj_exponents:
            col = int(np.argmin(np.abs(exponents - target)))
            if np.isclose(exponents[col], target):
                cols.append(col)
            else:
                print(f'WARNING: k1 = 1e{target:g} is not on the plotted grid; skipped.')
    else:
        cols = np.linspace(0, n_points - 1, n_traj).round().astype(int).tolist()
    cols = sorted(set(cols))
    traj_cols = [c for c in cols if trajs_k3[c]]
    if len(traj_cols) < len(cols):
        print('WARNING: no trajectories for k1 = '
              + ', '.join(f'1e{exponents[c]:.2f}' for c in sorted(set(cols) - set(traj_cols))))

    sns.set_theme(style='ticks', context='paper', font_scale=font_scale)
    fs_tick, fs_label, fs_legend = base_fontsize, base_fontsize + 3, base_fontsize - 2
    fig, (ax_hm, ax_mid, ax_bot) = plt.subplots(nrows=3, ncols=1, figsize=(6.2, 12.5), dpi=300)

    decade_exps = draw_alpha_heatmap(ax_hm, alpha_grid, exponents, scale_type, linthresh,
                                     traj_cols, k3_row, fs_tick, fs_label)
    draw_k3_slice(ax_mid, k_vals, alpha_grid[k3_row], r2_grid[k3_row], decade_exps,
                  fs_tick, fs_label)
    draw_trajectories(ax_bot, traj_cols, k_vals, trajs_k3, n_interp_points, show_fit,
                      fit_tail_fraction, time_max, fs_tick, fs_label, fs_legend)

    for ax in (ax_hm, ax_mid, ax_bot):
        ax.set_box_aspect(1)  # Identical square plotting areas
    plt.tight_layout(h_pad=0.8)

    tag = '' if scale_type == 'symlog' else f'_{scale_type}'
    tag += '' if alpha_stat == 'mean' else f'_{alpha_stat}'
    out_png = os.path.join(FIG_DIR, f'k_sweep_composite_column_{sim_prefix}{tag}.png')
    os.makedirs(FIG_DIR, exist_ok=True)
    plt.savefig(out_png, bbox_inches='tight', dpi=300)
    print(f'Saved figure to:\n - {out_png}\n')
    plt.show()


if __name__ == '__main__':
    plot_k_sweep_composite(
        trynum='highconc_lowvol',
        scale_type='symlog',  # 'symlog' or 'log'
        linthresh=1e-9,
        alpha_stat='median',
        k_exp_range=(-5, 5),
        k1_traj_exponents=(5, 1, 0, -1, -2, -5),
        show_fit=False,
        time_max='auto',  # 'auto', 'first_end', a time, or None (longest run)
        print_alpha_grid=True,
        print_every=5,
    )
