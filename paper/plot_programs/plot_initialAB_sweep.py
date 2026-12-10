"""
Figure of an initial catalyst [AB]_0 sweep made by drago/catalyst_sweep.py:

  top     growth rate alpha (mean +/- SD over replicates) and mean R^2 of the
          fit against [AB]_0;
  bottom  mean volume V(t) +/- SD over replicates for one in every traj_step
          [AB]_0 values, up to the time the shortest of those runs ends.

Reads data_archive/catalyst_sweep_summary<k2>.pkl and saves
figures/catalyst_concentration_sweep<k2>.png. The k2 values are set in __main__.
"""
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.common import DATA_DIR, FIG_DIR, load_pickle

COLOR_ALPHA = "#1f77b4"
COLOR_R2 = "#d62728"


def plot_catalyst_sweep(
    k2_label="1",  # As in the file name: '0.01', '1', '100.0'
    log_x_upper=False,
    log_y_lower=True,
    traj_step=3,  # Bottom panel: the first [AB]_0 and then one in every traj_step
    n_interp_points=400,
    font_scale=3,
):
    data = load_pickle(os.path.join(DATA_DIR, f"catalyst_sweep_summary{k2_label}.pkl"))
    conc_vals = data["catalyst_concentrations"]
    cat_name = str(data.get("catalyst_species_name", "AB")).upper()
    alpha_matrix = data["alpha_matrix"]  # (n_conditions, n_replicates)
    r2_matrix = data["r2_matrix"]
    trajectories = data["trajectories"]  # {condition index: [replicate dicts]}

    n_cond, n_rep = alpha_matrix.shape
    df_stats = pd.DataFrame({
        "Concentration": np.repeat(conc_vals, n_rep),
        "Alpha": alpha_matrix.ravel(),
        "R2": r2_matrix.ravel(),
    })

    sns.set_theme(style="ticks", context="paper", font_scale=font_scale)
    fig, (ax_top, ax_bot) = plt.subplots(
        nrows=2, ncols=1, figsize=(5.5, 7), dpi=300,
        gridspec_kw={"height_ratios": [1.15, 1.0]},
    )

    # =========================================================================
    # TOP: alpha (+/- SD) and mean R^2 against [AB]_0
    # =========================================================================
    ax_top_r2 = ax_top.twinx()
    sns.lineplot(data=df_stats, x="Concentration", y="Alpha", ax=ax_top, color=COLOR_ALPHA,
                 marker="o", markersize=7, linewidth=2.2, errorbar="sd", err_style="bars",
                 err_kws={"capsize": 4, "elinewidth": 1.5}, legend=False)
    sns.lineplot(data=df_stats, x="Concentration", y="R2", ax=ax_top_r2, color=COLOR_R2,
                 marker="s", markersize=6.5, linestyle="", errorbar=None, legend=False)

    if log_x_upper:
        ax_top.set_xscale("log")
    ax_top.set_xlim(conc_vals[0], conc_vals[-1])
    ax_top.margins(x=0.03)

    ax_top.set_xlabel(rf"Initial concentration $[{cat_name}]_0$", fontsize=15, labelpad=8)
    # Tighter label for k2 = 100, whose alpha tick labels are wider
    ax_top.set_ylabel(r"Growth rate $\alpha$", color=COLOR_ALPHA, fontsize=15,
                      labelpad=5 if k2_label == "100.0" else 10)
    ax_top_r2.set_ylabel(r"$R^2$ of fit", color=COLOR_R2, fontsize=15, labelpad=25, rotation=270)
    ax_top.tick_params(axis="y", colors=COLOR_ALPHA, labelsize=13)
    ax_top.tick_params(axis="x", labelsize=13)
    ax_top_r2.tick_params(axis="y", colors=COLOR_R2, labelsize=13)
    ax_top_r2.set_ylim(-0.05, 1.05)

    # =========================================================================
    # BOTTOM: mean volume +/- SD across replicates
    # =========================================================================
    cond_keys = sorted(trajectories.keys())
    selected = [cond_keys[0]] + cond_keys[1::traj_step]

    def replicates(c_idx):  # Older summaries stored a single dict per condition
        entry = trajectories[c_idx]
        return entry if isinstance(entry, list) else [entry]

    # Common time grid up to the end of the shortest selected run
    t_limit = min(tr["times"][-1] for c_idx in selected for tr in replicates(c_idx)
                  if len(tr["times"]) > 0)
    common_times = np.linspace(0.0, t_limit, n_interp_points)

    frames = []
    v_min, v_max = np.inf, -np.inf
    for c_idx in selected:
        reps = [tr for tr in replicates(c_idx) if len(tr["times"]) > 0]
        if not reps:
            continue
        label = f"${reps[0]['c_val']:g}$"
        for rep_idx, tr in enumerate(reps):
            v_interp = np.interp(common_times, tr["times"], tr["volumes"])
            v_min, v_max = min(v_min, v_interp.min()), max(v_max, v_interp.max())
            frames.append(pd.DataFrame({"Time": common_times, "Volume": v_interp,
                                        "Condition": label, "Replicate": rep_idx}))
    df_traj = pd.concat(frames, ignore_index=True)

    sns.lineplot(data=df_traj, x="Time", y="Volume", hue="Condition",
                 palette=sns.color_palette("turbo", n_colors=len(selected)),
                 ax=ax_bot, linewidth=1.0, errorbar="sd", alpha=0.9)

    if log_y_lower:
        ax_bot.set_yscale("log")
    ax_bot.set_xlim(0.0, t_limit)
    ax_bot.set_ylim(v_min, v_max)
    ax_bot.margins(x=0, y=0)
    ax_bot.set_xlabel("Time", fontsize=15, labelpad=8)
    ax_bot.set_ylabel("Volume", fontsize=15, labelpad=10)
    ax_bot.tick_params(axis="both", which="both", labelsize=13)
    ax_bot.legend(title=rf"$[{cat_name}]_0$", title_fontsize=13, fontsize=12,
                  bbox_to_anchor=(1, 1.2), loc="upper left", frameon=False)

    plt.tight_layout(h_pad=0.5)

    os.makedirs(FIG_DIR, exist_ok=True)
    png_path = os.path.join(FIG_DIR, f"catalyst_concentration_sweep{k2_label}.png")
    plt.savefig(png_path, bbox_inches="tight", dpi=300)
    plt.close(fig)
    print(f"Saved figure to:\n - {png_path}")


if __name__ == "__main__":
    for k2_label in ("0.01", "1", "100.0"):
        plot_catalyst_sweep(k2_label=k2_label, log_x_upper=False, log_y_lower=True,
                            traj_step=3, font_scale=7)
