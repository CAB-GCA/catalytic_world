"""
Time evolution of a single run saved by simulations/runs_simulation.py:

  top     concentrations of the non-food species;
  bottom  volume (log scale) with the exponential fit over the last 80% of
          the run's time (same fit as stored with the run).

Reads data_archive/trajectory_<label>[_det].pkl and saves
figures/trajectory_<label>[_det].png. The runs to plot are set in __main__.
"""
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.common import DATA_DIR, FIG_DIR, fit_growth_rate, load_pickle, run_label

FIT_FRACTION = 0.8  # Fit over the last 80% of the run's time


def plot_simulation_trajectory(input_filename, downsample_factor=10, font_scale=1.8):
    """Two-panel figure (concentrations, volume with fit) of one saved run."""
    file_path = os.path.join(DATA_DIR, input_filename)
    if not os.path.exists(file_path):
        raise FileNotFoundError(f"Pickle file not found: {file_path}")
    data = load_pickle(file_path)

    times = data["times"][::downsample_factor]
    volumes = data["volumes"][::downsample_factor]
    concs = data["concentrations"][::downsample_factor]
    species = [str(sp) for sp in data["species"]]

    # Growth-rate fit on the full-resolution run
    alpha, v0_fit, r2 = fit_growth_rate(data["times"], data["volumes"],
                                        burn_in_fraction=1.0 - FIT_FRACTION)
    t_full = np.asarray(data["times"])
    fit_start = t_full[0] + (1.0 - FIT_FRACTION) * (t_full[-1] - t_full[0])

    # Food species (single letters) stay at concentration 1 and are not plotted
    df_concs = pd.concat(
        [
            pd.DataFrame({"Time": times, "Concentration": concs[:, i],
                          "Species": f"[{sp.upper()}]"})
            for i, sp in enumerate(species) if len(sp) > 1
        ],
        ignore_index=True,
    )
    n_lines = df_concs["Species"].nunique()

    sns.set_theme(style="ticks", context="paper", font_scale=font_scale)
    fig, (ax_conc, ax_vol) = plt.subplots(
        nrows=2, ncols=1, figsize=(8, 7), dpi=300,
        gridspec_kw={"height_ratios": [1.3, 0.7]},
    )

    # --- Top: concentrations ---
    sns.lineplot(data=df_concs, x="Time", y="Concentration", hue="Species",
                 palette=sns.color_palette("tab10", n_colors=n_lines),
                 ax=ax_conc, linewidth=1.8, alpha=0.85)
    ax_conc.set_xlim(times[0], times[-1])
    ax_conc.margins(x=0)
    ax_conc.set_xlabel("Time", fontsize=15, labelpad=8)
    ax_conc.set_ylabel("Concentration", fontsize=15, labelpad=10)
    ax_conc.tick_params(axis="both", which="major", labelsize=13)
    ax_conc.legend(bbox_to_anchor=(1, 1.1), loc="upper left", frameon=False, fontsize=12)

    # --- Bottom: volume and exponential fit V0 exp(alpha t) ---
    ax_vol.plot(times, volumes, color="#1f77b4", linewidth=2.0, label="Volume")
    fit_t = times[times >= fit_start]
    ax_vol.plot(fit_t, v0_fit * np.exp(alpha * fit_t), color="#d62728", linestyle="--",
                linewidth=2.4,
                label=rf"Fit: $\alpha = {alpha:.2}$," + "\n" + rf"      $R^2 = {r2:.2f}$")
    ax_vol.set_xlim(times[0], times[-1])
    ax_vol.margins(x=0)
    ax_vol.set_yscale("log")
    ax_vol.set_xlabel("Time", fontsize=15, labelpad=8)
    ax_vol.set_ylabel("Volume", fontsize=15, labelpad=10)
    ax_vol.tick_params(axis="both", which="both", labelsize=10)
    ax_vol.legend(bbox_to_anchor=(1, 1.1), loc="upper left", frameon=False, fontsize=12)

    plt.tight_layout(h_pad=0.1)

    os.makedirs(FIG_DIR, exist_ok=True)
    png_path = os.path.join(FIG_DIR, f"{os.path.splitext(input_filename)[0]}.png")
    plt.savefig(png_path, bbox_inches="tight", dpi=300)
    plt.close(fig)
    print(f"Saved trajectory plot:\n - {png_path}")


if __name__ == "__main__":
    # Same k_custom / c_custom as the run in simulations/runs_simulation.py
    for k_custom, c_custom in [({0: 1e4, 2: 1e-5}, {4: 10})]:
        name = f"trajectory_{run_label(k_custom, c_custom)}"
        for suffix in ("", "_det"):  # Stochastic and deterministic runs
            plot_simulation_trajectory(f"{name}{suffix}.pkl", downsample_factor=10, font_scale=10)
