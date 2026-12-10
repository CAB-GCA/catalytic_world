# paper_protocell

Stochastic (Gillespie) and deterministic (ODE) simulations of a growing
autocatalytic protocell.

## Layout

| Folder | Contents |
|---|---|
| `src/` | Simulation core and shared helpers |
| `drago/` | Parameter sweeps, run on the Drago cluster (Slurm) or locally |
| `simulations/` | Single runs (one stochastic and one deterministic trajectory) |
| `plot_programs/` | Figure scripts; they read `data_archive/` and save to `figures/` |
| `examples/` | Reaction networks (`reactions_autocat.txt` is the paper's model) |
| `data_archive/` | All simulation output (`.pkl`) |
| `figures/` | All figures (`.png`) |

### `src/`
- `gilles.py`: reaction files, `gillespieProtocell` (stochastic) and
  `deterministicProtocell` (ODE). The module docstring explains the reaction
  types and how the volume is defined.
- `common.py`: project paths, `load_system` (network + initial state), the
  growth-rate fits (`fit_growth_rate`: last 80% of the run's time), trajectory
  down-sampling, safe pickling and core detection.

### `drago/`
| Script | What it does | Main output |
|---|---|---|
| `k_sweep_2d.py` | k1-k3 grid, replicates per point | `alpha_`, `alpha_std_`, `r2_`, `outcomes_`, `k3_trajectories_`, `volumes_sweep_k0_k2<trynum>.pkl` |
| `catalyst_sweep.py` | [AB]_0 from 0.5 to 10 for one k2 | `catalyst_sweep_summary<k2>.pkl` |
| `third_order_sweep.py` | Intermediate vs third-order model along k_eff | `third_order_sweep<trynum>.pkl` |
| `third_order_heatmap.py` | Same comparison on a (K, k3) grid, ODE and/or Gillespie | `third_order_heatmap<trynum>.pkl` |
| `submit_ab_k.sh` | Slurm job that runs the sweeps | |

All sweeps resume from their checkpoints if interrupted. Run them from the
project root, e.g.

```bash
python drago/k_sweep_2d.py --npoints 11 --reps 25 --ab0 10 --vinit 500 --trynum highconc_lowvol
python drago/catalyst_sweep.py --k2 100 --reps 25
```

`python <script> --help` lists every option.

### `simulations/`
- `runs_simulation.py`: one Gillespie run plus the ODE of the same system,
  saved as `trajectory_<label>.pkl` and `trajectory_<label>_det.pkl`.

### `plot_programs/`
| Script | Figure | Data |
|---|---|---|
| `alpha_subplots.py` | α heatmap, k3 = 1 slice and trajectories | `k_sweep_2d.py` |
| `alpha_heatmap_det.py` | Deterministic α heatmap (computes and caches the ODE grid) | itself |
| `plot_initialAB_sweep.py` | α and V(t) against [AB]_0 | `catalyst_sweep.py` |
| `plot_time_ev.py` | Concentrations and volume of one run | `runs_simulation.py` |

The settings of each figure are in the script's `__main__` block (or its
command-line options, for `alpha_heatmap_det.py`).
