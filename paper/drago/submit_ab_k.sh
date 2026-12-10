#!/bin/bash
# Slurm job for Drago: runs the sweeps from the project root.
#   sbatch drago/submit_ab_k.sh
# Comment out the commands you do not need.
#SBATCH --job-name=protocell_sweep
#SBATCH --output=logs/protocell_%j.out
#SBATCH --error=logs/protocell_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32          # Cores on a single Drago node
#SBATCH --mem=16G
#SBATCH --time=24:00:00
# #SBATCH --partition=generic       # Uncomment/adjust if Drago requires a partition

mkdir -p logs

# Load the Python environment on Drago, e.g.
# module load Anaconda3
# source activate your_env_name

export OMP_NUM_THREADS=1
export PYTHONUNBUFFERED=1

echo "Starting job on host $(hostname) with $SLURM_CPUS_PER_TASK cores..."

# 1. k1-k3 sweeps (outputs data_archive/*_sweep_k0_k2<trynum>.pkl). Each sweep needs
#    its own --trynum, or it resumes (and overwrites) the other's checkpoint.
python -u drago/k_sweep_2d.py --ky 0 --kx 2 --ab0 1.0  --npoints 25 --reps 25 --iters 1000000
python -u drago/k_sweep_2d.py --ky 0 --kx 2 --ab0 10.0 --npoints 25 --reps 25 --iters 1000000 --trynum highconc
# python -u drago/k_sweep_2d.py --ky 1 --kx 3 --ab0 10.0 --npoints 25 --reps 5 --iters 1000000

# 2. Initial catalyst [AB]_0 sweeps (outputs data_archive/catalyst_sweep_summary<k2>.pkl)
python -u drago/catalyst_sweep.py --k2 1.0   --reps 10 --iters 1000000
python -u drago/catalyst_sweep.py --k2 100.0 --reps 10 --iters 1000000
python -u drago/catalyst_sweep.py --k2 0.01  --reps 10 --iters 1000000

# 3. Intermediate vs third-order model: deterministic heatmap (minutes)
python -u drago/third_order_heatmap.py --method ode --n-K 25 --n-k3 31 --trynum _ode
# Stochastic version (about 1 h on 32 cores with the default 13x16 grid):
# python -u drago/third_order_heatmap.py --method gillespie --reps 10 --iters 1000000 --trynum _gillespie

echo "All simulations completed!"
