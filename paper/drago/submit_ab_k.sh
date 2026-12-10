#!/bin/bash
#SBATCH --job-name=protocell_sweep
#SBATCH --output=logs/protocell_%j.out
#SBATCH --error=logs/protocell_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --partition=generic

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


echo "All simulations completed!"
