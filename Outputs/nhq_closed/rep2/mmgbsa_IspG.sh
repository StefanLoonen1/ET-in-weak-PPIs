#!/bin/bash
#SBATCH --job-name="mmgbsa_nhq_closed_rep2"
#SBATCH --time=2:00:00
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --partition=rome
#SBATCH --mem-per-cpu=1GB
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=s.loonen-2@tudelft.nl

set -eo pipefail

TAG="nhq_closed_rep2"
DATA_DIR="data"

# ── gmxMMPBSA: MM-GBSA binding energy ────────────────────
# Index groups (verify against index.ndx):
#   5 = IspG
#   6 = FldA
module load 2025 Miniforge3/25.3.0-3
unset CONDA_SHLVL
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate gmxMMPBSA

mpirun -np 16 gmx_MMPBSA \
    -O -i "mmpbsa.in" \
    -cs "md.tpr" \
    -ct "md_whole_nojump_100_restart.xtc" \
    -ci "index.ndx" \
    -cg 9 11 \
    -cp "nhq_closed_solv_gro.top" \
    -o  "${TAG}_MMGBSA_IspG.dat" \
    -do "${TAG}_MMGBSA_IspG_decomp.dat" \
    -eo "${TAG}_MMGBSA_IspG.csv" \
    -nogui

conda deactivate
