#!/bin/bash
#SBATCH --job-name="Boltz2_Ecoli"
#SBATCH --time=5:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gpus-per-task=1
#SBATCH --partition=gpu_a100
#SBATCH --mem-per-cpu=4GB
#SBATCH --output=/home/sloonen/Output/Boltz2_Ecoli

module load 2025 Miniconda3/25.5.1-1

# Set conda env:
unset CONDA_SHLVL
source "$(conda info --base)/etc/profile.d/conda.sh"

conda activate boltz2

#boltz predict ecoli.yaml --use_msa_server --output_format pdb --diffusion_samples 5 --out_dir ./output_ecoli
boltz predict ecoli_2y0f.yaml --use_msa_server --output_format pdb --diffusion_samples 5 --out_dir ./output_ecoli_2y0f
boltz predict ecoli_4g9p.yaml --use_msa_server --output_format pdb --diffusion_samples 5 --out_dir ./output_ecoli_4g9p