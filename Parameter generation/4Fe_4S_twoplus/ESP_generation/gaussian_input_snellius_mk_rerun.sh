#!/bin/bash
#SBATCH --job-name=twoplus_cluster
#SBATCH --partition=rome
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=32G
#SBATCH --time=40:00:00
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err


# --- Modules ---
module load 2024 Gaussian/g16.c02

g16 < small_MK_rerun.com > small_MK_rerun.log