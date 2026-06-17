#!/bin/bash
#SBATCH --job-name=FMN_ASQ_opt
#SBATCH --partition=rome
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err


# --- Modules ---
module load 2024 Gaussian/g16.c02

INP="FMN_asq_MK_pop.com"
OUT="FMN_asq_MK_pop.log"

g16 < "${INP}" > "${OUT}"

