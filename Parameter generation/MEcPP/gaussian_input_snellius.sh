#!/bin/bash
#SBATCH --job-name=MEcPP_opt
#SBATCH --partition=rome
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err


# --- Modules ---
module load 2024 Gaussian/g16.c02

g16 < "MEcPP.com" > "MEcPP.log"
g16 < "MEcPP_MK_pop.com" > "MEcPP_MK_pop.log"

