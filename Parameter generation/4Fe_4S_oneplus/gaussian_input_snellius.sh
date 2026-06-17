#!/bin/bash
#SBATCH --job-name=oneplus_cluster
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

g16 < MOL_small_opt.com > MOL_small_opt.log
g16 < MOL_small_fc.com > MOL_small_fc.log
g16 < MOL_large_SP_dft.com > MOL_large_SP_dft.log
g16 < MOL_large_mk.com > MOL_large_mk.log
g16 < MOL_large_mk_esp_rerun.com > MOL_large_mk_esp_rerun.log
g16 < check_wavefunction.com > check_wavefunction.log
g16 < alternative_BS_solution1.com > alternative_BS_solution1.log
g16 < alternative_BS_solution2.com > alternative_BS_solution2.log
g16 < alternative_BS_solution3.com > alternative_BS_solution3.log
g16 < alternative_BS_solution4.com > alternative_BS_solution4.log

g16 < MOL_small_opt_fc_reoptimization.com > MOL_small_opt_fc_reoptimization.log