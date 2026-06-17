#!/bin/bash
#SBATCH --job-name="nhq_closed_v1"
#SBATCH --time=120:00:00
#SBATCH --ntasks=1
#SBATCH --gpus-per-task=1
#SBATCH --cpus-per-task=8
#SBATCH --partition=gpu_a100
#SBATCH --mem-per-cpu=1GB
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sloonen-2@tudelft.nl

set -euo pipefail

module load 2024 GROMACS/2024.3-foss-2024a-CUDA-12.6.0-PLUMED-2.9.2

# ----- Preparation / equilibration-----
gmx_mpi grompp -f minim.mdp -c nhq_closed_solv.gro -p nhq_closed_solv_gro.top -o em.tpr -maxwarn 1
gmx_mpi mdrun -v -deffnm em

gmx_mpi grompp -f nvt.mdp -c em.gro -r em.gro -p nhq_closed_solv_gro.top -o nvt.tpr -maxwarn 1
gmx_mpi mdrun -deffnm nvt

gmx_mpi grompp -f npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p nhq_closed_solv_gro.top -o npt.tpr -maxwarn 1
gmx_mpi mdrun -deffnm npt

gmx_mpi grompp -f md.mdp -c npt.gro -t npt.cpt -p nhq_closed_solv_gro.top -o md.tpr -maxwarn 1
gmx_mpi mdrun -deffnm md -maxh 119.5

# ----- Post-processing (only after full completion) -----
# Make whole, then remove jumps, then downsample
printf "0\n" | gmx_mpi trjconv -s md.tpr -f md.xtc -o md_whole.xtc -pbc whole
printf "0\n" | gmx_mpi trjconv -s md.tpr -f md_whole.xtc -o md_whole_nojump.xtc -pbc nojump
printf "0\n" | gmx_mpi trjconv -s md.tpr -f md_whole_nojump.xtc -o md_whole_nojump_100.xtc -skip 100

