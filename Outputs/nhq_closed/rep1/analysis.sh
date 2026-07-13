#!/bin/bash
#SBATCH --job-name="analysis_nhq_closed_rep1"
#SBATCH --time=4:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --partition=rome
#SBATCH --mem-per-cpu=1GB
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=s.loonen-2@tudelft.nl

set -euo pipefail

module load 2024 GROMACS/2024.3-foss-2024a-CUDA-12.6.0-PLUMED-2.9.2

TPR="md.tpr"
XTC="md_whole_nojump.xtc"
NDX="index.ndx"

DATA_DIR="data"

TAG="nhq_closed_rep1"

# Build index file from scratch
# Group layout:
#   0=System  1=Protein  2=Protein-H  3=C-alpha  4=Backbone
#   5=IspG    6=FldA
#   7=FMN     8=FeS
#   9=IspG monomer A  10=FeS monomer A
#   11=IspG monomer B  12=FeS monomer B

gmx_mpi select -s "$TPR" -on "$NDX" -select \
    'all;
     protein;
     group "Protein" and mass >= 2.0;
     group "Protein" and name CA;
     group "Backbone";
     (residue 1 to 372) || (residue 550 to 921);
     residue 374 to 549;
     resname FMN;
     resname FER || resname FEO;
     residue 1 to 372;
     residue 260 to 372;
     residue 550 to 921;
     residue 809 to 921'

# RMSD whole protein (protein vs protein)
printf '1\n1\n' | gmx_mpi rms -f "$XTC" -s "$TPR" -n "$NDX" \
    -o "$DATA_DIR/RMSD_${TAG}.xvg"

# RMSD IspG (IspG vs IspG)
printf '5\n5\n' | gmx_mpi rms -f "$XTC" -s "$TPR" -n "$NDX" \
    -o "$DATA_DIR/RMSD_IspG_${TAG}.xvg"

# RMSD FldA (FldA vs FldA)
printf '6\n6\n' | gmx_mpi rms -f "$XTC" -s "$TPR" -n "$NDX" \
    -o "$DATA_DIR/RMSD_FldA_${TAG}.xvg"

# RMSD FldA (fit protein, measure FldA)
printf '5\n6\n' | gmx_mpi rms -f "$XTC" -s "$TPR" -n "$NDX" \
    -o "$DATA_DIR/RMSD_fitIspg_measureFldA_${TAG}.xvg"

# RMSD cluster coordinating vs monomer A
printf '10\n9\n' | gmx_mpi rms -f "$XTC" -s "$TPR" -n "$NDX" \
    -o "$DATA_DIR/RMSD_FeS_A_${TAG}.xvg"

# RMSD cluster coordinating vs monomer B
printf '12\n11\n' | gmx_mpi rms -f "$XTC" -s "$TPR" -n "$NDX" \
    -o "$DATA_DIR/RMSD_FeS_B_${TAG}.xvg"

# RMSF backbone per residue
printf '4\n' | gmx_mpi rmsf -f "$XTC" -s "$TPR" -n "$NDX" -res \
    -o "$DATA_DIR/RMSF_${TAG}.xvg"

# Minimal FMN–FeS distance
printf '7\n8\n' | gmx_mpi mindist -f "$XTC" -s "$TPR" -n "$NDX" \
    -od "$DATA_DIR/mindis_${TAG}.xvg"

