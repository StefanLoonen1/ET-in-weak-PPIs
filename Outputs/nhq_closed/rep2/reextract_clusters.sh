#!/bin/bash
#SBATCH --job-name="reextract_nhq_closed_rep2"
#SBATCH --time=2:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --partition=rome
#SBATCH --mem-per-cpu=4GB
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=s.loonen-2@tudelft.nl

set -euo pipefail

TRAJ_DIR="."

module load 2024 GROMACS/2024.3-foss-2024a-CUDA-12.6.0-PLUMED-2.9.2

TPR="$TRAJ_DIR/npt.tpr"
XTC="$TRAJ_DIR/md_whole_nojump.xtc"
OUTDIR="$TRAJ_DIR/clustering"
TOP_N_CLUSTERS=20
TOP_CSV="$OUTDIR/rmsd_middle_top${TOP_N_CLUSTERS}.csv"
CUSTOM_NDX="$OUTDIR/protein_cofactors.ndx"
REP_DIR="$OUTDIR/rmsd_middle_top${TOP_N_CLUSTERS}_reps_dry"

for f in "$TPR" "$XTC" "$TOP_CSV"; do
  [[ -f "$f" ]] || { echo "ERROR: missing required file '$f'"; exit 1; }
done

mkdir -p "$REP_DIR"

echo "==> Building protein + cofactors index"
gmx_mpi select -s "$TPR" -on "$CUSTOM_NDX" \
  -select 'group "Protein" || resname C1O || resname C2O || resname C3O || resname FMN || resname FEO || resname SUB'

echo "==> Re-extracting top ${TOP_N_CLUSTERS} cluster representatives (protein + cofactors)"
while IFS=, read -r cl nst midtime; do
  cluster="Cluster_${cl}"
  rawpdb="$REP_DIR/${cluster}_raw.pdb"
  dry_pdb="$REP_DIR/${cluster}_dry.pdb"

  if [[ -f "$dry_pdb" ]]; then
    echo "  Cluster ${cl}: skipping (${dry_pdb} already exists)"
    continue
  fi

  echo "  Cluster ${cl} (${nst} frames) at t=${midtime} ps"

  printf "0\n" | \
    gmx_mpi trjconv -s "$TPR" -f "$XTC" -o "$rawpdb" -dump "$midtime" >/dev/null

  printf "0\n0\n" | \
    gmx_mpi trjconv -s "$TPR" -f "$rawpdb" -n "$CUSTOM_NDX" -o "$dry_pdb" -pbc mol -center >/dev/null
  rm -f "$rawpdb"
done < "$TOP_CSV"

echo "DONE. Re-extracted PDBs in $REP_DIR"
