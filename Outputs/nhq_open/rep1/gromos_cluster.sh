#!/bin/bash
#SBATCH --job-name="gromos_nhq_open_rep1"
#SBATCH --time=12:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --partition=rome
#SBATCH --mem-per-cpu=4GB
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=s.loonen-2@tudelft.nl

set -euo pipefail

SCRIPT_DIR="."
TRAJ_DIR="$SCRIPT_DIR"

module load 2024 GROMACS/2024.3-foss-2024a-CUDA-12.6.0-PLUMED-2.9.2

TPR="$TRAJ_DIR/npt.tpr"
XTC="$TRAJ_DIR/md_whole_nojump.xtc"
OUTDIR="$TRAJ_DIR/clustering"

CLUSTER_TARGET_FRAMES=10000
CLUSTER_METHOD=gromos
CLUSTER_CUTOFF_NM=0.35
TOP_N_CLUSTERS=20

SYS_GID=0
PROT_GID=1
CA_GID=3

for f in "$TPR" "$XTC"; do
  [[ -f "$f" ]] || { echo "ERROR: missing required file '$f'"; exit 1; }
done

echo "Working dir: $TRAJ_DIR"
echo "OUTDIR:      $OUTDIR"

FIT_XTC="$OUTDIR/fit_ca.xtc"
CLUST_XTC="$OUTDIR/fit_ca_strided.xtc"

# ----------------------------------------------------------
# 1) Build C-alpha fitted full-system trajectory
# ----------------------------------------------------------
echo "==> Building C-alpha fitted trajectory"
printf "%s\n%s\n" "$CA_GID" "$SYS_GID" | \
  gmx_mpi trjconv -s "$TPR" -f "$XTC" -o "$FIT_XTC" -fit rot+trans >/dev/null

# ----------------------------------------------------------
# 2) Stride for clustering
# ----------------------------------------------------------
echo "==> Computing stride (target ~${CLUSTER_TARGET_FRAMES} frames)"
NFRAMES=$(gmx_mpi check -f "$FIT_XTC" 2>&1 | awk '/Frames:/ {print $2}' | tail -n 1 || echo "")
if [[ -z "$NFRAMES" ]]; then
  SKIP=9
else
  SKIP=$(python3 -c "import math; N=int('$NFRAMES'); T=$CLUSTER_TARGET_FRAMES; print(max(1, math.ceil(N/T)))")
fi
echo "  NFRAMES=$NFRAMES  SKIP=$SKIP"

printf "%s\n" "$SYS_GID" | \
  gmx_mpi trjconv -s "$TPR" -f "$FIT_XTC" -o "$CLUST_XTC" -skip "$SKIP" >/dev/null

# ----------------------------------------------------------
# 3) GROMOS clustering on C-alpha
# ----------------------------------------------------------
echo "==> Running GROMOS clustering (cutoff=${CLUSTER_CUTOFF_NM} nm)"
CLUST_LOG="$OUTDIR/cluster.log"
CLUST_NDX="$OUTDIR/clusters.ndx"
CLUST_CENTRAL="$OUTDIR/cluster_central_CA.pdb"

printf "%s\n%s\n" "$CA_GID" "$CA_GID" | \
  gmx_mpi cluster -s "$TPR" -f "$CLUST_XTC" \
    -method "$CLUSTER_METHOD" -cutoff "$CLUSTER_CUTOFF_NM" \
    -clndx "$CLUST_NDX" -cl "$CLUST_CENTRAL" -g "$CLUST_LOG" >/dev/null

# ----------------------------------------------------------
# 4) Extract top N clusters as dry PDBs (protein only)
# ----------------------------------------------------------
TOP_CSV="$OUTDIR/rmsd_middle_top${TOP_N_CLUSTERS}.csv"
REP_DIR="$OUTDIR/rmsd_middle_top${TOP_N_CLUSTERS}_reps_dry"
mkdir -p "$REP_DIR"

awk -F'|' '
  /^[[:space:]]*[0-9]+[[:space:]]*\|/ {
    gsub(/^[[:space:]]+|[[:space:]]+$/, "", $1); cl=$1
    s2=$2; gsub(/^[[:space:]]+|[[:space:]]+$/, "", s2); split(s2,a,/[[:space:]]+/); nst=a[1]
    s3=$3; gsub(/^[[:space:]]+|[[:space:]]+$/, "", s3); split(s3,b,/[[:space:]]+/); mid=b[1]
    if (cl ~ /^[0-9]+$/ && nst ~ /^[0-9]+$/) printf("%04d,%d,%s\n", cl, nst, mid)
  }
' "$CLUST_LOG" | sort -t, -k2,2nr | head -n "$TOP_N_CLUSTERS" > "$TOP_CSV"

echo "==> Extracting top ${TOP_N_CLUSTERS} cluster representatives (dry PDBs)"
while IFS=, read -r cl nst midtime; do
  cluster="Cluster_${cl}"
  rawpdb="$REP_DIR/${cluster}_raw.pdb"
  dry_pdb="$REP_DIR/${cluster}_dry.pdb"

  echo "  Cluster ${cl} (${nst} frames) at t=${midtime} ps"

  printf "%s\n" "$SYS_GID" | \
    gmx_mpi trjconv -s "$TPR" -f "$XTC" -o "$rawpdb" -dump "$midtime" >/dev/null

  printf "%s\n%s\n" "$PROT_GID" "$PROT_GID" | \
    gmx_mpi trjconv -s "$TPR" -f "$rawpdb" -o "$dry_pdb" -pbc mol -center >/dev/null
  rm -f "$rawpdb"
done < "$TOP_CSV"

echo "DONE. Outputs in $OUTDIR"
echo "  Cluster log:       $CLUST_LOG"
echo "  Top clusters CSV:  $TOP_CSV"
echo "  Dry PDB reps:      $REP_DIR"
