#!/bin/bash
#SBATCH --job-name="fes_param_analysis_FEO"
#SBATCH --time=4:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --partition=rome
#SBATCH --mem-per-cpu=4GB
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=<your_email>

set -euo pipefail

# SLURM_SUBMIT_DIR is the directory from which sbatch was called.
# Submit this job from within the FEO/ directory: sbatch analysis.sh
SCRIPT_DIR="${SLURM_SUBMIT_DIR:-.}"
DATA_DIR="$SCRIPT_DIR/data"
mkdir -p "$DATA_DIR"

TPR="$SCRIPT_DIR/npt.tpr"
XTC="$SCRIPT_DIR/md_whole_nojump.xtc"
NDX="$SCRIPT_DIR/index.ndx"

TAG="FEO"
CRYSTAL_PDB="${SCRIPT_DIR}/../references/2y0f.pdb"

# ── Pre-flight checks ────────────────────────────────────────────────────────
for f in "$TPR" "$XTC" "$CRYSTAL_PDB"; do
    if [ ! -f "$f" ]; then
        echo "ERROR: Required file not found: $f" >&2
        echo "       Copy references/2y0f.pdb alongside this directory and ensure simulation outputs exist." >&2
        exit 1
    fi
done

# ════════════════════════════════════════════════════════════════════════════
# GROMACS phase  (steps 1–5)
# ════════════════════════════════════════════════════════════════════════════
module load 2024 GROMACS/2024.3-foss-2024a-CUDA-12.6.0-PLUMED-2.9.2

# ── 1. Build custom index file ───────────────────────────────────────────────
# Group order (0-indexed): Backbone, FEO_all, FEO_Fe, FEO_S, C1O_SG, C2O_SG, C3O_SG
if [ ! -f "$NDX" ]; then
    gmx_mpi select -s "$TPR" -on "$NDX" -select \
        'backbone; resname FEO; resname FEO and name FE1 FE2 FE3 FE4; resname FEO and name S1 S2 S3 S4; resname C1O and name SG; resname C2O and name SG; resname C3O and name SG'
else
    echo "Step 1: skipped — $NDX already exists"
fi

# ── 2. Backbone RMSD vs starting structure ───────────────────────────────────
# Fit group 0 (Backbone), RMSD group 0 (Backbone)
if [ ! -f "$DATA_DIR/backbone_RMSD_${TAG}.xvg" ]; then
    printf '0\n0\n' | gmx_mpi rms -f "$XTC" -s "$TPR" -n "$NDX" \
        -o "$DATA_DIR/backbone_RMSD_${TAG}.xvg"
else
    echo "Step 2: skipped — backbone_RMSD_${TAG}.xvg already exists"
fi

# ── 3. FeS cluster RMSD vs starting structure ────────────────────────────────
# Fit group 0 (Backbone), RMSD group 2 (FEO_Fe)
if [ ! -f "$DATA_DIR/fes_RMSD_${TAG}.xvg" ]; then
    printf '0\n2\n' | gmx_mpi rms -f "$XTC" -s "$TPR" -n "$NDX" \
        -o "$DATA_DIR/fes_RMSD_${TAG}.xvg"
else
    echo "Step 3: skipped — fes_RMSD_${TAG}.xvg already exists"
fi

# ── 4. Cys-SG – Fe minimum distances ────────────────────────────────────────
# Groups: C1O_SG(4), C2O_SG(5), C3O_SG(6) vs FEO_Fe(2)
# Both FeS sites are included (two C1O residues in the dimer); mindist gives
# the minimum across all SG–Fe pairs, which reflects the coordinating distance.
if [ ! -f "$DATA_DIR/mindist_C1O_${TAG}.xvg" ]; then
    printf '4\n2\n' | gmx_mpi mindist -f "$XTC" -s "$TPR" -n "$NDX" \
        -od "$DATA_DIR/mindist_C1O_${TAG}.xvg"
else
    echo "Step 4a: skipped — mindist_C1O_${TAG}.xvg already exists"
fi

if [ ! -f "$DATA_DIR/mindist_C2O_${TAG}.xvg" ]; then
    printf '5\n2\n' | gmx_mpi mindist -f "$XTC" -s "$TPR" -n "$NDX" \
        -od "$DATA_DIR/mindist_C2O_${TAG}.xvg"
else
    echo "Step 4b: skipped — mindist_C2O_${TAG}.xvg already exists"
fi

if [ ! -f "$DATA_DIR/mindist_C3O_${TAG}.xvg" ]; then
    printf '6\n2\n' | gmx_mpi mindist -f "$XTC" -s "$TPR" -n "$NDX" \
        -od "$DATA_DIR/mindist_C3O_${TAG}.xvg"
else
    echo "Step 4c: skipped — mindist_C3O_${TAG}.xvg already exists"
fi

# ── 5. Intra-cluster Fe–S minimum distance (cluster integrity check) ─────────
# Group 2 (FEO_Fe) vs Group 3 (FEO_S)
if [ ! -f "$DATA_DIR/fes_FeS_mindist_${TAG}.xvg" ]; then
    printf '2\n3\n' | gmx_mpi mindist -f "$XTC" -s "$TPR" -n "$NDX" \
        -od "$DATA_DIR/fes_FeS_mindist_${TAG}.xvg"
else
    echo "Step 5: skipped — fes_FeS_mindist_${TAG}.xvg already exists"
fi

# ════════════════════════════════════════════════════════════════════════════
# Python phase  (step 6)
# Purge the GROMACS module first to avoid numpy binary conflicts between the
# GROMACS SciPy-bundle and the conda environment.
# ════════════════════════════════════════════════════════════════════════════
module purge
module load 2024 Miniconda3/24.7.1-0
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate mdanalysis_env   # adjust to your own MDAnalysis environment

# ── 6. FeS cluster RMSD vs. crystal structure (2Y0F, chain A) ───────────────
# Cross-topology superposition (Kabsch) handled by Python helper.
# Permutation symmetry is applied so Fe/S numbering differences don't matter.
if [ ! -f "$DATA_DIR/fes_RMSD_crystal_${TAG}.xvg" ]; then
    python "${SCRIPT_DIR}/../compute_crystal_rmsd.py" \
        --tpr     "$TPR" \
        --xtc     "$XTC" \
        --crystal "$CRYSTAL_PDB" \
        --cluster-resname "$TAG" \
        --crystal-chain A \
        --out     "$DATA_DIR/fes_RMSD_crystal_${TAG}.xvg"
else
    echo "Step 6: skipped — fes_RMSD_crystal_${TAG}.xvg already exists"
fi
