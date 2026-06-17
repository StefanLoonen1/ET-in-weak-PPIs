#!/bin/bash
# =============================================================
# run_pipeline.sh  --  Fe4S4 charge parameterization pipeline
#
# Full workflow from Gaussian log outputs to AMBER-ready mol2
# files for the Fe4S4 cluster and coordinating cysteines in
# both oxidation states.
#
# Requires:  AmberTools (espgen, antechamber, resp), Python 3
#
# Usage:     bash run_pipeline.sh
#
# Required inputs (must be present before running):
#   small_MK_oxidized.log  --  Gaussian output, oxidized cluster
#   small_MK_reduced.log   --  Gaussian output, reduced cluster
#   CYX.mol2               --  ff19SB cysteine reference
#
# Step 1 intermediates:
#   fes_oxidized.esp  fes_oxidized_fixed.ac
#   fes_reduced.esp   fes_reduced_fixed.ac
#
# Step 2 intermediates (written by Python):
#   resp1_FEO.in  resp1_FEO.crg  resp1_FEO.out  ...
#   resp1_FER.in  resp1_FER.crg  resp1_FER.out  ...
#
# Primary outputs:
#   FEO_core.mol2
#   CX1O.mol2  CX2O.mol2  CX3O.mol2
#   FER_core.mol2
#   CX1R.mol2  CX2R.mol2  CX3R.mol2
#
# Logs:
#   pipeline.log             --  all stdout/stderr from this script
#   FEO_charge_assembly.log  --  per-state detail (oxidized)
#   FER_charge_assembly.log  --  per-state detail (reduced)
# =============================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

OX_LOG="small_MK_oxidized.log"
RED_LOG="small_MK_reduced.log"
PIPELINE_LOG="pipeline.log"

exec > >(tee -i "$PIPELINE_LOG") 2>&1

echo "============================================================"
echo " Fe4S4 charge parameterization pipeline"
echo " $(date '+%Y-%m-%d %H:%M:%S')"
echo "============================================================"
echo ""

# --- Verify required inputs -----------------------------------------
echo "Checking required inputs..."
missing=0
for f in "$OX_LOG" "$RED_LOG" "CYX.mol2" "fix_fes_ac.py" "generate_mol2_files.py"; do
    if [ -f "$f" ]; then
        echo "  OK  $f"
    else
        echo "  MISSING  $f"
        missing=1
    fi
done
if [ "$missing" -eq 1 ]; then
    echo ""
    echo "ERROR: one or more required files are missing. Aborting."
    exit 1
fi
echo ""

# ---------------------------------------------------------------
# Function: prepare ESP grid and fixed ac file for one state
# Arguments: $1=log  $2=formal_charge  $3=prefix
# ---------------------------------------------------------------
prepare_esp() {
    local log=$1
    local charge=$2
    local prefix=$3

    echo "------------------------------------------------------------"
    echo " $prefix  (formal charge = ${charge})"
    echo "------------------------------------------------------------"

    echo "[1/3] espgen..."
    espgen -i "$log" -o "${prefix}.esp"

    echo "[2/3] antechamber (atom typing)..."
    antechamber -i "$log" -fi gout \
                -o "${prefix}.ac" -fo ac \
                -nc "$charge" -dr no

    echo "[3/3] fix_fes_ac.py..."
    python fix_fes_ac.py "${prefix}.ac" "${prefix}_fixed.ac"

    echo "  Done: ${prefix}.esp  ${prefix}_fixed.ac"
}

# ---------------------------------------------------------------
# Step 1: ESP grid and ac file preparation
# ---------------------------------------------------------------
echo "============================================================"
echo " Step 1: ESP grid and ac file preparation"
echo " Inputs:  $OX_LOG  $RED_LOG"
echo "============================================================"

prepare_esp "$OX_LOG" -1 "fes_oxidized"
prepare_esp "$RED_LOG" -2 "fes_reduced"

for f in fes_oxidized.esp fes_oxidized_fixed.ac fes_reduced.esp fes_reduced_fixed.ac; do
    if [ ! -f "$f" ]; then
        echo "ERROR: expected Step 1 output not found: $f"
        exit 1
    fi
done

echo ""
echo "Step 1 complete."

# ---------------------------------------------------------------
# Step 2: RESP fitting and mol2 assembly  (Python)
#   - Reads CYX.mol2 to compute backbone-adjusted RESP targets
#   - Writes resp input files and runs resp for both states
#   - Assembles cluster core + 3 CYX residues per state
#   - Verifies assembled unit charges against formal integer targets
# ---------------------------------------------------------------
echo ""
echo "============================================================"
echo " Step 2: RESP fitting and mol2 assembly"
echo " Input:   fes_*.esp  fes_*_fixed.ac  CYX.mol2"
echo " Outputs: FEO_core.mol2  CX1O.mol2  CX2O.mol2  CX3O.mol2"
echo "          FER_core.mol2  CX1R.mol2  CX2R.mol2  CX3R.mol2"
echo "============================================================"
python generate_mol2_files.py

echo ""
echo "Step 2 complete."

# ---------------------------------------------------------------
# Summary
# ---------------------------------------------------------------
echo ""
echo "============================================================"
echo " Pipeline complete"
echo " $(date '+%Y-%m-%d %H:%M:%S')"
echo "============================================================"
echo ""
echo " Primary output mol2 files:"
echo ""
all_ok=1
for f in FEO_core.mol2 \
          CX1O.mol2 CX2O.mol2 CX3O.mol2 \
          FER_core.mol2 \
          CX1R.mol2 CX2R.mol2 CX3R.mol2; do
    if [ -f "$f" ]; then
        q=$(awk '/@<TRIPOS>ATOM/{found=1;next} /@<TRIPOS>/{found=0} found&&NF>0{sum+=$9} END{printf "%+.4f",sum}' "$f")
        echo "    $f   charge = $q"
    else
        echo "    MISSING: $f"
        all_ok=0
    fi
done

echo ""
echo " Logs:"
echo "    pipeline.log"
for f in FEO_charge_assembly.log FER_charge_assembly.log; do
    [ -f "$f" ] && echo "    $f"
done
echo ""

if [ "$all_ok" -eq 1 ]; then
    echo " All outputs generated successfully."
else
    echo " WARNING: one or more output files are missing."
    exit 1
fi
echo "============================================================"
