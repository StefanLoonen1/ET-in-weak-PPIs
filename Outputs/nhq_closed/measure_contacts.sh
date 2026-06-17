#!/bin/bash
#SBATCH --job-name="contacts_nhq_closed"
#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --partition=rome
#SBATCH --mem-per-cpu=4GB
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=s.loonen-2@tudelft.nl

# Measures interface contacts for nhq_closed (all 3 replicates) on the FULL
# (non-strided) trajectory md_whole_nojump_100_restart.xtc.
#
# Outputs per rep go to nhq_closed/rep*/  as:
#   interface_contacts_by_type_timeseries.tsv
#   interaction_maps_counts.npz
#   edge_list_by_type.tsv
#   edge_list_wide.tsv
#   artifact_detection_qc.tsv

set -euo pipefail

SCRIPT_DIR="."
CONTACT_SCRIPT="$SCRIPT_DIR/../scripts/interface_contacts/measure_contacts.py"
RESULTS_DIR="$SCRIPT_DIR/interface_contacts_results"

module load 2024 Miniconda3/24.7.1-0
unset CONDA_SHLVL
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate mdanalysis_env

python3 "$CONTACT_SCRIPT" \
    --root "$SCRIPT_DIR" \
    --out  "$RESULTS_DIR" \
    --cutoff-contact 4.5 \
    --salt-cutoff 4.0 \
    --polar-cutoff 4.5 \
    --hydroph-cutoff 4.5 \
    --pi-cutoff 5.5 \
    --pi-angle-tol 30 \
    --use-hbond-analysis \
    --hbond-dist 3.5 \
    --hbond-angle 150 \
    -v

conda deactivate
echo "DONE. Contact results in $RESULTS_DIR"
