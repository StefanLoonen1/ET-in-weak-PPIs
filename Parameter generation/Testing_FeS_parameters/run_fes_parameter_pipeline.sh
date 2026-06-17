#!/usr/bin/env bash
set -euo pipefail

STRIDE="${STRIDE:-1}"
PYTHON_EXE="${PYTHON_EXE:-python}"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

"${PYTHON_EXE}" "${SCRIPT_DIR}/fes_parameter_pipeline.py" \
  --run "FEO=${SCRIPT_DIR}/FEO" \
  --run "FER=${SCRIPT_DIR}/FER" \
  --outdir "${SCRIPT_DIR}/fes_parameter_analysis" \
  --cluster-reference-dir "${SCRIPT_DIR}/references" \
  --stride "${STRIDE}" \
  --format png pdf
