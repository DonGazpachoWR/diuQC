#!/usr/bin/env bash
#SBATCH --job-name=diuqc_cal
#SBATCH --qos=short
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --array=0-39
#SBATCH --output=/home/adrianbe/diuqc/logs/%x.%A_%a.log
set -euo pipefail
#
# File: cal_features.sbatch
# Purpose: Metrics of diuqc on every reference set of the calibration
#   manifest, one array task per chunk (cal_features.py skips the sets
#   already done, so the array can be relaunched).
# Version: 0.1
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-30

readonly DIUQC_DIR="/home/adrianbe/diuqc"
readonly PYTHON="/home/adrianbe/tappas_bench/env/bin/python"
readonly MANIFEST="${DIUQC_DIR}/calibration/manifest.tsv"
readonly OUT_DIR="${DIUQC_DIR}/calibration/features"

#######################################
# Run the chunk of the manifest of this array task.
# Globals:
#   DIUQC_DIR, PYTHON, MANIFEST, OUT_DIR
# Arguments:
#   None
# Outputs:
#   One <set_id>.tsv.gz per set in OUT_DIR; progress to stdout.
# Returns:
#   (int) Exit code of cal_features.py.
#######################################
main() {
  export PYTHONPATH="${DIUQC_DIR}/src"
  export OMP_NUM_THREADS=1
  "${PYTHON}" "${DIUQC_DIR}/calibration/cal_features.py" \
    "${MANIFEST}" "${OUT_DIR}"
}

main "$@"
