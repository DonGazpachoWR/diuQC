#!/usr/bin/env bash
set -euo pipefail
# File: build.sh
# Purpose: Rebuild the generated part of the diuQC website (example
#   reports, guide figures, reference panel, screenshots) from one
#   commit of the package, never from uncommitted changes.
# Usage: _build/build.sh [COMMIT]   (default: main)
# Version: 1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-30

SITE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
readonly SITE_DIR
readonly REPO_DIR="${DIUQC_REPO:-${SITE_DIR}/../diuqc}"
readonly PYTHON="${DIUQC_PYTHON:-${REPO_DIR}/.venv/bin/python}"
readonly CHROME="${CHROME:-google-chrome}"

#######################################
# Take a screenshot of the first screen of an example report.
# Arguments:
#   $1 - key (string): Example key, folder under reports/.
#   $2 - work_dir (path): Scratch folder for the raw screenshot.
# Outputs:
#   Writes assets/img/shots/<key>.webp.
# Returns:
#   (int) 0 on success, non-zero on failure.
#######################################
shoot_report() {
  local key="$1"
  local work_dir="$2"
  local raw="${work_dir}/${key}.png"
  "${CHROME}" --headless=new --hide-scrollbars --window-size=1400,880 \
    --virtual-time-budget=15000 --screenshot="${raw}" \
    "file://${SITE_DIR}/reports/${key}/qc_report.html" >/dev/null 2>&1
  "${PYTHON}" -c 'import sys; from PIL import Image
Image.open(sys.argv[1]).convert("RGB").resize((1120, 704)).save(
    sys.argv[2], quality=82)' "${raw}" \
    "${SITE_DIR}/assets/img/shots/${key}.webp"
}

#######################################
# Build the site from a commit of the package.
# Globals:
#   SITE_DIR, REPO_DIR, PYTHON, WORK_DIR (set here)
# Arguments:
#   $1 - commit (string, optional): Commit of the package (main).
# Outputs:
#   Generated files under SITE_DIR; progress on stdout.
#######################################
main() {
  local commit="${1:-main}"
  local short
  WORK_DIR="$(mktemp -d)"
  readonly WORK_DIR
  trap 'rm -rf "${WORK_DIR}"' EXIT
  short="$(git -C "${REPO_DIR}" rev-parse --short "${commit}")"
  git -C "${REPO_DIR}" archive "${commit}" | tar -x -C "${WORK_DIR}"
  mkdir -p "${SITE_DIR}/assets/img/shots"
  PYTHONPATH="${WORK_DIR}/src" MPLBACKEND=Agg "${PYTHON}" \
    "${SITE_DIR}/_build/make_data.py" --site "${SITE_DIR}" \
    --commit "${short}"
  cp "${WORK_DIR}/src/diuqc/data/logo.svg" "${SITE_DIR}/assets/logo.svg"
  shoot_report dlpfc "${WORK_DIR}"
  shoot_report mbrain "${WORK_DIR}"
  echo "built from ${short}"
}

main "$@"
