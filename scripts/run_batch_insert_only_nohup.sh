#!/usr/bin/env bash
# Batch extraction template. Configure paths with environment variables.
set -euo pipefail

ROOT="${ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
: "${OUT_ROOT:?Set OUT_ROOT to the directory containing 5mC/bam and MOVETABLE}"
: "${SIG_DIR:?Set SIG_DIR to the directory containing CCF5 files}"
: "${PYCCF5:?Set PYCCF5 to the local pyccf5 import path}"

OUT_DIR="${OUT_DIR:-${ROOT}/results/batch_all_tiles}"
LOG="${LOG:-${ROOT}/extract_task.log}"
PY="${PY:-python3}"
MODIFIED_REGION="${MODIFIED_REGION:-CG}"
A_MAX_MISMATCH="${A_MAX_MISMATCH:-3}"
B_MAX_MISMATCH="${B_MAX_MISMATCH:-5}"

cd "${ROOT}"
export PYTHONUNBUFFERED=1

exec "${PY}" -m modify_data_extract \
  --all-stems \
  --out-root "${OUT_ROOT}" \
  --signal-dir "${SIG_DIR}" \
  --pyccf5-path "${PYCCF5}" \
  --out-dir "${OUT_DIR}" \
  --max-reads 0 \
  --max-matches 0 \
  --modified-region "${MODIFIED_REGION}" \
  --a-max-mismatch "${A_MAX_MISMATCH}" \
  --b-max-mismatch "${B_MAX_MISMATCH}" \
  > "${LOG}" 2>&1
