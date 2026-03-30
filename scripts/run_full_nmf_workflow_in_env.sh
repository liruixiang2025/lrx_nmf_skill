#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SKILL_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
PARAMS_FILE="${SKILL_DIR}/references/nmf_params.txt"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --params)
      PARAMS_FILE="$2"
      shift 2
      ;;
    *)
      echo "[ERROR] Unknown argument: $1" >&2
      exit 1
      ;;
  esac
done

if [[ ! -f "${PARAMS_FILE}" ]]; then
  echo "[ERROR] Params file not found: ${PARAMS_FILE}" >&2
  exit 1
fi

bash "${SKILL_DIR}/scripts/run_nmf_in_env.sh" --params "${PARAMS_FILE}"

echo "[OK] NMF workflow finished (NMF + per-MP genes + enrichment)."