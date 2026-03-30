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

echo "[ERROR] run_eachmp_in_env.sh is deprecated and disabled." >&2
echo "[ERROR] Use scripts/run_nmf_in_env.sh or scripts/run_full_nmf_workflow_in_env.sh instead." >&2
exit 2
