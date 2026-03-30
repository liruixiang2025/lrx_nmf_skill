#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SKILL_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
PARAMS_FILE="${SKILL_DIR}/references/linux_env_params.txt"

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

read_kv_file() {
  local file="$1"
  while IFS= read -r line || [[ -n "$line" ]]; do
    line="$(echo "$line" | sed 's/[[:space:]]*$//')"
    [[ -z "$line" || "$line" =~ ^# ]] && continue
    [[ "$line" != *"="* ]] && continue
    local key="${line%%=*}"
    local val="${line#*=}"
    key="$(echo "$key" | xargs)"
    val="${val%%#*}"
    val="$(echo "$val" | xargs)"
    printf -v "$key" "%s" "$val"
  done < "$file"
}

read_kv_file "${PARAMS_FILE}"

RUNTIME_ROOT_DEFAULT="${SKILL_DIR}/_runtime"
: "${mamba_root_prefix:=${RUNTIME_ROOT_DEFAULT}/micromamba-root}"
: "${conda_pkgs_dirs:=${RUNTIME_ROOT_DEFAULT}/micromamba-pkgs}"
: "${env_prefix:=${RUNTIME_ROOT_DEFAULT}/skill-envs/nmf}"
: "${r_libs_user:=${RUNTIME_ROOT_DEFAULT}/skill-envs/nmf-rlibs}"
: "${pip_cache_dir:=${RUNTIME_ROOT_DEFAULT}/pip-cache}"
: "${r_packages_file:=references/r_packages.txt}"
: "${cran_mirror:=https://cloud.r-project.org}"

export MAMBA_ROOT_PREFIX="${mamba_root_prefix}"
export CONDA_PKGS_DIRS="${conda_pkgs_dirs}"
export PIP_CACHE_DIR="${pip_cache_dir}"
export R_LIBS_USER="${r_libs_user}"

mkdir -p "${MAMBA_ROOT_PREFIX}" "${CONDA_PKGS_DIRS}" "${PIP_CACHE_DIR}" "${R_LIBS_USER}"

if [[ "${r_packages_file}" = /* ]]; then
  R_PKGS_FILE="${r_packages_file}"
else
  R_PKGS_FILE="${SKILL_DIR}/${r_packages_file}"
fi

if [[ ! -f "${R_PKGS_FILE}" ]]; then
  echo "[ERROR] r_packages_file not found: ${R_PKGS_FILE}" >&2
  exit 1
fi

MICROMAMBA_BIN=""
if command -v micromamba >/dev/null 2>&1; then
  MICROMAMBA_BIN="$(command -v micromamba)"
else
  TOOLS_BIN="${RUNTIME_ROOT_DEFAULT}/tools/bin"
  MICROMAMBA_BIN="${TOOLS_BIN}/micromamba"
  if [[ ! -x "${MICROMAMBA_BIN}" ]]; then
    echo "[INFO] micromamba not found. Installing to ${MICROMAMBA_BIN}"
    mkdir -p "${TOOLS_BIN}"
    TMP_DIR="$(mktemp -d)"
    curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C "${TMP_DIR}" bin/micromamba
    mv "${TMP_DIR}/bin/micromamba" "${MICROMAMBA_BIN}"
    chmod +x "${MICROMAMBA_BIN}"
    rm -rf "${TMP_DIR}"
  fi
fi

echo "[INFO] Using micromamba: ${MICROMAMBA_BIN}"
echo "[INFO] Env prefix: ${env_prefix}"

if [[ -f "${env_prefix}/conda-meta/history" ]]; then
  "${MICROMAMBA_BIN}" env update -y -p "${env_prefix}" -f "${SKILL_DIR}/references/environment-linux.yml"
else
  "${MICROMAMBA_BIN}" create -y -p "${env_prefix}" -f "${SKILL_DIR}/references/environment-linux.yml"
fi

echo "[INFO] Installing extra R packages from ${R_PKGS_FILE}"
"${MICROMAMBA_BIN}" run -p "${env_prefix}" Rscript "${SKILL_DIR}/scripts/install_r_packages.R" "${R_PKGS_FILE}" "${R_LIBS_USER}" "${cran_mirror}"

echo
echo "[OK] Skill env is ready."
echo "[INFO] Activate with:"
echo "  export MAMBA_ROOT_PREFIX='${MAMBA_ROOT_PREFIX}'"
echo "  export CONDA_PKGS_DIRS='${CONDA_PKGS_DIRS}'"
echo "  export R_LIBS_USER='${R_LIBS_USER}'"
echo "  ${MICROMAMBA_BIN} activate -p '${env_prefix}'"
