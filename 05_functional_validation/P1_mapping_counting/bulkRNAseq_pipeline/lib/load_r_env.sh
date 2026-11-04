#!/usr/bin/env bash
# Activate the R conda environment defined in config.yaml.
# shellcheck source=config.sh
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/config.sh"

activate_r_env() {
  local r_env
  r_env="$(awk -f "${LIB_DIR}/parse_yaml.awk" -v key="conda.r_env" "${CONFIG_FILE}" 2>/dev/null || true)"

  if [[ -n "${r_env}" && -x "${r_env}/bin/Rscript" ]]; then
    export PATH="${r_env}/bin:${PATH}"
    export CONDA_PREFIX="${r_env}"
    export CONDA_DEFAULT_ENV="${r_env}"
    hash -r
    log_step "R environment: ${r_env} ($("${r_env}/bin/Rscript" --version 2>&1 | head -1))"
    return 0
  fi

  load_module r
  if command -v Rscript >/dev/null 2>&1; then
    local mod
    mod="$(awk -f "${LIB_DIR}/parse_yaml.awk" -v key="modules.r" "${CONFIG_FILE}" 2>/dev/null || echo r)"
    log_step "R environment: module ${mod}"
    return 0
  fi

  echo "ERROR: R not found. Set conda.r_env in config.yaml or modules.r." >&2
  exit 1
}
