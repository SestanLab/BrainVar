#!/usr/bin/env bash
# Shared config loader for bulkRNAseq_mapping.
set -euo pipefail

LIB_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_ROOT="$(cd "${LIB_DIR}/.." && pwd)"
PARSE_YAML_AWK="${LIB_DIR}/parse_yaml.awk"

if [[ -z "${CONFIG_FILE:-}" ]]; then
  echo "ERROR: CONFIG_FILE not set. Run: bulkRNAseq_mapping --config <config.yaml>" >&2
  exit 1
fi

if [[ ! -f "${CONFIG_FILE}" ]]; then
  echo "ERROR: config not found: ${CONFIG_FILE}" >&2
  exit 1
fi

CONFIG_FILE="$(cd "$(dirname "${CONFIG_FILE}")" && pwd)/$(basename "${CONFIG_FILE}")"

resolve_project_root() {
  local pr
  pr="$(awk -f "${PARSE_YAML_AWK}" -v key="paths.project_root" "${CONFIG_FILE}" 2>/dev/null || echo ".")"
  if [[ "${pr}" == "." ]]; then
    dirname "${CONFIG_FILE}"
  elif [[ "${pr}" = /* ]]; then
    echo "${pr}"
  else
    (cd "$(dirname "${CONFIG_FILE}")" && cd "${pr}" && pwd)
  fi
}

if [[ -z "${PROJECT_ROOT:-}" ]]; then
  PROJECT_ROOT="$(resolve_project_root)"
fi

load_yaml() {
  local key="$1"
  local value
  if ! value="$(awk -f "${PARSE_YAML_AWK}" -v key="${key}" "${CONFIG_FILE}")"; then
    echo "ERROR: config key not found: ${key}" >&2
    exit 1
  fi
  echo "${value}"
}

cfg() {
  load_yaml "$1"
}

resolve_path() {
  local p="$1"
  if [[ "${p}" = /* ]]; then
    echo "${p}"
  else
    echo "${PROJECT_ROOT}/${p}"
  fi
}

resolve_fastq_path() {
  local fq="$1"
  if [[ "${fq}" = /* ]]; then
    echo "${fq}"
  elif [[ -n "${RAWDATA_DIR:-}" ]]; then
    echo "${RAWDATA_DIR}/${fq}"
  else
    echo "${PROJECT_ROOT}/${fq}"
  fi
}

export LIB_DIR
export PIPELINE_ROOT
export PROJECT_ROOT
export CONFIG_FILE
export RESULTS_DIR="$(resolve_path "$(cfg paths.results)")"
export SAMPLES_FILE="$(resolve_path "$(cfg paths.samples)")"
export SPECIES="$(cfg project.species)"

_rawdata="$(awk -f "${PARSE_YAML_AWK}" -v key="paths.rawdata" "${CONFIG_FILE}" 2>/dev/null || true)"
if [[ -n "${_rawdata}" ]]; then
  export RAWDATA_DIR="$(resolve_path "${_rawdata}")"
else
  export RAWDATA_DIR=""
fi

resolve_species_key() {
  echo "$(echo "${SPECIES}" | tr '[:upper:]' '[:lower:]')"
}

species_cfg() {
  load_yaml "species.$(resolve_species_key).${1}"
}

mapping_step() {
  local step="$1"
  local default="$2"
  awk -f "${PARSE_YAML_AWK}" -v key="mapping.${step}" "${CONFIG_FILE}" 2>/dev/null || echo "${default}"
}

export FASTQC_DIR="${RESULTS_DIR}/$(mapping_step fastqc 01_fastqc)"
export STAR_DIR="${RESULTS_DIR}/$(mapping_step star 03_star)"
export FEATURECOUNTS_DIR="${RESULTS_DIR}/$(mapping_step featurecounts 04_featurecounts)"
export COUNT_MATRIX_DIR="${RESULTS_DIR}/$(mapping_step count_matrix 05_count_matrix)"

ensure_dir() {
  mkdir -p "$1"
}

star_bam_path() {
  local sample_id="$1"
  local out_dir="${STAR_DIR}/${sample_id}"
  local standard="${out_dir}/Aligned.sortedByCoord.out.bam"
  local prefixed="${out_dir}/${sample_id}Aligned.sortedByCoord.out.bam"
  if [[ -f "${standard}" ]]; then
    echo "${standard}"
  elif [[ -f "${prefixed}" ]]; then
    echo "${prefixed}"
  else
    echo "${standard}"
  fi
}

star_bam_exists() {
  [[ -f "$(star_bam_path "${1}")" ]]
}

log_step() {
  echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"
}

init_modules() {
  if command -v module >/dev/null 2>&1; then
    return 0
  fi
  local init_script
  for init_script in \
    "$(awk -f "${PARSE_YAML_AWK}" -v key="modules.init" "${CONFIG_FILE}" 2>/dev/null || true)" \
    "/apps/share/Modules/init/bash" \
    "/usr/share/Modules/init/bash"; do
    [[ -n "${init_script}" && -f "${init_script}" ]] || continue
    # shellcheck source=/dev/null
    source "${init_script}"
    return 0
  done
  echo "WARNING: could not initialize environment modules" >&2
}

load_module() {
  init_modules
  local mod
  mod="$(cfg "modules.${1}")"
  if [[ -n "${mod}" ]]; then
    if ! module load "${mod}"; then
      echo "ERROR: failed to load module '${mod}' (modules.${1})" >&2
      exit 1
    fi
    log_step "Loaded module: ${mod}"
  fi
}

load_modules() {
  local key
  for key in "$@"; do
    load_module "${key}"
  done
}

read_samples() {
  python3 - "${SAMPLES_FILE}" <<'PY'
import csv, sys
with open(sys.argv[1]) as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        print("\t".join([
            row["sample_id"],
            row["condition"],
            row["replicate"],
            row["species"],
            row["fastq_r1"],
            row["fastq_r2"],
        ]))
PY
}
