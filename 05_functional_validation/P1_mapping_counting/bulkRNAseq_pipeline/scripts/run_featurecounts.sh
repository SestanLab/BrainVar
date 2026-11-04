#!/usr/bin/env bash
# featureCounts gene-level quantification.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../lib/config.sh
source "${SCRIPT_DIR}/../lib/config.sh"

OUT_DIR="${FEATURECOUNTS_DIR}"
GTF="$(species_cfg gtf)"
THREADS="$(cfg featurecounts.threads)"
FEATURE_TYPE="$(cfg featurecounts.feature_type)"
ATTRIBUTE="$(cfg featurecounts.attribute)"
STRAND="$(cfg featurecounts.strand)"
EXTRA_ARGS="$(cfg featurecounts.extra_args)"

ensure_dir "${OUT_DIR}"
load_module subread

FC_ARGS=(
  -T "${THREADS}"
  -a "${GTF}"
  -o "${OUT_DIR}/all_samples.counts.txt"
  -t "${FEATURE_TYPE}"
  -g "${ATTRIBUTE}"
  -s "${STRAND}"
  -p
)

if [[ -n "${EXTRA_ARGS}" ]]; then
  # shellcheck disable=SC2206
  FC_ARGS+=(${EXTRA_ARGS})
fi

BAM_LIST=()
while IFS=$'\t' read -r sample_id _ _ _ _ _; do
  BAM="$(star_bam_path "${sample_id}")"
  if [[ ! -f "${BAM}" ]]; then
    echo "WARNING: BAM not found for ${sample_id}: ${BAM}" >&2
    continue
  fi
  BAM_LIST+=("${BAM}")
done < <(read_samples)

if [[ ${#BAM_LIST[@]} -eq 0 ]]; then
  echo "ERROR: No BAM files found for featureCounts." >&2
  exit 1
fi

log_step "Running featureCounts on ${#BAM_LIST[@]} samples"
featureCounts "${FC_ARGS[@]}" "${BAM_LIST[@]}"

while IFS=$'\t' read -r sample_id _ _ _ _ _; do
  BAM="$(star_bam_path "${sample_id}")"
  [[ -f "${BAM}" ]] || continue
  featureCounts "${FC_ARGS[@]}" -o "${OUT_DIR}/${sample_id}.counts.txt" "${BAM}"
done < <(read_samples)

log_step "featureCounts complete -> ${OUT_DIR}/all_samples.counts.txt"
