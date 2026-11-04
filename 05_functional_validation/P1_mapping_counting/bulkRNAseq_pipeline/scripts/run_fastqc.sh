#!/usr/bin/env bash
# FastQC on all paired-end FASTQ files.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../lib/fastqc_env.sh
source "${SCRIPT_DIR}/../lib/fastqc_env.sh"

OUT_DIR="${FASTQC_DIR}"
THREADS="$(cfg fastqc.threads)"
EXTRA_ARGS="$(cfg fastqc.extra_args)"

ensure_dir "${OUT_DIR}"
resolve_fastqc_cmd

log_step "Starting FastQC -> ${OUT_DIR}"

while IFS=$'\t' read -r sample_id condition replicate species fq1 fq2; do
  for fq_path in "${fq1}" "${fq2}"; do
    fq="$(resolve_fastq_path "${fq_path}")"
    if [[ ! -f "${fq}" ]]; then
      echo "WARNING: FASTQ not found, skipping: ${fq}" >&2
      continue
    fi
    base=$(basename "${fq}" .fastq.gz)
    base=$(basename "${base}" .fq.gz)
    if [[ -f "${OUT_DIR}/${base}_fastqc.zip" ]]; then
      log_step "FastQC: ${sample_id} $(basename "${fq}") already done, skipping."
      continue
    fi
    log_step "FastQC: ${sample_id} $(basename "${fq}")"
    # shellcheck disable=SC2086
    run_fastqc -t "${THREADS}" -o "${OUT_DIR}" ${EXTRA_ARGS} "${fq}"
  done
done < <(read_samples)

log_step "FastQC complete."
