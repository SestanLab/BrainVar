#!/usr/bin/env bash
# STAR paired-end alignment per sample.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../lib/config.sh
source "${SCRIPT_DIR}/../lib/config.sh"

OUT_BASE="${STAR_DIR}"
STAR_INDEX="$(species_cfg star_index)"
GTF="$(species_cfg gtf)"
THREADS="$(cfg star.threads)"

ensure_dir "${OUT_BASE}"
load_module star

if [[ ! -d "${STAR_INDEX}" ]]; then
  echo "ERROR: STAR index not found: ${STAR_INDEX}" >&2
  echo "Update config.yaml species.$(resolve_species_key).star_index" >&2
  exit 1
fi

STAR_ARGS=(
  --runThreadN "${THREADS}"
  --genomeDir "${STAR_INDEX}"
  --sjdbGTFfile "${GTF}"
  --outFilterMultimapNmax "$(cfg star.out_filter_multimap_nmax)"
  --alignSJoverhangMin "$(cfg star.align_sjoverhang_min)"
  --alignSJDBoverhangMin "$(cfg star.align_sjdboverhang_min)"
  --outFilterMismatchNmax "$(cfg star.out_filter_mismatch_nmax)"
  --outFilterMismatchNoverLmax "$(cfg star.out_filter_mismatch_nover_lmax)"
  --alignIntronMax "$(cfg star.align_introns_max)"
  --alignMatesGapMax "$(cfg star.align_mates_gap_max)"
  --outSAMtype BAM SortedByCoordinate
  --readFilesCommand zcat
  --quantMode GeneCounts
)

EXTRA_ARGS="$(cfg star.extra_args)"
if [[ -n "${EXTRA_ARGS}" ]]; then
  # shellcheck disable=SC2206
  STAR_ARGS+=(${EXTRA_ARGS})
fi

while IFS=$'\t' read -r sample_id condition replicate species fq1 fq2; do
  FQ1="$(resolve_fastq_path "${fq1}")"
  FQ2="$(resolve_fastq_path "${fq2}")"
  OUT_DIR="${OUT_BASE}/${sample_id}"

  if [[ ! -f "${FQ1}" || ! -f "${FQ2}" ]]; then
    echo "WARNING: FASTQ missing for ${sample_id}, skipping." >&2
    continue
  fi

  if star_bam_exists "${sample_id}"; then
    log_step "STAR: ${sample_id} already aligned, skipping."
    continue
  fi

  ensure_dir "${OUT_DIR}"
  log_step "STAR alignment: ${sample_id}"

  STAR "${STAR_ARGS[@]}" \
    --readFilesIn "${FQ1}" "${FQ2}" \
    --outFileNamePrefix "${OUT_DIR}/"
done < <(read_samples)

log_step "STAR alignment complete."
