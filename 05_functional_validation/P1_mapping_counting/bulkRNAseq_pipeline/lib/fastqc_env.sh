#!/usr/bin/env bash
# Run FastQC via Java directly (bypasses broken Perl/FindBin on some HPC nodes).
# shellcheck source=config.sh
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/config.sh"

FASTQC_ROOT=""

resolve_fastqc_root() {
  if [[ -n "${EBROOTFASTQC:-}" && -d "${EBROOTFASTQC}" ]]; then
    FASTQC_ROOT="${EBROOTFASTQC}"
    return 0
  fi
  if command -v fastqc >/dev/null 2>&1; then
    FASTQC_ROOT="$(dirname "$(command -v fastqc)")"
    return 0
  fi
  return 1
}

resolve_fastqc_cmd() {
  load_modules java fastqc

  if ! command -v java >/dev/null 2>&1; then
    echo "ERROR: java not found after loading modules.java" >&2
    exit 1
  fi

  if ! resolve_fastqc_root; then
    echo "ERROR: could not locate FastQC installation (EBROOTFASTQC unset)" >&2
    exit 1
  fi

  export CLASSPATH="${FASTQC_ROOT}:${FASTQC_ROOT}/htsjdk.jar:${FASTQC_ROOT}/jbzip2-0.9.jar:${FASTQC_ROOT}/cisd-jhdf5.jar"

  local ver
  ver="$(java -XX:+ExitOnOutOfMemoryError -Djava.awt.headless=true -Dfastqc.show_version=true \
    uk.ac.babraham.FastQC.FastQCApplication 2>&1 | head -1)"
  log_step "FastQC root: ${FASTQC_ROOT}"
  log_step "FastQC version: ${ver}"
}

run_fastqc() {
  if [[ -z "${FASTQC_ROOT}" ]]; then
    echo "ERROR: resolve_fastqc_cmd() must be called first" >&2
    exit 1
  fi

  local threads="" outdir=""
  local -a java_args files

  java_args=(
    -XX:+ExitOnOutOfMemoryError
    -XX:ParallelGCThreads=1
    -Djava.awt.headless=true
  )

  while [[ $# -gt 0 ]]; do
    case "$1" in
      -t|--threads)
        threads="$2"
        shift 2
        ;;
      -o|--outdir)
        outdir="$2"
        shift 2
        ;;
      *)
        files+=("$1")
        shift
        ;;
    esac
  done

  [[ -n "${outdir}" ]] && java_args+=("-Dfastqc.output_dir=${outdir}")
  [[ -n "${threads}" ]] && java_args+=("-Dfastqc.threads=${threads}")

  if [[ ${#files[@]} -eq 0 ]]; then
    echo "ERROR: no input files provided to run_fastqc" >&2
    exit 1
  fi

  java "${java_args[@]}" uk.ac.babraham.FastQC.FastQCApplication "${files[@]}"
}
