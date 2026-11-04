#!/bin/bash
#SBATCH --job-name=bulkRNAseq_mapping
#SBATCH --output=results/logs/bulkRNAseq_mapping_%j.out
#SBATCH --error=results/logs/bulkRNAseq_mapping_%j.err
#SBATCH --time=24:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=20
#SBATCH --partition=priority
#SBATCH --account=prio_ns44

set -euo pipefail

# Submit from your project directory (where config.yaml lives):
#   cd /path/to/project
#   sbatch /path/to/bulkRNAseq_pipeline/slurm/bulkRNAseq_mapping.slurm

PROJECT_DIR="${SLURM_SUBMIT_DIR:-$(pwd)}"
PIPELINE_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

cd "${PROJECT_DIR}"
mkdir -p results/logs

export PATH="${PIPELINE_ROOT}/bin:${PATH}"

/nfs/roberts/pi/pi_ns44/yl2699/wet-lab/TWIST2/bulkRNAseq_pipeline/bin/bulkRNAseq_mapping --config "${PROJECT_DIR}/config.yaml"
