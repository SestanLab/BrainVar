#!/bin/bash
#SBATCH --job-name=P10_THRB_CRE_accessibility
#SBATCH --output=P10_THRB_CRE_accessibility_%j.out
#SBATCH --error=P10_THRB_CRE_accessibility_%j.err
#SBATCH --time=06:00:00
#SBATCH --mem=40G
#SBATCH --cpus-per-task=8
#SBATCH --partition=priority
#SBATCH --account=prio_ns44

set -euo pipefail

module purge
module load deepTools/3.5.5-gfbf-2024a

BW_DIR="/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-ATAC/ArchRProj/mergebyPeriod/P10/GroupBigWigs/atac_celltype_v2"
REGIONS="/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-RNA-V2/data/RA-TH-interaction/RARB_THRB_linkedCRE/P10_RARB_regulated_CREs_hg38.bed"
OUT_DIR="/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-RNA-V2/data/RA-TH-interaction/RARB_THRB_linkedCRE/P10_RARB_CRE_accessibility"

UPSTREAM=2000
DOWNSTREAM=2000
BIN_SIZE=25
THREADS="${SLURM_CPUS_PER_TASK:-8}"

mkdir -p "$OUT_DIR"

if [[ ! -s "$REGIONS" ]]; then
  echo "ERROR: BED file is missing or empty: $REGIONS" >&2
  exit 1
fi

if [[ ! -d "$BW_DIR" ]]; then
  echo "ERROR: BigWig directory does not exist: $BW_DIR" >&2
  exit 1
fi

mapfile -t BW_FILES < <(
  find "$BW_DIR" -maxdepth 1 -type f -name '*.bw' -print | sort
)

if [[ "${#BW_FILES[@]}" -eq 0 ]]; then
  echo "ERROR: No BigWig files found in: $BW_DIR" >&2
  exit 1
fi

SAMPLE_LABELS=()
for bw in "${BW_FILES[@]}"; do
  label="$(basename "$bw")"
  label="${label%-TileSize-100-normMethod-ReadsInTSS-ArchR.bw}"
  SAMPLE_LABELS+=("$label")
done

MATRIX_GZ="$OUT_DIR/P10_RARB_CRE_accessibility_matrix.gz"
MATRIX_TAB="$OUT_DIR/P10_RARB_CRE_accessibility_matrix.tab"
SORTED_BED="$OUT_DIR/P10_RARB_CREs_sorted_by_accessibility.bed"
HEATMAP_PDF="$OUT_DIR/P10_RARB_CRE_accessibility_heatmap.pdf"
HEATMAP_PNG="$OUT_DIR/P10_RARB_CRE_accessibility_heatmap.png"
SAMPLE_TABLE="$OUT_DIR/P10_RARB_CRE_BigWig_samples.tsv"

printf 'sample\tbigwig\n' > "$SAMPLE_TABLE"
for i in "${!BW_FILES[@]}"; do
  printf '%s\t%s\n' "${SAMPLE_LABELS[$i]}" "${BW_FILES[$i]}" >> "$SAMPLE_TABLE"
done

echo "Found ${#BW_FILES[@]} BigWig files."
echo "Computing accessibility matrix around THRB-regulated CRE centers."

computeMatrix reference-point \
  --referencePoint center \
  --regionsFileName "$REGIONS" \
  --scoreFileName "${BW_FILES[@]}" \
  --samplesLabel "${SAMPLE_LABELS[@]}" \
  --beforeRegionStartLength "$UPSTREAM" \
  --afterRegionStartLength "$DOWNSTREAM" \
  --binSize "$BIN_SIZE" \
  --missingDataAsZero \
  --sortRegions descend \
  --sortUsing mean \
  --numberOfProcessors "$THREADS" \
  --outFileName "$MATRIX_GZ" \
  --outFileNameMatrix "$MATRIX_TAB" \
  --outFileSortedRegions "$SORTED_BED"

echo "Creating PDF heatmap."

plotHeatmap \
  --matrixFile "$MATRIX_GZ" \
  --outFileName "$HEATMAP_PDF" \
  --outFileSortedRegions "$SORTED_BED" \
  --sortRegions keep \
  --colorMap YlGnBu \
  --missingDataColor white \
  --heatmapHeight 12 \
  --heatmapWidth 18 \
  --whatToShow 'heatmap and colorbar' \
  --regionsLabel 'RARB-regulated CREs' \
  --xAxisLabel 'Distance from CRE center (bp)' \
  --plotTitle 'P10 accessibility around RARB-regulated CREs'

echo "Creating PNG heatmap."

plotHeatmap \
  --matrixFile "$MATRIX_GZ" \
  --outFileName "$HEATMAP_PNG" \
  --sortRegions keep \
  --colorMap YlGnBu \
  --missingDataColor white \
  --heatmapHeight 12 \
  --heatmapWidth 18 \
  --whatToShow 'heatmap and colorbar' \
  --regionsLabel 'RARB-regulated CREs' \
  --xAxisLabel 'Distance from CRE center (bp)' \
  --plotTitle 'P10 accessibility around RARB-regulated CREs' \
  --dpi 300

echo "Completed."
echo "Compressed deepTools matrix: $MATRIX_GZ"
echo "Tab-delimited signal matrix: $MATRIX_TAB"
echo "Sorted regions: $SORTED_BED"
echo "PDF heatmap: $HEATMAP_PDF"
echo "PNG heatmap: $HEATMAP_PNG"

