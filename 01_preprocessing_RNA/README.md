
# snRNA-seq Preprocessing and Cell-Type Annotation

## Overview

This directory contains scripts for preprocessing, quality control, integration, and cell-type annotation of the **RNA modality of the BrainVar single-nucleus multiome dataset** from the human prefrontal cortex (PFC).

Following alignment with Cell Ranger, transcriptomic data were processed using Seurat. Quality control and filtering of low-quality nuclei and doublets were performed at both individual-library and cross-library levels. Cell-type annotations were progressively refined through hierarchical integration across individual developmental periods, prenatal and postnatal stages, and major cell classes. Final annotations were manually curated using canonical marker genes and cross-validated against published single-nucleus transcriptomic reference datasets.

For detailed methods, filtering criteria, and analysis parameters, please refer to the Methods section of our manuscript.

## Workflow

The analysis pipeline includes initial data processing and quality control, followed by two major stages of integration and cell-type annotation.

### Initial Processing and Quality Control

Raw sequencing reads were aligned to the human reference genome (hg38; Ensembl release 107, GENCODE v41) using Cell Ranger (`cellranger count --include-introns`, v6.0.1).

1. **Library-level quality assessment:** Evaluate sequencing depth, estimated cell numbers, median gene and UMI counts, mitochondrial transcript percentages, and distributions of detected genes and reads. Exclude libraries with poor sequencing quality or insufficient nuclei.
2. **Doublet detection:** Predict doublets using scDblFinder and evaluate doublet-enriched clusters using AUCell scores derived from canonical cell-type marker genes.
3. **Low-quality nucleus filtering:** Remove nuclei with elevated mitochondrial transcript content and identify low-quality clusters based on depletion of high-quality-cell-associated flag genes.
4. **Cross-library quality control:** Reassess doublets and low-quality populations following integration to ensure consistent filtering across samples and developmental periods.

A total of 10 low-quality RNA libraries out of 147 generated libraries were excluded from downstream analyses.

### P1. Data Integration (`P1_integration/`)

This stage integrates transcriptomic profiles across libraries and developmental stages, supporting consistent identification of cell populations throughout the lifespan.

1. **Period-level integration:** Integrate libraries within individual developmental periods to identify major cell populations and evaluate cellular heterogeneity.
2. **Prenatal and postnatal integration:** Integrate datasets across prenatal and postnatal developmental stages to examine transcriptional relationships and refine cellular populations.
3. **Major cell-class integration:** Perform CCA- and MNN-based integration separately for excitatory neurons, inhibitory neurons, and non-neuronal cells.
4. **Lifespan-wide integration:** Integrate major cell classes across developmental periods P3–P15 using FastMNN to harmonize cell populations across the lifespan.
5. **Additional quality control:** Evaluate and remove remaining doublets and low-quality populations following integration, particularly within immature prenatal neuronal populations.

### P2. Cell-Type Annotation (`P2_annotation/`)

This stage performs hierarchical cell-type annotation and refinement across developmental periods and major cell classes.

1. **Period-level annotation:** Identify major cell classes and neuronal subtypes within individual developmental periods using canonical marker gene expression.
2. **Prenatal and postnatal annotation:** Refine cell-type identities across prenatal and postnatal developmental stages, accounting for differences in neuronal maturation and subtype specification.
3. **Major cell-class annotation:** Perform detailed annotation of excitatory neurons, inhibitory neurons, and non-neuronal populations following integration.
4. **Annotation harmonization:** Combine annotations across developmental periods and major cell classes to generate consistent cell-type labels.
5. **Annotation validation:** Cross-validate manually curated cell-type identities using label transfer from published prenatal and postnatal single-nucleus RNA-seq reference datasets.
6. **Visualization:** Generate UMAP embeddings, marker gene expression plots, and cell-type distributions across developmental stages.

## Input Data

The analyses require the following inputs:

- **Cell Ranger outputs:** Gene expression count matrices and sequencing quality metrics generated from the RNA modality of the BrainVar snMultiome dataset.
- **Sample metadata:** Library identifiers, donor information, developmental periods, and sequencing metadata.
- **Reference genome and annotations:** Human reference genome hg38 (Ensembl release 107; GENCODE v41).
- **Cell-type marker genes:** Canonical marker gene sets used for preliminary cell classification and doublet assessment.
- **Published reference datasets:** Previously annotated prenatal and postnatal single-nucleus transcriptomic datasets used for annotation validation.

## Output Data

The pipeline generates the following outputs:

- **Quality control summaries:** Library- and nucleus-level quality metrics, filtering results, and doublet predictions.
- **Filtered gene expression datasets:** Quality-controlled RNA expression matrices and Seurat objects.
- **Integrated Seurat objects:** Transcriptomic datasets integrated within developmental periods, prenatal/postnatal stages, and major cell classes.
- **Cell-type annotations:** Curated cell identities spanning neuronal and non-neuronal populations across the lifespan.
- **Annotation validation results:** Comparisons of manually curated cell identities with transferred annotations from published reference datasets.
- **Visualizations:** UMAP embeddings, marker gene expression plots, and cell-type distributions across developmental periods.

## Software and Dependencies

The primary software packages used in this workflow include:

| Software | Version | Purpose |
|---|---|---|
| Cell Ranger | 6.0.1 | Alignment and gene expression quantification |
| Seurat | 5.5.0 | Quality control, integration, clustering, and annotation |
| scDblFinder | See environment configuration | Computational doublet detection |
| AUCell | See environment configuration | Marker gene activity scoring and preliminary cell classification |
| FastMNN | See environment configuration | Integration across developmental periods |
| R | See environment configuration | Data processing and visualization |

Additional package dependencies and version information are provided in the repository's environment configuration files.

## Notes

- The RNA and ATAC modalities of the BrainVar snMultiome dataset were processed independently to maximize data retention and support modality-specific quality control.
- Quality control was conducted at both library and cross-library levels to remove low-quality nuclei and potential doublets.
- Doublet identification combined computational predictions from scDblFinder with marker gene enrichment and cluster-level assessment.
- Low-quality nuclei were identified using mitochondrial transcript content and expression of high-quality-cell-associated flag genes.
- Cell-type annotation followed a hierarchical strategy, progressing from individual developmental periods to prenatal/postnatal integration and lifespan-wide refinement within major cell classes.
- Final RNA-based annotations were used to support cross-modal annotation consistency with the ATAC modality.
- Some scripts include exploratory integration strategies, parameter evaluations, and intermediate annotation refinements. The exact settings used for the final analyses are documented in the accompanying manuscript.
- Large intermediate objects, raw sequencing data, and restricted donor-level information are not included in this repository.
