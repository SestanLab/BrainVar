# snATAC-seq Preprocessing and Cell-Type Annotation

## Overview

This directory contains scripts for preprocessing, quality control, integration, and cell-type annotation of the chromatin accessibility (ATAC) modality of the BrainVar single-nucleus multiome dataset from the human prefrontal cortex (PFC).

Following alignment with Cell Ranger ATAC, chromatin accessibility data were processed using ArchR. Quality control and filtering of low-quality nuclei and doublets were performed hierarchically at the individual library, developmental period, prenatal/postnatal, and major cell-class levels. Cell-type annotations were progressively refined across developmental periods and major cell classes, with cross-modal consistency assessed using matched snRNA-seq annotations. Finally, cleaned ArchR projects were generated at multiple resolutions, including projects containing both RNA and ATAC modalities for downstream SCENIC+ gene regulatory network analyses.

For detailed methods, filtering criteria, and analysis parameters, please refer to the Methods section of our manuscript.

## Workflow

The preprocessing pipeline is organized into three major stages.

### P1. Quality Control (`P1_QC/`)

This stage evaluates snATAC-seq data quality and removes low-quality libraries, nuclei, and potential doublets.

1. **Library-level quality control:** Examine Cell Ranger ATAC sequencing metrics, fragment counts, transcription start site (TSS) enrichment, and cellular heterogeneity to identify and exclude low-quality libraries.
2. **Initial ArchR processing:** Generate ArchR Arrow files and projects for individual libraries and developmental periods, including genome-wide tile matrices and dimensionality reduction.
3. **Nucleus-level quality control:** Evaluate ATAC quality metrics and identify low-quality nuclei through filtering thresholds and cluster-level inspection.
4. **Doublet filtering:** Examine doublet predictions, including those derived from matched snRNA-seq data, and exclude doublet-enriched clusters.
5. **Period-level integration and visualization:** Integrate libraries within each developmental period using Harmony and visualize QC metrics and marker gene activity to identify remaining low-quality populations.

### P2. Integration and Cell-Type Annotation (`P2_Integration_annotation/`)

This stage performs hierarchical integration, clustering, and cell-type annotation across developmental stages and major cell classes.

1. **Period-level annotation:** Identify major cell classes within individual developmental periods using clustering and canonical marker gene activity.
2. **Cross-modal annotation consistency:** Compare and reconcile snRNA-seq and snATAC-seq annotations, retaining RNA-derived labels for shared nuclei and ATAC-derived labels for ATAC-only nuclei.
3. **Major cell-class refinement:** Subset excitatory neurons, inhibitory neurons, and non-neuronal populations for reclustering, quality assessment, and annotation refinement.
4. **Prenatal and postnatal integration:** Merge datasets across prenatal or postnatal developmental periods and refine cell-type identities within major cell classes.
5. **Lifespan-wide integration:** Integrate datasets across all developmental periods within major cell classes, followed by clustering, annotation refinement, and metadata harmonization.
6. **Chromatin accessibility matrix generation:** Generate peak-based accessibility matrices for downstream analyses and cross-modal comparisons.

### P3. Generation of Cleaned Analysis Objects (`P3_Generate_cleanversion_obj/`)

This stage generates finalized ArchR projects incorporating quality-controlled nuclei and curated cell-type annotations.

1. **Period-level projects:** Generate cleaned ArchR projects for individual developmental periods.
2. **Major cell-class projects:** Generate cleaned projects for excitatory neurons, inhibitory neurons, and non-neuronal cells.
3. **Full dataset project:** Assemble the final ArchR project containing quality-controlled nuclei across the lifespan.
4. **SCENIC+ input preparation:** Generate period-specific projects containing both RNA and ATAC modalities for downstream SCENIC+ gene regulatory network inference.

## Input Data

The pipeline requires the following inputs:

- **Cell Ranger ATAC outputs:** Fragment files, peak-barcode matrices, and sequencing quality metrics generated using Cell Ranger ATAC (v2.0.0).
- **Sample metadata:** Library identifiers, donor information, developmental periods, and relevant sequencing metadata.
- **Reference genome and annotations:** Human reference genome hg38 (Ensembl release 107; GENCODE v41).
- **snRNA-seq annotations:** Cell-type annotations and doublet predictions from the matched transcriptomic modality, used for cross-modal annotation consistency and filtering.

Raw sequencing data and processed datasets are available through the resources described in the main repository README, subject to applicable data access requirements.

## Output Data

The pipeline generates the following outputs:

- **Quality control summaries:** Library- and nucleus-level quality metrics, filtering results, and doublet assessments.
- **Filtered ArchR projects:** Quality-controlled chromatin accessibility datasets organized by library, developmental period, and major cell class.
- **Cell-type annotations:** Curated cell identities with consistent annotation across RNA and ATAC modalities.
- **Chromatin accessibility matrices:** Genome-wide tile matrices and peak-based accessibility matrices for downstream analyses.
- **Final integrated projects:** Cleaned ArchR projects spanning individual developmental periods, major cell classes, and the full lifespan.
- **SCENIC+ input projects:** Processed projects containing both transcriptomic and chromatin accessibility information for downstream gene regulatory network inference.

## Software and Dependencies

The primary software tools used in this workflow include:

| Software | Version | Purpose |
|---|---|---|
| Cell Ranger ATAC | 2.0.0 | Alignment and initial processing of snATAC-seq reads |
| ArchR | 1.0.2 | Quality control, dimensionality reduction, integration, and annotation |
| Harmony | See environment configuration | Batch integration across libraries and developmental periods |
| R | See environment configuration | Data processing, statistical analyses, and visualization |

Additional R package dependencies and version information are provided in the repository's environment configuration files.

## Notes

- Scripts are organized according to the major processing stages (`P1`–`P3`), with filenames reflecting the analysis sequence.
- Some scripts are used for exploratory quality assessment, parameter evaluation, and intermediate annotation refinement.
- Large intermediate objects, raw sequencing files, and restricted donor-level data are not included in this repository.
- Execution may require adapting input/output paths and computational resources to the user's environment.
- Detailed methodological descriptions and filtering criteria are provided in the accompanying manuscript.
