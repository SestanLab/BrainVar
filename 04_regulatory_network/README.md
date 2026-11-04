# Gene Regulatory Network Inference and Analysis

## Overview

This directory contains scripts for inferring and characterizing enhancer-driven gene regulatory networks (GRNs) across human prefrontal cortex (PFC) development using **SCENIC+** and the paired RNA and ATAC modalities of the BrainVar single-nucleus multiome dataset.

Using quality-controlled nuclei with both transcriptomic and chromatin accessibility profiles, we applied SCENIC+ to identify candidate cis-regulatory elements, infer transcription factor (TF)–enhancer–gene relationships, and construct enhancer-driven regulons (eRegulons). We subsequently quantified regulon activities and characterized their developmental dynamics across cell types and developmental periods, identifying shared and stage-specific regulatory programs associated with neuronal maturation.

For detailed methods, statistical criteria, and analysis parameters, please refer to the Methods section of our manuscript.

## Workflow

The regulatory network analysis is organized into two major stages.

### P1. SCENIC+ Regulatory Network Inference (`P1_scenicplus/`)

This stage preprocesses paired RNA and ATAC data, identifies candidate regulatory elements, and infers enhancer-driven gene regulatory networks using SCENIC+.

1. **ATAC data preparation:** Extract quality-controlled chromatin accessibility data from the BrainVar multiome dataset, retaining nuclei with both RNA and ATAC modalities.
2. **Topic modeling:** Generate cisTopic objects from peak-by-cell accessibility matrices and perform latent Dirichlet allocation (LDA) topic modeling using pycisTopic and MALLET. Evaluate candidate models to select the optimal topic number.
3. **Regulatory region identification:** Identify topic-associated regulatory regions using binarization approaches, including the top 3,000 regions and Otsu thresholding. Identify differentially accessible regions (DARs) using imputed accessibility and Wilcoxon tests.
4. **RNA preprocessing and multimodal integration:** Normalize gene expression matrices using CP10K and log transformation, and integrate RNA and ATAC information into a unified MuData object for SCENIC+ analysis.
5. **Enhancer-driven GRN inference:** Perform TF motif enrichment using pycistarget and infer region-to-gene and TF-to-gene associations to construct enhancer-driven regulons (eRegulons).
6. **Regulon activity scoring:** Calculate gene-based and region-based eRegulon activity scores using AUCell and binarize activity values to characterize regulon ON/OFF states across nuclei.
7. **Output preparation:** Generate processed SCENIC+ objects and regulon activity matrices for downstream exploration and comparison.

### P2. Regulon Exploration and Developmental Dynamics (`P2_regulon_exploration/`)

This stage characterizes inferred eRegulons and compares regulatory programs across developmental periods and neuronal populations.

1. **Regulon characterization:** Explore inferred eRegulons, TF targets, associated regulatory regions, and gene- and region-based regulon activities.
2. **Developmental comparisons:** Compare regulatory networks and regulon activity patterns between individual developmental periods.
3. **Cross-period integration:** Characterize shared and period-specific regulatory programs across multiple developmental stages.
4. **Temporal program association:** Examine the relationships between inferred eRegulons and the temporal gene expression programs identified using tradeSeq and Mfuzz.
5. **Visualization:** Generate regulon activity plots, TF–target summaries, and developmental comparisons to characterize regulatory dynamics across neuronal maturation.

## Input Data

The analyses require the following inputs:

- **Paired RNA and ATAC data:** Quality-controlled gene expression and chromatin accessibility matrices from nuclei with both modalities in the BrainVar snMultiome dataset.
- **Cell metadata:** Curated cell-type annotations, developmental period assignments, and associated nucleus-level metadata.
- **Chromatin accessibility regions:** Peak-by-cell matrices and genomic coordinates of accessible chromatin regions.
- **Reference genome and annotations:** Human reference genome hg38 and corresponding gene annotations.
- **Motif databases:** hg38-compatible transcription factor motif rankings and annotations used by pycistarget.
- **Temporal gene expression programs:** Mfuzz-defined temporal gene clusters from the temporal dynamics analysis, used for downstream associations with inferred regulatory networks.

## Output Data

The pipeline generates the following outputs:

- **cisTopic models:** Topic assignments, topic–region probabilities, and inferred accessibility topics.
- **Candidate regulatory regions:** Topic-associated genomic regions and differentially accessible regions.
- **Enhancer-driven regulatory networks:** Inferred TF–region–gene relationships and eRegulon definitions.
- **SCENIC+ objects:** Processed objects integrating RNA and ATAC information with inferred regulatory relationships.
- **Regulon activity matrices:** Gene-based and region-based AUCell scores and binarized regulon activity states.
- **Developmental regulatory comparisons:** Shared and stage-specific regulons, regulatory targets, and activity profiles across developmental periods.
- **Visualizations:** Regulon activity plots, TF–target summaries, and developmental comparisons.

## Software and Dependencies

The primary software tools used in this workflow include:

| Software | Version | Purpose |
|---|---|---|
| SCENIC+ | 1.0 | Enhancer-driven gene regulatory network inference |
| pycisTopic | See environment configuration | ATAC topic modeling and regulatory region identification |
| MALLET | See environment configuration | Latent Dirichlet allocation topic modeling |
| pycistarget | See environment configuration | Transcription factor motif enrichment |
| AUCell | See environment configuration | Regulon activity scoring |
| MuData | See environment configuration | Integration and handling of paired RNA and ATAC data |
| Python | See environment configuration | Regulatory network inference and analysis |
| R | See environment configuration | Data preparation, downstream comparisons, and visualization |

Additional software dependencies and version information are provided in the repository's environment configuration files.

## Notes

- Scripts are organized into two major stages (`P1`–`P2`), with filenames reflecting the analysis sequence.
- Regulatory network inference was performed using only nuclei with both RNA and ATAC modalities after quality control.
- ATAC topic modeling and differential accessibility analysis were used to identify candidate regulatory elements for downstream motif enrichment and regulatory inference.
- Inferred TF–region–gene relationships represent computationally predicted regulatory associations rather than experimentally validated direct interactions.
- Gene-based and region-based eRegulon activity scores were calculated using AUCell, with binarized scores used to characterize regulatory activity states.
- Some scripts support exploratory parameter evaluation, intermediate processing, and visualization.
- Large intermediate objects, reference databases, and restricted donor-level data are not included in this repository.
- Detailed methodological descriptions and analysis parameters are provided in the accompanying manuscript.
