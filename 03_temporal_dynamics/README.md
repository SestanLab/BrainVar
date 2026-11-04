# Temporal Gene Expression Dynamics and Module Preservation

## Overview

This directory contains scripts for characterizing temporal gene expression dynamics and evaluating the conservation of temporal programs across neuronal and glial cell types during human PFC development and aging.

Using a pseudolineage framework that connects immature prenatal neurons with their corresponding mature neuronal subtypes, we identified temporally dynamic genes using **tradeSeq** and grouped them into temporal expression programs based on their developmental trajectories using **Mfuzz**. These Mfuzz-defined gene clusters were subsequently used as **predefined modules in hdWGCNA** to characterize co-expression network properties, identify hub genes, and evaluate module preservation across cell types. This framework enabled us to investigate shared and cell-type-specific molecular programs underlying neuronal maturation.

For detailed methods, statistical criteria, and analysis parameters, please refer to the Methods section of our manuscript.

## Workflow

The analysis pipeline is organized into three major stages.

### P1. Identification of Temporal Gene Expression Programs (`P1_mfuzz_clustering/`)

This stage identifies genes with significant temporal expression changes and groups them into programs with similar developmental trajectories.

1. **Pseudolineage construction:** Organize nuclei into major neuronal and glial pseudolineages spanning prenatal and postnatal development, incorporating immature prenatal neuronal populations into appropriate lineages to reconstruct continuous maturation trajectories.
2. **Identification of temporally dynamic genes:** Generate pseudobulk expression matrices for each pseudolineage, filter lowly expressed genes using edgeR, and identify temporally dynamic genes using tradeSeq with developmental period as a pseudotime-like covariate.
3. **Temporal expression clustering:** Cluster temporally dynamic genes using Mfuzz based on smoothed pseudobulk expression trajectories across developmental periods.
4. **Parameter optimization:** Evaluate fuzzification parameters, cluster numbers, and clustering robustness to identify biologically interpretable temporal expression programs.
5. **Cross-lineage comparison:** Compare temporally dynamic genes and their expression patterns across pseudolineages to identify shared and lineage-specific maturation dynamics.

### P2. Co-expression Network and Hub Gene Analysis (`P2_hdWGCNA/`)

This stage uses the temporal gene clusters identified by Mfuzz as predefined modules in hdWGCNA to characterize their co-expression network properties and identify hub genes.

1. **Customized module assignment:** Import Mfuzz-defined temporal gene clusters as predefined modules in hdWGCNA, preserving their original gene memberships rather than performing de novo module identification.
2. **Co-expression network analysis:** Construct gene co-expression networks and calculate module-level connectivity statistics to characterize the network organization of each temporal program.
3. **Hub gene identification:** Identify highly connected genes within each predefined temporal module based on intramodular connectivity and module membership.
4. **Module characterization:** Calculate module eigengenes and summarize the transcriptional activity of each temporal program across developmental periods.
5. **Visualization:** Generate module eigengene trajectories, average expression profiles, and hub gene visualizations to characterize temporal patterns.

### P3. Cross-Cell-Type Module Conservation and Functional Characterization (`P3_celltype_conversation/`)

This stage evaluates the conservation and divergence of Mfuzz-defined temporal programs across neuronal populations and characterizes their associated biological functions.

1. **Hub gene validation:** Examine developmental expression patterns of representative hub genes across independent public transcriptomic datasets.
2. **Functional enrichment:** Perform Gene Ontology (GO) enrichment analysis to characterize biological processes associated with temporal programs and their hub genes.
3. **Hub gene overlap:** Quantify shared and cell-type-specific hub genes across lineages and temporal modules using Jaccard similarity.
4. **Module preservation:** Project predefined temporal modules from L2/3 IT neurons onto other lineages and evaluate the preservation of their co-expression network properties using hdWGCNA, including permutation-based preservation Z-scores.
5. **Cell-type-specific temporal programs:** Compare developmental expression trajectories and functional enrichment across neuronal lineages, with particular emphasis on the perinatal transition.
6. **Visualization:** Generate module preservation summaries, hub gene overlap plots, developmental trajectory heatmaps, and representative gene expression plots.

## Input Data

The analyses require the following inputs:

- **Processed snRNA-seq data:** Quality-controlled gene expression matrices and cell-type annotations derived from the RNA modality of the BrainVar snMultiome dataset.
- **Pseudolineage metadata:** Cell identities, developmental period assignments, and pseudolineage classifications, including immature prenatal neuronal populations.
- **Pseudobulk expression matrices:** Gene expression count matrices aggregated by pseudolineage and developmental period.
- **Mfuzz-defined temporal modules:** Temporal gene clusters identified in P1, used as predefined modules for subsequent hdWGCNA analyses.
- **External reference datasets:** Publicly available transcriptomic datasets used for validation of selected gene expression trajectories.
- **Gene annotations:** Gene identifiers and functional annotation resources for GO enrichment analyses.

## Output Data

The pipeline generates the following outputs:

- **Temporally dynamic gene sets:** Lists of genes exhibiting significant developmental expression changes within individual pseudolineages.
- **Temporal gene expression programs:** Mfuzz-defined gene clusters, including gene memberships and developmental expression profiles.
- **Co-expression network results:** Network connectivity statistics, module eigengenes, and hub genes calculated for predefined temporal modules using hdWGCNA.
- **Module preservation statistics:** Preservation Z-scores and summary statistics describing the conservation of temporal module co-expression networks across cell types.
- **Cross-cell-type comparisons:** Hub gene overlap statistics, shared and cell-type-specific gene sets, and temporal expression comparisons.
- **Functional enrichment results:** GO enrichment tables describing biological processes associated with temporal programs and their hub genes.
- **Visualizations:** Temporal expression trajectories, module eigengene plots, hub gene overlap plots, preservation summaries, and representative gene expression heatmaps.

## Software and Dependencies

The primary software packages used in this workflow include:

| Software | Version | Purpose |
|---|---|---|
| R | See environment configuration | Data processing, statistical analyses, and visualization |
| Seurat | See environment configuration | Single-nucleus data handling and pseudolineage organization |
| edgeR | 4.2.2 | Filtering of lowly expressed genes |
| tradeSeq | 1.18.0 | Identification of temporally dynamic genes |
| Mfuzz | 2.64.0 | Identification of temporal gene expression programs |
| hdWGCNA | See environment configuration | Network characterization, hub gene analysis, and module preservation using predefined temporal modules |

Additional package dependencies and version information are provided in the repository's environment configuration files.

## Notes

- Scripts are organized according to three major stages (`P1`–`P3`), with filenames reflecting the analysis sequence.
- Pseudolineages were constructed to represent continuous neuronal maturation trajectories, incorporating immature prenatal neurons when subtype identity could not be reliably resolved.
- **Temporal gene programs were defined by Mfuzz clustering, not by de novo WGCNA module detection.** The Mfuzz-defined clusters were supplied to hdWGCNA as customized modules for co-expression network characterization, hub gene identification, and module preservation analysis.
- Cross-cell-type module preservation was evaluated using L2/3 IT neurons as the reference, with 250 permutations used to estimate preservation statistics.
- Some scripts support exploratory parameter evaluation, robustness assessment, and intermediate visualization.
- Large intermediate objects and restricted donor-level data are not included in this repository.
- Detailed methodological descriptions and statistical thresholds are provided in the accompanying manuscript.
