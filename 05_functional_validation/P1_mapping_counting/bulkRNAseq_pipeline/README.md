# bulkRNAseq_mapping

Single-command bulk RNA-seq mapping: **FastQC → STAR → featureCounts → count matrix**.

Edit `config.yaml` and `samples.tsv` in your project directory, then run:

```bash
bulkRNAseq_mapping --config /path/to/project/config.yaml
```

## Setup

Add the pipeline `bin` directory to your `PATH`, or call it with the full path:

```bash
export PATH="/home/yl2699/wkproject/wet-lab/TWIST2/bulkRNAseq_pipeline/bin:$PATH"
```

Copy the example config and samples file into your project:

```bash
cp bulkRNAseq_pipeline/config/config.yaml.example my_project/config.yaml
cp bulkRNAseq_pipeline/config/samples.tsv.example my_project/samples.tsv
```

Edit `config.yaml` (reference paths, Slurm resources, modules) and `samples.tsv` (FASTQ paths).

### Path layout

`paths.rawdata` should be an **absolute path** to the FASTQ directory when raw data lives outside the project folder:

```yaml
paths:
  project_root: "."
  rawdata: "/nfs/roberts/pi/pi_ns44/yl2699/data/my_experiment/fastq"
  samples: "samples.tsv"
  results: "results"
```

In `samples.tsv`, `fastq_r1` / `fastq_r2` are **relative to `paths.rawdata`**:

```text
Sample1  Ctrl  R1  Human  Sample1/Sample1_R1.fastq.gz  Sample1/Sample1_R2.fastq.gz
```

You can also use **absolute FASTQ paths** directly in `samples.tsv` if needed.

## Slurm

From your project directory:

```bash
cd /path/to/project
sbatch /path/to/bulkRNAseq_pipeline/slurm/bulkRNAseq_mapping.slurm
```

Update `#SBATCH` lines in the Slurm script or set `slurm.*` keys in `config.yaml` to match your cluster.

## Outputs

Under `results/` (configurable via `paths.results`):

| Step | Directory | Key output |
|------|-----------|------------|
| FastQC | `01_fastqc/` | `*_fastqc.zip` |
| STAR | `03_star/<sample_id>/` | `Aligned.sortedByCoord.out.bam` |
| featureCounts | `04_featurecounts/` | `all_samples.counts.txt` |
| Count matrix | `05_count_matrix/` | `count_matrix.csv`, `count_matrix.rds` |

Directory names default to match the TWIST2 downstream pipeline. Override with the `mapping:` section in `config.yaml`.

## Count matrix gene labels

`count_matrix.csv` has a primary `gene` column:

- **gene symbol** when available (from GTF `gene_name`, with optional `org.*.eg.db` fallback)
- **Ensembl gene_id** when symbol is missing

`gene_id` and `gene_symbol` columns are also included. `count_matrix.rds` keeps Ensembl IDs as row names for DESeq2 compatibility.

## Resume / skip steps

Completed steps are skipped automatically (existing FastQC zip, BAM, etc.). To rerun only part of the pipeline:

```bash
bulkRNAseq_mapping --config config.yaml --skip-fastqc --skip-star
```

Options: `--skip-fastqc`, `--skip-star`, `--skip-featurecounts`, `--skip-count-matrix`

## TWIST2 project

The TWIST2 project config at the repo root already works with this tool:

```bash
cd /home/yl2699/wkproject/wet-lab/TWIST2
bulkRNAseq_mapping --config config.yaml
```

Downstream analysis (`pipeline/scripts/06_*` onward) reads from the same `results/` layout.

## Requirements

- HPC modules: Java, FastQC, STAR, Subread (see `modules:` in config)
- R conda env with `yaml`, `dplyr`, `readr`, `tibble` (for count matrix step)
- `samples.tsv` columns: `sample_id`, `condition`, `replicate`, `species`, `fastq_r1`, `fastq_r2`
