#!/usr/bin/env Rscript
# Build count matrix from featureCounts output.
# Primary gene column uses gene symbol, falling back to Ensembl gene_id when missing.
args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[[1]] else Sys.getenv("CONFIG_FILE", unset = "")

pipeline_root <- Sys.getenv("PIPELINE_ROOT", unset = "")
if (!nzchar(pipeline_root)) {
  script_path <- sub("--file=", "", commandArgs(trailingOnly = FALSE)[grep("--file=", commandArgs(trailingOnly = FALSE))])
  pipeline_root <- normalizePath(file.path(dirname(normalizePath(script_path)), ".."), winslash = "/")
}
source(file.path(pipeline_root, "lib", "config.R"))

cfg <- load_config(config_path)
samples <- load_samples(cfg = cfg, config_path = config_path)
sp <- species_cfg(cfg)

fc_step <- mapping_step_dir(cfg, "featurecounts", "04_featurecounts")
cm_step <- mapping_step_dir(cfg, "count_matrix", "05_count_matrix")
out_dir <- result_dir(cfg, cm_step, config_path)

ensure_packages(c("dplyr", "readr", "tibble"))

fc_file <- file.path(
  get_project_root(cfg, config_path),
  cfg$paths$results,
  fc_step,
  "all_samples.counts.txt"
)
if (!file.exists(fc_file)) {
  stop("featureCounts output not found: ", fc_file)
}

log_step("Reading featureCounts output")
raw <- read.delim(fc_file, comment.char = "#", check.names = FALSE, stringsAsFactors = FALSE)

meta_cols <- c("Geneid", "Chr", "Start", "End", "Strand", "Length")
count_cols <- setdiff(colnames(raw), meta_cols)

colnames(raw)[colnames(raw) %in% count_cols] <- vapply(
  count_cols,
  function(col) {
    bam_path <- sub("\\.bam$", "", col)
    parent_dir <- basename(dirname(bam_path))
    if (parent_dir %in% samples$sample_id) {
      return(parent_dir)
    }
    bam_name <- basename(bam_path)
    matched <- samples$sample_id[grepl(bam_name, samples$sample_id, fixed = TRUE)]
    if (length(matched) == 1) matched else col
  },
  character(1)
)

count_matrix <- raw %>%
  dplyr::select(Geneid, dplyr::all_of(samples$sample_id)) %>%
  tibble::column_to_rownames("Geneid") %>%
  as.matrix()

gene_ids <- rownames(count_matrix)
gene_symbols <- map_ensembl_to_symbol(gene_ids, cfg)
labels <- gene_label(gene_ids, gene_symbols)

annotated_matrix <- data.frame(
  gene = labels,
  gene_id = gene_ids,
  gene_symbol = gene_symbols,
  count_matrix,
  check.names = FALSE,
  row.names = NULL
)

saveRDS(count_matrix, file.path(out_dir, "count_matrix.rds"))
write.csv(annotated_matrix, file.path(out_dir, "count_matrix.csv"), row.names = FALSE)

sample_metadata <- samples %>%
  dplyr::select(sample_id, condition, replicate, species)

write.csv(sample_metadata, file.path(out_dir, "sample_metadata.csv"), row.names = FALSE)

n_labeled <- sum(labels != gene_ids)
log_step(paste(
  "Count matrix saved:", nrow(count_matrix), "genes x", ncol(count_matrix), "samples;",
  n_labeled, "with gene symbol,", sum(labels == gene_ids), "using gene_id fallback"
))
