# Shared config loader for bulkRNAseq_mapping R steps.
suppressPackageStartupMessages({
  library(yaml)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

get_project_root <- function(cfg = NULL, config_path = NULL) {
  env_root <- Sys.getenv("PROJECT_ROOT", unset = "")
  if (nzchar(env_root)) {
    return(normalizePath(env_root, winslash = "/", mustWork = FALSE))
  }

  if (is.null(config_path) || !nzchar(config_path)) {
    config_path <- Sys.getenv("CONFIG_FILE", unset = "")
  }
  if (!nzchar(config_path)) {
    stop("PROJECT_ROOT or CONFIG_FILE must be set")
  }

  config_path <- normalizePath(config_path, winslash = "/", mustWork = TRUE)
  pr <- if (is.null(cfg)) "." else cfg$paths$project_root %||% "."

  if (is.null(pr) || pr == ".") {
    return(dirname(config_path))
  }
  if (grepl("^/", pr)) {
    return(normalizePath(pr, winslash = "/", mustWork = FALSE))
  }
  normalizePath(file.path(dirname(config_path), pr), winslash = "/", mustWork = FALSE)
}

load_config <- function(config_path = NULL) {
  if (is.null(config_path) || !nzchar(config_path)) {
    config_path <- Sys.getenv("CONFIG_FILE", unset = "")
  }
  if (!nzchar(config_path)) {
    stop("config path required (pass --config or set CONFIG_FILE)")
  }
  if (!file.exists(config_path)) {
    stop("config not found: ", config_path)
  }
  yaml::read_yaml(config_path)
}

mapping_step_dir <- function(cfg, step, default) {
  mapping <- cfg$mapping
  if (!is.null(mapping) && !is.null(mapping[[step]])) {
    return(mapping[[step]])
  }
  default
}

load_samples <- function(samples_path = NULL, cfg = NULL, config_path = NULL) {
  if (is.null(cfg)) cfg <- load_config(config_path)
  root <- get_project_root(cfg, config_path)
  if (is.null(samples_path)) {
    samples_path <- file.path(root, cfg$paths$samples)
  }
  samples <- read.delim(samples_path, stringsAsFactors = FALSE, check.names = FALSE)
  required <- c("sample_id", "condition", "replicate", "species", "fastq_r1", "fastq_r2")
  missing <- setdiff(required, colnames(samples))
  if (length(missing) > 0) {
    stop("samples.tsv missing columns: ", paste(missing, collapse = ", "))
  }
  samples
}

species_cfg <- function(cfg) {
  key <- tolower(cfg$project$species)
  if (!key %in% names(cfg$species)) {
    stop("Unknown species in config: ", cfg$project$species)
  }
  cfg$species[[key]]
}

result_dir <- function(cfg, step, config_path = NULL) {
  root <- get_project_root(cfg, config_path)
  out <- file.path(root, cfg$paths$results, step)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  out
}

log_step <- function(msg) {
  message("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] ", msg)
}

ensure_packages <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    stop("Missing R packages: ", paste(missing, collapse = ", "))
  }
  if ("dplyr" %in% packages && !"magrittr" %in% packages) {
    packages <- c("magrittr", packages)
  }
  for (pkg in packages) {
    suppressPackageStartupMessages(
      library(pkg, character.only = TRUE)
    )
  }
  invisible(packages)
}

build_gtf_symbol_map <- function(gtf_path) {
  if (!file.exists(gtf_path)) {
    stop("GTF not found: ", gtf_path)
  }
  lines <- grep("\tgene\t", readLines(gtf_path, warn = FALSE), value = TRUE)
  gene_ids <- sub('.*gene_id "([^"]+)".*', "\\1", lines)
  gene_names <- sub('.*gene_name "([^"]+)".*', "\\1", lines)
  invalid <- gene_names == lines
  gene_names[invalid] <- ""
  ens_base <- sub("\\.[0-9]+$", "", gene_ids)
  sym_df <- data.frame(ensembl = ens_base, symbol = gene_names, stringsAsFactors = FALSE)
  sym_df <- sym_df[sym_df$symbol != "", ]
  sym_df <- sym_df[!duplicated(sym_df$ensembl), ]
  stats::setNames(sym_df$symbol, sym_df$ensembl)
}

map_ensembl_to_symbol <- function(ensembl_ids, cfg) {
  sp <- species_cfg(cfg)
  ens_clean <- sub("\\.[0-9]+$", "", ensembl_ids)

  gtf_map <- build_gtf_symbol_map(sp$gtf)
  symbols <- gtf_map[ens_clean]
  symbols <- unname(symbols)
  symbols[is.na(symbols)] <- ""

  missing <- symbols == ""
  if (any(missing)) {
    org_db_name <- sp$org_db
    if (requireNamespace(org_db_name, quietly = TRUE)) {
      org_db <- get(org_db_name, envir = asNamespace(org_db_name))
      mapped <- AnnotationDbi::select(
        org_db,
        keys = unique(ens_clean[missing]),
        columns = "SYMBOL",
        keytype = "ENSEMBL"
      )
      mapped <- mapped[!is.na(mapped$SYMBOL) & mapped$SYMBOL != "", ]
      mapped <- mapped[!duplicated(mapped$ENSEMBL), ]
      org_symbols <- mapped$SYMBOL[match(ens_clean[missing], mapped$ENSEMBL)]
      org_symbols[is.na(org_symbols)] <- ""
      symbols[missing] <- org_symbols
    }
  }

  symbols
}

gene_label <- function(gene_ids, gene_symbols) {
  ifelse(is.na(gene_symbols) | gene_symbols == "", gene_ids, gene_symbols)
}
