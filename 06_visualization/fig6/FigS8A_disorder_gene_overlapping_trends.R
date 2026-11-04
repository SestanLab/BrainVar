##################################################
## Project: bv fig1
## Script purpose: check gex of example genes for specific biological process
## Date: October 01, 2025
## Author: Yuting Liu
##################################################


## Section: set env
##################################################
setwd("/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-RNA-V2")


library(Seurat)

library(tidyverse)
library(paletteer)
library(pheatmap)
library(RColorBrewer)
library(ggrepel)
library(readxl)
library(openxlsx)

source('../Functions/Seuart/Custom_theme.R')
load('../Functions/Seuart/prettyrainbow-colpalette.RData')
source('../Functions/Seuart/BV_colorpalette.R')


set.seed(1)

##################################################
## Section: load trend and axis genes
##################################################
# hubs module assignment
hub.df <- readRDS('data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.rds')




disorder.raw <- read_excel(
  "../BrainVar2-ATAC/data/disorder_genes/260610-DiseaseGeneList (1).xlsx",
  sheet = 1
)

## convert all gene symbols to uppercase
## important because deg.sig contains mouse-style symbols such as Thrb
disorder.raw <- disorder.raw %>%
  mutate(across(everything(), ~ toupper(trimws(as.character(.)))))

## convert wide table to named list
disorder.list <- lapply(disorder.raw, function(x) {
  unique(x[!is.na(x) & x != ""])
})

## optionally remove empty gene sets
disorder.list <- disorder.list[lengths(disorder.list) > 0]
disorder.list = disorder.list[c(2,4)]


## add id
gene.id <- read.xlsx('../BrainVar2-ATAC/data/disorder_genes/ID_41576_2016_BFnrg3999_MOESM17_ESM.xlsx', startRow = 2)
gene.id <- unique(gene.id$Gene.name.Inheritance)[-707]
disorder.list[['ID']] = str_to_upper(gene.id)


# add ASD253
tada <- as.data.frame(readxl::read_excel('data/ASD/media-1.xlsx', sheet = "S9 - Autism TADA results"))
gene.asd = tada$Gene[which(tada$ASD_253 == 'TRUE')]
disorder.list[['ASD253_Daly_2026']] = str_to_upper(gene.asd)

## add sfari 1s
df = read.csv('../BrainVar2-ATAC/data/disorder_genes/SFARI-Gene_genes_07-08-2025release_08-01-2025export.csv')
gene.sfari = df$gene.symbol[which(df$gene.score == 1 & df$syndromic == 1)]
disorder.list[['SFARI1S']] = str_to_upper(gene.sfari)


df = read.csv('../BrainVar2-ATAC/data/disorder_genes/SFARI-Gene_genes_07-08-2025release_08-01-2025export.csv')
gene.sfari = df$gene.symbol[which(df$gene.score == 1 )]
disorder.list[['SFARI1']] = str_to_upper(gene.sfari)

## ASD GWAS
test = read.csv('../BrainVar2-ATAC/data/disorder_genes/magma.genes.out', sep = '\t')
test = test[order(test$P, decreasing = FALSE),]
test = test$SYMBOL[1:500]
disorder.list[['ASD_GWAS']] = test




##################################################
## Section: overlapping
##################################################
library(dplyr)
library(tidyr)
library(ComplexHeatmap)
library(circlize)
library(grid)



pal_green <- c(
  c('grey85', rev(paletteer_c("grDevices::YlGnBu", 5)))
)

pal_green =  rev(brewer.pal(n = 11, name = "RdBu"))

pal_green = colorRampPalette(c('#F8F8F8', '#383838'))(30)

pal_green = paletteer_c("ggthemes::Gray", 30)

pal_green = rev(paletteer_c("grDevices::Blues", 30))


celltype.level = names(hub.df)
modules.use <- paste0("T", 1:5)

## background: all expressed genes in combined
combined = readRDS("../BrainVar2-RNA/data/dynamic-get-pattern/BrainVar2_level_2_celltype_2_lineagepsedobulk_seurat_D241217.rds")
DefaultAssay(combined) <- "RNA"
bg.genes <- rownames(combined)

expr.avg <- Matrix::rowMeans(
  GetAssayData(combined, layer  = "data")
)

bg.genes <- names(sort(expr.avg, decreasing = TRUE))[
  1:floor(length(expr.avg) * 0.7)
]


library(dplyr)
library(tidyr)
library(tibble)
library(ComplexHeatmap)
library(circlize)
library(grid)

##################################################
## Settings
##################################################

out_dir <- "result/ASD/N7_disorder_gene_overlapping_trends"

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

clean_genes <- function(x) {
  x <- unique(as.character(x))
  x[!is.na(x) & nzchar(x)]
}

bg.genes <- clean_genes(bg.genes)
celltype.level <- clean_genes(celltype.level)
modules.use <- clean_genes(modules.use)


##################################################
## Prepare module genes once
##################################################

module_gene_sets <- setNames(
  lapply(celltype.level, function(ct) {
    
    df <- hub.df[[ct]]
    
    if (is.null(df)) {
      return(
        setNames(
          rep(list(character(0)), length(modules.use)),
          modules.use
        )
      )
    }
    
    stopifnot(
      all(c("module", "gene_name") %in% names(df))
    )
    
    df <- df %>%
      mutate(
        module = as.character(module),
        gene_name = as.character(gene_name)
      ) %>%
      filter(
        module %in% modules.use,
        !is.na(gene_name),
        nzchar(gene_name)
      )
    
    setNames(
      lapply(modules.use, function(m) {
        intersect(
          clean_genes(df$gene_name[df$module == m]),
          bg.genes
        )
      }),
      modules.use
    )
  }),
  celltype.level
)

##################################################
## Assign row groups by cell-type name
##################################################

row.group <- setNames(
  case_when(
    grepl("IT", celltype.level) ~ "IT",
    grepl("ET|CT|NP|L6b", celltype.level) ~ "ET",
    celltype.level %in% c("Lamp5", "Vip", "Sst", "Pvalb") ~
      "Interneuron",
    celltype.level %in% c(
      "Astrocyte", "OPC", "Oligo", "Micro", "Endo"
    ) ~ "Glial",
    TRUE ~ "Other"
  ),
  celltype.level
)

##################################################
## Helper: ordered matrix
##################################################

make_matrix <- function(df, value_col) {
  
  wide <- df %>%
    select(celltype, module, all_of(value_col)) %>%
    pivot_wider(
      names_from = module,
      values_from = all_of(value_col)
    ) %>%
    as.data.frame()
  
  rownames(wide) <- as.character(wide$celltype)
  wide$celltype <- NULL
  
  as.matrix(wide)[
    celltype.level,
    modules.use,
    drop = FALSE
  ]
}

##################################################
## Helper: save six heatmap formats
##################################################

save_heatmaps <- function(
    count.mat,
    jaccard.mat,
    sig.mat,
    gene_set_name,
    pdf_file
) {
  
  row.split <- factor(
    row.group[rownames(count.mat)],
    levels = c("IT", "ET", "Interneuron", "Glial", "Other")
  )
  
  # Count color scale
  count_col_fun <- circlize::colorRamp2(
    seq(
      0,
      max(1, max(count.mat, na.rm = TRUE)),
      length.out = length(pal_green)
    ),
    pal_green
  )
  
  # Jaccard color scale
  finite_jaccard <- jaccard.mat[is.finite(jaccard.mat)]
  
  jaccard_max <- if (length(finite_jaccard)) {
    max(0.01, max(finite_jaccard))
  } else {
    0.01
  }
  
  jaccard_col_fun <- circlize::colorRamp2(
    seq(
      0,
      jaccard_max,
      length.out = length(pal_green)
    ),
    pal_green
  )
  
  make_heatmap <- function(
    mat,
    metric,
    col_fun,
    show_value = TRUE,
    split_rows = FALSE
  ) {
    
    ComplexHeatmap::Heatmap(
      mat,
      name = if (metric == "count") {
        "Overlap\ncount"
      } else {
        "Jaccard\nindex"
      },
      col = col_fun,
      na_col = "gray90",
      cluster_rows = FALSE,
      cluster_columns = FALSE,
      cluster_row_slices = FALSE,
      row_names_side = "left",
      row_names_gp = grid::gpar(fontsize = 9),
      column_names_gp = grid::gpar(fontsize = 9),
      column_title = paste0(
        gene_set_name,
        "\n",
        if (metric == "count") {
          "Overlap count"
        } else {
          "Jaccard index"
        }
      ),
      column_title_gp = grid::gpar(fontsize = 10),
      row_title = if (split_rows) "%s" else "Cell type",
      row_title_gp = grid::gpar(fontsize = 9),
      row_split = if (split_rows) row.split else NULL,
      rect_gp = grid::gpar(col = NA),
      cell_fun = function(j, i, x, y, width, height, fill) {
        
        label <- if (show_value) {
          
          value <- if (is.na(mat[i, j])) {
            "NA"
          } else if (metric == "count") {
            as.character(mat[i, j])
          } else {
            sprintf("%.3f", mat[i, j])
          }
          
          paste0(value, sig.mat[i, j])
          
        } else {
          sig.mat[i, j]
        }
        
        grid::grid.text(
          label,
          x = x,
          y = y,
          gp = grid::gpar(
            fontsize = if (metric == "jaccard" && show_value) {
              7
            } else {
              9
            }
          )
        )
      }
    )
  }
  
  grDevices::pdf(
    pdf_file,
    width = 5,
    height = 5,
    onefile = TRUE
  )
  on.exit(grDevices::dev.off(), add = TRUE)
  
  for (metric in c("count", "jaccard")) {
    
    mat <- if (metric == "count") {
      count.mat
    } else {
      jaccard.mat
    }
    
    col_fun <- if (metric == "count") {
      count_col_fun
    } else {
      jaccard_col_fun
    }
    
    # Format 1: numbers + significance, no row split
    ComplexHeatmap::draw(
      make_heatmap(
        mat = mat,
        metric = metric,
        col_fun = col_fun,
        show_value = TRUE,
        split_rows = FALSE
      ),
      newpage = TRUE
    )
    
    # Format 2: significance only, no row split
    ComplexHeatmap::draw(
      make_heatmap(
        mat = mat,
        metric = metric,
        col_fun = col_fun,
        show_value = FALSE,
        split_rows = FALSE
      ),
      newpage = TRUE
    )
    
    # Format 3: significance only, with row split
    ComplexHeatmap::draw(
      make_heatmap(
        mat = mat,
        metric = metric,
        col_fun = col_fun,
        show_value = FALSE,
        split_rows = TRUE
      ),
      newpage = TRUE
    )
  }
}

##################################################
## Analyze all disorder gene sets
##################################################

# Unique filenames after replacing special characters
pdf_names <- make.unique(
  gsub("[^A-Za-z0-9._-]+", "_", names(disorder.list)),
  sep = "_"
)

overlap.results <- setNames(
  vector("list", length(disorder.list)),
  names(disorder.list)
)

for (idx in seq_along(disorder.list)) {
  
  gene_set_name <- names(disorder.list)[idx]
  
  axis.gene.use <- intersect(
    clean_genes(disorder.list[[idx]]),
    bg.genes
  )
  
  overlap.df <- lapply(celltype.level, function(ct) {
    
    lapply(modules.use, function(m) {
      
      module.genes <- module_gene_sets[[ct]][[m]]
      overlap_genes <- intersect(axis.gene.use, module.genes)
      
      a <- length(overlap_genes)
      b <- length(setdiff(axis.gene.use, module.genes))
      c <- length(setdiff(module.genes, axis.gene.use))
      d <- length(setdiff(
        bg.genes,
        union(axis.gene.use, module.genes)
      ))
      
      # Test only when both membership variables vary
      testable <- all(c(
        a + b,
        c + d,
        a + c,
        b + d
      ) > 0L)
      
      if (testable) {
        
        ft <- fisher.test(
          matrix(c(a, b, c, d), nrow = 2),
          alternative = "greater"
        )
        
        odds_ratio <- unname(ft$estimate)
        pvalue <- ft$p.value
        
      } else {
        
        odds_ratio <- NA_real_
        pvalue <- NA_real_
      }
      
      n_union <- length(union(axis.gene.use, module.genes))
      
      tibble(
        gene_set = gene_set_name,
        celltype = ct,
        module = m,
        n_overlap = a,
        n_axis = length(axis.gene.use),
        n_module = length(module.genes),
        n_union = n_union,
        jaccard = if (n_union > 0L) {
          a / n_union
        } else {
          NA_real_
        },
        odds_ratio = odds_ratio,
        pvalue = pvalue,
        overlap_genes = paste(overlap_genes, collapse = ",")
      )
    }) %>%
      bind_rows()
    
  }) %>%
    bind_rows() %>%
    mutate(
      # BH correction across cell types × modules
      # separately for each disorder gene set
      padj = p.adjust(pvalue, method = "BH"),
      sig = case_when(
        is.na(padj) ~ "",
        padj < 0.001 ~ "***",
        padj < 0.01 ~ "**",
        padj < 0.05 ~ "*",
        TRUE ~ ""
      ),
      celltype = factor(celltype, levels = celltype.level),
      module = factor(module, levels = modules.use)
    ) %>%
    arrange(celltype, module)
  
  overlap.results[[gene_set_name]] <- overlap.df
  
  count.mat <- make_matrix(overlap.df, "n_overlap")
  jaccard.mat <- make_matrix(overlap.df, "jaccard")
  sig.mat <- make_matrix(overlap.df, "sig")
  
  pdf_file <- file.path(
    out_dir,
    paste0(
      pdf_names[idx],
      "_overlapping_trend_hub200genes_count_jaccard_blue.pdf"
    )
  )
  
  save_heatmaps(
    count.mat = count.mat,
    jaccard.mat = jaccard.mat,
    sig.mat = sig.mat,
    gene_set_name = gene_set_name,
    pdf_file = pdf_file
  )
  
  message(
    "Saved: ", pdf_file,
    " | Genes in background: ", length(axis.gene.use)
  )
}

# Combined results for further analysis
overlap.all <- bind_rows(overlap.results)



##################################################
## Section: examples of ASD risk genes with trends
##################################################
library(dplyr)
library(ggplot2)


hub_selected <- hub.df$L4IT %>%
  dplyr::filter(module %in% paste0("T", 1:5))

module_tables <- list()
module_plots <- list()

for (set_name in names(disorder.list)) {
  
  genes <- unique(as.character(
    unlist(disorder.list[[set_name]], use.names = FALSE)
  ))
  
  counts <- hub_selected %>%
    dplyr::filter(
      !is.na(gene_name),
      gene_name %in% genes
    ) %>%
    dplyr::arrange(module, dplyr::desc(kME)) %>%
    dplyr::distinct(module, gene_name, .keep_all = TRUE) %>%
    dplyr::group_by(module) %>%
    dplyr::summarise(
      number = dplyr::n(),
      gene_names = paste(gene_name, collapse = ", "),
      .groups = "drop"
    )
  
  # Include modules with zero matching genes
  counts <- data.frame(module = paste0("T", 1:5)) %>%
    dplyr::left_join(counts, by = "module") %>%
    dplyr::mutate(
      number = dplyr::coalesce(number, 0L),
      gene_names = dplyr::coalesce(gene_names, ""),
      module = factor(module, levels = paste0("T", 5:1))
    )
  
  counts$gene_labels <- mapply(
    function(txt, n) {
      stringr::str_wrap(txt, width = max(12, round(n * 5)))
    },
    counts$gene_names,
    counts$number,
    USE.NAMES = FALSE
  )
  
  p <- ggplot(counts, aes(x = number, y = module)) +
    geom_col(fill = "#4DBBD5", width = 0.8) +
    geom_text(
      aes(x = number / 2, label = gene_labels),
      size = 3,
      lineheight = 0.95
    ) +
    geom_text(
      aes(label = number),
      hjust = -0.3,
      size = 4
    ) +
    scale_x_continuous(
      limits = c(0, max(1, max(counts$number)) * 1.15),
      breaks = scales::breaks_pretty(),
      expand = expansion(mult = c(0, 0))
    ) +
    scale_y_discrete(drop = FALSE) +
    theme_classic() +
    labs(
      title = set_name,
      subtitle = "L4 IT",
      x = "Number of genes",
      y = NULL
    )
  
  module_tables[[set_name]] <- counts
  module_plots[[set_name]] <- p
}

# Display one plot
module_plots[["ASD185_Fu_2022"]]


# Save all plots in one PDF, one gene set per page
pdf("result/ASD/N7_disorder_gene_overlapping_trends/L4ITtrends_disorder_gene_overlapping_barplot.pdf", width = 5, height = 4)
for (p in module_plots) {
  print(p)
}
dev.off()