##################################################
## Project: bv atac
## Script purpose: merge the meta for major class 
## Date: 2024-07-24
## Author: Yuting Liu
##################################################



## Section: set env
##################################################
setwd("/gpfs/gibbs/pi/sestan/yl2699/BrainVar2-ATAC")



## Section: load meta
##################################################
meta.exn <- readRDS('ArchRProj/mergealllib/ExN/P3-P15_ExN_R1_meta.rds')
meta.inn <- readRDS('ArchRProj/mergealllib/InN/P3-P15_InN_R2_filterlq_meta.rds')
meta.nnc <- readRDS('ArchRProj/mergealllib/Nonneuronal/P3-P15_NNC_R1_meta.rds')

cell.share <- intersect(rownames(meta.exn), rownames(meta.nnc))
meta.exn <- meta.exn[which(rownames(meta.exn) %ni% cell.share),]


# merge all cells
col.sel <- colnames(meta.exn)[ c(1,13:14,27:30,35)]
meta <- rbind(meta.exn[, col.sel], meta.inn[, col.sel], meta.nnc[, col.sel])

# add rna-format cell id
meta$rna_cellid <- str_replace_all(rownames(meta), '#', '_')
meta$rna_cellid <- str_replace_all(meta$rna_cellid, '-1','')
meta <- data.frame(meta)

# add subject-associated meta
meta.sub <- readRDS('~/ycga_work/BrainVar2-ATAC/data/brainvar2_subject_metadata_for_bv2only.rds')
meta.sub <- meta.sub[, c(1:8)]
meta.sub <- meta.sub[match(meta$Sample, meta.sub$library),]


meta <- data.frame(cbind(meta, meta.sub))
meta$Sex <- ifelse(meta$SexForAnalysis == 'XX', 'Female', 'Male')


# curated na value
meta$rna_celltype_v1[which(is.na(meta$rna_celltype_v1))] <- 'None'
meta$rna_majorclass_v1[which(is.na(meta$rna_majorclass_v1))] <- 'None'

vec <- meta$rna_celltype_v1
vec[which(vec %in% c('None', 'Unknown'))] <- meta$atac_celltype_v1[which(vec %in% c('None', 'Unknown'))]
meta$atac_celltype_v2 <- vec


saveRDS(meta, file = 'data/BVar2_atac_cellpassingfiltering_P3-P15_meta.rds')
