# Load packages
import pandas as pd
import anndata as ad
import os
import scanpy as sc
import glob

# Define base directory
projDir = "/gpfs/ycga/work/sestan/yl2699/BrainVar2-ATAC/"
input_dir = projDir + "data/multiome_sharedcells_P3toP6_celltypev2/"
output_base_dir = projDir + "data/scenicplus/res_peakbycelltypev2/"

# Get all P3-P15 .h5ad files
h5ad_files = sorted(glob.glob(os.path.join(input_dir, "BrainVar2_P*_sharedcells_RNA_*.h5ad")))
#h5ad_files = ["/gpfs/ycga/work/sestan/yl2699/BrainVar2-ATAC/data/multiome_sharedcells/BrainVar2_P12_sharedcells_RNA_D250222.h5ad"]

# Process each .h5ad file
for h5ad_file in h5ad_files:
    # Extract period name (e.g., P3, P4, P5, etc.)
    period = os.path.basename(h5ad_file).split("_")[1]  # Extracts "P3", "P4", etc.

    # Define output directory for the period
    out_dir = os.path.join(output_base_dir, period, "outs/")
    os.makedirs(out_dir, exist_ok=True)  # Create output directory if it doesn't exist

    # Load the AnnData file
    adata = ad.read_h5ad(h5ad_file)


    # Set 'Symbol' as the index for test.var
    adata.var = adata.var.set_index("Symbol", drop=False)

    # Ensure the index name is 'GeneSymbol' (same as adata.var)
    adata.var.index.name = "GeneSymbol"

    # make sure the genesymbol is unqiue
    adata.var = adata.var.reset_index()

    # Identify duplicates and modify only the second occurrence onward
    adata.var["GeneSymbol"] = adata.var["GeneSymbol"].astype(str)  # Ensure it's a string
    dup_counts = {}  # Dictionary to track counts of duplicates

    def make_unique(gene):
        if gene in dup_counts:
            dup_counts[gene] += 1
            return f"{gene}.{dup_counts[gene]}"  # Append ".1", ".2", etc., for duplicates
        else:
            dup_counts[gene] = 0
            return gene  # Keep the first occurrence unchanged

    adata.var["GeneSymbol"] = adata.var["GeneSymbol"].apply(make_unique)

    # Restore the format with GeneSymbol as index
    adata.var = adata.var.set_index("GeneSymbol")
    adata.var.index.name = "GeneSymbol"
    
    # Normalize
    adata.raw = adata
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    # Save the filtered AnnData object
    output_file = os.path.join(out_dir, f"{period}_rna_countmatrix.h5ad")
    adata.write(output_file)

    # Print status
    print(f"Processed {h5ad_file} → Saved to {output_file}")

print("Processing complete!")


