# -------------------------------------------
# Import Required Packages
# -------------------------------------------
import os
import sys
import dill
import mudata
import pandas as pd
import scenicplus
from scenicplus.scenicplus_class import mudata_to_scenicplus
from scenicplus.eregulon_enrichment import binarize_AUC
from scenicplus.loom import export_to_loom

# -------------------------------------------
# Handle Input Argument (Period Selection)
# -------------------------------------------
if len(sys.argv) != 2:
    print("❌ Error: Please provide a period (e.g., P3, P4, ..., P15) as an argument.")
    sys.exit(1)

period = sys.argv[1]
valid_periods = [f"P{i}" for i in range(3, 16)]

if period not in valid_periods:
    print(f"❌ Error: Invalid period '{period}'. Must be one of {valid_periods}.")
    sys.exit(1)

# -------------------------------------------
# Set Working Directory
# -------------------------------------------
work_dir = f"/gpfs/ycga/work/sestan/yl2699/BrainVar2-ATAC/data/scenicplus/res_peakbyperiod/{period}/outs/scplus_pipeline/Snakemake"
os.chdir(work_dir)
print(f"✅ Working directory set to: {work_dir}")

# -------------------------------------------
# Load MuData Object
# -------------------------------------------
scplus_mdata = mudata.read("scplusmdata.h5mu")
print("✅ Successfully loaded MuData object.")

# -------------------------------------------
# Convert MuData to SCENIC+ Object
# -------------------------------------------
scplus_obj = mudata_to_scenicplus(mdata=scplus_mdata)
print("✅ Successfully converted MuData to SCENIC+ object.")

# -------------------------------------------
# Extract and Store AUC Matrices
# -------------------------------------------
try:
    gene_auc_matrix = scplus_mdata["direct_gene_based_AUC"].X
    region_auc_matrix = scplus_mdata["direct_region_based_AUC"].X
except KeyError as e:
    raise KeyError(f"❌ Missing AUC key in MuData: {e}")

# Store AUC matrices in `.uns`
scplus_obj.uns["eRegulon_AUC"] = {
    "Gene_based": pd.DataFrame(
        gene_auc_matrix,
        index=scplus_mdata.obs.index,
        columns=scplus_mdata["direct_gene_based_AUC"].var.index
    ),
    "Region_based": pd.DataFrame(
        region_auc_matrix,
        index=scplus_mdata.obs.index,
        columns=scplus_mdata["direct_region_based_AUC"].var.index
    )
}

# Validate structure
print("✅ Successfully stored AUC matrices in `.uns`")
print(f"Available eRegulon AUC keys: {scplus_obj.uns['eRegulon_AUC'].keys()}")
print(f"Gene-based AUC shape: {scplus_obj.uns['eRegulon_AUC']['Gene_based'].shape}")
print(f"Region-based AUC shape: {scplus_obj.uns['eRegulon_AUC']['Region_based'].shape}")

# -------------------------------------------
# Binarize AUC Matrices
# -------------------------------------------
print("🔹 Binarizing Gene-based AUC...")
binarize_AUC(
    scplus_obj,
    auc_key="eRegulon_AUC",
    out_key="eRegulon_AUC_thresholds",
    signature_keys=["Gene_based"],
    n_cpu=10
)

print("🔹 Binarizing Region-based AUC...")
binarize_AUC(
    scplus_obj,
    auc_key="eRegulon_AUC",
    out_key="eRegulon_AUC_thresholds",
    signature_keys=["Region_based"],
    n_cpu=10
)

# -------------------------------------------
# Convert DataFrame to NumPy Array (for Loom Compatibility)
# -------------------------------------------
scplus_obj.X_EXP = scplus_obj.X_EXP.to_numpy()
scplus_obj.X_ACC = scplus_obj.X_ACC.to_numpy()

# Verify conversion
print(f"✅ Type of scplus_obj.X_EXP: {type(scplus_obj.X_EXP)}")
print(f"✅ Type of scplus_obj.X_ACC: {type(scplus_obj.X_ACC)}")

# -------------------------------------------
# Save SCENIC+ Object
# -------------------------------------------
scplus_obj_path = os.path.join(work_dir, "scplus_obj.pkl")

with open(scplus_obj_path, "wb") as f:
    dill.dump(scplus_obj, f)

print(f"✅ Successfully saved SCENIC+ object to: {scplus_obj_path}")

# -------------------------------------------
# Export to Loom Format
# -------------------------------------------
print("🔹 Exporting Gene-based eGRN to Loom...")
export_to_loom(
    scplus_obj,
    signature_key="Gene_based",
    eRegulon_metadata_key="eRegulon_metadata",
    auc_key="eRegulon_AUC",
    auc_thr_key="eRegulon_AUC_thresholds",
    keep_direct_and_extended_if_not_direct=True,
    tree_structure=(),
    title="Gene based eGRN",
    nomenclature="hg38",
    out_fname=os.path.join(work_dir, "SCENIC+_gene_based.loom")
)

print("🔹 Exporting Region-based eGRN to Loom...")
export_to_loom(
    scplus_obj,
    signature_key="Region_based",
    eRegulon_metadata_key="eRegulon_metadata",
    auc_key="eRegulon_AUC",
    auc_thr_key="eRegulon_AUC_thresholds",
    keep_direct_and_extended_if_not_direct=True,
    tree_structure=(),
    title="Region based eGRN",
    nomenclature="hg38",
    out_fname=os.path.join(work_dir, "SCENIC+_region_based.loom")
)

print(f"✅ SCENIC+ processing completed successfully for {period}!")
