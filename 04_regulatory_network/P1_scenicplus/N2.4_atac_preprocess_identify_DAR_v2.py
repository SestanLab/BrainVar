# Load required packages
import os
import sys
import time
import pickle
import pandas as pd
import numpy as np
from pycisTopic.cistopic_class import *
from pycisTopic.lda_models import *
from pycisTopic.diff_features import (
    impute_accessibility,
    normalize_scores,
    find_highly_variable_features,
    find_diff_features
)
from pycisTopic.clust_vis import plot_imputed_features
from pycisTopic.utils import region_names_to_coordinates

# Track runtime
start_time = time.time()

# Ensure period argument is provided
if len(sys.argv) < 2:
    print("Usage: python identify_dars.py <PERIOD>")
    sys.exit(1)

period = sys.argv[1]  # Example: "P9"
print(f"🚀 Identifying DARs for period: {period}")

# Define directories
projDir = "/gpfs/ycga/work/sestan/yl2699/BrainVar2-ATAC/"
output_base_dir = os.path.join(projDir, "data/scenicplus/res_peakbycelltypev2/")
out_dir = os.path.join(output_base_dir, period, "outs/")
tmpDir = '/gpfs/gibbs/pi/sestan/yl2699/tmp'  # Temporary directory for spill storage

# Define file paths
obj_path = os.path.join(out_dir, "cistopic_obj.pkl")

# Step 1: Load cistopic object
print(f"🔹 Step 1: Loading cistopic object for {period}...")

if not os.path.exists(obj_path):
    print(f"❌ Error: {obj_path} not found. Run the previous preprocessing steps first.")
    sys.exit(1)

with open(obj_path, "rb") as f:
    cistopic_obj = pickle.load(f)

# Step 2: Impute accessibility matrix
print(f"🔹 Step 2: Imputing accessibility matrix for {period}...")

imputed_acc_obj = impute_accessibility(
    cistopic_obj,
    selected_cells=None,
    selected_regions=None,
    scale_factor=10**6
)
normalized_imputed_acc_obj = normalize_scores(imputed_acc_obj, scale_factor=10**4)

# Step 3: Identify variable regions
print(f"🔹 Step 3: Identifying highly variable regions for {period}...")

os.makedirs(os.path.join(out_dir, "DARs"), exist_ok=True)

variable_regions = find_highly_variable_features(
    normalized_imputed_acc_obj,
    min_disp=0.05,
    min_mean=0.0125, 
    max_mean=3,
    max_disp=np.inf,
    n_bins=20, 
    n_top_features=None,
    plot=True,
    save=os.path.join(out_dir, "DARs", "HVR_plot.pdf")
)

print(f"✅ Found {len(variable_regions)} variable regions.")

# Step 4: Identify Differentially Accessible Regions (DARs)
print(f"🔹 Step 4: Identifying DARs for cell types in {period}...")

# Count the number of cells per cell type
celltype_counts = cistopic_obj.cell_data['rna_celltype_v2'].value_counts()

# Select cell types with more than 50 cells
valid_celltypes = celltype_counts[celltype_counts > 50].index.tolist()
print(f"✅ Cell types with >50 cells: {valid_celltypes}")

# Run find_diff_features only for selected cell types
markers_dict = find_diff_features(
    cistopic_obj, 
    imputed_acc_obj,
    variable='rna_celltype_v2',
    var_features=variable_regions,
    #contrasts=valid_celltypes,  # Pass only selected cell types
    adjpval_thr=0.05,
    log2fc_thr=np.log2(1.5),
    n_cpu=20,
    _temp_dir=os.path.join(tmpDir, 'ray_spill'),
    split_pattern='-'
)

# Step 5: Visualize DARs
print(f"🔹 Step 5: Visualizing DARs for {period}...")

# Extract markers that have at least 1 region
valid_markers = {k: v for k, v in markers_dict.items() if len(v) > 0}

# Extract marker features only from valid markers
all_marker_features = [marker.index.tolist()[0] for marker in valid_markers.values()]

print(f"✅ Filtered markers: {len(valid_markers)} cell types retained.")

# Plot imputed features for all markers
plot_imputed_features(
    cistopic_obj,
    reduction_name='UMAP',
    imputed_data=imputed_acc_obj,
    features=all_marker_features,  # Use all extracted markers
    scale=False,
    num_columns=4,  # Adjust columns based on the number of features
    save=os.path.join(out_dir, "DARs", "all_markers_DARs.pdf")  # Save the plot
)

print("Number of DARs found:")
print("---------------------")
for cell_type, regions in markers_dict.items():
    print(f"  {cell_type}: {len(regions)}")

# Step 6: Save results
print(f"🔹 Step 6: Saving results for {period}...")

dar_dir = os.path.join(out_dir, "DARs")
os.makedirs(dar_dir, exist_ok=True)

with open(os.path.join(dar_dir, "Imputed_accessibility.pkl"), "wb") as f:
    pickle.dump(imputed_acc_obj, f)
with open(os.path.join(dar_dir, "DARs.pkl"), "wb") as f:
    pickle.dump(markers_dict, f)


# Step 7: Save DAR coordinates (only for cell types with >50 cells)
print(f"🔹 Step 7: Saving DAR coordinates for cell types with >50 cells in {period}...")

region_sets_dir = os.path.join(out_dir, "region_sets", "DARs_cell_type")
os.makedirs(region_sets_dir, exist_ok=True)

# Filter markers_dict to keep only cell types in valid_celltypes
filtered_markers_dict = {cell_type: markers for cell_type, markers in markers_dict.items() 
                         if cell_type in valid_celltypes and len(markers) > 0}


# Save only filtered markers
for cell_type, markers in filtered_markers_dict.items():
    # Replace spaces and "/" with "_"
    sanitized_cell_type = cell_type.replace(" ", "_").replace("/", "_")
    
    region_names_to_coordinates(markers.index).sort_values(
        ["Chromosome", "Start", "End"]
    ).to_csv(
        os.path.join(region_sets_dir, f"{sanitized_cell_type}.bed"),
        sep="\t",
        header=False, index=False
    )


print(f"✅ Saved BED files for {len(filtered_markers_dict)} cell types with >50 cells.")

# Save results (only filtered markers)
dar_dir = os.path.join(out_dir, "DARs")
os.makedirs(dar_dir, exist_ok=True)

with open(os.path.join(dar_dir, "Imputed_accessibility.pkl"), "wb") as f:
    pickle.dump(imputed_acc_obj, f)
with open(os.path.join(dar_dir, "DARs.pkl"), "wb") as f:
    pickle.dump(filtered_markers_dict, f)

# Print total runtime
end_time = time.time()
print(f"✅ Process completed in {round((end_time - start_time) / 60, 2)} minutes!")

