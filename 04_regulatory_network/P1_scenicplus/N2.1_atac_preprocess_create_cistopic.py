# Load necessary packages
import os
import pickle
import pandas as pd
from scipy.io import mmread
from pycisTopic.cistopic_class import create_cistopic_object

# Define project directory
projDir = "/gpfs/ycga/work/sestan/yl2699/BrainVar2-ATAC/"
input_dir = os.path.join(projDir, "data/multiome_sharedcells_P3toP6_celltypev2/")
output_base_dir = os.path.join(projDir, "data/scenicplus/res_peakbycelltypev2/")
tmpDir = "/gpfs/gibbs/pi/sestan/yl2699/tmp"  # Temporary directory for handling paths

# Ensure base output directory exists
os.makedirs(output_base_dir, exist_ok=True)

# Get list of P3-P15 periods based on available .mtx files
mtx_files = sorted([f for f in os.listdir(input_dir) if f.endswith("_atac_peakmatrix_peakbyperiod_sharedcells_ct.mtx")])
periods = [f.split("_")[0] for f in mtx_files]  # Extract P3, P4, ..., P15
#periods = ['P3']

# run p12 separately as its large number of cells
# Extract period names (P3, P4, ..., P15) and exclude P12
#periods = [f.split("_")[0] for f in mtx_files if f.split("_")[0] != "P12"]

# Path to blacklist file
blacklist_path = os.path.join(projDir, "data/scenicplus/explore_cistargetdatabase/hg38-blacklist.v2.bed")

# Process each period
for period in periods:
    print(f"Processing {period}...")

    # Define input and output paths
    out_dir = os.path.join(output_base_dir, period, "outs")
    os.makedirs(out_dir, exist_ok=True)  # Ensure output directory exists
    output_file = os.path.join(out_dir, "cistopic_obj.pkl")

    # Skip if cistopic_obj.pkl already exists
    if os.path.exists(output_file):
        print(f"Skipping {period} (cistopic_obj.pkl already exists).")
        continue

    # Define input file paths
    mtx_path = os.path.join(input_dir, f"{period}_atac_peakmatrix_peakbyperiod_sharedcells_ct.mtx")
    peak_coords_path = os.path.join(input_dir, f"{period}_atac_peakmatrix_peakbyperiod_sharedcells_peakcoords.tsv")
    barcodes_path = os.path.join(input_dir, f"{period}_atac_peakmatrix_peakbyperiod_sharedcells_barcodes.tsv")
    meta_path = os.path.join(input_dir, f"{period}_atac_peakmatrix_peakbyperiod_sharedcells_meta.tsv")

    # Load count matrix
    count_matrix = mmread(mtx_path)

    # Load cell and region names
    row_names = pd.read_csv(peak_coords_path, sep="\t", header=None)[0].tolist()
    col_names = pd.read_csv(barcodes_path, sep="\t", header=None)[0].tolist()

    # Convert sparse matrix to dense Pandas DataFrame
    dense_matrix = pd.DataFrame.sparse.from_spmatrix(
        count_matrix, 
        index=row_names,  # Rows as region names
        columns=col_names  # Columns as cell names
    )

    # Create cistopic object
    cistopic_obj = create_cistopic_object(
        fragment_matrix=dense_matrix, 
        path_to_blacklist=blacklist_path, 
        cell_names=col_names, 
        region_names=row_names
    )

    # Add cell metadata
    cell_data = pd.read_csv(meta_path, sep="\t")
    # Extract correct cell names from cistopic_obj
    cistopic_cell_names = cistopic_obj.cell_names

    # Standardize cell names in cell_data
    cell_data.index = cell_data.iloc[:, 0].str.replace("#", "_").str.replace("-1", "") + "___cisTopic"

    # Ensure only matching cells are retained
    matching_cells = list(set(cistopic_cell_names).intersection(cell_data.index))
    cell_data = cell_data.loc[matching_cells]
    cistopic_obj.add_cell_data(cell_data)

    # Save cistopic object
    with open(output_file, "wb") as f:
        pickle.dump(cistopic_obj, f)

    print(f"Saved cistopic object for {period} at {output_file}")

print("Processing complete!")
