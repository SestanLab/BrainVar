# Load required packages
import os
import sys
import time
import pickle
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pycisTopic.cistopic_class import *
from pycisTopic.lda_models import *
from pycisTopic.clust_vis import *
from pycisTopic.topic_binarization import *
from pycisTopic.topic_qc import compute_topic_metrics, plot_topic_qc
from pycisTopic.utils import fig2img, region_names_to_coordinates

# Track runtime
start_time = time.time()

# Ensure period argument is provided
if len(sys.argv) < 2:
    print("Usage: python process_cistopic.py <PERIOD>")
    sys.exit(1)

period = sys.argv[1]  # Example: "P9"
print(f"🚀 Identifying topics for period: {period}")

# Define directories
projDir = "/gpfs/ycga/work/sestan/yl2699/BrainVar2-ATAC/"
output_base_dir = os.path.join(projDir, "data/scenicplus/res_peakbycelltypev2/")
out_dir = os.path.join(output_base_dir, period, "outs/")
os.makedirs(out_dir, exist_ok=True)

# Define file paths
obj_path = os.path.join(out_dir, "cistopic_obj.pkl")
model_path = os.path.join(out_dir, "models.pkl")

# Step 1: Load cistopic object and models
print(f"🔹 Step 1: Loading cistopic object and models for {period}...")

if not os.path.exists(obj_path):
    print(f"❌ Error: {obj_path} not found. Create cistopic first.")
    sys.exit(1)
if not os.path.exists(model_path):
    print(f"❌ Error: {model_path} not found. Run modeling first.")
    sys.exit(1)

with open(obj_path, "rb") as f:
    cistopic_obj = pickle.load(f)
with open(model_path, "rb") as f:
    models = pickle.load(f)

# Step 2: Selecting the number of topics
print("🔹 Step 2: Selecting the optimal number of topics...")

os.makedirs(os.path.join(out_dir, 'visualization'), exist_ok=True)
model = evaluate_models(
    models,
    select_model=None,
    return_model=True,
    metrics=['Arun_2010', 'Cao_Juan_2009', 'Minmo_2011', 'loglikelihood'],
    save=os.path.join(out_dir, 'visualization', 'model_selection.pdf')
)

cistopic_obj.add_LDA_model(model)

# Save updated object
with open(obj_path, "wb") as f:
    pickle.dump(cistopic_obj, f)

# Step 3: Topic binarization
print("🔹 Step 3: Binarizing topics...")

region_bin_topics_top_3k = binarize_topics(cistopic_obj, method='ntop', ntop=3000, plot=True, num_columns=5)
region_bin_topics_otsu = binarize_topics(cistopic_obj, method='otsu', plot=True, num_columns=5)
binarized_cell_topic = binarize_topics(cistopic_obj, target='cell', method='li', plot=True, num_columns=5, nbins=100)

# Step 4: Dimensionality reduction based on topics
print("🔹 Step 4: Running dimensionality reduction...")

find_clusters(cistopic_obj, target='cell', k=10, res=[0.6], prefix='pycisTopic_', scale=True, split_pattern='-')
run_umap(cistopic_obj, target='cell', scale=True)

# Plot and save UMAPs
plot_metadata(
    cistopic_obj, reduction_name='UMAP',
    variables=['library', 'rna_celltype_v1', 'pycisTopic_leiden_10_0.6'],
    target='cell', num_columns=3, text_size=10, dot_size=1,
    figsize=(15, 5),
    save=os.path.join(out_dir, 'visualization', 'cistopic_umap_basedon_topic_meta.pdf')
)
plot_topic(
    cistopic_obj, reduction_name='UMAP', target='cell',
    num_columns=5,
    save=os.path.join(out_dir, 'visualization', 'cistopic_umap_basedon_topic_topicscore.pdf')
)
cell_topic_heatmap(
    cistopic_obj, variables=['rna_celltype_v1'], scale=False,
    legend_loc_x=1.05, legend_loc_y=-1.2, legend_dist_y=-1,
    figsize=(10, 10),
    save=os.path.join(out_dir, 'visualization', 'cistopic_topicscore_heatmap.pdf')
)

# Step 5: Topic Quality Control (QC)
print("🔹 Step 5: Performing topic QC...")

topic_qc_metrics = compute_topic_metrics(cistopic_obj)

# Generate QC plots
fig_dict = {
    'CoherenceVSAssignments': plot_topic_qc(topic_qc_metrics, var_x='Coherence', var_y='Log10_Assignments', var_color='Gini_index', plot=False, return_fig=True),
    'AssignmentsVSCells_in_bin': plot_topic_qc(topic_qc_metrics, var_x='Log10_Assignments', var_y='Cells_in_binarized_topic', var_color='Gini_index', plot=False, return_fig=True),
    'CoherenceVSCells_in_bin': plot_topic_qc(topic_qc_metrics, var_x='Coherence', var_y='Cells_in_binarized_topic', var_color='Gini_index', plot=False, return_fig=True),
    'CoherenceVSRegions_in_bin': plot_topic_qc(topic_qc_metrics, var_x='Coherence', var_y='Regions_in_binarized_topic', var_color='Gini_index', plot=False, return_fig=True),
    'CoherenceVSMarginal_dist': plot_topic_qc(topic_qc_metrics, var_x='Coherence', var_y='Marginal_topic_dist', var_color='Gini_index', plot=False, return_fig=True),
    'CoherenceVSGini_index': plot_topic_qc(topic_qc_metrics, var_x='Coherence', var_y='Gini_index', var_color='Gini_index', plot=False, return_fig=True),
}

fig = plt.figure(figsize=(40, 43))
for i, (title, fig_) in enumerate(fig_dict.items(), start=1):
    plt.subplot(2, 3, i)
    img = fig2img(fig_)
    plt.imshow(img)
    plt.axis('off')
plt.subplots_adjust(wspace=0, hspace=-0.70)
fig.savefig(os.path.join(out_dir, 'visualization', 'cistopic_topic_qc.pdf'))
plt.show()

# Step 6: Save topics
print("🔹 Step 6: Saving topic data...")

# save cistopic obj
with open(obj_path, "wb") as f:
        pickle.dump(cistopic_obj, f)

topic_dir = os.path.join(out_dir, "topic_binarization")
os.makedirs(topic_dir, exist_ok=True)

with open(os.path.join(topic_dir, 'Topic_qc_metrics_annot.pkl'), 'wb') as f:
    pickle.dump(topic_qc_metrics, f)
with open(os.path.join(topic_dir, 'binarized_cell_topic.pkl'), 'wb') as f:
    pickle.dump(binarized_cell_topic, f)
with open(os.path.join(topic_dir, 'binarized_topic_region_otsu.pkl'), 'wb') as f:
    pickle.dump(region_bin_topics_otsu, f)
with open(os.path.join(topic_dir, 'binarized_topic_region_top3k.pkl'), 'wb') as f:
    pickle.dump(region_bin_topics_top_3k, f)

# Save topic coordinates
region_sets_dir = os.path.join(out_dir, "region_sets")
os.makedirs(os.path.join(region_sets_dir, "Topics_otsu"), exist_ok=True)
os.makedirs(os.path.join(region_sets_dir, "Topics_top_3k"), exist_ok=True)

for topic, regions in region_bin_topics_otsu.items():
    region_names_to_coordinates(regions.index).to_csv(os.path.join(region_sets_dir, "Topics_otsu", f"{topic}.bed"), sep="\t", header=False, index=False)
for topic, regions in region_bin_topics_top_3k.items():
    region_names_to_coordinates(regions.index).to_csv(os.path.join(region_sets_dir, "Topics_top_3k", f"{topic}.bed"), sep="\t", header=False, index=False)

# Print total runtime
end_time = time.time()
print(f"✅ Process completed in {round((end_time - start_time) / 60, 2)} minutes!")
