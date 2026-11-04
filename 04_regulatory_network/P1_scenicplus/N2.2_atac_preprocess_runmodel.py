import os
import sys
import time
import pickle
from pycisTopic.cistopic_class import *
from pycisTopic.lda_models import run_cgs_models_mallet

# Set MALLET memory limit
os.environ['MALLET_MEMORY'] = '400G'

# Ensure the user provides a period as input
if len(sys.argv) < 2:
    print("Usage: python run_mallet.py <PERIOD>")
    sys.exit(1)

period = sys.argv[1]  # Example: "P9"
print(f"🚀 Running MALLET LDA modeling for period: {period}")

# Start the timer
start_time = time.time()

# Define working directory
projDir = "/gpfs/ycga/work/sestan/yl2699/BrainVar2-ATAC/"
out_dir = os.path.join(projDir, "data/scenicplus/res_peakbycelltypev2/", period, "outs")
os.makedirs(out_dir, exist_ok=True)

# Load the cisTopicObject
obj_path = os.path.join(out_dir, "cistopic_obj.pkl")
if not os.path.exists(obj_path):
    print(f"❌ Error: {obj_path} not found. Ensure the cistopic object is created first.")
    sys.exit(1)

print("🔹 Step 1: Loading cisTopic object...")
with open(obj_path, "rb") as f:
    cistopic_obj = pickle.load(f)

# Configure MALLET path
mallet_path = "/gpfs/gibbs/project/sestan/yl2699/Mallet-202108/bin/mallet"
mallet_tmp_path = f"/home/yl2699/wkproject/tmp/test-scenicplus/mallet/{period}"  # Create unique path per period
os.makedirs(mallet_tmp_path, exist_ok=True)  # Ensure the directory exists

# Step 2: Running LDA topic models using MALLET
print("🔹 Step 2: Running LDA topic models with MALLET...")

models = run_cgs_models_mallet(
    cistopic_obj,
    n_topics=[2, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50],  # Topic numbers
    n_cpu=20,
    n_iter=500,
    random_state=555,
    alpha=50,
    alpha_by_topic=True,
    eta=0.1,
    eta_by_topic=False,
    tmp_path=mallet_tmp_path,
    save_path=mallet_tmp_path,
    mallet_path=mallet_path,
)

# Step 3: Saving models
print("🔹 Step 3: Saving trained LDA models...")
model_path = os.path.join(out_dir, "models.pkl")
with open(model_path, "wb") as f:
    pickle.dump(models, f)

# End the timer
end_time = time.time()
elapsed_time = (end_time - start_time) / 60
print(f"✅ Script executed in {elapsed_time:.2f} minutes")
