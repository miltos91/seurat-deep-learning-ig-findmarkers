######################################################################################
########################### Importing packages #######################################
######################################################################################
print("Initializing packages...")
import os, json
os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "1")  # hides TF INFO only; keep WARNING+ERROR
os.environ["DATASET_BATCHESERAS_BACDATASET_BATCHESEND"] = "tensorflow"
import tensorflow as tf
import keras
from keras import layers
import numpy as np
import pandas as pd
from alibi.explainers import IntegratedGradients
import numpy as np, gc

import logging
logging.getLogger("alibi").setLevel(logging.ERROR)

######################################################################################
############## Set parameters only in case settings.env is not used ##################
######################################################################################

LOCAL_BASE = "to_be_set"           # Project base location / output root for developed directories
LOCAL_IG_METHOD = "gausslegendre"  # gausslegendre | riemann_left | riemann_right | trapezoid, etc.
LOCAL_IG_STEPS = 64                # steps between baseline and actual values
LOCAL_IG_BATCH_SIZE = 32           # amount of samples to be examined in one batch
LOCAL_DATASET_BATCHES = 8          # Total amount of batches to split test dataset. If low in RAM, increase number. 8 batches safe for 32GM RAM
######################################################################################
######################## Arguements (Do not change) ##################################
######################################################################################

BASE = os.environ.get("BASE", LOCAL_BASE)
IG_METHOD = os.getenv("IG_METHOD", LOCAL_IG_METHOD)
IG_STEPS = int(os.getenv("IG_STEPS", LOCAL_IG_STEPS))
IG_BATCH_SIZE = int(os.getenv("IG_BATCH_SIZE", LOCAL_IG_BATCH_SIZE))
DATASET_BATCHES = int(os.getenv("DATASET_BATCHES", LOCAL_DATASET_BATCHES))
######################################################################################
############################ Adjusting paths automatically ###########################
######################################################################################

MODEL_PATH = f"{BASE}/Results/model_full.keras"
META_PATH  = f"{BASE}/Results/metadata.json"
TEST_CSV   = f"{BASE}/Input_files/test.csv"
TRAIN_CSV  = f"{BASE}/Input_files/train.csv"
OUT_DIR    = f"{BASE}/Analysis/"

os.makedirs(OUT_DIR, exist_ok=True)

######################################################################################
################################# Get metadata info ##################################
######################################################################################

with open(META_PATH) as f:
    meta = json.load(f)
    
feature_cols = meta["feature_cols"]
label_name   = meta["label_name"]

######################################################################################
#################################### Load model ######################################
######################################################################################
print("Loading model...")
model_sigmoid = keras.models.load_model(MODEL_PATH, compile=False)

######################################################################################
########################### Load train set for medians ###############################
######################################################################################
print("Loading training and test datasets...")
df_tr = pd.read_csv(TRAIN_CSV, index_col=0)
df_tr["main_label"] = pd.to_numeric(df_tr["main_label"], errors="coerce")

gmed = df_tr.groupby("main_label")[feature_cols].median()
base_0 = gmed.loc[0].to_numpy(dtype="float32", copy=True)
base_1 = gmed.loc[1].to_numpy(dtype="float32", copy=True)

base_0 = base_0.reshape(1, -1)
base_1 = base_1.reshape(1, -1)


del df_tr, gmed
gc.collect()

######################################################################################
################################# Load test set ######################################
######################################################################################

df = pd.read_csv(TEST_CSV, index_col=0)

df0 = df.loc[df["main_label"].eq(0)].copy()
df1 = df.loc[df["main_label"].eq(1)].copy()

X0 = df0[feature_cols].astype("float32").to_numpy(copy=True)
X1 = df1[feature_cols].astype("float32").to_numpy(copy=True)

del df, df0, df1
gc.collect()

######################################################################################
################### Remove sigmoid for logits as last layer ##########################
######################################################################################
print("Replacing sigmoid output layer with logit layer...")
last = model_sigmoid.layers[-1]            # Dense(1, sigmoid)
h    = last.input                          # penultimate tensor

logit_out   = layers.Dense(1, activation=None, name="logit")(h)
model_logit = keras.Model(model_sigmoid.input, logit_out)

W, b = last.get_weights()                  # kernel and bias from the sigmoid head
model_logit.get_layer("logit").set_weights([W, b])

######################################################################################
############################### Save IG parameters ###################################
######################################################################################
print("Adjusting parameters in Integrated Gradients variable ...")
ig = IntegratedGradients(
    model_logit,
    layer=None,
    method=IG_METHOD,
    n_steps=IG_STEPS,
    internal_batch_size=IG_BATCH_SIZE
)

######################################################################################
################## Split into pieces to avoid RAM overload ###########################
######################################################################################
print("Splitting test dataset to chunks to avoid RAM overload...")

parts0 = [a.copy() for a in np.array_split(X0, DATASET_BATCHES, axis=0)]
parts1 = [a.copy() for a in np.array_split(X1, DATASET_BATCHES, axis=0)]

for i, arr in enumerate(parts0, 1):
    globals()[f"X0_{i}"] = arr

for i, arr in enumerate(parts1, 1):
    globals()[f"X1_{i}"] = arr

del parts0, parts1
gc.collect()

print("Scoring gene importance and direction for population 0 and population 1...")
for a in range(1, DATASET_BATCHES + 1):
    X0_batch = globals()[f"X0_{a}"]
    B1_batch = np.repeat(base_1, repeats=X0_batch.shape[0], axis=0)
    exp   = ig.explain(X0_batch, baselines=B1_batch)
    attrs = exp.attributions 
    attrs = np.squeeze(attrs)
    globals()[f"IG_frame0_{a}"] = pd.DataFrame(attrs, columns=feature_cols, dtype=np.float32)
    del globals()[f"X0_{a}"], exp, attrs, X0_batch, B1_batch
    gc.collect()

for a in range(1, DATASET_BATCHES + 1):
    X1_batch = globals()[f"X1_{a}"]
    B0_batch = np.repeat(base_0, repeats=X1_batch.shape[0], axis=0)
    exp   = ig.explain(X1_batch, baselines=B0_batch)
    attrs = exp.attributions 
    attrs = np.squeeze(attrs)
    globals()[f"IG_frame1_{a}"] = pd.DataFrame(attrs, columns=feature_cols, dtype=np.float32)
    del globals()[f"X1_{a}"], exp, attrs, X1_batch, B0_batch
    gc.collect()

frames0 = []
frames1 = []

for a in range(1, DATASET_BATCHES + 1):
    frames0.append(globals()[f"IG_frame0_{a}"])

for a in range(1, DATASET_BATCHES + 1):
    frames1.append(globals()[f"IG_frame1_{a}"])

IG_all0 = pd.concat(frames0, axis=0, ignore_index=True, copy=False)
IG_all1 = pd.concat(frames1, axis=0, ignore_index=True, copy=False)

IG_all0 = IG_all0.astype(np.float32, copy=False)   
IG_all1 = IG_all1.astype(np.float32, copy=False)   

for a in range(1, DATASET_BATCHES + 1):
    del globals()[f"IG_frame0_{a}"]
    del globals()[f"IG_frame1_{a}"]

del frames0, frames1
gc.collect()

######################################################################################
######################## Alter sign according to directionality ######################
######################################################################################

# --- sanity check ---
assert IG_all0.shape[1] == len(feature_cols) == base_1.shape[1] == X0.shape[1]
assert IG_all1.shape[1] == len(feature_cols) == base_0.shape[1] == X1.shape[1]

sign0 = np.sign(X0.astype(np.float32, copy=False) - base_1)
sign1 = np.sign(X1.astype(np.float32, copy=False) - base_0)

IG_all0_adj = (IG_all0.to_numpy(np.float32) * sign0.astype(np.float32, copy=False))
IG_all1_adj = (IG_all1.to_numpy(np.float32) * sign1.astype(np.float32, copy=False))

IG_all0_adj = pd.DataFrame(IG_all0_adj, index=IG_all0.index, columns=feature_cols)
IG_all1_adj = pd.DataFrame(IG_all1_adj, index=IG_all1.index, columns=feature_cols)

######################################################################################
############################## Transpose #############################################
######################################################################################

IG_all_T0 = IG_all0_adj.T
IG_all_T1 = IG_all1_adj.T

del IG_all0, IG_all1, IG_all0_adj, IG_all1_adj
gc.collect()

######################################################################################
########################## Save Integrated_Gradients.csv #############################
######################################################################################
print("Saving results to Analysis directory...")
row_sums0 = IG_all_T0.sum(axis=1).rename("sum")
row_sums1 = IG_all_T1.sum(axis=1).rename("sum")

row_sums_sorted0 = row_sums0.sort_values(ascending=False)
row_sums_sorted1 = row_sums1.sort_values(ascending=False)

row_sums_sorted0.to_csv(os.path.join(OUT_DIR, "pop_0_Integrated_Gradients.csv"), header=False)
row_sums_sorted1.to_csv(os.path.join(OUT_DIR, "pop_1_Integrated_Gradients.csv"), header=False)

