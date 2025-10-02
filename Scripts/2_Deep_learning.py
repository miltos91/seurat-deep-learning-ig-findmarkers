#########################################################################################################
########################################## Initialize packages ##########################################
#########################################################################################################
print("Initializing packages...")

import os, sys, platform
os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "1")
os.environ["KERAS_BACKEND"] = "torch"  # keep Torch backend
import torch, json
import pandas as pd
import numpy as np
from sklearn.utils.class_weight import compute_class_weight
import keras
from keras import layers, regularizers, callbacks

##########################################################################################################
############# LOCAL parameter setting in case of skipping settings.env ###################################
##########################################################################################################

LOCAL_BASE              = "to_be_set"            # Project base location / output root for developed directories
LOCAL_HIDDEN            = "to_be_set"            # e.g., "512" for one layer, or "512,256" for 2 layers
LOCAL_DROP              = 0.3                    # dropout node number for each layer
LOCAL_ACT               = "to_be_set"            # activation type, e.g. "relu"
LOCAL_L1                = 0                      # l1 weight adjsutment (lasso type)
LOCAL_L2                = 0                      # l2 weight adjsutment (ridge type). Set to 0 when optimizer is adamw
LOCAL_OPTIMIZER         = "to_be_set"            # optimizer set, e.g. "sgd" or "adam" or "adamw"
LOCAL_LR                = 1e-3                   # learning rate of optimizer
LOCAL_WEIGHT_DECAY      = 1e-4                   # weight decay. Works like L2, pulls weights towards 0. avoids overfitting
LOCAL_MOMENTUM          = 0.9                    # only used if OPTIMIZER=sgd
LOCAL_LOSS              = "to_be_set"            # method to calculate loss. Strong when great difference between observed and predicted e.g. "binary_crossentropy"
LOCAL_METRICS           = "to_be_set"            # comma-separated, e.g. "accuracy" or "accuracy,AUC"
LOCAL_EPOCHS            = 200	                 # number of total runs of whole training set
LOCAL_BATCH             = 512                    # batch size of whole trianing set fed to the model
LOCAL_BALANCED_WEIGHTS  = True                   # use balanced weights or not for model fitting. True or False
##########################################################################################################
########################################## Directory location ############################################
##########################################################################################################

BASE = os.environ.get("BASE", LOCAL_BASE)
INPUT_LOCATION       = f"{BASE}/Input_files"
CHECKPOINT_LOCATION  = f"{BASE}/Checkpoints"
RESULTS_LOCATION     = f"{BASE}/Results"
MODEL_PATH           = f"{RESULTS_LOCATION}/model_full.keras"
LAST_WEIGHTS_PATH    = f"{RESULTS_LOCATION}/last.weights.h5"
META_PATH            = f"{RESULTS_LOCATION}/metadata.json"
LOG_PATH             = f"{RESULTS_LOCATION}/training_log.csv"

os.makedirs(INPUT_LOCATION, exist_ok=True)
os.makedirs(CHECKPOINT_LOCATION, exist_ok=True)
os.makedirs(RESULTS_LOCATION, exist_ok=True)

##########################################################################################################
########################################## Data preparation and shape ####################################
##########################################################################################################
print("Loading datasets...")
TARGET_FEATURE_NAME = "main_label"

train_frame = pd.read_csv(f"{INPUT_LOCATION}/train.csv", index_col=0)
val_frame   = pd.read_csv(f"{INPUT_LOCATION}/val.csv",   index_col=0)
test_frame   = pd.read_csv(f"{INPUT_LOCATION}/test.csv", index_col=0)

##########################################################################################################
########################################## Define dataset metadata #######################################
##########################################################################################################

# 1) Basic sanity checks
assert TARGET_FEATURE_NAME in train_frame.columns, f"Target '{TARGET_FEATURE_NAME}' not in train_frame"
assert TARGET_FEATURE_NAME in val_frame.columns,   f"Target '{TARGET_FEATURE_NAME}' not in val_frame"
assert TARGET_FEATURE_NAME in test_frame.columns,  f"Target '{TARGET_FEATURE_NAME}' not in test_frame"

# 2) Split features vs target
feature_cols = [c for c in train_frame.columns if c != TARGET_FEATURE_NAME]

assert set(feature_cols) == set([c for c in val_frame.columns if c != TARGET_FEATURE_NAME]), "Train/val feature columns do not match"
assert set(feature_cols) == set([c for c in test_frame.columns if c != TARGET_FEATURE_NAME]), "Train/test feature columns do not match"

# 3) Enforce float for ALL gene columns
_ = train_frame[feature_cols].apply(pd.to_numeric, errors="raise")
_ = val_frame[feature_cols].apply(pd.to_numeric, errors="raise")
_ = test_frame[feature_cols].apply(pd.to_numeric, errors="raise")

# Cast to float32
X_train  = train_frame[feature_cols].astype("float32").to_numpy(copy=False)
X_val    = val_frame[feature_cols].astype("float32").to_numpy(copy=False)
X_test   = test_frame[feature_cols].astype("float32").to_numpy(copy=False)

y_train = train_frame[TARGET_FEATURE_NAME].astype("float32").to_numpy()
y_val   = val_frame[TARGET_FEATURE_NAME].astype("float32").to_numpy()
y_test  = test_frame[TARGET_FEATURE_NAME].astype("float32").to_numpy()

# After building, y_train, y_val, and y_test are (float32) as NumPy 2D arrays:
y_train = y_train.reshape(-1, 1)
y_val   = y_val.reshape(-1, 1)
y_test  = y_test.reshape(-1, 1)

# more sanity checks
assert set(np.unique(y_train)).issubset({0.0, 1.0}), "Train population values are not binary"
assert set(np.unique(y_val)).issubset({0.0, 1.0}), "Val population values are not binary"
assert set(np.unique(y_test)).issubset({0.0, 1.0}), "Test population values are not binary"
assert np.isfinite(X_train).all() and np.isfinite(X_val).all() and np.isfinite(X_test).all(), "Non-finite values in features"
assert X_train.shape[1] == X_val.shape[1], "Mismatch in feature count between train/val"
assert X_train.shape[1] == X_test.shape[1], "Mismatch in feature count between train/test"

##########################################################################################################
############################################# Model building #############################################
##########################################################################################################
print("Building model...")
N_FEATURES = X_train.shape[1]

def create_model_from_env():
    sizes_str = os.getenv("HIDDEN", LOCAL_HIDDEN)
    sizes = [int(s) for s in sizes_str.replace(" ", "").split(",") if s]
    drop  = float(os.getenv("DROP",          LOCAL_DROP))
    act   = os.getenv("ACT",                 LOCAL_ACT)
    l1    = float(os.getenv("L1",            LOCAL_L1))
    l2    = float(os.getenv("L2",            LOCAL_L2))

    inp = keras.Input(shape=(N_FEATURES,), dtype="float32", name="genes")
    x = inp
    for i, h in enumerate(sizes, 1):
        x = layers.Dense(h, kernel_initializer="he_normal", kernel_regularizer=regularizers.L1L2(l1=l1, l2=l2), name=f"dense_{i}",)(x)
        x = layers.Activation(act, name=f"{act}_{i}")(x)
        x = layers.Dropout(drop, name=f"dropout_{i}")(x)
    out = layers.Dense(1, activation="sigmoid", name="out")(x)
    return keras.Model(inp, out, name=f"mlp_{'-'.join(map(str, sizes))}")

model = create_model_from_env()

# ------------ Model compiling preparation ------------
opt_name = (os.getenv("OPTIMIZER", LOCAL_OPTIMIZER) or "").strip().lower()
lr = float(os.getenv("LR", LOCAL_LR))
wd = float(os.getenv("WEIGHT_DECAY", LOCAL_WEIGHT_DECAY))

if opt_name == "adamw":
    optimizer = keras.optimizers.AdamW(learning_rate=lr, weight_decay=wd)
elif opt_name == "adam":
    optimizer = keras.optimizers.Adam(learning_rate=lr)
elif opt_name == "sgd":
    momentum = float(os.getenv("MOMENTUM", LOCAL_MOMENTUM))
    optimizer = keras.optimizers.SGD(learning_rate=lr, momentum=momentum, nesterov=True)
else:
    raise ValueError(f"Unknown OPTIMIZER: {opt_name}")

loss = os.getenv("LOSS", LOCAL_LOSS)
metrics = [m.strip() for m in os.getenv("METRICS", LOCAL_METRICS).split(",") if m.strip()]
model.compile(optimizer=optimizer, loss=loss, metrics=metrics)

##########################################################################################################
############################################### Callbacks ################################################
##########################################################################################################

# Reduce LR when val_loss plateaus
reduce_on_plateau = callbacks.ReduceLROnPlateau(
    monitor="val_loss",
    factor=0.5,
    patience=4,
    cooldown=2, 
    min_lr=1e-6,
    verbose=1)

# Save weights for every epoch
ckpt_all = callbacks.ModelCheckpoint(
    filepath=os.path.join(CHECKPOINT_LOCATION, "epoch{epoch:03d}-val_loss{val_loss:.4f}.weights.h5"),
    save_weights_only=True, 
    save_freq="epoch", 
    monitor="val_loss", 
    verbose=0)

# keep the BEST checkpoint by val_loss
ckpt_best = callbacks.ModelCheckpoint(
    filepath=f"{CHECKPOINT_LOCATION}/best.weights.h5",
    save_weights_only=True,
    save_best_only=True,
    monitor="val_loss",
    mode="min",
    verbose=1)

# stop early and restore best weights
early_stop = callbacks.EarlyStopping(
    monitor="val_loss",
    patience=12,
    restore_best_weights=True,
    verbose=1)

# Log all metrics to CSV for easy review
csv_logger = callbacks.CSVLogger(LOG_PATH, append=False)

class LrLogger(callbacks.Callback):
    def on_epoch_end(self, epoch, logs=None):
        if logs is None: logs = {}
        lr = float(self.model.optimizer.learning_rate)
        logs["learning_rate"] = lr

lr_logger = LrLogger()

##########################################################################################################
########################################## Model fitting #################################################
##########################################################################################################

classes=np.array([0,1])
y_classes = np.asarray(y_train).ravel()
cw = compute_class_weight(class_weight="balanced", classes=classes, y=y_classes)
class_weight = {int(c): float(w) for c, w in zip(classes, cw)}
print("Identifying class weights for balanced model fitting: ", class_weight)

print("Fitting training model...")
EPOCHS = int(os.getenv("EPOCHS", LOCAL_EPOCHS))
BATCH  = int(os.getenv("BATCH", LOCAL_BATCH))
USE_CLASS_WEIGHT = os.getenv("BALANCED_WEIGHTS", str(LOCAL_BALANCED_WEIGHTS)).strip().lower() == "true"

history = model.fit(
    X_train, y_train,
    validation_data=(X_val, y_val),
    class_weight=class_weight if USE_CLASS_WEIGHT else None,
    epochs=EPOCHS,
    batch_size=BATCH,
    callbacks=[reduce_on_plateau, ckpt_all, ckpt_best, lr_logger, csv_logger, early_stop],
    verbose=1
)

print("Saving model to Results directory...")
model.save(MODEL_PATH)
model.save_weights(LAST_WEIGHTS_PATH)

meta = {
    "feature_cols": feature_cols,
    "n_features": int(N_FEATURES),
    "label_name": TARGET_FEATURE_NAME,
    "versions": {
        "python": sys.version,
        "keras": keras.__version__,
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "backend": "torch",
    }
}

with open(META_PATH,"w") as f: json.dump(meta, f, indent=2)
    
##########################################################################################################
######################################### Test data prediction ###########################################
##########################################################################################################
print("Predicting probabilities for test dataset cells...")
probab_on_test = model.predict(X_test, batch_size=512, verbose=1).astype("float32").reshape(-1)

pred_df = pd.DataFrame(
    {"predicted": probab_on_test,
     "observed": test_frame["main_label"].astype(int)},
    index=test_frame.index).rename_axis("cell_id").reset_index()

print("Saving predicted probabilities to Results directory...")
out_path = os.path.join(RESULTS_LOCATION, "test_predictions.csv")
pred_df.to_csv(out_path, index=False)
