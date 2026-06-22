######################################################################################
######################### Libraries and helper #######################################
######################################################################################
print("Loading packages...")
requireNamespace("utils")
min_seurat <- package_version("5.0.0")

if (!requireNamespace("Seurat", quietly = TRUE)) {
  stop("Seurat is not installed. Please install Seurat ≥ 5.0.0.", call. = FALSE)
}
if (packageVersion("Seurat") < min_seurat) {
  stop(sprintf("Seurat %s found, but ≥ %s required.",
               as.character(packageVersion("Seurat")), min_seurat),
       call. = FALSE)
}

suppressPackageStartupMessages({
  library(dplyr)
  library(Seurat)
})

getenv_any <- function(keys, default) {
  for (k in keys) {
    v <- Sys.getenv(k, unset = "")
    if (nzchar(v)) return(v)
  }
  default
}

######################################################################################
############### Use Local fallbacks only used if env is not used #####################
######################################################################################

LOCAL_BASE       <- "to_be_filled"        # Project base location / output root for developed directories
LOCAL_SEURAT_OBJ <- "/home/test.rds"      # Seurat .rds to analyze
LOCAL_ASSAY 	 <- "to_be_filled" 	  # Set default assay, e.g. "SCT"
LOCAL_LAYER 	 <- "to_be_filled" 	  # Set default layer, e.g. "data"
LOCAL_GROUPING   <- "to_be_filled"        # seurat_obj@meta.data column used for Idents
LOCAL_POP_0      <- "to_be_filled"        # Ident name for class 0 (must match Idents) (base pop, like WT or Control)
LOCAL_POP_1      <- "to_be_filled"        # Ident name for class 1 (must match Idents) (target pop, or mutant pop...)
LOCAL_POP_0_BIN  <- 0L			  # Numeric label for POP_0
LOCAL_POP_1_BIN  <- 1L		  	  # Numeric label for POP_1
LOCAL_TRAIN      <- 0.6		  	  # Train split fraction
LOCAL_VAL        <- 0.2		  	  # Validation split fraction (test = 1 - train - val)

######################################################################################
######################## Arguements (Do not change) ##################################
######################################################################################

BASE            <- path.expand(getenv_any("BASE", LOCAL_BASE))
SEURAT_OBJ_PATH <- path.expand(getenv_any("SEURAT_OBJ", LOCAL_SEURAT_OBJ))
DEFAULT_ASSAY   <- getenv_any("DEFAULT_ASSAY", LOCAL_ASSAY)
DEFAULT_LAYER   <- getenv_any("DEFAULT_LAYER", LOCAL_LAYER)
Grouping        <- getenv_any("GROUPING", LOCAL_GROUPING)
POP_0           <- getenv_any("POP_0", LOCAL_POP_0)
POP_1           <- getenv_any("POP_1", LOCAL_POP_1)
POP_0_BINARY    <- as.integer(getenv_any("POP_0_BINARY", as.character(LOCAL_POP_0_BIN)))
POP_1_BINARY    <- as.integer(getenv_any("POP_1_BINARY", as.character(LOCAL_POP_1_BIN)))
TRAIN_SET_SIZE  <- as.numeric(getenv_any("TRAIN_SET_SIZE", as.character(LOCAL_TRAIN)))
VAL_SET_SIZE    <- as.numeric(getenv_any("VAL_SET_SIZE",   as.character(LOCAL_VAL)))

#############################################################################################################
########################################## Create directories ###############################################
#############################################################################################################

save_dir_train_val_test <- file.path(BASE, "Input_files")
dir.create(save_dir_train_val_test, recursive = TRUE, showWarnings = FALSE)

#############################################################################################################
######################################## Creating the data frames ###########################################
#############################################################################################################
print("Reading Seurat file...")
seurat_obj <- readRDS(SEURAT_OBJ_PATH)
seurat_obj <- UpdateSeuratObject(seurat_obj)   # migrate objects saved under older SeuratObject (e.g. VisiumV2 missing 'misc' slot)
Idents(seurat_obj) <- Grouping
POP_0_seurat <- subset(seurat_obj, idents = POP_0)
POP_1_seurat <- subset(seurat_obj, idents = POP_1)

POP_0_layer  <- as.data.frame(t(GetAssayData(POP_0_seurat, assay = DEFAULT_ASSAY, layer = DEFAULT_LAYER)))
POP_1_layer <- as.data.frame(t(GetAssayData(POP_1_seurat, assay = DEFAULT_ASSAY, layer = DEFAULT_LAYER)))

stopifnot(identical(rownames(POP_0_layer), rownames(POP_0_seurat@meta.data)))
stopifnot(identical(rownames(POP_1_layer), rownames(POP_1_seurat@meta.data)))

#############################################################################################################
############################################ Adding labels ##################################################
#############################################################################################################

POP_0_layer$main_label <- POP_0
POP_1_layer$main_label <- POP_1

#############################################################################################################
################################## Preparing training, validation and test dataset ##########################
#############################################################################################################
set.seed(1)
print("Creating population 0 and population 1 and shuffling cells for each population independently...")
print("Splitting each population to training, validation and test datasets...")
## ---------- POP_0 ----------
n0   <- nrow(POP_0_layer)
i0   <- sample.int(n0)
n0_tr <- floor(TRAIN_SET_SIZE * n0)
n0_va <- floor(VAL_SET_SIZE * n0)

POP_0_train <- POP_0_layer[i0[1:n0_tr], , drop = FALSE]
POP_0_val   <- POP_0_layer[i0[(n0_tr + 1):(n0_tr + n0_va)], , drop = FALSE]
POP_0_test  <- POP_0_layer[i0[(n0_tr + n0_va + 1):n0], , drop = FALSE]

## ---------- POP_1 ----------
n1   <- nrow(POP_1_layer)
i1   <- sample.int(n1)
n1_tr <- floor(TRAIN_SET_SIZE * n1)
n1_va <- floor(VAL_SET_SIZE * n1)

POP_1_train <- POP_1_layer[i1[1:n1_tr], , drop = FALSE]
POP_1_val   <- POP_1_layer[i1[(n1_tr + 1):(n1_tr + n1_va)], , drop = FALSE]
POP_1_test  <- POP_1_layer[i1[(n1_tr + n1_va + 1):n1], , drop = FALSE]

#############################################################################################################
###################################### Pull together POP_1 and POP_0 ########################################
#############################################################################################################
print("Pulling population 0 and population 1 cells across training, validation and test datasets...")
stopifnot(identical(colnames(POP_0_train), colnames(POP_1_train)))
stopifnot(identical(colnames(POP_0_val), colnames(POP_1_val)))
stopifnot(identical(colnames(POP_0_test), colnames(POP_1_test)))

pulled_train <- rbind(POP_0_train, POP_1_train)
pulled_val <- rbind(POP_0_val, POP_1_val)
pulled_test <- rbind(POP_0_test, POP_1_test)

#############################################################################################################
######################################## Exclude complete 0s gene sum #######################################
#############################################################################################################

zero_cols_train <- names(which(colSums(pulled_train[, sapply(pulled_train, is.numeric), drop=FALSE], na.rm=TRUE) == 0))
zero_cols_val   <- names(which(colSums(pulled_val[,   sapply(pulled_val,   is.numeric), drop=FALSE], na.rm=TRUE) == 0))
zero_cols_test  <- names(which(colSums(pulled_test[,  sapply(pulled_test,  is.numeric), drop=FALSE], na.rm=TRUE) == 0))

zeros_sum_val_test_train <- unique(c(zero_cols_val, zero_cols_test, zero_cols_train))

Train_no_zeros  <- pulled_train[, !(names(pulled_train) %in% zeros_sum_val_test_train), drop = FALSE]
Val_no_zeros    <- pulled_val[, !(names(pulled_val) %in% zeros_sum_val_test_train), drop = FALSE]
Test_no_zeros   <- pulled_test[, !(names(pulled_test) %in% zeros_sum_val_test_train), drop = FALSE]

#############################################################################################################
###################################### Scaling and centering ################################################
#############################################################################################################
print("Centering and scaling gene values across cells...")
train_scaled <- as.data.frame(scale(Train_no_zeros[, sapply(Train_no_zeros, is.numeric), drop=FALSE], center = TRUE, scale = TRUE))
val_scaled   <- as.data.frame(scale(Val_no_zeros[, sapply(Val_no_zeros, is.numeric), drop=FALSE], center = TRUE, scale = TRUE))
test_scaled  <- as.data.frame(scale(Test_no_zeros[, sapply(Test_no_zeros, is.numeric), drop=FALSE], center = TRUE, scale = TRUE))

#############################################################################################################
######################################### Exclude genes with 0 variance #####################################
#############################################################################################################
print("Excluding genes with no presence in any cell of the populations or 0 variance...")
na_cols_train <- names(which(colSums(is.na(train_scaled)) > 0))
na_cols_val   <- names(which(colSums(is.na(val_scaled)) > 0))
na_cols_test  <- names(which(colSums(is.na(test_scaled)) > 0))

zeros_var_val_test_train <- unique(c(na_cols_val, na_cols_test, na_cols_train))

train_no_zero_sum_var  <- train_scaled[, !(names(train_scaled) %in% zeros_var_val_test_train), drop = FALSE]
val_no_zero_sum_var    <- val_scaled[, !(names(val_scaled) %in% zeros_var_val_test_train), drop = FALSE]
test_no_zero_sum_var   <- test_scaled[, !(names(test_scaled) %in% zeros_var_val_test_train), drop = FALSE]

#############################################################################################################
############################################## Return labels ################################################
#############################################################################################################

stopifnot(identical(rownames(train_no_zero_sum_var), rownames(Train_no_zeros)))
stopifnot(identical(rownames(val_no_zero_sum_var), rownames(Val_no_zeros)))
stopifnot(identical(rownames(test_no_zero_sum_var), rownames(Test_no_zeros)))

train_no_zero_sum_var$main_label <- Train_no_zeros$main_label
val_no_zero_sum_var$main_label   <- Val_no_zeros$main_label
test_no_zero_sum_var$main_label  <- Test_no_zeros$main_label

train_no_zero_sum_var$main_label <- sub(POP_0, POP_0_BINARY, train_no_zero_sum_var$main_label, fixed = TRUE)
train_no_zero_sum_var$main_label <- sub(POP_1, POP_1_BINARY, train_no_zero_sum_var$main_label, fixed = TRUE)

val_no_zero_sum_var$main_label <- sub(POP_0, POP_0_BINARY, val_no_zero_sum_var$main_label, fixed = TRUE)
val_no_zero_sum_var$main_label <- sub(POP_1, POP_1_BINARY, val_no_zero_sum_var$main_label, fixed = TRUE)

test_no_zero_sum_var$main_label <- sub(POP_0, POP_0_BINARY, test_no_zero_sum_var$main_label, fixed = TRUE)
test_no_zero_sum_var$main_label <- sub(POP_1, POP_1_BINARY, test_no_zero_sum_var$main_label, fixed = TRUE)

#############################################################################################################
################################################ Save #######################################################
#############################################################################################################
print("Saving training, validation and test datasets into Input_files directory...")
write.csv(train_no_zero_sum_var, file = file.path(save_dir_train_val_test, "train.csv"), row.names = TRUE)
write.csv(val_no_zero_sum_var, file = file.path(save_dir_train_val_test, "val.csv"), row.names = TRUE)
write.csv(test_no_zero_sum_var, file = file.path(save_dir_train_val_test, "test.csv"), row.names = TRUE)
