# Seurat v5 - Deep Learning with Integrated Gradients & FindMarkers

## Main goal of the pipeline
This pipeline takes a Seurat v5 object as input and runs five scripts that:
1. Build training, validation, and test datasets from two user-defined populations of the Seurat object.
2. Train a binary deep-learning model to distinguish those populations.
3. Rank genes with Integrated Gradients (IG), including directionality (toward population 0 or 1).
4. Produce evaluation plots: confusion matrix, class-probability distributions, and ROC curve.
5. Run FindMarkers, intersect its top 5 percent results with the top 5 percent IG-ranked genes, and highlight surfaceome-only overlaps via Venn diagrams.

## Essential packages and versions

### R environment (tested on 4.5.1)
Required
- Seurat >= 5.0.0

Recommended
- dplyr 1.1.4
- readr 2.1.5
- pROC 1.19.0.1
- tidyr 1.3.1
- ggplot2 3.5.2
- VennDiagram 1.7.3
- grid (ships with base R)

### Python environment (tested on 3.12.11)
Required
- Keras >= 3.0.0

Recommended
- TensorFlow 2.20.0
- PyTorch 2.8.0
- pandas 2.3.2
- numpy 1.26.4
- scikit-learn 1.7.2
- alibi 0.9.6

## Installation

### 1) Clone the repository
On Ubuntu:
```bash
sudo apt update
sudo apt install -y git r-base r-base-dev   # if needed

git clone git@github.com:miltos91/seurat-deep-learning-ig-findmarkers.git
cd seurat-deep-learning-ig-findmarkers
```

### 2) Build Python environment (deep_learn)
```bash
conda create -n deep_learn python=3.12 -y
conda activate deep_learn

pip install \
  keras==3.11.3 \
  tensorflow==2.20.0 \
  pandas==2.3.2 \
  numpy==1.26.4 \
  scikit-learn==1.7.2 \
  alibi==0.9.6 \
  torch==2.8.0
```

### 3) Install R libraries
```bash
Rscript -e 'pkgs <- c("Seurat","dplyr","readr","pROC","tidyr","ggplot2","VennDiagram"); \
miss <- setdiff(pkgs, rownames(installed.packages())); \
if(length(miss)) install.packages(miss, repos="https://cloud.r-project.org")'
```

## How to use

### 1) Configure settings.env
Edit settings.env: It is auto-loaded by the pipeline, so everything becomes an environment variable:
- Data paths: Seurat v5 object path, output folders, surfaceome list directory (surfaceome file are included).
- Populations and filters: the two population labels, thresholds for preparation and plots.
- Model or training: layers, units, dropout, epochs, batch size, class weights, seed.
- IG params: steps, chunk size, top or bottom cut-percent.
- Runtime envs: PY_CONDA_ENV, R_CONDA_ENV (set to an env name, or leave blank for system).

The file contains additional notes inline.

### 2) Run the full pipeline
The pipeline is orchestrated with [Snakemake](https://snakemake.github.io/). If needed once:
```bash
pip install snakemake        # or: conda install -c bioconda snakemake
```
Then, from the repository root:
```bash
snakemake -c1 --forceall     # run the whole pipeline
snakemake -c1                # resume: run only the stages still missing
```
You will see which interpreters are used, logs in logs/, and outputs in the folders you selected in settings.env.

Outputs (by stage):
- Input_files/ - train, validation, and test splits from the Seurat object
- Results/ - trained model, test-set predictions
- Analysis/ - IG attributions, gene lists, overlaps, Venn diagrams, evaluation plots

### Run a single stage (or skip stages)
- Comment inside the Snakefile:
  Edit the `STAGES` list in `Snakefile` and put "#" before the scripts you want to skip
  (1_Preparation.R is commented out by default):
  ```python
  STAGES = [
  #   "1_Preparation.R",
      "2_Deep_learning.py",
  #   "3_Importance_IG.py",
      "4_Accuracy_ROC.R",
      "5_Genes_analysis.R",
  ]
  ```
  
## Complete steps of the pipeline

### 1) 1_Preparation.R - dataset building
- Load packages
- Read the Seurat file
- Define populations 0 and 1 and shuffle cells per population
- Split each population into training, validation, and test sets
- Assemble population 0 and 1 cells across the splits
- Center and scale gene values
- Remove genes absent in all cells or with zero variance
- Save datasets to Input_files/

### 2) 2_Deep_learning.py - model training and test prediction
- Initialize packages
- Load datasets
- Build the model
- Compute class weights for balanced fitting
- Train on the training data
- Save the model to Results/
- Predict probabilities for the test set
- Save predictions to Results/

### 3) 3_Importance_IG.py - Integrated Gradients (directional)
- Initialize packages
- Load the trained model
- Load training and test datasets
- Replace sigmoid output with a logit layer for attribution
- Set Integrated Gradients parameters
- Chunk the test set to manage RAM
- Score gene importance and direction for populations 0 and 1
- Save results to Analysis/

### 4) 4_Accuracy_ROC.R - evaluation plots
- Load packages
- Load test-set predictions
- Generate the confusion matrix
- Generate class-probability distribution plots
- Generate the ROC curve
- Save all graphs

### 5) 5_Genes_analysis.R - markers, overlaps and Venns
- Load packages
- Load the Seurat file
- Load test-set IG importance
- Save the top 2.5 percent and bottom 2.5 percent genes by IG magnitude
- Save surfaceome-only top and bottom 2.5 percent IG genes
- Run univariate analysis with Seurat FindMarkers
- Keep the top 5 percent genes by adjusted p value
- Save up- and down-regulated top-5-percent lists
- Find and save overlaps between up-IG and up-FindMarkers (and down vs down)
- Find and save surfaceome-only overlaps
- Save overlap results as Venn diagrams
