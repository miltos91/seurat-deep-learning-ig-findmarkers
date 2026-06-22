# =============================================================================
# Seurat v5 -> Deep Learning + Integrated Gradients + FindMarkers
# Snakemake port of run_pipeline.sh (faithful linear mirror).
#
# The five scripts run in order. Runtime config (incl. which conda env or the
# system interpreter to use) is read from settings.env exactly as before — the
# Snakefile hardcodes nothing.
#
# Run:        snakemake --cores 1 --forceall      # run the whole pipeline
# Resume:     snakemake --cores 1                 # run only missing stages
# Skip a stage: comment out its line in STAGES below (same idea as the bash).
# =============================================================================

import os

SCRIPT_DIR  = os.path.dirname(os.path.abspath(workflow.snakefile))
SCRIPTS_DIR = os.path.join(SCRIPT_DIR, "Scripts")
LOG_DIR     = os.path.join(SCRIPT_DIR, "logs")
SETTINGS    = os.path.join(SCRIPT_DIR, "settings.env")

# ---------------------------------------------------------------------------
# Stage selection: comment out a line to SKIP that script (1_Preparation.R is
# commented out by default, matching the original run_pipeline.sh).
# ---------------------------------------------------------------------------
STAGES = [
    "1_Preparation.R",
    "2_Deep_learning.py",
    "3_Importance_IG.py",
    "4_Accuracy_ROC.R",
    "5_Genes_analysis.R",
]

def sentinel(script):
    """Deterministic per-stage completion marker."""
    return os.path.join(LOG_DIR, ".stage_%s.done" % script[0])

def prev_sentinel(script):
    """Sentinel of the previous *enabled* stage, so stages stay ordered."""
    if script not in STAGES:
        return []
    i = STAGES.index(script)
    return sentinel(STAGES[i - 1]) if i > 0 else []

# ---------------------------------------------------------------------------
# Shared recipe: source settings.env, build the Python/R command (conda env or
# system interpreter), run the script and tee a timestamped log. This mirrors
# run_pipeline.sh one-to-one.
# ---------------------------------------------------------------------------
RUN = r'''
set -euo pipefail
set -a; source "%(settings)s"; set +a

# Normalize sentinel values: "", "-", "system", "none" => use system interpreter
shopt -s nocasematch
case "${{PY_CONDA_ENV:-}}" in ""|"-"|"system"|"none") PY_CONDA_ENV="" ;; esac
case "${{R_CONDA_ENV:-}}"  in ""|"-"|"system"|"none") R_CONDA_ENV=""  ;; esac
shopt -u nocasematch
export PYTHONUNBUFFERED=1

if [ "{params.kind}" = "PY" ]; then
    if [ -n "${{PY_CONDA_ENV:-}}" ]; then
        command -v conda >/dev/null || (echo "ERROR: conda not found but PY_CONDA_ENV is set." && exit 1)
        INTERP="conda run --no-capture-output -n ${{PY_CONDA_ENV}} python -u"
    else
        INTERP="$(command -v python3 || command -v python) -u"
    fi
else
    if [ -n "${{R_CONDA_ENV:-}}" ]; then
        command -v conda >/dev/null || (echo "ERROR: conda not found but R_CONDA_ENV is set." && exit 1)
        INTERP="stdbuf -oL -eL conda run --no-capture-output -n ${{R_CONDA_ENV}} Rscript --vanilla"
    else
        INTERP="stdbuf -oL -eL Rscript --vanilla"
    fi
fi

mkdir -p "%(logdir)s"
LOG="%(logdir)s/{params.logbase}_$(date +%%F_%%H-%%M).log"
echo ">>> starting {params.tag}  (interpreter: $INTERP)"
$INTERP "%(scripts)s/{params.script}" 2>&1 | tee "$LOG"
touch "{output}"
''' % {"settings": SETTINGS, "logdir": LOG_DIR, "scripts": SCRIPTS_DIR}

# ---------------------------------------------------------------------------
# Default target: the sentinels of every enabled stage.
# ---------------------------------------------------------------------------
rule all:
    input:
        [sentinel(s) for s in STAGES]

rule preparation:
    input:  prev_sentinel("1_Preparation.R")
    output: sentinel("1_Preparation.R")
    params: kind="R",  script="1_Preparation.R",   tag="R1",  logbase="01_R_preparation"
    shell:  RUN

rule deep_learning:
    input:  prev_sentinel("2_Deep_learning.py")
    output: sentinel("2_Deep_learning.py")
    params: kind="PY", script="2_Deep_learning.py", tag="PY2", logbase="02_py_deeplearn"
    shell:  RUN

rule importance_ig:
    input:  prev_sentinel("3_Importance_IG.py")
    output: sentinel("3_Importance_IG.py")
    params: kind="PY", script="3_Importance_IG.py", tag="PY3", logbase="03_py_importance"
    shell:  RUN

rule accuracy_roc:
    input:  prev_sentinel("4_Accuracy_ROC.R")
    output: sentinel("4_Accuracy_ROC.R")
    params: kind="R",  script="4_Accuracy_ROC.R",   tag="R4",  logbase="04_R_roc"
    shell:  RUN

rule genes_analysis:
    input:  prev_sentinel("5_Genes_analysis.R")
    output: sentinel("5_Genes_analysis.R")
    params: kind="R",  script="5_Genes_analysis.R", tag="R5",  logbase="05_R_genes"
    shell:  RUN
