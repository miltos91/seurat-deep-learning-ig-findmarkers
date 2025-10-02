#!/usr/bin/env bash
set -Eeuo pipefail
trap 'echo "[FAIL] Pipeline error"; exit 1' ERR

# ================== CONFIG (fallback defaults; will be overridden by settings.env) ==================
PY_CONDA_ENV="${PY_CONDA_ENV:-deep_learn}"
R_CONDA_ENV="${R_CONDA_ENV:-}"
# ===================================================================================================

SCRIPT_DIR="$(cd -- "$(dirname "${BASH_SOURCE[0]}")" >/dev/null 2>&1 && pwd)"
SCRIPTS_DIR="$SCRIPT_DIR/Scripts"
LOG_DIR="$SCRIPT_DIR/logs"
mkdir -p "$LOG_DIR"

# Load user config (exports all vars from settings.env)
set -a; source "$SCRIPT_DIR/settings.env"; set +a

# Normalize sentinel values from settings.env: "", "-", "system", "none" => use system interpreters
shopt -s nocasematch
case "${PY_CONDA_ENV:-}" in ""|"-"|"system"|"none") PY_CONDA_ENV="";; esac
case "${R_CONDA_ENV:-}"  in ""|"-"|"system"|"none") R_CONDA_ENV="";; esac
shopt -u nocasematch

export PYTHONUNBUFFERED=1

# ---- Build Python command ----
if [[ -n "$PY_CONDA_ENV" ]]; then
  command -v conda >/dev/null || { echo "ERROR: conda not found but PY_CONDA_ENV is set."; exit 1; }
  PY_EXE="$(conda run -n "$PY_CONDA_ENV" python -c 'import sys; print(sys.executable)')"
  PY_CMD=("$PY_EXE" -u)
  PY_ENV_DISPLAY="$PY_CONDA_ENV"
else
  PY_EXE="$(command -v python3 || command -v python)"
  PY_CMD=("$PY_EXE" -u)
  PY_ENV_DISPLAY="system"
fi

# ---- Build R command (line-buffered) ----
if [[ -n "$R_CONDA_ENV" ]]; then
  command -v conda >/dev/null || { echo "ERROR: conda not found but R_CONDA_ENV is set."; exit 1; }
  R_EXE_DISPLAY="$(conda run -n "$R_CONDA_ENV" bash -lc 'command -v Rscript')"
  R_CMD=(stdbuf -oL -eL conda run -n "$R_CONDA_ENV" Rscript --vanilla)
  R_ENV_DISPLAY="$R_CONDA_ENV"
else
  R_EXE_DISPLAY="$(command -v Rscript)"
  R_CMD=(stdbuf -oL -eL Rscript --vanilla)
  R_ENV_DISPLAY="system"
fi

# ---- Show what will be used ----
echo "[using] Python: $PY_EXE -u  (env: $PY_ENV_DISPLAY)"
echo "[using] R:      ${R_EXE_DISPLAY:-Rscript} --vanilla  (env: $R_ENV_DISPLAY)"

# ===== Run Scripts =====
echo ">>> starting R1"  ; "${R_CMD[@]}" "$SCRIPTS_DIR/1_Preparation.R"        2>&1 | tee "$LOG_DIR/01_R_preparation_$(date +%F_%H-%M).log"
echo ">>> starting PY2" ; "${PY_CMD[@]}"   "$SCRIPTS_DIR/2_Deep_learning.py"  2>&1 | tee "$LOG_DIR/02_py_deeplearn_$(date +%F_%H-%M).log"
echo ">>> starting PY3" ; "${PY_CMD[@]}"   "$SCRIPTS_DIR/3_Importance_IG.py"  2>&1 | tee "$LOG_DIR/03_py_importance_$(date +%F_%H-%M).log"
echo ">>> starting R4"  ; "${R_CMD[@]}" "$SCRIPTS_DIR/4_Accuracy_ROC.R"       2>&1 | tee "$LOG_DIR/04_R_roc_$(date +%F_%H-%M).log"
echo ">>> starting R5"  ; "${R_CMD[@]}" "$SCRIPTS_DIR/5_Genes_analysis.R"     2>&1 | tee "$LOG_DIR/05_R_genes_$(date +%F_%H-%M).log"

echo "[OK] Pipeline completed"

