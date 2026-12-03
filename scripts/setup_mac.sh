#!/usr/bin/env bash
# ==============================================================================
# One-Command Setup for macOS Apple Silicon (M1 / M2 / M3 / M4 / M5)
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
ENV_NAME="apple-rnaseq"

echo "============================================================"
echo " Setting up Apple Silicon RNA-seq Environment (${ENV_NAME})"
echo "============================================================"

if [[ "$(uname -s)" == "Darwin" && "$(uname -m)" != "arm64" ]]; then
    echo "WARNING: You appear to be running under x86_64/Rosetta. Switch to native arm64 terminal for full speed & Metal GPU!"
fi

# Prefer mamba / micromamba, fall back to conda
if command -v mamba >/dev/null 2>&1; then
    CONDA_CMD="mamba"
elif command -v conda >/dev/null 2>&1; then
    CONDA_CMD="conda"
else
    echo "ERROR: Neither 'mamba' nor 'conda' was found."
    echo "Install Miniforge (native Apple Silicon) first:"
    echo "  brew install --cask miniforge"
    exit 1
fi

echo "[1/3] Creating native osx-arm64 environment '${ENV_NAME}' via ${CONDA_CMD}..."
CONDA_SUBDIR=osx-arm64 "${CONDA_CMD}" env create -f "${PROJECT_ROOT}/env/environment-osx-arm64.yml" || \
CONDA_SUBDIR=osx-arm64 "${CONDA_CMD}" env update -f "${PROJECT_ROOT}/env/environment-osx-arm64.yml" --prune

echo "[2/3] Installing Apple MLX, PyTorch MPS, PyDESeq2, and Streamlit GUI via uv..."
eval "$(conda shell.bash hook)"
conda activate "${ENV_NAME}"
uv pip install -r "${PROJECT_ROOT}/env/requirements-gpu-mac.txt"

echo "[3/3] Verifying tools and Apple Metal GPU access..."
python3 - <<'PY'
import platform
print(f"Python: {platform.python_version()} ({platform.machine()})")
try:
    import mlx.core as mx
    print(f"MLX Metal available: {mx.metal.is_available()} | Device: {mx.metal.device_info() if hasattr(mx.metal, 'device_info') else 'ok'}")
except Exception as e:
    print(f"MLX check: {e}")
try:
    import torch
    print(f"PyTorch {torch.__version__} | MPS available: {torch.backends.mps.is_available()}")
except Exception as e:
    print(f"PyTorch check: {e}")
PY

for tool in nextflow falco fastqc fastp salmon kallisto STAR hisat2 featureCounts samtools rapidgzip pigz multiqc streamlit; do
    if command -v "${tool}" >/dev/null 2>&1; then
        echo "  [OK] ${tool} -> $(command -v "${tool}")"
    else
        echo "  [MISSING] ${tool}"
    fi
done

echo ""
echo "Setup complete! To start the point-and-click GUI:"
echo "  conda activate ${ENV_NAME}"
echo "  bash scripts/launch_gui.sh"
