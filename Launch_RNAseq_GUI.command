#!/usr/bin/env bash
# Double-click this file in macOS Finder to open the Point-and-Click RNA-seq GUI!
set -euo pipefail

cd "$(dirname "$0")"

# Locate conda/mamba automatically even when launched from Finder
for CAND in \
    "$HOME/miniforge3/etc/profile.d/conda.sh" \
    "$HOME/mambaforge/etc/profile.d/conda.sh" \
    "$HOME/miniconda3/etc/profile.d/conda.sh" \
    "$HOME/anaconda3/etc/profile.d/conda.sh" \
    "/opt/homebrew/Caskroom/miniforge/base/etc/profile.d/conda.sh" \
    "/opt/homebrew/anaconda3/etc/profile.d/conda.sh"; do
    if [ -f "$CAND" ]; then
        # shellcheck disable=SC1090
        source "$CAND"
        break
    fi
done

if ! command -v conda >/dev/null 2>&1; then
    echo "ERROR: Could not find Conda. Please double-click Install_On_Mac.command first."
    read -r -p "Press Enter to close..."
    exit 1
fi

conda activate apple-rnaseq
echo "Starting Apple Silicon RNA-seq GUI in your browser..."
echo "Keep this window open while the pipeline is running."
echo ""
streamlit run app/gui_launcher.py --server.headless false
