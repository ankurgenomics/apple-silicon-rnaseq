#!/usr/bin/env bash
# Double-click this file in macOS Finder to install the Apple Silicon RNA-seq environment!
set -euo pipefail

cd "$(dirname "$0")"

echo "=================================================================="
echo "  Apple Silicon RNA-seq Pipeline — One-Time Automatic Installer"
echo "=================================================================="
echo ""

# Automatically install Miniforge if conda/mamba is missing
if ! command -v mamba >/dev/null 2>&1 && ! command -v conda >/dev/null 2>&1; then
    if [ -x "$HOME/miniforge3/bin/conda" ]; then
        export PATH="$HOME/miniforge3/bin:$PATH"
    elif [ -x "/opt/homebrew/Caskroom/miniforge/base/bin/conda" ]; then
        export PATH="/opt/homebrew/Caskroom/miniforge/base/bin:$PATH"
    else
        echo "Conda/Mamba not found. Installing Miniforge (native Apple Silicon)..."
        curl -fsSL "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-MacOSX-arm64.sh" -o /tmp/Miniforge3.sh
        bash /tmp/Miniforge3.sh -b -p "$HOME/miniforge3"
        rm -f /tmp/Miniforge3.sh
        export PATH="$HOME/miniforge3/bin:$PATH"
        "$HOME/miniforge3/bin/conda" init zsh || true
    fi
fi

bash scripts/setup_mac.sh

echo ""
echo "=================================================================="
echo "  ALL DONE! Next time, just double-click Launch_RNAseq_GUI.command"
echo "=================================================================="
read -r -p "Press Enter to close this window..."
