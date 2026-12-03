#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

echo "Launching Apple Silicon RNA-seq GUI..."
cd "${PROJECT_ROOT}"
exec streamlit run app/gui_launcher.py --server.headless false
