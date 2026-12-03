#!/usr/bin/env bash
# ==============================================================================
# Build Experimental Apple Metal GPU Pseudoaligner (`metalkallisto`) on macOS
# ==============================================================================
# Source: https://github.com/pachterlab/kallisto (branch: metal)
# Requires: Apple Silicon Mac (M1/M2/M3/M4/M5) + Xcode Command Line Tools + CMake
#
# Installs `metalkallisto` and `kallisto.metallib` into the active Conda env
# (or into ./bin/metalkallisto_bin if Conda is not active).
# ==============================================================================
set -euo pipefail

if [[ "$(uname -s)" != "Darwin" ]]; then
    echo "ERROR: metalkallisto requires macOS Apple Silicon (Metal SDK)."
    exit 1
fi

if ! xcrun -f metal >/dev/null 2>&1; then
    echo "ERROR: Apple Metal compiler ('xcrun metal') not found."
    echo "Please install Xcode from the Mac App Store (full Xcode, not just Command Line Tools)"
    echo "and run: sudo xcode-select -s /Applications/Xcode.app/Contents/Developer"
    exit 1
fi

if ! command -v cmake >/dev/null 2>&1; then
    echo "ERROR: cmake not found. Install via: brew install cmake (or activate apple-rnaseq conda env)"
    exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
BUILD_ROOT="${PROJECT_ROOT}/.build_metalkallisto"

if [[ -n "${CONDA_PREFIX:-}" ]]; then
    INSTALL_BIN="${CONDA_PREFIX}/bin"
else
    INSTALL_BIN="${PROJECT_ROOT}/bin"
fi

echo "============================================================"
echo " Building metalkallisto (Apple Metal GPU) from pachterlab/kallisto"
echo " Install target: ${INSTALL_BIN}"
echo "============================================================"

rm -rf "${BUILD_ROOT}"
git clone --depth 1 --branch metal https://github.com/pachterlab/kallisto.git "${BUILD_ROOT}"

mkdir -p "${BUILD_ROOT}/build"
cd "${BUILD_ROOT}/build"

NCPU=$(sysctl -n hw.perflevel0.logicalcpu 2>/dev/null || sysctl -n hw.ncpu)

cmake .. \
    -DCMAKE_BUILD_TYPE=Release \
    -DUSE_HDF5=OFF \
    -DUSE_BAM=OFF \
    -DMAX_KMER_SIZE=32

cmake --build . --target metalkallisto -j "${NCPU}"

cp "${BUILD_ROOT}/build/src/metalkallisto" "${INSTALL_BIN}/metalkallisto"
cp "${BUILD_ROOT}/build/src/kallisto.metallib" "${INSTALL_BIN}/kallisto.metallib"
chmod +x "${INSTALL_BIN}/metalkallisto"

echo ""
echo "============================================================"
echo " SUCCESS! Installed metalkallisto + kallisto.metallib"
echo " Location: ${INSTALL_BIN}/metalkallisto"
echo "============================================================"
"${INSTALL_BIN}/metalkallisto" || true
