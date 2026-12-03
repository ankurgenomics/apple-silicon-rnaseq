#!/usr/bin/env bash
# ==============================================================================
# Build Chip-Tuned Native Apple Silicon STAR (-O3 -mcpu=native)
# ==============================================================================
# Generic Bioconda ARM64 STAR binaries target baseline arm64. Compiling STAR
# natively on your M1/M2/M3/M4/M5 Mac with `-O3 -mcpu=native` unlocks exact
# Apple Silicon CPU microarchitecture & NEON instructions (10-20% faster).
# ==============================================================================
set -euo pipefail

if [[ "$(uname -s)" != "Darwin" || "$(uname -m)" != "arm64" ]]; then
    echo "ERROR: This script is designed for macOS Apple Silicon (arm64)."
    exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
BUILD_ROOT="${PROJECT_ROOT}/.build_star_native"

if [[ -n "${CONDA_PREFIX:-}" ]]; then
    INSTALL_BIN="${CONDA_PREFIX}/bin"
else
    INSTALL_BIN="${PROJECT_ROOT}/bin"
fi

echo "============================================================"
echo " Compiling Chip-Tuned STAR (-O3 -mcpu=native) for Apple Silicon"
echo " Target CPU : $(sysctl -n machdep.cpu.brand_string 2>/dev/null || echo 'Apple Silicon')"
echo " Install to : ${INSTALL_BIN}/STAR"
echo "============================================================"

rm -rf "${BUILD_ROOT}"
git clone --depth 1 https://github.com/alexdobin/STAR.git "${BUILD_ROOT}"

cd "${BUILD_ROOT}/source"
NCPU=$(sysctl -n hw.perflevel0.logicalcpu 2>/dev/null || sysctl -n hw.ncpu)

make -j "${NCPU}" STARforMacStatic \
    CXX=clang++ \
    CXXFLAGSextra="-O3 -mcpu=native -mtune=native" \
|| make -j "${NCPU}" STAR \
    CXX=clang++ \
    CXXFLAGSextra="-O3 -mcpu=native -mtune=native"

cp "${BUILD_ROOT}/source/STAR" "${INSTALL_BIN}/STAR"
chmod +x "${INSTALL_BIN}/STAR"

echo ""
echo "============================================================"
echo " SUCCESS! Installed chip-tuned native STAR:"
"${INSTALL_BIN}/STAR" --version
echo "============================================================"
