#!/usr/bin/env bash
# ==============================================================================
# Apple Silicon Unified Memory & Metal GPU Ceiling Utility
# ==============================================================================
# Inspects macOS Apple Silicon CPU/RAM/GPU settings and safely configures
# `iogpu.wired_limit_mb` (with built-in OS headroom safety check).
#
# Usage:
#   bash bin/mac_gpu_config.sh --info
#   sudo bash bin/mac_gpu_config.sh --set-gb 52
#   sudo bash bin/mac_gpu_config.sh --reset
# ==============================================================================
set -euo pipefail

if [[ "$(uname -s)" != "Darwin" ]]; then
    echo "This utility is for macOS Apple Silicon only (detected: $(uname -s))."
    exit 1
fi

TOTAL_BYTES=$(sysctl -n hw.memsize)
TOTAL_GB=$(( TOTAL_BYTES / 1024 / 1024 / 1024 ))
TOTAL_MB=$(( TOTAL_BYTES / 1024 / 1024 ))
PERF_CORES=$(sysctl -n hw.perflevel0.logicalcpu 2>/dev/null || sysctl -n hw.ncpu)
EFF_CORES=$(sysctl -n hw.perflevel1.logicalcpu 2>/dev/null || echo "0")
CURRENT_WIRED=$(sysctl -n iogpu.wired_limit_mb 2>/dev/null || echo "unsupported")

show_info() {
    echo "============================================================"
    echo " Apple Silicon Hardware & Unified Memory Status"
    echo "============================================================"
    echo " Chip / Brand        : $(sysctl -n machdep.cpu.brand_string 2>/dev/null || echo 'Apple Silicon')"
    echo " Architecture        : $(uname -m)"
    echo " Performance Cores   : ${PERF_CORES}"
    echo " Efficiency Cores    : ${EFF_CORES}"
    echo " Total Unified RAM   : ${TOTAL_GB} GB (${TOTAL_MB} MB)"
    echo " iogpu.wired_limit_mb: ${CURRENT_WIRED} (0 = macOS default ~65-75%)"
    echo " Recommended Safe Cap: $(( TOTAL_GB > 16 ? TOTAL_GB - 8 : TOTAL_GB - 4 )) GB"
    echo "============================================================"
    echo ""
    echo "Recommended Nextflow flags for this Mac:"
    SAFE_NF_RAM=$(( TOTAL_GB > 16 ? TOTAL_GB - 8 : TOTAL_GB - 4 ))
    echo "  --max_cpus ${PERF_CORES} --max_memory ${SAFE_NF_RAM}.GB --gpu_memory_fraction 0.70"
}

case "${1:---info}" in
    --info|-i)
        show_info
        ;;
    --set-gb)
        TARGET_GB="${2:-}"
        if [[ -z "${TARGET_GB}" || ! "${TARGET_GB}" =~ ^[0-9]+$ ]]; then
            echo "ERROR: Provide an integer GB value, e.g.: sudo bash bin/mac_gpu_config.sh --set-gb 52"
            exit 1
        fi
        MIN_OS_HEADROOM=4
        MAX_SAFE_GB=$(( TOTAL_GB - MIN_OS_HEADROOM ))
        if (( TARGET_GB > MAX_SAFE_GB )); then
            echo "ERROR: Requested ${TARGET_GB} GB exceeds safe ceiling (${MAX_SAFE_GB} GB out of ${TOTAL_GB} GB)."
            echo "       Always leave at least ${MIN_OS_HEADROOM} GB for macOS to prevent system lockups."
            exit 1
        fi
        TARGET_MB=$(( TARGET_GB * 1024 ))
        echo "Setting Metal GPU wired memory ceiling to ${TARGET_GB} GB (${TARGET_MB} MB)..."
        sysctl -w "iogpu.wired_limit_mb=${TARGET_MB}"
        echo "Done. (Temporary until next reboot.)"
        ;;
    --reset)
        echo "Resetting iogpu.wired_limit_mb to macOS default (0)..."
        sysctl -w iogpu.wired_limit_mb=0
        echo "Done."
        ;;
    *)
        echo "Usage: $0 [--info | --set-gb <GB> | --reset]"
        exit 1
        ;;
esac
