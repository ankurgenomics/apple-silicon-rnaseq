#!/usr/bin/env bash
# ==============================================================================
# Automated GENCODE Reference Genome & Annotation Downloader
# ==============================================================================
# Downloads and decompresses matched Genome FASTA, Transcriptome FASTA, and
# Primary Gene Annotation GTF for reproducible bulk RNA-seq analysis.
#
# Usage:
#   bash scripts/download_reference.sh human   [outdir]   # GRCh38.p14 / GENCODE v46
#   bash scripts/download_reference.sh mouse   [outdir]   # GRCm39 / GENCODE vM35
# ==============================================================================
set -euo pipefail

SPECIES="${1:-human}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

case "${SPECIES}" in
    human|GRCh38|hg38)
        RELEASE="46"
        OUTDIR="${2:-${PROJECT_ROOT}/references/GRCh38_gencode_v46}"
        BASE_URL="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_${RELEASE}"
        GENOME_FILE="GRCh38.primary_assembly.genome.fa.gz"
        TX_FILE="gencode.v${RELEASE}.transcripts.fa.gz"
        GTF_FILE="gencode.v${RELEASE}.primary_assembly.annotation.gtf.gz"
        INFO_URL="https://www.gencodegenes.org/human/release_${RELEASE}.html"
        BUILD="GRCh38.p14"
        ;;
    mouse|GRCm39|mm39)
        RELEASE="M35"
        OUTDIR="${2:-${PROJECT_ROOT}/references/GRCm39_gencode_vM35}"
        BASE_URL="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_${RELEASE}"
        GENOME_FILE="GRCm39.primary_assembly.genome.fa.gz"
        TX_FILE="gencode.v${RELEASE}.transcripts.fa.gz"
        GTF_FILE="gencode.v${RELEASE}.primary_assembly.annotation.gtf.gz"
        INFO_URL="https://www.gencodegenes.org/mouse/release_${RELEASE}.html"
        BUILD="GRCm39"
        ;;
    *)
        echo "Usage: $0 <human|mouse> [output_directory]"
        exit 1
        ;;
esac

mkdir -p "${OUTDIR}"
cd "${OUTDIR}"

echo "=================================================================="
echo " Downloading GENCODE Reference: ${SPECIES} (${BUILD}, Release ${RELEASE})"
echo " Source URL : ${INFO_URL}"
echo " Destination: ${OUTDIR}"
echo "=================================================================="

for FILE in "${GENOME_FILE}" "${TX_FILE}" "${GTF_FILE}"; do
    UNZIPPED="${FILE%.gz}"
    if [[ -f "${UNZIPPED}" ]]; then
        echo "[SKIP] Already exists: ${UNZIPPED}"
        continue
    fi
    echo "[DOWNLOAD] ${BASE_URL}/${FILE}"
    curl -fL --retry 3 --progress-bar "${BASE_URL}/${FILE}" -o "${FILE}"
    echo "[DECOMPRESS] ${FILE} -> ${UNZIPPED}"
    if command -v rapidgzip >/dev/null 2>&1; then
        rapidgzip -dc "${FILE}" > "${UNZIPPED}" && rm -f "${FILE}"
    else
        gunzip -f "${FILE}"
    fi
done

echo ""
echo "=================================================================="
echo " Reference Ready in: ${OUTDIR}"
echo "   Genome FASTA        : ${OUTDIR}/${GENOME_FILE%.gz}"
echo "   Transcriptome FASTA : ${OUTDIR}/${TX_FILE%.gz}"
echo "   Annotation GTF      : ${OUTDIR}/${GTF_FILE%.gz}"
echo "=================================================================="
