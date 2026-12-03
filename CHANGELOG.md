# Changelog

All notable changes to `apple-silicon-rnaseq` are documented in this file following [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and [Semantic Versioning](https://semver.org/).

## [1.0.0] - 2026-12-03

### Added
- **End-to-end Nextflow DSL2 bulk RNA-seq workflow (`main.nf`)** engineered natively for macOS Apple Silicon (`osx-arm64`).
- **Seven selectable alignment/quantification modes (`--aligner`)**: `both` (Salmon + STAR), `star`, `hisat2`, `salmon_hisat2`, `salmon`, `metalkallisto` (experimental Apple Metal GPU pseudoalignment from `pachterlab/kallisto` `metal` branch), and `metalkallisto_star`.
- **Apple Silicon True-STAR Turbo optimizations**: C++ `falco` QC (with `FastQC` fallback), multi-core `rapidgzip` FASTQ decompression, single-pass streamed `STAR BAM_Unsorted | samtools sort --write-index` (`libdeflate`), zero-cost `STAR --quantMode GeneCounts`, Performance-core thread pinning, and optional native `-O3 -mcpu=native` STAR builder (`scripts/build_star_native_mac.sh`).
- **Explicit Unified Memory & Apple Metal GPU controls**: hardware tier presets (`mac_16gb` through `mac_studio_ultra`), `--max_cpus`, `--max_memory`, `--gpu_memory_fraction`, `--gpu_memory_limit_gb`, and `bin/mac_gpu_config.sh` for `iogpu.wired_limit_mb`.
- **Apple MLX & PyTorch MPS downstream analytics (`bin/gpu_rnaseq_analytics.py`)** and **PyDESeq2 differential expression (`bin/run_pydeseq2.py`)** producing 300-DPI PNG + vector PDF publication figures.
- **Automated Scientific & Reproducibility Report (`bin/generate_report.py`)**: self-contained `RNAseq_Analysis_Report.html`, GitHub-rendered Markdown report, draft `Methods_Draft.md`, `citations.bib`, and `reproducibility_manifest.json` capturing every explicit and default parameter, software version, and reference database URL/checksum.
- **Galaxy-inspired local Streamlit GUI (`app/gui_launcher.py`)** with macOS Finder `.command` launchers, Run History sidebar, hardware-aware `?` hover tooltips, interactive DE explorer, automated FASTQ folder discovery (`scripts/auto_samplesheet.py`), and GENCODE reference downloader (`scripts/download_reference.sh`).
- **Collaborator Standard Operating Procedure (`docs/SOP_BULK_RNASEQ_APPLE_SILICON.md`)** aligned with *Nature Methods* / Nature Portfolio reporting standards.
- **Automated CI (`macos-latest`) and end-to-end unit/integration test suite (`tests/test_pipeline.py`)**.
