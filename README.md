# `apple-silicon-rnaseq`

[![Nextflow](https://img.shields.io/badge/Nextflow-DSL2%20%E2%89%A524.04-23aa62.svg)](https://www.nextflow.io/)
[![Platform](https://img.shields.io/badge/Platform-macOS%20Apple%20Silicon%20(arm64)-000000.svg)](https://support.apple.com/en-us/116943)
[![GPU](https://img.shields.io/badge/Apple%20GPU-Metal%20%7C%20MLX%20%7C%20MPS-0072b2.svg)](https://github.com/ml-explore/mlx)
[![License](https://img.shields.io/badge/License-All%20Rights%20Reserved-red.svg)](LICENSE)

**An end-to-end, reproducible bulk RNA-seq Nextflow DSL2 pipeline and Galaxy-inspired local GUI engineered natively for macOS Apple Silicon (M1 / M2 / M3 / M4 / M5 Pro, Max, and Ultra).**

Designed so collaborators only need to supply raw `.fastq.gz` files to generate **journal-ready 300-DPI PNG + vector PDF figures**, a **self-contained scientific HTML report**, a **manuscript Methods draft (`Methods_Draft.md`)**, **BibTeX citations (`citations.bib`)**, and a **byte-level reproducibility manifest** capturing every explicit and default parameter, software version, and reference database provenance.

---

## Live Example Outputs & Collaborator SOP

| Resource | Description |
| :--- | :--- |
| **[Standard Operating Procedure (SOP)](docs/SOP_BULK_RNASEQ_APPLE_SILICON.md)** | Formal end-to-end protocol: `.fastq.gz` files to *Nature Methods*-grade figures, QC gates, interpretation, and GEO/SRA deposition |
| **[Collaborator Step-by-Step Guide (GUI & CLI Separate)](docs/COLLABORATOR_GUIDE_TRISTEN.md)** | Ultra-granular walkthrough with completely separate Track A (100% GUI) and Track B (100% CLI) instructions |
| **[Example Illustrated Report (Markdown)](docs/example_report/RNAseq_Analysis_Report.md)** | Complete 20,000-gene × 12-sample analysis rendered directly on GitHub with all 8 figures, interpretation, exact CLI, versions & GENCODE GRCh38 v46 provenance |
| **[Example Self-Contained HTML Report](docs/example_report/RNAseq_Analysis_Report.html)** | Single-file HTML report with base64-embedded 300-DPI figures (download & open in any browser) |
| **[Manuscript Methods Draft](docs/example_report/Methods_Draft.md)** & **[BibTeX](docs/example_report/citations.bib)** | Ready-to-paste *Materials & Methods* paragraph and bibliography generated automatically for every run |
| **[Reproducibility Manifest](docs/example_report/reproducibility_manifest.json)** | Machine-readable audit of all explicit + default parameters, captured software versions, and SHA-256 reference checksums |

| Principal Component Analysis (300 DPI) | Labeled Volcano Plot — PyDESeq2 (300 DPI) |
| :---: | :---: |
| ![PCA Plot](docs/example_figures/pca_plot.png) | ![Volcano Plot](docs/example_figures/volcano_treated_vs_control.png) |

---

## Pipeline Architecture

```mermaid
flowchart LR
    A["Raw FASTQ.gz"] --> B["C++ falco / FastQC"]
    A --> C["fastp Trimming"]
    C --> D["Trimmed QC"]
    C --> E1["STAR Turbo (rapidgzip + streamed samtools sort --write-index + GeneCounts)"]
    C --> E2["HISAT2 (Low-RAM ~8 GB BAM)"]
    C --> E3["Salmon (Native ARM64)"]
    C --> E4["MetalKallisto (Apple Metal GPU)"]
    E1 --> F["featureCounts (optional)"]
    E2 --> F
    E1 --> G["Unified Gene Count & TPM Merger"]
    E3 --> G
    E4 --> G
    F --> G
    G --> H["PyDESeq2 DE (Volcano + MA)"]
    G --> I["Apple MLX / MPS GPU Analytics (PCA, Scree, QC, Clustermaps)"]
    H --> J["Self-Contained HTML/MD Report + Methods_Draft.md + citations.bib"]
    I --> J
    B & C & D & E1 & E2 & E3 & E4 & F --> K["MultiQC Report"]
```

---

## Key Technical Capabilities

### 1. Apple Silicon True-STAR Turbo Acceleration
Because NVIDIA Parabricks is CUDA-only and Docker/Podman on macOS runs inside a Linux VM without Apple Metal GPU access, this pipeline runs natively on `osx-arm64` Conda/Mamba + `uv` and eliminates the five primary macOS RNA-seq bottlenecks:
- **C++ `falco` QC (`--qc_tool auto`)**: 5–10× faster MultiQC-compatible drop-in replacement for Java `FastQC`.
- **Parallel `rapidgzip -dc` (`--star_decompressor auto`)**: True multi-core decompression of standard `.fastq.gz` files (2–4× faster STAR I/O than single-threaded `gunzip`/`pigz -dc`).
- **Streamed `STAR BAM_Unsorted | samtools sort --write-index` (`--star_stream_samtools_sort true`)**: Single-pass `libdeflate`-accelerated BAM coordinate sorting and `.bai` indexing with level-1 compression (25–50% faster than STAR's internal sorter + separate indexing).
- **Zero-cost `STAR --quantMode GeneCounts`**: Counts genes during alignment at ~0% overhead (with optional `--skip_featurecounts true` to eliminate a second full BAM read pass).
- **Chip-tuned native STAR (`scripts/build_star_native_mac.sh`)**: Optional `clang++ -O3 -mcpu=native` build tailored to M1–M5 microarchitectures, paired with Performance (P) core thread pinning and sequential Unified RAM page-cache scheduling (`--star_max_forks 1`).

### 2. Seven Selectable Aligner Modes (`--aligner`)
| Mode | Engine(s) | Typical RAM (Human) | Best Use Case |
| :--- | :--- | :---: | :--- |
| `both` *(default)* | Salmon + STAR Turbo + featureCounts | ~32–36 GB | Comprehensive analysis (splice-aware BAMs + isoform TPMs) on ≥48–64 GB Macs |
| `star` | STAR Turbo + GeneCounts / featureCounts | ~32–36 GB | Fastest true base-level splice-aware genome alignment on ≥48–64 GB Macs |
| `hisat2` | HISAT2 + featureCounts | **~8 GB** | True splice-aware BAMs on **16–32 GB Macs** without SSD swap |
| `salmon_hisat2` | Salmon + HISAT2 + featureCounts | **~8 GB** | Fast transcript quantification + low-RAM BAMs on 16–32 GB Macs |
| `salmon` | Salmon (`osx-arm64`) | **~4–8 GB** | Fastest stable gene/transcript DE when BAMs are not required (5–15× faster) |
| `metalkallisto` | Apple Metal GPU `metalkallisto` *(experimental)* | **~4–8 GB** | Native Apple Metal GPU pseudoalignment (`pachterlab/kallisto` `metal` branch; falls back to CPU `kallisto`) |
| `metalkallisto_star` | MetalKallisto + STAR Turbo | ~32–36 GB | Metal GPU quantification + STAR BAMs |

### 3. Explicit Unified Memory & Apple GPU Controls
- **CLI & GUI Sliders:** `--max_cpus`, `--max_memory`, `--gpu_enabled`, `--gpu_backend` (`auto`/`mlx`/`mps`/`cpu`), `--gpu_memory_fraction`, `--gpu_memory_limit_gb`, and `--gpu_max_forks`.
- **Hardware Tier Profiles (`conf/mac_profiles.config`):** `mac_16gb`, `mac_32gb`, `mac_48gb`, `mac_64gb`, `mac_128gb`, and `mac_studio_ultra`.
- **macOS Metal Wired Limit Utility:** `bash bin/mac_gpu_config.sh --info` / `sudo bash bin/mac_gpu_config.sh --set-gb <GB>`.

### 4. Galaxy-Inspired Local GUI (`app/gui_launcher.py`)
- Double-click macOS Finder launchers (`Install_On_Mac.command`, `Launch_RNAseq_GUI.command`) — zero terminal usage required.
- Auto-detects Mac RAM, P/E cores, and Metal/MLX status; every widget displays hardware-aware `?` hover tooltips indicating recommended settings for that specific laptop.
- Automated `.fastq.gz` folder scanner (`scripts/auto_samplesheet.py`) and one-click GENCODE reference downloader (`scripts/download_reference.sh`).
- Left-sidebar **Run History & `(i)` Provenance Inspector**, **Interactive DE Gene Filter**, **Tool Help & Citations Tab**, and 1-click **Publication Bundle Downloads** (`HTML Report`, `Methods_Draft.md`, `citations.bib`, `reproducibility_manifest.json`).

---

## Quickstart

### Track A — Point-and-Click GUI (Recommended for Collaborators)
1. Download or clone this repository on your Apple Silicon Mac.
2. Double-click **`Install_On_Mac.command`** once (automatically installs Miniforge if absent + native `osx-arm64` tools + Apple MLX/MPS + GUI).
3. Double-click **`Launch_RNAseq_GUI.command`** to open the browser interface at `http://localhost:8501`.
4. Follow **[`docs/SOP_BULK_RNASEQ_APPLE_SILICON.md`](docs/SOP_BULK_RNASEQ_APPLE_SILICON.md)** for exact end-to-end steps from raw `.fastq.gz` files to publication.

### Track B — Command Line (Nextflow CLI)
```bash
# 1. One-time environment installation
bash scripts/setup_mac.sh
conda activate apple-rnaseq

# 2. Download matched reference genome & GTF (Human GRCh38.p14 GENCODE v46 or Mouse GRCm39 vM35)
bash scripts/download_reference.sh human

# 3. Auto-generate samplesheet from any folder of .fastq.gz files
python3 scripts/auto_samplesheet.py --fastq-dir /path/to/fastq --output samplesheet.csv

# 4. Run end-to-end pipeline (example: 64 GB Apple Silicon Mac, STAR Turbo + Salmon)
nextflow run main.nf \
  -profile local_env,mac_64gb \
  --input samplesheet.csv \
  --aligner both \
  --genome_fasta references/GRCh38_gencode_v46/GRCh38.primary_assembly.genome.fa \
  --transcriptome_fasta references/GRCh38_gencode_v46/gencode.v46.transcripts.fa \
  --gtf references/GRCh38_gencode_v46/gencode.v46.primary_assembly.annotation.gtf \
  --reference_species "Homo sapiens" \
  --reference_build "GRCh38.p14" \
  --reference_source "GENCODE" \
  --reference_release "Release 46" \
  --reference_download_url "https://www.gencodegenes.org/human/release_46.html" \
  --outdir results \
  -resume
```

*(Pass `--star_index`, `--salmon_index`, `--hisat2_index`, or `--kallisto_index` on subsequent runs to reuse pre-built indices.)*

---

## Publication-Ready Figures & Measured Benchmarks

All figures below are generated automatically at **300 DPI PNG + vector PDF** (benchmarked on a 20,000-gene × 12-sample dataset; full downstream merge + PyDESeq2 + 5 plots + self-contained HTML report completes in **~48.7 s**):

| Library Size & Expression Distribution QC | MA Plot (Expression vs. Fold Change) |
| :---: | :---: |
| ![Library QC](docs/example_figures/library_qc_panel.png) | ![MA Plot](docs/example_figures/ma_plot_treated_vs_control.png) |

| Sample Correlation Clustermap | Top 50 Variable Genes Heatmap |
| :---: | :---: |
| ![Sample Correlation](docs/example_figures/sample_correlation_heatmap.png) | ![Top 50 Heatmap](docs/example_figures/top_variable_genes_heatmap.png) |

| PCA Scree & Cumulative Variance | Measured Downstream Execution Timings |
| :---: | :---: |
| ![PCA Scree](docs/example_figures/pca_scree.png) | ![Step Timings](docs/example_figures/step_timings.png) |

---

## Repository Structure

```text
apple-silicon-rnaseq/
├── main.nf                              # Nextflow DSL2 pipeline orchestrator
├── nextflow.config                      # Core parameters, GPU/UMA controls, reporting
├── conf/                                # base.config & mac_profiles.config (16 GB – 512 GB tiers)
├── modules/local/                       # Modular DSL2 processes (falco/FastQC, fastp, STAR, HISAT2, Salmon, MetalKallisto, featureCounts, PyDESeq2, MLX GPU, Report, MultiQC)
├── bin/                                 # merge_counts.py, run_pydeseq2.py, gpu_rnaseq_analytics.py, generate_report.py, mac_gpu_config.sh
├── app/gui_launcher.py                  # Galaxy-inspired Streamlit GUI launcher
├── scripts/                             # setup_mac.sh, auto_samplesheet.py, download_reference.sh, build_star_native_mac.sh, build_metalkallisto_mac.sh
├── env/                                 # environment-osx-arm64.yml & requirements-gpu-mac.txt
├── docs/
│   ├── COLLABORATOR_GUIDE_TRISTEN.md    # Ultra-granular collaborator guide (separate end-to-end GUI & CLI tracks)
│   ├── SOP_BULK_RNASEQ_APPLE_SILICON.md # Formal Standard Operating Procedure (Nature Methods aligned)
│   ├── example_report/                  # Live sample HTML/MD report, Methods_Draft.md, citations.bib, manifest
│   └── example_figures/                 # 300-DPI sample figures
├── tests/test_pipeline.py               # Automated end-to-end integration test suite
├── Install_On_Mac.command               # Double-click macOS installer
├── Launch_RNAseq_GUI.command            # Double-click macOS GUI launcher
├── CITATION.cff                         # GitHub Citation File Format metadata
├── CHANGELOG.md                         # Release history
└── LICENSE                              # All Rights Reserved (Permission & Credit Required)
```

---

## Verification & Testing

```bash
python3 -m unittest discover -s tests -v
python3 scripts/test_downstream_local.py
```

Continuous Integration runs automatically on `macos-latest` via [`.github/workflows/ci.yml`](.github/workflows/ci.yml).

## License, Permissions & Mandatory Attribution

**Copyright © 2026 Ankur Sharma (`ankurgenomics`, `ankurs@a-star.edu.sg`). All Rights Reserved.**

This software is **proprietary** and is **not** licensed for unrestricted public or commercial use. **No individual, laboratory, or organization may use, copy, modify, or redistribute this software without prior explicit written permission from Ankur Sharma.** Authorized collaborators must provide explicit credit and citation (see [`LICENSE`](LICENSE) and [`CITATION.cff`](CITATION.cff)) in any resulting manuscript, preprint, or presentation, and must not redistribute the code to third parties.
