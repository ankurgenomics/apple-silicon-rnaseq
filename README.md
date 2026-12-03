# Apple Silicon GPU-Focused End-to-End Bulk RNA-seq Pipeline

> **📊 Explore Live Example Outputs & Publication Report Directly on GitHub:**
> - **Full Illustrated Scientific & Reproducibility Report (with all 8 embedded 300-DPI figures, biological interpretation, exact CLI + all defaults, software versions & GENCODE GRCh38 v46 provenance):** **[`docs/example_report/RNAseq_Analysis_Report.md`](docs/example_report/RNAseq_Analysis_Report.md)** *(and standalone downloadable **[`RNAseq_Analysis_Report.html`](docs/example_report/RNAseq_Analysis_Report.html)**)*
> - **Ready-to-Paste Manuscript Methods Paragraph:** **[`docs/example_report/Methods_Draft.md`](docs/example_report/Methods_Draft.md)** & **[`citations.bib`](docs/example_report/citations.bib)**
> - **Zero-Coding Step-by-Step Mac Handbook:** **[`BEGINNER_GUIDE_MAC.md`](BEGINNER_GUIDE_MAC.md)**

| Principal Component Analysis (PCA — 300 DPI) | Labeled Differential Expression Volcano Plot (300 DPI) |
| :---: | :---: |
| ![PCA Plot](docs/example_figures/pca_plot.png) | ![Volcano Plot](docs/example_figures/volcano_treated_vs_control.png) |

An end-to-end **Nextflow DSL2** bulk RNA-seq pipeline with a **Galaxy-inspired Point-and-Click Mac GUI** built specifically for **macOS Apple Silicon (M1 / M2 / M3 / M4 / M5 Pro, Max, and Ultra)**, featuring:

- **Selectable Aligners (`--aligner`)**: Choose `both` (**Salmon + STAR + featureCounts**), `salmon` (fastest stable, ~4–8 GB RAM), `metalkallisto` (**⚡ Experimental Apple Metal GPU pseudoalignment** from `pachterlab/kallisto` `metal` branch), `metalkallisto_star`, `star` (splice-aware BAMs, ~32 GB RAM), `hisat2` (low-RAM BAMs ~8 GB for 16–32 GB Macs), or `salmon_hisat2`
- **No-Code Mac Experience**: Double-click **`Install_On_Mac.command`** once and **`Launch_RNAseq_GUI.command`** anytime — see **[BEGINNER_GUIDE_MAC.md](BEGINNER_GUIDE_MAC.md)** for a complete zero-terminal walkthrough!
- **Apple Silicon True-STAR Turbo Speedups**:
  - **C++ `falco`** (`--qc_tool auto`) drop-in replacement for Java FastQC (**5–10× faster QC**)
  - **`rapidgzip -dc`** (`--star_decompressor auto`) true multi-core parallel `.fastq.gz` decompression (**2–4× faster STAR I/O**)
  - **Streamed `STAR BAM_Unsorted | samtools sort --write-index`** (`--star_stream_samtools_sort true`, `libdeflate`-accelerated, single-pass `.bam` + `.bai` with level-1 compression — **25–50% faster sorting & indexing**)
  - **Zero-cost `STAR --quantMode GeneCounts`** (with optional `--skip_featurecounts true` to eliminate the second BAM read pass)
  - **Chip-tuned native STAR builder** (`scripts/build_star_native_mac.sh` with `clang++ -O3 -mcpu=native` — **10–20% faster core mapping**) + Performance (P) core thread pinning & `--star_max_forks 1` Unified RAM caching
- **Explicit Unified Memory & Apple GPU utilization controls** (`--max_cpus`, `--max_memory`, `--gpu_memory_fraction`, `--gpu_memory_limit_gb`, plus ready-to-use Mac RAM tier presets)
- **Apple Metal GPU Acceleration** via **Apple MLX** and **PyTorch MPS** for downstream matrix normalization, variance selection, SVD/PCA, and sample correlation analytics
- **Point-and-Click Local GUI Launcher** (Streamlit) with **hardware-aware `?` hover tooltips** showing what each option does and whether it is recommended for your specific Mac's RAM/CPU/GPU

---

## Why Not NVIDIA Parabricks on Mac? (Architecture Overview)

NVIDIA Parabricks depends strictly on **CUDA** and cannot run on macOS. Because Apple Silicon uses a **Unified Memory Architecture (UMA)** shared between CPU and Metal GPU, this pipeline uses the fastest native Apple Silicon strategy for each stage:

| Stage | Tool(s) | Acceleration on Apple Silicon |
| :--- | :--- | :--- |
| **Raw & Trimmed QC** | `FastQC`, `fastp`, `MultiQC` | Native `osx-arm64` multi-threaded CPU |
| **Fast Quantification** | `Salmon` (quasi-mapping) | Native `osx-arm64` multi-threading + high-bandwidth Unified RAM |
| **Splice-Aware Alignment** | `STAR` + `Samtools` + `featureCounts` | Native `osx-arm64` + Unified RAM (`maxForks = 1` prevents RAM oversubscription) |
| **Differential Expression** | `PyDESeq2` | Multi-threaded Python DESeq2 + Volcano plots |
| **Downstream Analytics** | `MLX` / `PyTorch MPS` (`bin/gpu_rnaseq_analytics.py`) | **Apple Metal GPU** (zero-copy Unified Memory + strict memory cap) |

> **Why Native Conda/Mamba instead of Docker?**
> Docker/Podman on macOS runs inside a Linux VM and **cannot access Apple's Metal GPU**. Running natively in `osx-arm64` Conda/Mamba + `uv` unlocks both native ARM64 speed and direct Metal GPU access.

### Can Alignment Itself Run on Apple GPUs? (Best Speed Options Today)

There is currently **no production-ready Metal GPU port of STAR or Salmon** (NVIDIA Parabricks `rna_fq2bam` and GPU minimap2 ports like `mm2-ax` are CUDA/ROCm-only). Short-read suffix-array alignment is heavily branch- and random-memory-bound, so GPUs only beat CPUs when heavily rewritten around coalesced memory kernels.

To get the **fastest possible alignment on Apple Silicon today**:
1. **Use `--aligner salmon` when BAM files aren't required (5–15× faster):** Quasi-mapping runs natively on ARM64 P-cores over Apple's high-bandwidth Unified Memory (400–800 GB/s on Max/Ultra) and quantifies ~30M paired-end reads in 1–2 minutes.
2. **Avoid Rosetta 2 / x86_64 Docker (2–3× speedup):** Always use the native `osx-arm64` Conda/Mamba environment (`scripts/setup_mac.sh`) so `STAR`, `salmon`, `fastp`, and `featureCounts` leverage ARM64 NEON SIMD instructions.
3. **Keep the STAR index warm in Unified Memory across batches:** On 64 GB+ Macs, macOS Unified Memory caches the ~30 GB STAR genome index in RAM (OS page cache) automatically between sequential samples, eliminating disk reload bottlenecks.
4. **Long-read / Direct RNA-seq (ONT):** If you later add Oxford Nanopore sequencing, **Dorado** *does* natively accelerate basecalling on Apple Metal GPUs, paired with ARM64 NEON `minimap2 -x splice`.
5. **Custom Metal GPU Acceleration (R&D path):** For developers building custom aligners on Apple Silicon, the most promising GPU-offloadable kernels are **WFA2 (Wavefront Alignment)** and **Smith-Waterman** gapped extension via Metal Compute Shaders, taking advantage of zero-copy Unified Memory.

---

## Quick Start on Your Mac

### 1. One-Command Environment Setup
Install [Miniforge (Apple Silicon)](https://github.com/conda-forge/miniforge) if you don't already have Conda/Mamba (`brew install --cask miniforge`), then run:

```bash
bash scripts/setup_mac.sh
conda activate apple-rnaseq
```

### 2. Optional: Verify Apple Metal GPU Immediately (Synthetic Smoke Test)
```bash
python3 scripts/test_downstream_local.py
```
Check `test_gpu_smoke/gpu_report/gpu_telemetry.json` to confirm `"active_backend": "mlx"` (or `"mps"`) and see your configured GPU memory cap.

### 3. Option A — Launch the Point-and-Click GUI (Recommended)
```bash
conda activate apple-rnaseq
bash scripts/launch_gui.sh
```
This opens a local browser UI where you can:
- Inspect your Mac's CPU cores, Unified Memory, and Metal GPU status
- Set **CPU threads**, **Max Unified RAM (GB)**, **GPU Backend (`auto`/`mlx`/`mps`/`cpu`)**, and **GPU Memory Fraction (10%–90%)** with sliders
- Choose **Both (Salmon + STAR + featureCounts)**, **Salmon only**, or **STAR + featureCounts**
- Launch Nextflow with live logs and view all generated plots & DE tables in the browser

### 4. Option B — Run via Nextflow CLI
```bash
conda activate apple-rnaseq

nextflow run main.nf \
  -profile local_env,mac_64gb \
  --input assets/samplesheet.example.csv \
  --aligner both \
  --genome_fasta /path/to/genome.fa \
  --transcriptome_fasta /path/to/transcripts.fa \
  --gtf /path/to/genes.gtf \
  --max_cpus 12 \
  --max_memory 54.GB \
  --gpu_enabled true \
  --gpu_backend auto \
  --gpu_memory_fraction 0.70 \
  --outdir results \
  -resume
```

*(If you already have pre-built indices, pass `--salmon_index /path/to/salmon_idx --star_index /path/to/star_idx` instead of FASTAs to skip index building.)*

---

## Controlling Shared Unified Memory & GPU Allocation

### Hardware Tier Profiles (`conf/mac_profiles.config`)
Combine `-profile local_env,<tier>` with any custom overrides:

| Profile | Target Mac RAM | `--max_cpus` | `--max_memory` | `--gpu_memory_fraction` | Hard GPU Cap |
| :--- | :--- | :---: | :---: | :---: | :---: |
| `mac_16gb` | 16 GB *(use `--aligner salmon`)* | 6 | `12.GB` | `0.50` | `8 GB` |
| `mac_32gb` | 32–36 GB | 8 | `26.GB` | `0.60` | `18 GB` |
| `mac_48gb` | 48 GB | 10 | `40.GB` | `0.65` | `28 GB` |
| `mac_64gb` | 64 GB *(recommended for Human STAR)* | 12 | `54.GB` | `0.70` | `40 GB` |
| `mac_128gb` | 128 GB (Max / Ultra) | 16 | `112.GB` | `0.75` | `88 GB` |
| `mac_studio_ultra` | 192 GB – 512 GB | 24 | `176.GB` | `0.80` | `140 GB` |

### System-Level macOS Metal GPU Ceiling (`bin/mac_gpu_config.sh`)
macOS defaults the Metal GPU wired memory ceiling to ~65–75% of total RAM. Use the included helper script to inspect or safely adjust it:

```bash
# Inspect Mac CPU, Unified RAM, and current Metal wired limit
bash bin/mac_gpu_config.sh --info

# Temporarily raise/set Metal GPU ceiling to 52 GB (e.g., on a 64 GB Mac)
sudo bash bin/mac_gpu_config.sh --set-gb 52

# Reset back to macOS default
sudo bash bin/mac_gpu_config.sh --reset
```

---

## Output Directory Structure

```text
results/
├── qc/
│   ├── fastqc/                    # Raw & trimmed FastQC HTML/ZIP reports
│   └── fastp/                     # Trimming JSON/HTML reports
├── quant/
│   ├── salmon/                    # Per-sample Salmon quant.sf directories
│   └── featurecounts/             # Subread featureCounts gene matrix & summary
├── align/
│   └── star/                      # Sorted BAMs, .bai indices, flagstat, SJ.out.tab
├── counts/
│   ├── primary_gene_counts.csv    # Primary merged raw gene counts
│   ├── primary_gene_tpm.csv       # Primary merged gene TPMs
│   ├── salmon_gene_counts.csv     # Salmon gene-level counts (when Salmon enabled)
│   └── star_fc_gene_counts.csv    # STAR+featureCounts gene counts (when STAR enabled)
├── differential_expression/
│   └── de_results/                # PyDESeq2 DE_*.csv tables, normalized counts, volcano plots
├── gpu_analytics/
│   └── gpu_report/                # 300-DPI PNG + vector PDF PCA, Scree, Library QC, Correlation & Top-50 heatmaps + gpu_telemetry.json
├── report/
│   ├── RNAseq_Analysis_Report.html # Self-contained report with embedded 300-DPI figures, interpretation, exact CLI + versions + DB provenance
│   ├── RNAseq_Analysis_Report.md   # Markdown version of the full scientific & reproducibility report
│   ├── Methods_Draft.md            # Ready-to-paste manuscript Materials & Methods paragraph
│   ├── citations.bib               # BibTeX citations for every tool used in the run
│   └── reproducibility_manifest.json
├── multiqc/
│   └── multiqc_report.html        # Combined QC & alignment report
└── pipeline_info/                 # Nextflow execution timeline, trace, report & DAG
```

---

## Example Publication-Ready Figures (300 DPI PNG + Vector PDF)

Every run automatically produces journal-ready 300-DPI PNG and vector PDF figures embedded inside `results/report/RNAseq_Analysis_Report.html`:

| Principal Component Analysis (PCA) | Labeled Volcano Plot (PyDESeq2) |
| :---: | :---: |
| ![PCA Plot](docs/example_figures/pca_plot.png) | ![Volcano Plot](docs/example_figures/volcano_treated_vs_control.png) |

| Library Size & Expression Distribution QC | MA Plot (Expression vs. Fold Change) |
| :---: | :---: |
| ![Library QC](docs/example_figures/library_qc_panel.png) | ![MA Plot](docs/example_figures/ma_plot_treated_vs_control.png) |

| Sample Correlation Clustermap | Top 50 Variable Genes Heatmap |
| :---: | :---: |
| ![Sample Correlation](docs/example_figures/sample_correlation_heatmap.png) | ![Top 50 Heatmap](docs/example_figures/top_variable_genes_heatmap.png) |

| PCA Scree & Cumulative Variance | Measured Downstream Benchmark Timings (20k Genes × 12 Samples) |
| :---: | :---: |
| ![PCA Scree](docs/example_figures/pca_scree.png) | ![Step Timings](docs/example_figures/step_timings.png) |

