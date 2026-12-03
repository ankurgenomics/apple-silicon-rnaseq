# Standard Operating Procedure (SOP): End-to-End Bulk RNA-seq Analysis on Apple Silicon

| Field | Value |
| :--- | :--- |
| **Document ID** | `SOP-RNASEQ-MAC-001` |
| **Version** | `1.0.0` |
| **Effective Date** | 2026-12-03 |
| **Pipeline Repository** | `https://github.com/ankurgenomics/apple-silicon-rnaseq` |
| **Target Platform** | macOS Apple Silicon (M1 / M2 / M3 / M4 / M5 Pro, Max, Ultra — `arm64`) |
| **Target Audience** | Wet-lab collaborators, computational biologists, and clinical researchers |
| **Publication Standard** | *Nature Methods* / *Nature Portfolio* Reporting Summary & FAIR Genomics |

---

## 1. Purpose & Scope

This Standard Operating Procedure defines a fully reproducible, end-to-end workflow for bulk RNA-sequencing (Illumina paired-end or single-end `.fastq.gz`) executed locally on an Apple Silicon Mac.

**What the user provides:**
1. A folder of raw sequencing files (`*.fastq.gz` or `*.fq.gz`).
2. Experimental group labels for each sample (e.g., `control` vs. `treated`, and optional `batch`).

**What the pipeline delivers automatically:**
1. Quality control reports (`falco`/`FastQC`, `fastp`, and aggregated `MultiQC`).
2. Coordinate-sorted, indexed genome alignments (`.bam` + `.bam.bai` via STAR Turbo or HISAT2) and/or transcript quantification (`Salmon` / `MetalKallisto`).
3. Gene-level raw count and TPM matrices (`primary_gene_counts.csv`, `primary_gene_tpm.csv`).
4. Differential expression tables (`DE_<contrast>.csv` via `PyDESeq2`).
5. **Publication-ready 300-DPI PNG and editable vector PDF figures** (Library QC Panel, PCA, Scree, Sample Correlation Clustermap, Top-50 Variable Genes Heatmap, Labeled Volcano Plot, and MA Plot).
6. **Self-contained Scientific & Reproducibility Bundle** (`RNAseq_Analysis_Report.html`, `RNAseq_Analysis_Report.md`, `Methods_Draft.md`, `citations.bib`, and `reproducibility_manifest.json` documenting every explicit and default parameter, software version, and reference database checksum).

---

## 2. System Requirements & Hardware Tier Planning

| Mac Unified Memory | Recommended `--aligner` Mode | Recommended Profile | Notes |
| :---: | :--- | :--- | :--- |
| **16 GB** | `salmon` *(no BAMs)* or `hisat2` *(BAMs, ~8 GB RAM)* | `mac_16gb` | Do **not** run human STAR (~32 GB RAM required; triggers SSD swap). |
| **32–36 GB** | `salmon_hisat2` or `hisat2` *(safe BAMs)*; `star` only with all other apps closed | `mac_32gb` | Keep `--star_max_forks 1`. |
| **48–64 GB** | **`both`** *(Salmon + STAR Turbo)* or **`star`** | `mac_48gb` / `mac_64gb` | Optimal workstation tier for human splice-aware STAR BAMs. |
| **128–512 GB** | **`both`** or **`star`** | `mac_128gb` / `mac_studio_ultra` | Full human index remains resident in Unified RAM page cache. |

**Disk Space Requirements:**
- **Software environment:** ~6 GB.
- **Human reference genome + indices (GENCODE GRCh38):** ~45 GB (one-time reusable).
- **Per paired-end human sample (30M reads):** ~8–15 GB temporary work space + ~3–5 GB final BAM/results.

---

## 3. One-Time Installation Procedure

### 3.1 Obtain the Pipeline
1. Open `https://github.com/ankurgenomics/apple-silicon-rnaseq` in Safari or Chrome.
2. Click **`<> Code`** → **`Download ZIP`** (or run `git clone https://github.com/ankurgenomics/apple-silicon-rnaseq.git`).
3. Unzip and move the folder to a stable local directory (e.g., `/Users/<username>/Documents/apple-silicon-rnaseq`). Avoid running heavy BAM alignments inside iCloud/OneDrive-synced folders if disk bandwidth is limited.

### 3.2 Run the Native Apple Silicon Installer
1. Open the folder in **Finder**.
2. **Right-click** `Install_On_Mac.command` → click **Open** → confirm **Open** on the macOS Gatekeeper dialog.
   - *Alternative (Terminal):* `cd /path/to/apple-silicon-rnaseq && bash scripts/setup_mac.sh`
3. Wait 10–15 minutes while Miniforge (if absent), the native `osx-arm64` Conda environment (`apple-rnaseq`), and the Apple MLX / PyTorch MPS / PyDESeq2 / Streamlit stack install automatically.
4. Confirm the installer displays **`ALL DONE!`** and reports `[OK]` for `nextflow`, `falco`, `fastp`, `STAR`, `hisat2`, `salmon`, `featureCounts`, `samtools`, `rapidgzip`, `multiqc`, and `streamlit`.

### 3.3 Hardware Verification (5-Second Self-Test)
1. Double-click **`Launch_RNAseq_GUI.command`** in Finder. Your browser opens to `http://localhost:8501`.
2. Verify the top status bar reports `Darwin (arm64)` and `MLX Metal GPU: Ready`.
3. Open the **`🛠️ Mac GPU Setup, MetalKallisto & Test`** tab → click **`🧪 Run Quick 20,000-Gene GPU Smoke Test`**.
4. Confirm `"active_backend": "mlx"` (or `"mps"`) in the output JSON.

### 3.4 Optional Maximum-Speed Builds (Recommended for Large Cohorts)
In the **`🛠️ Mac GPU Setup`** tab:
- **True STAR Alignment (+10–20% speed):** Click **`⚡ Build & Install Chip-Tuned Native STAR (-O3 -mcpu=native)`** (requires Xcode Command Line Tools: `xcode-select --install`).
- **Experimental Apple Metal GPU Pseudoalignment:** Click **`🔨 Build & Install metalkallisto (Apple Metal GPU)`** (requires full Xcode from the Mac App Store).

---

## 4. Automated Reference Genome & Annotation Acquisition

Always use matched Genome FASTA, Transcriptome FASTA, and Primary Gene Annotation GTF from the **same official release**.

### Option A — One-Click GUI Download
Open the **`🛠️ Mac GPU Setup`** tab → under **Automated Reference Genome Downloader (GENCODE)** click:
- **`Download Human GRCh38.p14 (GENCODE v46)`** → populates `references/GRCh38_gencode_v46/`
- **`Download Mouse GRCm39 (GENCODE vM35)`** → populates `references/GRCm39_gencode_vM35/`

### Option B — Command Line
```bash
conda activate apple-rnaseq
bash scripts/download_reference.sh human   # GRCh38.p14 / GENCODE Release 46
# OR
bash scripts/download_reference.sh mouse   # GRCm39 / GENCODE Release M35
```

**Official Reference Provenance (Default Human):**
- **Species:** *Homo sapiens* | **Assembly:** `GRCh38.p14` | **Annotation:** `GENCODE Release 46`
- **URL:** `https://www.gencodegenes.org/human/release_46.html`

---

## 5. Preparing Input `.fastq.gz` Files & Auto-Generating `samplesheet.csv`

### 5.1 Place Raw Sequencing Files in a Single Folder
Place all raw Illumina files (e.g., `CTRL_1_R1.fastq.gz`, `CTRL_1_R2.fastq.gz`, `TREAT_1_R1.fastq.gz`, `TREAT_1_R2.fastq.gz`) into one local folder (e.g., `/Users/<username>/RNAseq_Project/fastq/`).
- Supported paired-end patterns: `*_R1.fastq.gz`/`*_R2.fastq.gz`, `*_R1_001.fastq.gz`/`*_R2_001.fastq.gz`, `*_1.fastq.gz`/`*_2.fastq.gz`, and `.fq.gz` equivalents.
- Single-end files (`SAMPLE.fastq.gz`) are also detected automatically.

### 5.2 Auto-Generate the Samplesheet (Zero Manual Path Typing)
- **GUI Method:** In the **`🚀 Configure & Run`** tab, expand **`📂 Auto-Generate Samplesheet from a Folder of .fastq.gz Files`**, paste the FASTQ folder path (tip: select folder in Finder and press `Option + Command + C`), and click **`⚡ Scan Folder & Generate Samplesheet`**.
- **CLI Method:**
  ```bash
  python3 scripts/auto_samplesheet.py \
    --fastq-dir /Users/<username>/RNAseq_Project/fastq \
    --output samplesheet.csv
  ```
- **Verify Metadata:** Expand **`Preview / Edit Samplesheet Table`** in the GUI (or open `samplesheet.csv` in Excel) and verify:
  1. Every sample has the correct biological `condition` label (e.g., `control`, `treated`; **minimum `n ≥ 3` biological replicates per group** is strongly recommended for *Nature Methods* / peer-reviewed differential expression).
  2. If samples were prepared or sequenced in separate batches, record the exact `batch` label (e.g., `batch1`, `batch2`) and set **`DE Design Formula`** to `batch+condition`.
  3. Click **`💾 Save Samplesheet Edits`**.

---

## 6. Executing the End-to-End Pipeline

### 6.1 GUI Execution (Recommended for Collaborators)
In the **`🚀 Configure & Run`** tab:
1. Review the **green hardware recommendation banner** at the top of the page. Hover over any `?` icon to confirm whether each option is recommended for your Mac.
2. **Aligner Mode:** Select **`both`** (Salmon + STAR Turbo) or **`star`** on ≥48 GB Macs, **`hisat2`** / **`salmon_hisat2`** on 16–32 GB Macs needing BAMs, or **`salmon`** for fastest expression quantification.
3. **Reference Files:** Paste the paths created in Section 4 (`Genome FASTA`, `Transcriptome FASTA`, `Annotation GTF`). On subsequent runs, paste `results/indices/star_index` and `results/indices/salmon_index` to bypass index generation.
4. **Reference Database Provenance:** Confirm Species, Build, Source, Release, and Official Download URL match Section 4.
5. **Apple Silicon Turbo Settings (Default Recommended):**
   - `FASTQ QC Engine`: `auto` (C++ `falco`)
   - `FASTQ.gz Decompressor`: `auto` (`rapidgzip` parallel)
   - `BAM Compression Level`: `1` (Fast Apple SSD)
   - `Stream STAR | samtools sort --write-index`: **Checked**
   - `Pin CPU threads to Performance (P) cores only`: **Checked**
   - `Parallel STAR Jobs`: `1`
   - `Resume previous run (-resume)`: **Checked**
6. Click **`▶️ Run RNA-seq Pipeline`**. Monitor live progress in the log viewer. Upon completion, the run is permanently logged in the left-hand **Galaxy-Style Run History** sidebar.

### 6.2 CLI Execution (Reproducible Batch Mode)
```bash
conda activate apple-rnaseq

nextflow run main.nf \
  -profile local_env,mac_64gb \
  --input samplesheet.csv \
  --aligner both \
  --strandedness auto \
  --qc_tool auto \
  --star_decompressor auto \
  --star_stream_samtools_sort true \
  --star_bam_compression 1 \
  --genome_fasta references/GRCh38_gencode_v46/GRCh38.primary_assembly.genome.fa \
  --transcriptome_fasta references/GRCh38_gencode_v46/gencode.v46.transcripts.fa \
  --gtf references/GRCh38_gencode_v46/gencode.v46.primary_assembly.annotation.gtf \
  --reference_species "Homo sapiens" \
  --reference_build "GRCh38.p14" \
  --reference_source "GENCODE" \
  --reference_release "Release 46" \
  --reference_download_url "https://www.gencodegenes.org/human/release_46.html" \
  --de_design condition \
  --outdir results \
  -resume
```

---

## 7. Quantitative Quality Control Gates (Pass / Warning / Fail Criteria)

Inspect **`results/multiqc/multiqc_report.html`** and **`results/report/RNAseq_Analysis_Report.html`** before drawing any biological conclusions:

| QC Metric | Source | Pass (Expected) | Warning / Action Required |
| :--- | :--- | :---: | :--- |
| **Per-base Phred Quality** | `falco` / `FastQC` | Median **≥ Q30** across read length | < Q25: inspect `fastp` trimming retention; check sequencing run quality. |
| **Post-Trimming Retention** | `fastp` | **≥ 85%** reads passing filter | < 70%: high adapter dimer or degraded RNA input. |
| **Library Depth Uniformity** | `library_qc_panel.png` | **15–50M** paired reads/sample; < 3× depth spread | > 5× lower depth in one sample: verify library prep; consider flagging as low-depth outlier. |
| **STAR Uniquely Mapped %** | `MultiQC` / `Log.final.out` | **70–92%** (mammalian poly-A) | < 50%: check wrong species reference, rRNA depletion failure, or mycoplasma contamination. |
| **Exonic Read Assignment %** | `featureCounts` / `STAR GeneCounts` | **60–85%** | **< 20%**: strandedness mismatch! Re-check `--strandedness` (`reverse` for Illumina TruSeq dUTP kits, `forward`, or `unstranded`). |
| **Within-Group Replicate Correlation** | `sample_correlation_heatmap.png` | Pearson **r ≥ 0.90** | r < 0.85 within biological replicates: check for sample swap, outlier, or batch effect. |
| **MA Plot Centering** | `ma_plot_*.png` | Non-significant cloud flat around **log2FC = 0** | Systematic tilt/offset: inspect normalization or extreme global transcriptional shift. |

---

## 8. Statistical & Biological Interpretation Protocol

1. **Global Structure & Batch Diagnostics (`pca_plot.png` & `pca_scree.png`):**
   - Confirm biological replicates cluster around their group centroid (`✕`) and separate primarily by biological `condition` along PC1/PC2.
   - If samples segregate by `batch` instead of `condition`, re-run with `--de_design "batch+condition"` (keep `-resume` enabled so alignment is not repeated — only PyDESeq2 and the report re-run in < 60 seconds).
2. **Differential Expression Interpretation (`DE_<contrast>.csv`, `volcano_*.png`, `ma_plot_*.png`):**
   - **Always threshold on Benjamini–Hochberg FDR (`padj < 0.05`)**, never unadjusted `pvalue`.
   - Standard biological effect-size threshold: `|log2FoldChange| ≥ 1.0` (≥ 2-fold change). For subtle perturbations (e.g., mild drug treatments or heterogeneous clinical tissues), `|log2FoldChange| ≥ 0.585` (1.5-fold) with `padj < 0.05` is commonly used — document your chosen threshold explicitly.
   - Verify top candidate genes on the **Top-50 Variable Genes Heatmap** (`top_variable_genes_heatmap.png`) to ensure differential expression is consistent across all biological replicates and not driven by a single outlier sample.
3. **Interactive Filtering & Pathway Enrichment:**
   - In the GUI **`📊 Results, DE Explorer & Report`** tab, filter `DE_*.csv` by `padj` and `|log2FoldChange|` and click **`📥 Download Filtered Significant Genes CSV`**.
   - Perform functional & pathway enrichment using:
     - **Over-Representation Analysis (ORA):** Submit significantly up- and down-regulated gene lists separately to **g:Profiler** (`https://biit.cs.ut.ee/gprofiler/gost`), **Reactome** (`https://reactome.org`), or **Enrichr** (`https://maayanlab.cloud/Enrichr/`), supplying the full list of expressed/tested genes (`n_genes_filtered`) as the statistical background universe.
     - **Gene Set Enrichment Analysis (GSEA):** Rank **all** tested genes by the PyDESeq2 Wald statistic (`stat` column) or signed `-log10(pvalue)` to detect coordinated pathway shifts independent of hard fold-change cutoffs.

---

## 9. Publication & *Nature Methods* / Nature Portfolio Compliance Checklist

Before manuscript submission, verify every item below using the auto-generated files in `results/report/`:

### 9.1 Reporting Summary & Reproducibility
- [ ] **Code & Pipeline Version Archived:** Cite the exact GitHub release tag/commit hash of `apple-silicon-rnaseq` (and Zenodo DOI if minted) using [`CITATION.cff`](../CITATION.cff).
- [ ] **Exact Software Versions Disclosed:** Copy the captured version table from `results/report/RNAseq_Analysis_Report.html` (or `Methods_Draft.md`) into the *Materials & Methods* section and Nature Portfolio Reporting Summary.
- [ ] **Exact Reference Database & Checksums Disclosed:** Report exact species, genome assembly (`GRCh38.p14`), annotation release (`GENCODE Release 46`), official download URL, and SHA-256 checksums recorded in `results/report/reproducibility_manifest.json`.
- [ ] **All Explicit & Default Parameters Disclosed:** Attach `results/report/RNAseq_Analysis_Report.html` and `reproducibility_manifest.json` as Supplementary Information (or deposit alongside analysis scripts) so reviewers can reproduce the exact command byte-for-byte.
- [ ] **Citations Complete:** Import `results/report/citations.bib` into Zotero / EndNote / LaTeX so all underlying bioinformatics tools (`Nextflow`, `falco`/`FastQC`, `fastp`, `STAR`/`HISAT2`/`Salmon`, `featureCounts`, `samtools`, `PyDESeq2`, `MultiQC`) are properly cited.

### 9.2 Publication-Grade Figures
- [ ] **Vector Source Files Used:** Use the `.pdf` vector versions saved alongside every `.png` in `results/gpu_analytics/gpu_report/` and `results/differential_expression/de_results/` for final multi-panel assembly in Adobe Illustrator, Affinity Designer, or Inkscape.
- [ ] **Resolution & Accessibility:** All raster exports are 300 DPI and use colorblind-safe Okabe-Ito / diverging `RdBu_r` palettes compliant with *Nature* figure guidelines.
- [ ] **Exact Sample Size (`n`) & Statistical Tests Reported:** State exact biological replicate count `n`, statistical model (`PyDESeq2` negative binomial GLM + Wald test), multiple-testing correction (`Benjamini–Hochberg FDR`), and exact `padj`/`|log2FC|` cutoffs in every figure legend.

### 9.3 Mandatory Public Data Deposition (GEO / SRA or ArrayExpress / ENA)
*Nature Methods* and peer-reviewed journals require raw sequencing reads and processed count matrices to be deposited in a public repository prior to publication:
- [ ] **Raw Reads:** Upload all original `*.fastq.gz` files (with MD5 checksums: `md5 *.fastq.gz > md5sums.txt`) to **NCBI GEO / SRA** (`https://www.ncbi.nlm.nih.gov/geo/info/seq.html`) or **ENA / ArrayExpress**.
- [ ] **Processed Data:** Upload `results/counts/primary_gene_counts.csv` (raw gene counts) and `results/counts/primary_gene_tpm.csv` (normalized TPMs) as GEO processed supplementary files.
- [ ] **Accession Number:** Include the assigned GEO Series (`GSExxxxxx`) and BioProject (`PRJNAxxxxxx`) accession numbers in the manuscript's **Data Availability** section.

---

## 10. Troubleshooting Quick Reference

| Symptom | Root Cause | Resolution |
| :--- | :--- | :--- |
| macOS blocks `Install_On_Mac.command` ("unidentified developer") | macOS Gatekeeper quarantine attribute | Right-click file → **Open** → **Open**, or run `xattr -dr com.apple.quarantine .` in Terminal. |
| Pipeline stops midway (e.g., Mac sleeps) | Interrupted local execution | Re-run with **`-resume`** checked; Nextflow skips completed samples automatically. Keep Mac awake during large runs with `caffeinate -i`. |
| Low-RAM warning or slow STAR run on 16–32 GB Mac | Human STAR index requires ~32 GB Unified RAM | Switch `--aligner` to `hisat2` (~8 GB RAM for BAMs) or `salmon` (~4–8 GB RAM without BAMs). |
| Very low featureCounts assignment (<20%) | Library strandedness mismatch | Check kit protocol (`reverse` for Illumina TruSeq Stranded / dUTP) and update `--strandedness`. |
| GPU telemetry shows `CPU` instead of `MLX` | Launched outside `apple-rnaseq` env or on Intel/Windows | Ensure you launched via `Launch_RNAseq_GUI.command` or `conda activate apple-rnaseq` on native Apple Silicon (`uname -m` must return `arm64`). |
