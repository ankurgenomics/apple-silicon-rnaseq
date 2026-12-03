# Complete First-Time Beginner's Guide for Apple Silicon Macs (Zero Coding Needed!)

This step-by-step handbook is written for **biologists, clinicians, and first-time RNA-seq analysts** who have never written a script or used Terminal before. It covers every single click from **downloading the pipeline → installing → downloading reference genomes → running → understanding every plot & number → publishing reproducible Methods**.

---

## Phase 1: Download & One-Time Installation

### Step 1.1 — Download the Pipeline onto Your Mac
1. Open **`https://github.com/ankurgenomics/apple-silicon-rnaseq`** in Safari or Chrome.
2. Click the green **`<> Code`** button → click **`Download ZIP`**.
3. Open your **Downloads** folder and double-click the `.zip` file to unzip it.
4. Drag the unzipped folder to your **Documents** folder (e.g., `/Users/yourname/Documents/apple-silicon-rnaseq-main`).

### Step 1.2 — Run the Automatic Installer (10–15 Minutes)
1. Open the folder in **Finder**.
2. **Right-click** (or Control-click) **`Install_On_Mac.command`** → click **Open** → click **Open** again when macOS asks to confirm.
   - *If macOS shows "permission denied"*: Press `Cmd + Space`, type `Terminal`, press Enter. Type `chmod +x ` (with a space after `x`), drag `Install_On_Mac.command` and `Launch_RNAseq_GUI.command` from Finder into the Terminal window, press **Enter**, then double-click `Install_On_Mac.command`.
3. The installer automatically installs native Apple Silicon ARM64 tools:
   - **QC & Trimming:** `falco` (5–10× faster C++ FastQC), `fastqc`, `fastp`, `MultiQC`
   - **Aligners & Quantifiers:** `STAR`, `HISAT2`, `Salmon`, `Kallisto`, `featureCounts` (`subread`), `samtools` (`libdeflate`), `rapidgzip`, `pigz`
   - **Apple Metal GPU & Statistics:** `Apple MLX`, `PyTorch MPS`, `PyDESeq2`, `Streamlit GUI`
4. Wait until you see **`ALL DONE!`** and press **Enter**.

---

## Phase 2: Download Reference Genome & Annotation (Exact URLs & Versions)

To align RNA-seq reads, you need 3 files for your organism (**Genome FASTA**, **Transcriptome FASTA**, and **GTF Annotation**). Always download all 3 from the **same release** so gene and transcript IDs match!

### Human (`Homo sapiens` — GRCh38.p14, GENCODE Release 46)
1. Open: **`https://www.gencodegenes.org/human/release_46.html`**
2. Download these 3 files (click the `FASTA` / `GTF` links):
   - **Genome sequence, primary assembly (GRCh38):** `GRCh38.primary_assembly.genome.fa.gz` *(for STAR / HISAT2)*
   - **Transcript sequences:** `gencode.v46.transcripts.fa.gz` *(for Salmon / MetalKallisto)*
   - **Comprehensive gene annotation (PRI):** `gencode.v46.primary_assembly.annotation.gtf.gz` *(for STAR, featureCounts & gene rollup)*
3. Put all 3 files into a clean folder like `Documents/Reference_GRCh38_v46/` and **double-click each `.gz` file in Finder** to unzip them into `.fa` and `.gtf`.

### Mouse (`Mus musculus` — GRCm39, GENCODE Release M35)
1. Open: **`https://www.gencodegenes.org/mouse/release_M35.html`**
2. Download `GRCm39.primary_assembly.genome.fa.gz`, `gencode.vM35.transcripts.fa.gz`, and `gencode.vM35.primary_assembly.annotation.gtf.gz`, then double-click to unzip.

> **Important for Reproducibility:** In the GUI under **`📚 Reference Database Provenance`**, enter the exact species, build, release, and URL above — the pipeline automatically embeds these plus SHA-256 file checksums in your final report!

---

## Phase 3: Prepare Your Samplesheet & Run the GUI

### Step 3.1 — Launch the Point-and-Click GUI
1. Double-click **`Launch_RNAseq_GUI.command`** in Finder.
2. Your browser automatically opens to **`http://localhost:8501`**.
3. *(Optional 5-second GPU check)* Click the **`🛠️ Mac GPU Setup, MetalKallisto & Test`** tab → click **`🧪 Run Quick 20,000-Gene GPU Smoke Test`**. Confirm it prints `"active_backend": "mlx"`!
4. *(Optional extra speedups in the Setup tab)*:
   - Click **`⚡ Build & Install Chip-Tuned Native STAR (-O3 -mcpu=native)`** for 10–20% faster true STAR alignment tailored to your exact M1/M2/M3/M4/M5 chip.
   - Click **`🔨 Build & Install metalkallisto (Apple Metal GPU)`** *(requires Xcode from App Store)* if you want to try experimental Apple Metal GPU pseudoalignment.

### Step 3.2 — Create Your `samplesheet.csv` in Excel or Numbers
Create a spreadsheet with these 5 columns and **File → Save As → CSV (`.csv`)**:

| sample | fastq_1 | fastq_2 | condition | batch |
| :--- | :--- | :--- | :--- | :--- |
| CTRL_1 | `/Users/you/fastq/CTRL_1_R1.fastq.gz` | `/Users/you/fastq/CTRL_1_R2.fastq.gz` | control | batch1 |
| CTRL_2 | `/Users/you/fastq/CTRL_2_R1.fastq.gz` | `/Users/you/fastq/CTRL_2_R2.fastq.gz` | control | batch1 |
| CTRL_3 | `/Users/you/fastq/CTRL_3_R1.fastq.gz` | `/Users/you/fastq/CTRL_3_R2.fastq.gz` | control | batch1 |
| TREAT_1 | `/Users/you/fastq/TREAT_1_R1.fastq.gz` | `/Users/you/fastq/TREAT_1_R2.fastq.gz` | treated | batch1 |
| TREAT_2 | `/Users/you/fastq/TREAT_2_R1.fastq.gz` | `/Users/you/fastq/TREAT_2_R2.fastq.gz` | treated | batch1 |
| TREAT_3 | `/Users/you/fastq/TREAT_3_R1.fastq.gz` | `/Users/you/fastq/TREAT_3_R2.fastq.gz` | treated | batch1 |

> **Zero-Typing Mac Trick:** Select any file in Finder and press **`Option + Command + C`** (`⌥⌘C`) to copy its exact full path, then paste (`⌘V`) into Excel or the GUI! *(Leave `fastq_2` blank for single-end data.)*

### Step 3.3 — Configure & Click Run
In the **`🚀 Configure & Run`** tab:
1. **Read the green banner** — it auto-detects your Mac's Unified RAM, Performance CPU cores, and Metal GPU and recommends the best settings for your exact laptop.
2. **Hover over any `?` icon** next to any option to see what it does and whether it is **Recommended** for your Mac.
3. **Select your Aligner (`--aligner`):**
   - **True genome alignment (BAMs + splice junctions) on 48–128 GB+ Macs:** Choose **`star`** or **`both` (Salmon + STAR)** — keep **C++ `falco`**, **`rapidgzip`**, **Stream `STAR | samtools sort --write-index`**, and **BAM Compression Level 1** enabled for maximum Apple Silicon speed!
   - **True genome alignment (BAMs) on 16–32 GB Macs:** Choose **`hisat2`** or **`salmon_hisat2`** (~8 GB RAM, avoids swap slowdowns).
   - **Fastest gene/transcript quantification without BAMs (any Mac, 16 GB+):** Choose **`salmon`** or **`metalkallisto`** (Apple Metal GPU).
4. **Drag-and-drop** your `samplesheet.csv`, paste your reference FASTA/GTF paths, and click **`▶️ Run RNA-seq Pipeline`**.
   - *First run note:* Building a human STAR genome index takes ~25–45 min once. Nextflow saves it to `results/indices/star_index` — paste that folder into **`Pre-built STAR Index Dir`** on all future runs to skip index building!

---

## Phase 4: Making Sense of Your RNA-seq Results (Step-by-Step Interpretation Guide)

When the run finishes, open **`results/report/RNAseq_Analysis_Report.html`** (or download it from the **`📊 Results & Plots Viewer`** tab) and **`results/multiqc/multiqc_report.html`**. Here is how to interpret every chart like a seasoned bioinformatician:

### 1. Sequencing & Alignment Quality (`multiqc_report.html`)
- **Base Quality (`falco` / `FastQC`):** Look for median Phred score **≥ Q30** across read positions (green zone).
- **Trimming (`fastp`):** Typically >85–95% of reads survive adapter & quality filtering.
- **Uniquely Mapped Rate (`STAR` / `HISAT2`):** For healthy human/mouse poly-A bulk RNA-seq, expect **70–90% uniquely mapped reads**. Below 50% suggests rRNA contamination, degraded RNA (low RIN), or wrong reference species.
- **Assigned Exonic Reads (`featureCounts` / `STAR GeneCounts`):** Expect **60–85%**. If very low (<20%), check **Library Strandedness** (`reverse` vs. `forward` vs. `unstranded`)!

### 2. Library Size & Expression Distribution (`library_qc_panel.png`)
- **Panel A (Read Depth):** Check that all samples have similar total assigned read counts (typically 15–50 million for human bulk RNA-seq). A sample with 10× fewer reads may be a failed library.
- **Panel B (`log2(TPM+1)` Boxplots):** All boxes should have roughly aligned medians and interquartile ranges. A severely shifted box indicates technical degradation or failed normalization.

### 3. Principal Component Analysis (`pca_plot.png` & `pca_scree.png`)
- **What you want to see:** Replicates from the **same condition** cluster tightly together around their `✕` centroid, while **different conditions** separate clearly (ideally along **PC1**, which explains the largest % of variance).
- **Red flag #1 — Outlier sample:** One replicate sits far away from its group. Check its MultiQC mapping rate and Sample Correlation Heatmap.
- **Red flag #2 — Batch effect:** Samples cluster by `batch` (e.g., sequencing date or technician) instead of `condition`. **Fix:** Set **`DE Design Formula`** to `batch+condition` and re-run with `-resume`!

### 4. Sample-to-Sample Correlation Clustermap (`sample_correlation_heatmap.png`)
- Biological replicates normally have Pearson correlation **r = 0.92–0.99**.
- If two samples from *opposite* conditions correlate higher with each other than with their own replicates, check for a **sample label swap** in your samplesheet!

### 5. Differential Expression: Volcano Plot, MA Plot & `DE_*.csv`
Open `results/differential_expression/de_results/DE_<contrast>.csv` in Excel:
- **`baseMean`**: Average normalized expression across all samples (higher = more reliably measured).
- **`log2FoldChange`**: Magnitude & direction of change (`+1.0` = 2× higher in treated; `+2.0` = 4× higher; `-1.0` = 2× lower).
- **`padj` (Benjamini–Hochberg FDR)**: False-discovery-rate adjusted p-value. **Always filter by `padj < 0.05` (never raw `pvalue`)** to avoid false positives across 20,000 tests!
- **Volcano Plot (`volcano_*.png`)**: Upper-right (vermilion) = strongly **up-regulated**; upper-left (blue) = strongly **down-regulated**. Top genes are automatically labeled.
- **MA Plot (`ma_plot_*.png`)**: The gray cloud of unchanged genes should sit flat and centered along the horizontal `0` line from left to right.

### 6. Top 50 Variable Genes Heatmap (`top_variable_genes_heatmap.png`)
- Shows **Z-scores** (red = higher than that gene's average across samples; blue = lower). Look for clean blocks of co-expressed genes switching together between conditions.

### 7. Biological Pathway Discovery (Next Step!)
Copy the top 100–500 significant genes (`padj < 0.05`, sorted by `log2FoldChange`) from `DE_*.csv` into any free web tool to discover biological pathways:
- **Enrichr:** `https://maayanlab.cloud/Enrichr/`
- **g:Profiler:** `https://biit.cs.ut.ee/gprofiler/gost`
- **Reactome Pathway Analysis:** `https://reactome.org/PathwayBrowser/#TOOL=AT`

---

## Phase 5: Publishing & Reproducing Your Exact Run
Every run automatically creates **`results/report/RNAseq_Analysis_Report.html`**, **`RNAseq_Analysis_Report.md`**, and **`reproducibility_manifest.json`**, containing:
- **Publication-ready 300-DPI PNG + Vector `.pdf` figures** (ready for Adobe Illustrator / Nature / Cell journals)
- **The exact full CLI command** with **every single explicit and default parameter listed** so any colleague can reproduce your analysis identically
- **Every captured software version** (STAR, Salmon, Samtools, PyDESeq2, MLX, Python, macOS chip)
- **Exact Reference Genome & GTF database release, official download URL, file size, and SHA-256 checksum**
