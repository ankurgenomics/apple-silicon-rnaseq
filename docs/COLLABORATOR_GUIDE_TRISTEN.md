# Collaborator End-to-End Guide — Bulk RNA-seq Pipeline on Apple Silicon

| Field | Details |
| :--- | :--- |
| **Prepared For** | **Tristen** (Authorized Collaborator) |
| **Author & Pipeline Owner** | **Dr. Ankur Sharma** (`ankurs@a-star.edu.sg` / `https://github.com/ankurgenomics`) |
| **License & Confidentiality** | **All Rights Reserved — Authorized Collaborator Use Only.** Do not redistribute or share outside this collaboration without written permission from Ankur Sharma. All resulting manuscripts/preprints must credit Ankur Sharma (see `LICENSE` and `CITATION.cff`). |
| **Hardware Target** | Apple Silicon Mac (M1 / M2 / M3 / M4 / M5 — `arm64`, 16 GB – 512 GB Unified Memory) |

---

## How to Use This Guide

All you need to provide is **a folder containing your raw `.fastq.gz` files** and your **sample condition labels** (e.g., `control` vs. `treated`). From there, the pipeline runs completely end-to-end to produce QC reports, BAMs, count/TPM matrices, differential expression tables, **300-DPI PNG + editable vector PDF figures**, a **self-contained HTML scientific report**, a **manuscript Methods draft**, and **BibTeX citations**.

This guide is split into **two completely independent tracks** — choose whichever you prefer:
- **[PART I — Complete GUI Track](#part-i--complete-end-to-end-gui-track-zero-terminal-typing)** *(100% point-and-click in your browser; zero commands required)*
- **[PART II — Complete CLI Track](#part-ii--complete-end-to-end-cli-track-command-line--batch-runs)** *(100% Terminal commands; ideal for scripted or repeatable batch runs)*
- **[PART III — Making Sense of Your Results & Publishing (*Nature Methods* Checklist)](#part-iii--making-sense-of-your-data--publishing-in-nature-methods)** *(applies to both tracks)*

---

## Before You Start (2-Minute Check)

1. **Confirm your Mac's RAM & Chip:** Click the Apple menu (``) → **About This Mac**. Note:
   - **Chip:** Must be Apple Silicon (`M1`, `M2`, `M3`, `M4`, or `M5`).
   - **Memory (Unified RAM):**
     - **16–32 GB RAM:** Use **`hisat2`** or **`salmon_hisat2`** if you need BAM files (~8 GB RAM), or **`salmon`** for fastest gene/transcript counts (~4–8 GB RAM). Avoid human STAR on 16 GB Macs (~32 GB RAM needed).
     - **48 GB / 64 GB / 128 GB+ RAM:** Use **`both` (Salmon + STAR Turbo)** or **`star`** for full splice-aware BAMs + featureCounts at peak speed.
2. **Free Disk Space:** Keep at least **60–100 GB free** on your internal Apple SSD (or fast Thunderbolt NVMe SSD) for reference indices (~40 GB once) plus ~10 GB per paired-end sample.
3. **Put Your `.fastq.gz` Files in One Clean Local Folder**, e.g.:
   `/Users/tristen/RNAseq_Project/fastq/`
   *(Avoid spaces in folder or sample names, e.g., use `CTRL_1` rather than `CTRL 1`.)*

---

# PART I — Complete End-to-End GUI Track (Zero Terminal Typing)

Follow Steps **G1 → G7** strictly by clicking. You do not need to write any code or type commands.

### Step G1 — Download & Install Once (10–15 Minutes)
1. Open the private repository link Ankur shared with you (`https://github.com/ankurgenomics/apple-silicon-rnaseq`).
2. Click the green **`<> Code`** button → **`Download ZIP`**.
3. Open **Downloads** in Finder → double-click the `.zip` file to unzip it → drag the unzipped folder to **`Documents`** (e.g., `/Users/tristen/Documents/apple-silicon-rnaseq`).
4. Open the folder in Finder.
5. **Right-click** **`Install_On_Mac.command`** → click **Open** → click **Open** again on macOS's confirmation popup.
   - *Note:* If macOS refuses due to permissions, open **Terminal** once (`Cmd + Space` → `Terminal`), type `chmod +x ` (with a trailing space), drag BOTH `Install_On_Mac.command` and `Launch_RNAseq_GUI.command` into the Terminal window, press **Enter**, then double-click `Install_On_Mac.command`.
6. Wait until the installer finishes and prints **`ALL DONE!`**, then press **Enter** to close the window.

### Step G2 — Launch the GUI & Verify Your Mac GPU (5 Seconds)
1. In Finder, double-click **`Launch_RNAseq_GUI.command`**.
   - A small Terminal window opens (keep it minimized in the background while working), and Safari/Chrome automatically opens to **`http://localhost:8501`**.
2. Check the **6 metric boxes at the very top**:
   - Confirm **`Architecture`** shows `Darwin (arm64)` and **`MLX Metal GPU`** shows `✅ Ready`.
   - Read the **green banner** directly below — it automatically recommends the exact aligner, RAM cap, and GPU memory fraction tailored to **your specific Mac**.
3. Click the **`🛠️ Mac GPU Setup, MetalKallisto & Test`** tab → click **`🧪 Run Quick 20,000-Gene GPU Smoke Test`**.
   - In ~5 seconds it should say **`Smoke test passed!`** and display `"active_backend": "mlx"`.

### Step G3 — Download the Reference Genome & Annotation (One Click, Once Only)
Still inside the **`🛠️ Mac GPU Setup, MetalKallisto & Test`** tab:
1. Under **`0. Automated Reference Genome Downloader (GENCODE)`**, click:
   - **`Download Human GRCh38.p14 (GENCODE v46)`** *(for human samples)* — saves 3 matched files into `references/GRCh38_gencode_v46/`
   - OR **`Download Mouse GRCm39 (GENCODE vM35)`** *(for mouse samples)* — saves 3 matched files into `references/GRCm39_gencode_vM35/`
2. *(Optional for maximum STAR speed)* Under **`3. Build Chip-Tuned Native STAR`**, click **`⚡ Build & Install Chip-Tuned Native STAR (-O3 -mcpu=native)`** (takes ~2 min; speeds up STAR by 10–20% for your exact M-series chip).

### Step G4 — Auto-Generate Your Samplesheet from Your `.fastq.gz` Folder
Switch to the **`🚀 Configure & Run`** tab:
1. Under **`1. Aligner Choice & Inputs`**, click to expand **`📂 Auto-Generate Samplesheet from a Folder of .fastq.gz Files`**.
2. In **Finder**, click your FASTQ folder once and press **`Option + Command + C`** (`⌥⌘C`) to copy its exact path.
3. Paste (`⌘V`) that path into **`Path to Folder Containing .fastq.gz Files`** and click **`⚡ Scan Folder & Generate Samplesheet`**.
   - All paired-end (`_R1`/`_R2`, `_1`/`_2`) and single-end `.fastq.gz` files are automatically paired and saved to `assets/auto_samplesheet.csv`.
4. Click to expand **`Preview / Edit Samplesheet Table`**:
   - Verify the **`condition`** column for every row (e.g., `control` vs. `treated`).
   - If samples came from different sequencing runs/dates, update the **`batch`** column (e.g., `batch1`, `batch2`).
   - Click **`💾 Save Samplesheet Edits`**.

### Step G5 — Configure Aligner, References, Memory & GPU (Use `?` Hover Tooltips)
Every control in the GUI has a **`?` hover icon** explaining what it does and whether it is recommended for your Mac:
1. **Aligner Dropdown (`--aligner`):**
   - Pick the option marked **`⭐ Recommended for this laptop`** (e.g., `both` or `star` on 48–128 GB+ Macs; `hisat2` or `salmon_hisat2` on 16–32 GB Macs needing BAMs; `salmon` for fastest counts without BAMs).
2. **Library Strandedness (`--strandedness`):**
   - Leave **`auto`** if unsure, OR choose **`reverse`** if your sequencing core used Illumina TruSeq Stranded / dUTP kits.
3. **Reference Genome & Transcriptome (`2. Reference Genome & Transcriptome`):**
   - Paste the 3 paths downloaded in Step G3 (use `⌥⌘C` in Finder on each file inside `references/GRCh38_gencode_v46/`):
     - **Gene Annotation GTF:** `.../gencode.v46.primary_assembly.annotation.gtf`
     - **Genome FASTA:** `.../GRCh38.primary_assembly.genome.fa`
     - **Transcriptome FASTA:** `.../gencode.v46.transcripts.fa`
   - *(On your 2nd project and beyond, paste `results/indices/star_index` and `results/indices/salmon_index` into the "Pre-built Index" boxes so indexing is skipped!)*
4. **Reference Database Provenance (`📚 Reference Database Provenance`):**
   - Pre-filled for Human GRCh38.p14 GENCODE Release 46. If using Mouse, update to `Mus musculus` / `GRCm39` / `GENCODE` / `Release M35` / `https://www.gencodegenes.org/mouse/release_M35.html`.
5. **Apple Silicon Turbo Speedups (Right Panel & Expander):**
   - Leave **`FASTQ QC Engine`** = `auto` (`falco`), **`FASTQ.gz Decompressor`** = `auto` (`rapidgzip`), **`BAM Compression Level`** = `1`, **`Stream STAR | samtools sort --write-index`** = Checked, and **`Pin CPU threads to Performance (P) cores only`** = Checked.
   - Sliders for **`Max CPU Threads`**, **`Max Unified Memory (GB)`**, and **`GPU Memory Fraction`** are already pre-set safely for your Mac — adjust them anytime if you want to keep more RAM free for other apps while running.
6. **DE Design Formula (`4. Execution Options`):**
   - Use `condition` for standard experiments, or `batch+condition` if you have a batch variable.
   - Keep **`Resume previous run (-resume)`** checked!

### Step G6 — Run the Pipeline & Monitor Progress
1. Click the red **`▶️ Run RNA-seq Pipeline`** button.
2. Live Nextflow logs stream at the bottom of the page.
   - *First run with human STAR:* ~25–45 min one-time genome index build + ~2–4 min per sample.
   - *Subsequent runs with pre-built index:* ~2–4 min per sample (STAR) or ~1–2 min per sample (Salmon).
3. When it finishes, you will see **`Pipeline completed successfully!`**, and the run is permanently logged in the left-hand **`📜 Run History (Galaxy-Style)`** sidebar with its exact CLI command and timestamp.

### Step G7 — Inspect Figures, Filter DE Genes & Download Publication Bundle
Switch to the **`📊 Results, DE Explorer & Report`** tab:
1. Click the 4 download buttons at the top:
   - **`📥 Full HTML Report`** (`RNAseq_Analysis_Report.html`) — open in Safari/Chrome for the complete illustrated report with all figures, biological interpretation, exact CLI command, software versions, and DB provenance.
   - **`📝 Methods_Draft.md`** — ready-to-paste manuscript *Materials & Methods*.
   - **`📚 citations.bib`** — import straight into Zotero/EndNote/LaTeX.
   - **`🔎 Provenance JSON`** (`reproducibility_manifest.json`) — attach as Supplementary File for *Nature Methods*.
2. Scroll down to view all **300-DPI figures** directly in the browser.
3. Under **`Interactive Differential Expression Explorer`**, select `DE_<contrast>.csv`, adjust **`Max padj`** (`0.05`) and **`Min |log2FoldChange|`** (`1.0`), search specific genes of interest, and click **`📥 Download Filtered Significant Genes CSV`**.

---

# PART II — Complete End-to-End CLI Track (Command Line / Batch Runs)

Follow Steps **C1 → C6** in macOS Terminal (`Cmd + Space` → `Terminal`). Every command is copy-paste ready.

### Step C1 — One-Time Setup & Hardware Inspection
```bash
# 1. Clone the repository (once invited as collaborator on GitHub)
cd ~/Documents
git clone https://github.com/ankurgenomics/apple-silicon-rnaseq.git
cd apple-silicon-rnaseq

# 2. One-time native osx-arm64 installation (installs Conda env + MLX + PyTorch MPS + Nextflow + all bioinfo tools)
bash scripts/setup_mac.sh

# 3. Activate the environment (run this whenever you open a new Terminal)
conda activate apple-rnaseq

# 4. Inspect your Mac's P-cores, Unified Memory, and recommended Nextflow flags
bash bin/mac_gpu_config.sh --info

# 5. (Optional) 5-second GPU self-test on synthetic 20,000-gene data
python3 scripts/test_downstream_local.py
cat test_gpu_smoke/gpu_report/gpu_telemetry.json
rm -rf test_gpu_smoke
```

*(Optional — only if raising macOS's default ~75% Metal GPU wired memory ceiling on a 64 GB+ Mac for very large ML/analytics matrices:)*
```bash
# Example for a 64 GB Mac (allocates up to 54 GB to Metal GPU, leaving 10 GB for macOS; temporary until reboot)
sudo bash bin/mac_gpu_config.sh --set-gb 54
# Reset to macOS default anytime:
sudo bash bin/mac_gpu_config.sh --reset
```

### Step C2 — Optional Native Performance Compilations
```bash
# Optional A: Compile chip-tuned STAR (-O3 -mcpu=native) for 10-20% faster true genome alignment
bash scripts/build_star_native_mac.sh

# Optional B: Compile experimental Apple Metal GPU pseudoaligner (requires full Xcode from Mac App Store)
bash scripts/build_metalkallisto_mac.sh
```

### Step C3 — Download Matched Reference Genome & GTF (One Time)
```bash
# Human GRCh38.p14 (GENCODE Release 46) -> references/GRCh38_gencode_v46/
bash scripts/download_reference.sh human

# OR Mouse GRCm39 (GENCODE Release M35) -> references/GRCm39_gencode_vM35/
# bash scripts/download_reference.sh mouse
```

### Step C4 — Auto-Generate & Verify `samplesheet.csv` (and Optional `contrasts.csv`)
```bash
# Auto-scan your folder of raw .fastq.gz files (paired-end and single-end supported)
python3 scripts/auto_samplesheet.py \
  --fastq-dir /Users/tristen/RNAseq_Project/fastq \
  --output my_samplesheet.csv

# Inspect the generated CSV
cat my_samplesheet.csv
```
If you want to specify custom `condition`/`batch` labels, edit `my_samplesheet.csv` in Excel/Numbers or `nano my_samplesheet.csv`:
```csv
sample,fastq_1,fastq_2,condition,batch
CTRL_1,/Users/tristen/RNAseq_Project/fastq/CTRL_1_R1.fastq.gz,/Users/tristen/RNAseq_Project/fastq/CTRL_1_R2.fastq.gz,control,batch1
CTRL_2,/Users/tristen/RNAseq_Project/fastq/CTRL_2_R1.fastq.gz,/Users/tristen/RNAseq_Project/fastq/CTRL_2_R2.fastq.gz,control,batch1
CTRL_3,/Users/tristen/RNAseq_Project/fastq/CTRL_3_R1.fastq.gz,/Users/tristen/RNAseq_Project/fastq/CTRL_3_R2.fastq.gz,control,batch1
TREAT_1,/Users/tristen/RNAseq_Project/fastq/TREAT_1_R1.fastq.gz,/Users/tristen/RNAseq_Project/fastq/TREAT_1_R2.fastq.gz,treated,batch1
TREAT_2,/Users/tristen/RNAseq_Project/fastq/TREAT_2_R1.fastq.gz,/Users/tristen/RNAseq_Project/fastq/TREAT_2_R2.fastq.gz,treated,batch1
TREAT_3,/Users/tristen/RNAseq_Project/fastq/TREAT_3_R1.fastq.gz,/Users/tristen/RNAseq_Project/fastq/TREAT_3_R2.fastq.gz,treated,batch1
```

*(Optional — create `my_contrasts.csv` if you have >2 conditions and want specific pairwise comparisons; otherwise all pairs are compared automatically:)*
```csv
contrast_name,variable,treatment,control
treated_vs_control,condition,treated,control
```

### Step C5 — Choose & Run Your Exact Nextflow CLI Command

> **Tip:** Prefix long runs with `caffeinate -i` so macOS does not go to sleep during alignment! Replace `mac_64gb` with your Mac's tier (`mac_16gb`, `mac_32gb`, `mac_48gb`, `mac_64gb`, `mac_128gb`, `mac_studio_ultra`).

#### Scenario 1 — 64 GB+ Mac: Full True STAR Turbo + Salmon + featureCounts (Recommended Comprehensive Mode)
```bash
caffeinate -i nextflow run main.nf \
  -profile local_env,mac_64gb \
  --input my_samplesheet.csv \
  --aligner both \
  --strandedness auto \
  --qc_tool auto \
  --star_decompressor auto \
  --star_stream_samtools_sort true \
  --star_bam_compression 1 \
  --star_max_forks 1 \
  --genome_fasta references/GRCh38_gencode_v46/GRCh38.primary_assembly.genome.fa \
  --transcriptome_fasta references/GRCh38_gencode_v46/gencode.v46.transcripts.fa \
  --gtf references/GRCh38_gencode_v46/gencode.v46.primary_assembly.annotation.gtf \
  --reference_species "Homo sapiens" \
  --reference_build "GRCh38.p14" \
  --reference_source "GENCODE" \
  --reference_release "Release 46" \
  --reference_download_url "https://www.gencodegenes.org/human/release_46.html" \
  --de_design condition \
  --gpu_enabled true \
  --gpu_backend auto \
  --gpu_memory_fraction 0.70 \
  --outdir results_star_salmon \
  -resume
```

#### Scenario 2 — 64 GB+ Mac: Maximum-Speed True STAR Only (Zero-Cost STAR GeneCounts, Skips Redundant featureCounts BAM Re-Read)
```bash
caffeinate -i nextflow run main.nf \
  -profile local_env,mac_64gb \
  --input my_samplesheet.csv \
  --aligner star \
  --skip_featurecounts true \
  --strandedness reverse \
  --qc_tool falco \
  --star_decompressor rapidgzip \
  --star_stream_samtools_sort true \
  --star_bam_compression 1 \
  --genome_fasta references/GRCh38_gencode_v46/GRCh38.primary_assembly.genome.fa \
  --gtf references/GRCh38_gencode_v46/gencode.v46.primary_assembly.annotation.gtf \
  --outdir results_star_turbo \
  -resume
```

#### Scenario 3 — 16–32 GB Mac: Low-RAM True Splice-Aware BAMs (`HISAT2 + featureCounts` + optional `Salmon`)
```bash
caffeinate -i nextflow run main.nf \
  -profile local_env,mac_32gb \
  --input my_samplesheet.csv \
  --aligner salmon_hisat2 \
  --strandedness auto \
  --genome_fasta references/GRCh38_gencode_v46/GRCh38.primary_assembly.genome.fa \
  --transcriptome_fasta references/GRCh38_gencode_v46/gencode.v46.transcripts.fa \
  --gtf references/GRCh38_gencode_v46/gencode.v46.primary_assembly.annotation.gtf \
  --outdir results_hisat2 \
  -resume
```

#### Scenario 4 — Any Mac (16 GB+): Ultra-Fast Quantification Without BAMs (`Salmon` or Experimental Apple Metal `metalkallisto`)
```bash
# Stable & ultra-fast (Salmon):
nextflow run main.nf \
  -profile local_env,mac_16gb \
  --input my_samplesheet.csv \
  --aligner salmon \
  --transcriptome_fasta references/GRCh38_gencode_v46/gencode.v46.transcripts.fa \
  --gtf references/GRCh38_gencode_v46/gencode.v46.primary_assembly.annotation.gtf \
  --outdir results_salmon \
  -resume

# Experimental Apple Metal GPU pseudoalignment (after running scripts/build_metalkallisto_mac.sh):
nextflow run main.nf \
  -profile local_env,mac_32gb \
  --input my_samplesheet.csv \
  --aligner metalkallisto \
  --transcriptome_fasta references/GRCh38_gencode_v46/gencode.v46.transcripts.fa \
  --gtf references/GRCh38_gencode_v46/gencode.v46.primary_assembly.annotation.gtf \
  --outdir results_metalkallisto \
  -resume
```

#### Scenario 5 — Fast Re-Run Using Pre-Built Indices & Adjusting for Batch Effects (`-resume`)
```bash
# Adding batch correction re-runs ONLY PyDESeq2 & the Report in ~30-60 seconds thanks to -resume!
nextflow run main.nf \
  -profile local_env,mac_64gb \
  --input my_samplesheet.csv \
  --aligner both \
  --star_index results_star_salmon/indices/star_index \
  --salmon_index results_star_salmon/indices/salmon_index \
  --gtf references/GRCh38_gencode_v46/gencode.v46.primary_assembly.annotation.gtf \
  --de_design "batch+condition" \
  --de_padj_cutoff 0.05 \
  --de_lfc_cutoff 1.0 \
  --outdir results_star_salmon \
  -resume
```

### Step C6 — Inspecting Your Outputs from Terminal
```bash
# 1. Open the self-contained Scientific & Reproducibility HTML Report in Safari/Chrome
open results_star_salmon/report/RNAseq_Analysis_Report.html

# 2. Open the aggregated MultiQC sequencing & alignment report
open results_star_salmon/multiqc/multiqc_report.html

# 3. View your auto-generated manuscript Methods draft & BibTeX citations
cat results_star_salmon/report/Methods_Draft.md
cat results_star_salmon/report/citations.bib

# 4. Inspect top 20 differentially expressed genes
head -n 21 results_star_salmon/differential_expression/de_results/DE_treated_vs_control.csv | column -t -s,

# 5. Open the folder of editable vector PDF + 300-DPI PNG figures in Finder
open results_star_salmon/gpu_analytics/gpu_report/
open results_star_salmon/differential_expression/de_results/
```

---

# PART III — Making Sense of Your Data & Publishing in *Nature Methods*

Regardless of whether you ran **Part I (GUI)** or **Part II (CLI)**, follow this exact checklist before interpreting biology or submitting a manuscript:

### 1. Pass All Quantitative QC Gates First
- **MultiQC (`multiqc_report.html`):** Median base quality **≥ Q30**, post-`fastp` read retention **≥ 85%**, STAR uniquely mapped rate **70–92%** (mammalian poly-A), exonic assignment **60–85%**.
  - *If exonic assignment is < 20%:* Your kit is reverse-stranded — re-run with `--strandedness reverse` (keeps alignment cached with `-resume` or updates counting cleanly).
- **Library QC (`library_qc_panel.png`):** Total assigned reads should be comparable across samples (15–50M typical), and median `log2(TPM+1)` boxplots aligned.
- **PCA & Sample Correlation (`pca_plot.png`, `sample_correlation_heatmap.png`):** Replicates of the same condition should cluster tightly (`r ≥ 0.90`). If samples separate by `batch` instead of `condition`, re-run with `--de_design "batch+condition"`.

### 2. Biological Interpretation & Pathway Discovery
- Filter `DE_<contrast>.csv` using **`padj < 0.05`** (Benjamini–Hochberg FDR — never raw `pvalue`) and **`|log2FoldChange| ≥ 1.0`** (or `≥ 0.585` for 1.5-fold).
- Confirm on `ma_plot_*.png` that non-significant genes lie symmetrically around `0`, and on `top_variable_genes_heatmap.png` that expression shifts are consistent across all replicates.
- Submit filtered up/down gene lists to **g:Profiler** (`https://biit.cs.ut.ee/gprofiler/gost`), **Reactome** (`https://reactome.org`), or ranked **GSEA** (using the `stat` column of `DE_*.csv`).

### 3. *Nature Methods* Submission & Attribution Package
1. **Figures:** Import the vector **`.pdf`** files from `results/gpu_analytics/gpu_report/` and `results/differential_expression/de_results/` into Adobe Illustrator / Inkscape for multi-panel layout.
2. **Methods & Citations:** Copy `results/report/Methods_Draft.md` into *Materials & Methods* and import `results/report/citations.bib`.
3. **Full Reproducibility Supplement:** Attach `results/report/RNAseq_Analysis_Report.html` and `results/report/reproducibility_manifest.json` (contains every explicit & default CLI flag, captured tool versions, and GENCODE URL/SHA-256 hashes).
4. **Public Data Deposition:** Deposit raw `*.fastq.gz` files (with `md5 *.fastq.gz > md5sums.txt`) plus `results/counts/primary_gene_counts.csv` and `primary_gene_tpm.csv` to **NCBI GEO / SRA** (or **ENA / ArrayExpress**) and include the accession number in Data Availability.
5. **Mandatory Credit:** Credit **Ankur Sharma** (`ankurgenomics`, `ankurs@a-star.edu.sg`) per [`LICENSE`](../LICENSE) and [`CITATION.cff`](../CITATION.cff).

For complete QC troubleshooting tables and Reporting Summary checkboxes, also see [`docs/SOP_BULK_RNASEQ_APPLE_SILICON.md`](SOP_BULK_RNASEQ_APPLE_SILICON.md).
