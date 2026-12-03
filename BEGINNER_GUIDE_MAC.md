# Complete Beginner's Guide (No Coding / No Terminal Experience Needed!)

Welcome! This step-by-step guide walks you through running an **end-to-end bulk RNA-seq analysis on your Apple Silicon Mac (M1 / M2 / M3 / M4 / M5)** using the **Point-and-Click GUI**, even if you have never written a script or used Terminal before.

---

## Step 1: Download This Folder onto Your Mac

1. Open the GitHub page in Safari or Chrome:
   `https://github.com/ankurgenomics/apple-silicon-rnaseq`
2. Click the green **`<> Code`** button → click **`Download ZIP`**.
3. Open your **Downloads** folder and double-click the `.zip` file to unzip it.
4. Move the unzipped folder (`apple-silicon-rnaseq-main`) to your **Desktop** or **Documents** folder so it's easy to find.

---

## Step 2: One-Time Installation (10–15 Minutes, Automatic)

1. Open the pipeline folder in **Finder**.
2. **Right-click** (or Control-click) **`Install_On_Mac.command`** → choose **Open** → click **Open** if macOS asks to confirm.
   - *(Tip: If macOS says "permission denied", open **Terminal** from Spotlight Search `Cmd + Space`, type `chmod +x ` with a trailing space, drag `Install_On_Mac.command` and `Launch_RNAseq_GUI.command` into the Terminal window, and press **Enter**.)*
3. Sit back! The installer automatically downloads native Apple Silicon tools (**Nextflow, FastQC, fastp, Salmon, Kallisto, STAR, HISAT2, featureCounts, Samtools, pigz, MultiQC, Apple MLX, PyTorch MPS, PyDESeq2, and the GUI**).
4. Wait until you see **`ALL DONE!`** and press **Enter**.

---

## Step 3: Open the Point-and-Click GUI

1. In Finder, **double-click `Launch_RNAseq_GUI.command`**.
2. Your web browser (Safari/Chrome) will automatically open to **`http://localhost:8501`**.
   - Keep the small Terminal window minimized in the background while using the app.

---

## Step 4: Verify Your Mac GPU Works (5-Second Self-Test — Optional)

1. At the top of the GUI, click the **`🛠️ Mac GPU Setup, MetalKallisto & Test`** tab.
2. Click **`🧪 Run Quick 20,000-Gene GPU Smoke Test`**.
3. In ~5 seconds you should see **`Smoke test passed!`** and `"active_backend": "mlx"` (confirming your Apple Silicon GPU is active!).

### Optional: Enable Experimental Apple Metal GPU Pseudoalignment (`metalkallisto`)
If you want to try the brand-new 2026 **Apple Metal GPU pseudoaligner** (`pachterlab/kallisto` metal branch):
1. Make sure full **Xcode** is installed from the Mac App Store (free).
2. In the **`🛠️ Mac GPU Setup, MetalKallisto & Test`** tab, click **`🔨 Build & Install metalkallisto (Apple Metal GPU)`**.
3. Once it says **`SUCCESS!`**, refresh the page — you can now choose **`⚡ MetalKallisto`** in the Aligner dropdown!

---

## Step 5: Prepare Your Samplesheet in Excel or Numbers

Create a simple spreadsheet with these **5 column headers** in row 1 and save it as **CSV (`.csv`)**:

| sample | fastq_1 | fastq_2 | condition | batch |
| :--- | :--- | :--- | :--- | :--- |
| CTRL_1 | `/Users/yourname/data/CTRL_1_R1.fastq.gz` | `/Users/yourname/data/CTRL_1_R2.fastq.gz` | control | batch1 |
| CTRL_2 | `/Users/yourname/data/CTRL_2_R1.fastq.gz` | `/Users/yourname/data/CTRL_2_R2.fastq.gz` | control | batch1 |
| CTRL_3 | `/Users/yourname/data/CTRL_3_R1.fastq.gz` | `/Users/yourname/data/CTRL_3_R2.fastq.gz` | control | batch1 |
| TREAT_1 | `/Users/yourname/data/TREAT_1_R1.fastq.gz` | `/Users/yourname/data/TREAT_1_R2.fastq.gz` | treated | batch1 |
| TREAT_2 | `/Users/yourname/data/TREAT_2_R1.fastq.gz` | `/Users/yourname/data/TREAT_2_R2.fastq.gz` | treated | batch1 |
| TREAT_3 | `/Users/yourname/data/TREAT_3_R1.fastq.gz` | `/Users/yourname/data/TREAT_3_R2.fastq.gz` | treated | batch1 |

> **Easy Trick to Copy Exact File Paths on Mac (Zero Typing!):**
> In **Finder**, select any `.fastq.gz` (or reference `.fa` / `.gtf`) file and press **`Option + Command + C`** (`⌥⌘C`). That copies its exact full path so you can simply paste (`⌘V`) it into Excel or into the GUI!
> *(For single-end RNA-seq, just leave the `fastq_2` column blank.)*

---

## Step 6: Configure & Click Run in the GUI

Switch to the **`🚀 Configure & Run`** tab:

1. **Check the green banner at the top!** The app automatically inspects your Mac's RAM, Performance CPU cores, and Metal GPU and tells you which aligner and memory sliders are best for **your specific laptop**.
2. **Hover over any `?` icon** next to any dropdown, slider, or checkbox to see a plain-English explanation of what it does and whether it is **Recommended** or **Not Recommended** for your Mac.
3. **Choose your Aligner from the dropdown:**
   - **Want fastest gene counts, TPMs & differential expression (no BAM files)?** Choose **`Salmon`** (or **`⚡ MetalKallisto`** if you built it). Works even on **16 GB MacBooks**!
   - **Have a 16–32 GB Mac and need BAM files (for IGV/splicing)?** Choose **`HISAT2 + featureCounts`** or **`Salmon + HISAT2`** (~8 GB RAM).
   - **Have a 48 GB / 64 GB / 128 GB+ Mac and want gold-standard STAR BAMs?** Choose **`Both: Salmon + STAR & featureCounts`** or **`STAR + featureCounts`**.
4. **Upload your Samplesheet:** Drag-and-drop your `.csv` file into the upload box (you can even edit it directly inside the **`Preview / Edit Samplesheet Table`** section!).
5. **Paste your Reference Files:**
   - **GTF file** (e.g., GENCODE `gencode.v46.annotation.gtf`)
   - **Transcriptome FASTA** (for Salmon / MetalKallisto) and/or **Genome FASTA** (for STAR / HISAT2) — OR pre-built index folders if you already have them.
   - *(Where to download human/mouse references? Go to [gencodegenes.org](https://www.gencodegenes.org/) → download the **Genome sequence (PRI)** `.fa`, **Transcript sequences** `.fa`, and **Comprehensive gene annotation** `.gtf`, then unzip them.)*
6. **Adjust CPU, Unified RAM & GPU Sliders (Optional):** The sliders are already pre-set to safe, fast defaults for your Mac! Leave **`Pin CPU threads to Performance (P) cores only`** checked.
7. Click the big red **`▶️ Run RNA-seq Pipeline`** button!

---

## Step 7: View Your Results & Plots

1. Watch the live progress log until you see **`Pipeline completed successfully!`**.
2. Click the **`📊 Results & Plots Viewer`** tab to inspect:
   - **PCA Scatter Plot & Scree Plot** (computed on your Apple Metal GPU!)
   - **Sample-to-Sample Correlation Heatmap**
   - **Top 50 Most Variable Genes Heatmap**
   - **Volcano Plots & Differential Expression Tables (`DE_*.csv`)** — open these `.csv` files directly in Excel!
   - **GPU Telemetry JSON** showing your Apple Silicon GPU backend & speed.
3. Also open **`results/multiqc/multiqc_report.html`** in Safari/Chrome for a complete interactive sequencing QC & alignment report!

---

## Troubleshooting FAQ for Beginners

- **My run stopped halfway (e.g., laptop went to sleep). Do I have to start over?**
  - **No!** Make sure **`Resume previous run (-resume)`** is checked and click **Run** again — Nextflow skips every completed step and picks up right where it left off.
- **macOS says `"Install_On_Mac.command" cannot be opened because it is from an unidentified developer`:**
  - Right-click the file → click **Open** → click **Open** again in the popup dialog.
- **I see a Low-RAM Warning for STAR on my 16 GB MacBook:**
  - Human STAR needs ~32 GB of RAM. Switch the Aligner dropdown to **`Salmon`** (fastest, ~4–8 GB RAM) or **`HISAT2 + featureCounts`** (if you need BAM files, ~8 GB RAM).
- **Where are my final Excel-ready count tables?**
  - `results/counts/primary_gene_counts.csv` (raw gene counts)
  - `results/counts/primary_gene_tpm.csv` (TPM expression matrix)
  - `results/differential_expression/de_results/DE_*.csv` (fold changes & adjusted p-values)
