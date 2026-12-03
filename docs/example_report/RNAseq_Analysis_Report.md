# End-to-End Bulk RNA-seq Analysis & Reproducibility Report

**Generated:** 2026-12-03 13:07:32 | **Pipeline:** `apple-silicon-rnaseq` | **Aligner Mode:** `both` | **Compute Backend:** `CPU`

---

## 1. Executive Summary & Dataset Facts

- **Samples Analyzed:** 12 (`CTRL_1, CTRL_2, CTRL_3, CTRL_4, CTRL_5, CTRL_6, TREAT_1, TREAT_2, TREAT_3, TREAT_4, TREAT_5, TREAT_6`)
- **Primary Count Source:** `star_featurecounts` (All sources generated: `star_featurecounts`)
- **Genes Quantified:** 20000 total | 20000 passed expression filter (≥10 counts in ≥2 samples)
- **Differential Expression Design:** `~ condition` (padj < 0.05, |log2FC| ≥ 1.0)
- **Apple GPU / Analytics Telemetry:** Backend `CPU`, GPU memory fraction `0.65`, matrix compute `0.0036 s`

## 2. Plain-English Interpretation of Your Results

- **Quantification & Data Quality:** The primary expression matrix was built from **star_featurecounts** across **12 samples** (20,000 total genes). Check Panel A & B of the Library QC plot: healthy bulk RNA-seq libraries typically show comparable sequencing depth across replicates and aligned median log2(TPM+1) distributions.
- **PCA & Clustering Interpretation:** **PC1 explains 41.4%** and **PC2 explains 6.5%** of variance among the top 5,000 most variable genes (computed via **CPU**). PC1 captures a dominant biological or experimental axis (>40% variance). Verify that samples separate cleanly by your biological condition rather than batch.
- **Sample Correlation & Outlier Check:** Minimum inter-sample Pearson correlation is **r = 0.839** (< 0.85). Inspect the Sample Correlation Clustermap to check whether this reflects strong biological divergence between groups or a potential outlier sample.
- **Differential Expression Findings (PyDESeq2):** **treated_vs_control**: **453 up-regulated** and **393 down-regulated** genes (padj < 0.05, |log2FC| ≥ 1.0; top up: `DDX58, GBP1, XAF1`; top down: `MMP2, ENSG100759, ENSG100560`). On the **Volcano Plot**, genes in the upper-right (vermilion) are strongly up-regulated and upper-left (blue) are strongly down-regulated. On the **MA Plot**, verify that non-significant genes are centered symmetrically around log2FC = 0 across all expression levels.
- **Recommended Biological Next Steps:** Take the significant gene lists from `DE_<contrast>.csv` (filtered by `padj < 0.05`) and run pathway & functional enrichment (GO Biological Process, Reactome, KEGG, or ranked GSEA using the `stat` or `log2FoldChange` column) to identify perturbed biological pathways.

## 3. Publication-Ready Figures (300 DPI PNG & Vector PDF)

### Figure 1: Sequencing Library Size & Expression Distribution QC
Checks read depth consistency across samples (Panel A) and normalized log2(TPM+1) distributions (Panel B).

![Figure 1: Sequencing Library Size & Expression Distribution QC](../example_figures/library_qc_panel.png)

### Figure 2: Principal Component Analysis (PCA)
Visualizes global transcriptional similarity between samples. Biological replicates should cluster tightly around their group centroid (✕).

![Figure 2: Principal Component Analysis (PCA)](../example_figures/pca_plot.png)

### Figure 3: PCA Scree & Cumulative Variance Explained
Shows how much total transcriptional variance each principal component captures.

![Figure 3: PCA Scree & Cumulative Variance Explained](../example_figures/pca_scree.png)

### Figure 4: Sample-to-Sample Pearson Correlation Clustermap
Hierarchically clusters samples by pairwise transcriptome correlation with condition color annotations.

![Figure 4: Sample-to-Sample Pearson Correlation Clustermap](../example_figures/sample_correlation_heatmap.png)

### Figure 5: Top 50 Most Variable Genes Heatmap
Row-wise Z-scored log2(TPM+1) expression of the 50 most variable genes showing co-regulated gene modules.

![Figure 5: Top 50 Most Variable Genes Heatmap](../example_figures/top_variable_genes_heatmap.png)

### Figure (DE): Volcano Plot — treated_vs_control
Statistical significance (-log10 adjusted p-value) vs. effect size (log2 Fold Change) with top significant genes labeled.

![Figure (DE): Volcano Plot — treated_vs_control](../example_figures/volcano_treated_vs_control.png)

### Figure (DE): MA Plot — treated_vs_control
Evaluates log2 Fold Change against mean normalized expression level to verify unbiased normalization.

![Figure (DE): MA Plot — treated_vs_control](../example_figures/ma_plot_treated_vs_control.png)

### Figure (Performance): Per-Step Wall-Clock Execution Timings
Measured execution time per stage of the pipeline.

![Figure (Performance): Per-Step Wall-Clock Execution Timings](../example_figures/step_timings.png)

## 4. Exact Reproducible Command Line (All Explicit & Default Parameters)

Run the exact command below from the pipeline root to reproduce this analysis:

```bash
nextflow run main.nf \
  -profile local_env,mac_64gb \
  --aligner both \
  --contrasts assets/contrasts.example.csv \
  --de_count_source auto \
  --de_design condition \
  --de_lfc_cutoff 1.0 \
  --de_padj_cutoff 0.05 \
  --featurecounts_extra_args '-t exon -g gene_id' \
  --gpu_backend auto \
  --gpu_enabled true \
  --gpu_memory_fraction 0.7 \
  --gpu_memory_limit_gb 40 \
  --input assets/samplesheet.example.csv \
  --max_cpus 12 \
  --max_memory 54.GB \
  --outdir ./results \
  --qc_tool auto \
  --reference_build GRCh38.p14 \
  --reference_download_url https://www.gencodegenes.org/human/release_46.html \
  --reference_release 'Release 46' \
  --reference_source GENCODE \
  --reference_species 'Homo sapiens' \
  --salmon_extra_args '--gcBias --seqBias --validateMappings' \
  --skip_featurecounts false \
  --star_bam_compression 1 \
  --star_decompressor auto \
  --star_extra_args '--outFilterMultimapNmax 20 --alignSJoverhangMin 8 --alignSJDBoverhangMin 1' \
  --star_max_forks 1 \
  --star_stream_samtools_sort true \
  --strandedness auto \
  -resume
```

### Complete Parameter Table (Explicit + Defaults)

| Parameter | Value Used |
| :--- | :--- |
| `--aligner` | `both` |
| `--contrasts` | `assets/contrasts.example.csv` |
| `--de_count_source` | `auto` |
| `--de_design` | `condition` |
| `--de_lfc_cutoff` | `1.0` |
| `--de_padj_cutoff` | `0.05` |
| `--featurecounts_extra_args` | `-t exon -g gene_id` |
| `--gpu_backend` | `auto` |
| `--gpu_enabled` | `True` |
| `--gpu_memory_fraction` | `0.7` |
| `--gpu_memory_limit_gb` | `40` |
| `--input` | `assets/samplesheet.example.csv` |
| `--max_cpus` | `12` |
| `--max_memory` | `54.GB` |
| `--outdir` | `./results` |
| `--qc_tool` | `auto` |
| `--reference_build` | `GRCh38.p14` |
| `--reference_download_url` | `https://www.gencodegenes.org/human/release_46.html` |
| `--reference_release` | `Release 46` |
| `--reference_source` | `GENCODE` |
| `--reference_species` | `Homo sapiens` |
| `--salmon_extra_args` | `--gcBias --seqBias --validateMappings` |
| `--skip_featurecounts` | `False` |
| `--star_bam_compression` | `1` |
| `--star_decompressor` | `auto` |
| `--star_extra_args` | `--outFilterMultimapNmax 20 --alignSJoverhangMin 8 --alignSJDBoverhangMin 1` |
| `--star_max_forks` | `1` |
| `--star_stream_samtools_sort` | `True` |
| `--strandedness` | `auto` |

## 5. Reference Genome & Annotation Database Provenance

| Database Attribute | Value / Source / Checksum |
| :--- | :--- |
| **Reference Species** | Homo sapiens |
| **Genome Assembly / Build** | GRCh38.p14 |
| **Annotation Database & Release** | GENCODE — Release 46 |
| **Official Download URL** | https://www.gencodegenes.org/human/release_46.html |

## 6. Software & Environment Versions

| Tool / Package | Exact Version Captured |
| :--- | :--- |
| `OS / Platform` | `Windows 11 (AMD64)` |
| `Python` | `3.12.10` |
| `python:mlx` | `Not installed` |
| `python:torch` | `Not installed` |
| `python:pydeseq2` | `0.7.0` |
| `python:pandas` | `3.1.2` |
| `python:numpy` | `2.5.5` |
| `python:scipy` | `1.18.1` |
| `python:matplotlib` | `3.11.2` |
| `python:seaborn` | `0.13.2` |
| `python:streamlit` | `Not installed` |
| `python:rapidgzip` | `Not installed` |
| `nextflow` | `Not installed in current environment` |
| `falco` | `Not installed in current environment` |
| `fastqc` | `Not installed in current environment` |
| `fastp` | `Not installed in current environment` |
| `salmon` | `Not installed in current environment` |
| `kallisto` | `Not installed in current environment` |
| `metalkallisto` | `Not installed in current environment` |
| `STAR` | `Not installed in current environment` |
| `hisat2` | `Not installed in current environment` |
| `featureCounts` | `Not installed in current environment` |
| `samtools` | `Not installed in current environment` |
| `rapidgzip` | `Not installed in current environment` |
| `pigz` | `Not installed in current environment` |
| `multiqc` | `Not installed in current environment` |
