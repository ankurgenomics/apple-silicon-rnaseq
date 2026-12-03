# Draft Materials & Methods (Publication-Ready)

Bulk RNA-seq data processing and analysis were performed using the reproducible Nextflow DSL2 workflow `apple-silicon-rnaseq` (Nextflow: `Not installed in current environment`) executed on `Windows 11 (AMD64)`.

Raw FASTQ sequencing reads were assessed for base quality and adapter content using `auto` (`falco`: `Not installed in current environment`; `FastQC`: `Not installed in current environment`) and quality- and adapter-trimmed with `fastp` (`Not installed in current environment`). Reference genome and gene annotations for *Homo sapiens* (assembly `GRCh38.p14`, GENCODE `Release 46`, downloaded from https://www.gencodegenes.org/human/release_46.html) were used for alignment and quantification under pipeline mode `--aligner both` (strandedness: `auto`).

Where splice-aware genome alignment was enabled, reads were aligned with `STAR` (`Not installed in current environment`) using parallel FASTQ decompression (`--star_decompressor auto`), `--quantMode GeneCounts`, and single-pass `samtools` (`Not installed in current environment`) coordinate sorting and indexing (`--star_bam_compression 1`), or with `HISAT2` (`Not installed in current environment`), followed by exon-level gene counting with Subread `featureCounts` (`Not installed in current environment`, `-t exon -g gene_id`). Transcript-level pseudoalignment/quantification was additionally performed where configured using `Salmon` (`Not installed in current environment`, `--gcBias --seqBias --validateMappings`) or Apple Metal GPU `metalkallisto` (`pachterlab/kallisto`, `metal` branch).

Differential gene expression analysis was conducted on the `star_featurecounts` gene count matrix (20000 genes retained with ≥10 reads in ≥2 samples) using `PyDESeq2` (`0.7.0`) with design formula `~ condition` and Wald hypothesis testing; genes with Benjamini–Hochberg adjusted p-value < 0.05 and |log2 fold change| ≥ 1.0 were declared significantly differentially expressed. Principal component analysis (PCA), sample-to-sample Pearson correlation clustering, and top variable gene Z-score heatmaps were computed using `CPU` acceleration (Python `3.12.10`, `mlx`: `Not installed`, `torch`: `Not installed`). Quality control metrics across all stages were aggregated with `MultiQC` (`Not installed in current environment`).

## Key References
- Di Tommaso P et al. Nextflow enables reproducible computational workflows. Nature Biotechnology 35, 316-319 (2017).
- de Sena Brandine G & Smith AD. Falco: high-speed FastQC emulation for quality control of sequencing data. F1000Research 8:1874 (2021).
- Chen S et al. fastp: an ultra-fast all-in-one FASTQ preprocessor. Bioinformatics 34(17), i884-i890 (2018).
- Danecek P et al. Twelve years of SAMtools and BCFtools. GigaScience 10(2), giab008 (2021).
- Muzellec B et al. PyDESeq2: a python package for bulk RNA-seq differential expression analysis. Bioinformatics 39(9), btad547 (2023).
- Ewels P et al. MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics 32(19), 3047-3048 (2016).
- Dobin A et al. STAR: ultrafast universal RNA-seq aligner. Bioinformatics 29(1), 15-21 (2013).
- Liao Y, Smyth GK & Shi W. featureCounts: an efficient general purpose program for assigning sequence reads to genomic features. Bioinformatics 30(7), 923-930 (2014).
- Patro R et al. Salmon provides fast and bias-aware quantification of transcript expression. Nature Methods 14, 417-419 (2017).
