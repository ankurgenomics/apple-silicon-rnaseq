#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
========================================================================================
    Apple Silicon GPU-Focused End-to-End Bulk RNA-seq Pipeline
========================================================================================
    Usage:
      nextflow run main.nf -profile local_env,mac_64gb \
        --input assets/samplesheet.example.csv \
        --aligner both \
        --genome_fasta ref/genome.fa \
        --transcriptome_fasta ref/transcripts.fa \
        --gtf ref/genes.gtf \
        --max_cpus 12 \
        --max_memory 54.GB \
        --gpu_memory_fraction 0.70 \
        --outdir results
========================================================================================
*/

include { FASTQC as FASTQC_RAW     } from './modules/local/fastqc'
include { FASTQC as FASTQC_TRIMMED } from './modules/local/fastqc'
include { FASTP                    } from './modules/local/fastp'
include { SALMON_INDEX             } from './modules/local/salmon_index'
include { SALMON_QUANT             } from './modules/local/salmon_quant'
include { STAR_INDEX               } from './modules/local/star_index'
include { STAR_ALIGN               } from './modules/local/star_align'
include { SAMTOOLS_INDEX           } from './modules/local/samtools_index'
include { FEATURECOUNTS            } from './modules/local/featurecounts'
include { MERGE_COUNTS             } from './modules/local/merge_counts'
include { DIFF_EXPR                } from './modules/local/diff_expr'
include { MLX_GPU_ANALYTICS        } from './modules/local/mlx_gpu_analytics'
include { MULTIQC                  } from './modules/local/multiqc'

// =====================================================================================
// Startup Banner & Parameter Validation
// =====================================================================================
def validateParams() {
    if (!params.input) {
        error "ERROR: --input samplesheet CSV is required. See assets/samplesheet.example.csv"
    }
    if (!(params.aligner in ['salmon', 'star', 'both'])) {
        error "ERROR: --aligner must be one of: 'salmon', 'star', 'both'. Got: '${params.aligner}'"
    }
    if (params.aligner in ['salmon', 'both'] && !params.salmon_index && !params.transcriptome_fasta) {
        error "ERROR: For Salmon mode, provide either --salmon_index or --transcriptome_fasta"
    }
    if (params.aligner in ['star', 'both']) {
        if (!params.star_index && !params.genome_fasta) {
            error "ERROR: For STAR mode, provide either --star_index or --genome_fasta"
        }
        if (!params.gtf) {
            error "ERROR: --gtf is required for STAR alignment and featureCounts"
        }
    }
    if (params.gpu_memory_fraction <= 0 || params.gpu_memory_fraction > 0.95) {
        error "ERROR: --gpu_memory_fraction must be between 0.05 and 0.95. Got: ${params.gpu_memory_fraction}"
    }
}

log.info """
================================================================================
  Apple Silicon GPU-Focused Bulk RNA-seq Pipeline (Nextflow DSL2)
================================================================================
  Input samplesheet   : ${params.input}
  Output directory    : ${params.outdir}
  Aligner mode        : ${params.aligner} (Salmon + STAR/featureCounts)
  Unified RAM cap     : ${params.max_memory}
  CPU thread cap      : ${params.max_cpus}
  Apple GPU enabled   : ${params.gpu_enabled} (backend: ${params.gpu_backend})
  GPU memory fraction : ${params.gpu_memory_fraction} (limit GB: ${params.gpu_memory_limit_gb ?: 'auto'})
  GPU concurrency     : ${params.gpu_max_forks}
================================================================================
""".stripIndent()

// =====================================================================================
// Helper: Parse Samplesheet CSV
// Columns: sample,fastq_1,fastq_2,condition[,batch]
// =====================================================================================
def parseSamplesheet(csvPath) {
    return Channel
        .fromPath(csvPath, checkIfExists: true)
        .splitCsv(header: true, strip: true)
        .map { row ->
            def sample_id = row.sample
            if (!sample_id || !row.fastq_1) {
                error "Invalid row in samplesheet: 'sample' and 'fastq_1' are required. Row: ${row}"
            }
            def fq1 = file(row.fastq_1, checkIfExists: true)
            def has_fq2 = row.fastq_2 && row.fastq_2.trim() != ''
            def reads = has_fq2 ? [ fq1, file(row.fastq_2, checkIfExists: true) ] : [ fq1 ]
            def meta = [
                id         : sample_id,
                single_end : !has_fq2,
                condition  : row.condition ?: 'unknown',
                batch      : row.batch ?: 'batch1'
            ]
            return tuple(meta, reads)
        }
}

// =====================================================================================
// Main Workflow
// =====================================================================================
workflow {
    validateParams()

    ch_samplesheet = Channel.fromPath(params.input, checkIfExists: true)
    ch_reads       = parseSamplesheet(params.input)
    ch_multiqc     = Channel.empty()

    // ---------------------------------------------------------------------------------
    // 1. Raw Read QC (FastQC)
    // ---------------------------------------------------------------------------------
    if (!params.skip_fastqc) {
        FASTQC_RAW(ch_reads)
        ch_multiqc = ch_multiqc.mix(FASTQC_RAW.out.zip.map { meta, files -> files })
    }

    // ---------------------------------------------------------------------------------
    // 2. Adapter & Quality Trimming (fastp)
    // ---------------------------------------------------------------------------------
    if (!params.skip_trimming) {
        FASTP(ch_reads)
        ch_clean_reads = FASTP.out.reads
        ch_multiqc     = ch_multiqc.mix(FASTP.out.json.map { meta, f -> f })

        if (!params.skip_fastqc) {
            FASTQC_TRIMMED(ch_clean_reads)
            ch_multiqc = ch_multiqc.mix(FASTQC_TRIMMED.out.zip.map { meta, files -> files })
        }
    } else {
        ch_clean_reads = ch_reads
    }

    // ---------------------------------------------------------------------------------
    // 3A. Salmon Pseudo-Alignment / Quantification (ARM64-native, Unified Memory fast)
    // ---------------------------------------------------------------------------------
    ch_salmon_quants = Channel.empty()
    if (params.aligner in ['salmon', 'both']) {
        if (params.salmon_index) {
            ch_salmon_idx = Channel.fromPath(params.salmon_index, checkIfExists: true).first()
        } else {
            ch_tx_fasta   = Channel.fromPath(params.transcriptome_fasta, checkIfExists: true)
            ch_salmon_idx = SALMON_INDEX(ch_tx_fasta).index.first()
        }

        SALMON_QUANT(ch_clean_reads, ch_salmon_idx)
        ch_salmon_quants = SALMON_QUANT.out.results.map { meta, dir -> dir }.collect()
        ch_multiqc       = ch_multiqc.mix(SALMON_QUANT.out.results.map { meta, dir -> dir })
    }

    // ---------------------------------------------------------------------------------
    // 3B. STAR Splice-Aware Alignment + Samtools + featureCounts
    // ---------------------------------------------------------------------------------
    ch_fc_counts = Channel.empty()
    if (params.aligner in ['star', 'both']) {
        ch_gtf = Channel.fromPath(params.gtf, checkIfExists: true).first()

        if (params.star_index) {
            ch_star_idx = Channel.fromPath(params.star_index, checkIfExists: true).first()
        } else {
            ch_genome_fa = Channel.fromPath(params.genome_fasta, checkIfExists: true)
            ch_star_idx  = STAR_INDEX(ch_genome_fa, ch_gtf).index.first()
        }

        STAR_ALIGN(ch_clean_reads, ch_star_idx, ch_gtf)
        SAMTOOLS_INDEX(STAR_ALIGN.out.bam)

        ch_all_bams = STAR_ALIGN.out.bam.map { meta, bam -> bam }.collect()
        FEATURECOUNTS(ch_all_bams, ch_gtf)

        ch_fc_counts = FEATURECOUNTS.out.counts
        ch_multiqc   = ch_multiqc.mix(STAR_ALIGN.out.log_final.map { meta, f -> f })
        ch_multiqc   = ch_multiqc.mix(SAMTOOLS_INDEX.out.flagstat.map { meta, f -> f })
        ch_multiqc   = ch_multiqc.mix(FEATURECOUNTS.out.summary)
    }

    // ---------------------------------------------------------------------------------
    // 4. Merge Count & TPM Matrices (handles Salmon, featureCounts, or Both)
    // ---------------------------------------------------------------------------------
    ch_gtf_opt     = params.gtf     ? Channel.fromPath(params.gtf, checkIfExists: true).first()     : Channel.value(file('NO_GTF'))
    ch_tx2gene_opt = params.tx2gene ? Channel.fromPath(params.tx2gene, checkIfExists: true).first() : Channel.value(file('NO_TX2GENE'))
    ch_salmon_in   = (params.aligner in ['salmon', 'both']) ? ch_salmon_quants : Channel.value(file('NO_SALMON'))
    ch_fc_in       = (params.aligner in ['star', 'both'])   ? ch_fc_counts     : Channel.value(file('NO_FC'))

    MERGE_COUNTS(
        ch_samplesheet.first(),
        ch_gtf_opt,
        ch_tx2gene_opt,
        ch_salmon_in,
        ch_fc_in
    )

    // ---------------------------------------------------------------------------------
    // 5. Differential Expression Analysis (PyDESeq2)
    // ---------------------------------------------------------------------------------
    ch_de_results = Channel.value(file('NO_DE'))
    if (!params.skip_de) {
        ch_contrasts_opt = params.contrasts ? Channel.fromPath(params.contrasts, checkIfExists: true).first() : Channel.value(file('NO_CONTRASTS'))
        DIFF_EXPR(
            MERGE_COUNTS.out.primary_counts,
            ch_samplesheet.first(),
            ch_contrasts_opt
        )
        ch_de_results = DIFF_EXPR.out.results_dir
    }

    // ---------------------------------------------------------------------------------
    // 6. Apple Metal / MLX / PyTorch MPS GPU-Accelerated Downstream Analytics
    // ---------------------------------------------------------------------------------
    if (!params.skip_gpu_analytics) {
        MLX_GPU_ANALYTICS(
            MERGE_COUNTS.out.primary_counts,
            MERGE_COUNTS.out.primary_tpm,
            ch_samplesheet.first(),
            ch_de_results
        )
    }

    // ---------------------------------------------------------------------------------
    // 7. MultiQC Aggregated Report
    // ---------------------------------------------------------------------------------
    if (!params.skip_multiqc) {
        MULTIQC(ch_multiqc.collect())
    }
}

workflow.onComplete {
    log.info """
    ================================================================================
      Pipeline Completed!
      Status    : ${workflow.success ? 'SUCCESS' : 'FAILED'}
      Duration  : ${workflow.duration}
      Results   : ${params.outdir}
    ================================================================================
    """.stripIndent()
}
