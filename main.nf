#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
========================================================================================
    Apple Silicon GPU-Focused End-to-End Bulk RNA-seq Pipeline
========================================================================================
    Aligner modes (--aligner):
      - both               : Salmon + STAR (Turbo) + featureCounts/GeneCounts
      - salmon             : Salmon only (fastest CPU/UMA, ~4-8 GB RAM)
      - metalkallisto      : Apple Metal GPU pseudoalignment (pachterlab/kallisto metal)
      - metalkallisto_star : Apple Metal GPU pseudoalignment + STAR (Turbo) BAMs
      - star               : STAR (Turbo) + GeneCounts/featureCounts (~32 GB RAM for human)
      - hisat2             : HISAT2 + featureCounts (low-RAM BAMs ~8 GB, ideal for 16-32 GB Macs)
      - salmon_hisat2      : Salmon + HISAT2 + featureCounts (fast quant + low-RAM BAMs)
========================================================================================
*/

include { FASTQC as FASTQC_RAW     } from './modules/local/fastqc'
include { FASTQC as FASTQC_TRIMMED } from './modules/local/fastqc'
include { FASTP                    } from './modules/local/fastp'
include { SALMON_INDEX             } from './modules/local/salmon_index'
include { SALMON_QUANT             } from './modules/local/salmon_quant'
include { KALLISTO_INDEX           } from './modules/local/kallisto_index'
include { METALKALLISTO_QUANT      } from './modules/local/metalkallisto_quant'
include { STAR_INDEX               } from './modules/local/star_index'
include { STAR_ALIGN               } from './modules/local/star_align'
include { HISAT2_INDEX             } from './modules/local/hisat2_index'
include { HISAT2_ALIGN             } from './modules/local/hisat2_align'
include { SAMTOOLS_INDEX           } from './modules/local/samtools_index'
include { FEATURECOUNTS            } from './modules/local/featurecounts'
include { MERGE_COUNTS             } from './modules/local/merge_counts'
include { DIFF_EXPR                } from './modules/local/diff_expr'
include { MLX_GPU_ANALYTICS        } from './modules/local/mlx_gpu_analytics'
include { GENERATE_REPORT          } from './modules/local/generate_report'
include { MULTIQC                  } from './modules/local/multiqc'

// =====================================================================================
// Startup Banner & Parameter Validation
// =====================================================================================
def validateParams() {
    def valid_aligners = ['salmon', 'metalkallisto', 'metalkallisto_star', 'star', 'both', 'hisat2', 'salmon_hisat2']
    if (!params.input) {
        error "ERROR: --input samplesheet CSV is required. See assets/samplesheet.example.csv"
    }
    if (!(params.aligner in valid_aligners)) {
        error "ERROR: --aligner must be one of ${valid_aligners}. Got: '${params.aligner}'"
    }
    def run_salmon   = params.aligner in ['salmon', 'both', 'salmon_hisat2']
    def run_kallisto = params.aligner in ['metalkallisto', 'metalkallisto_star']
    def run_star     = params.aligner in ['star', 'both', 'metalkallisto_star']
    def run_hisat2   = params.aligner in ['hisat2', 'salmon_hisat2']

    if (run_salmon && !params.salmon_index && !params.transcriptome_fasta) {
        error "ERROR: Salmon mode requires either --salmon_index or --transcriptome_fasta"
    }
    if (run_kallisto && !params.kallisto_index && !params.transcriptome_fasta) {
        error "ERROR: MetalKallisto mode requires either --kallisto_index or --transcriptome_fasta"
    }
    if (run_star) {
        if (!params.star_index && !params.genome_fasta) {
            error "ERROR: STAR mode requires either --star_index or --genome_fasta"
        }
        if (!params.gtf) {
            error "ERROR: --gtf is required for STAR alignment and GeneCounts/featureCounts"
        }
    }
    if (run_hisat2) {
        if (!params.hisat2_index && !params.genome_fasta) {
            error "ERROR: HISAT2 mode requires either --hisat2_index or --genome_fasta"
        }
        if (!params.gtf) {
            error "ERROR: --gtf is required for HISAT2 + featureCounts"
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
  Aligner mode        : ${params.aligner} | QC tool: ${params.qc_tool}
  STAR Turbo options  : decomp=${params.star_decompressor}, stream_sort=${params.star_stream_samtools_sort}, BAM_comp=${params.star_bam_compression}, skip_fc=${params.skip_featurecounts}
  Unified RAM cap     : ${params.max_memory}
  CPU thread cap      : ${params.max_cpus}
  Apple GPU enabled   : ${params.gpu_enabled} (backend: ${params.gpu_backend})
  GPU memory fraction : ${params.gpu_memory_fraction} (limit GB: ${params.gpu_memory_limit_gb ?: 'auto'})
================================================================================
""".stripIndent()

// =====================================================================================
// Helper: Parse Samplesheet CSV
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

    def run_salmon   = params.aligner in ['salmon', 'both', 'salmon_hisat2']
    def run_kallisto = params.aligner in ['metalkallisto', 'metalkallisto_star']
    def run_star     = params.aligner in ['star', 'both', 'metalkallisto_star']
    def run_hisat2   = params.aligner in ['hisat2', 'salmon_hisat2']
    def run_bam      = run_star || run_hisat2
    def run_fc       = run_hisat2 || (run_star && !params.skip_featurecounts)

    ch_samplesheet = Channel.fromPath(params.input, checkIfExists: true)
    ch_reads       = parseSamplesheet(params.input)
    ch_multiqc     = Channel.empty()

    // ---------------------------------------------------------------------------------
    // 1. Raw Read QC (C++ falco 5-10x faster -> FastQC fallback)
    // ---------------------------------------------------------------------------------
    if (!params.skip_fastqc) {
        FASTQC_RAW(ch_reads)
        ch_multiqc = ch_multiqc.mix(FASTQC_RAW.out.multiqc_files.map { meta, files -> files })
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
            ch_multiqc = ch_multiqc.mix(FASTQC_TRIMMED.out.multiqc_files.map { meta, files -> files })
        }
    } else {
        ch_clean_reads = ch_reads
    }

    // ---------------------------------------------------------------------------------
    // 3A. Salmon Pseudo-Alignment / Quantification
    // ---------------------------------------------------------------------------------
    ch_salmon_quants = Channel.empty()
    if (run_salmon) {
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
    // 3B. MetalKallisto Apple Metal GPU Pseudo-Alignment
    // ---------------------------------------------------------------------------------
    ch_kallisto_quants = Channel.empty()
    if (run_kallisto) {
        if (params.kallisto_index) {
            ch_kallisto_idx = Channel.fromPath(params.kallisto_index, checkIfExists: true).first()
        } else {
            ch_tx_fasta_k   = Channel.fromPath(params.transcriptome_fasta, checkIfExists: true)
            ch_kallisto_idx = KALLISTO_INDEX(ch_tx_fasta_k).index.first()
        }

        METALKALLISTO_QUANT(ch_clean_reads, ch_kallisto_idx)
        ch_kallisto_quants = METALKALLISTO_QUANT.out.results.map { meta, dir -> dir }.collect()
        ch_multiqc         = ch_multiqc.mix(METALKALLISTO_QUANT.out.results.map { meta, dir -> dir })
    }

    // ---------------------------------------------------------------------------------
    // 3C. True Splice-Aware BAM Alignment (STAR Turbo or HISAT2) + Samtools + Counts
    // ---------------------------------------------------------------------------------
    ch_fc_counts     = Channel.empty()
    ch_star_gc_files = Channel.empty()
    if (run_bam) {
        ch_gtf = Channel.fromPath(params.gtf, checkIfExists: true).first()

        if (run_star) {
            if (params.star_index) {
                ch_star_idx = Channel.fromPath(params.star_index, checkIfExists: true).first()
            } else {
                ch_genome_fa = Channel.fromPath(params.genome_fasta, checkIfExists: true)
                ch_star_idx  = STAR_INDEX(ch_genome_fa, ch_gtf).index.first()
            }
            STAR_ALIGN(ch_clean_reads, ch_star_idx, ch_gtf)
            ch_aligned_bams  = STAR_ALIGN.out.bam
            ch_aligned_pair  = STAR_ALIGN.out.bam.join(STAR_ALIGN.out.bai)
            ch_star_gc_files = STAR_ALIGN.out.gene_counts.map { meta, f -> f }.collect()
            ch_multiqc       = ch_multiqc.mix(STAR_ALIGN.out.log_final.map { meta, f -> f })
            ch_multiqc       = ch_multiqc.mix(STAR_ALIGN.out.gene_counts.map { meta, f -> f })
        } else {
            if (params.hisat2_index) {
                ch_hisat2_idx = Channel.fromPath(params.hisat2_index, checkIfExists: true).first()
            } else {
                ch_genome_fa  = Channel.fromPath(params.genome_fasta, checkIfExists: true)
                ch_hisat2_idx = HISAT2_INDEX(ch_genome_fa).index.first()
            }
            HISAT2_ALIGN(ch_clean_reads, ch_hisat2_idx)
            ch_aligned_bams = HISAT2_ALIGN.out.bam
            ch_aligned_pair = HISAT2_ALIGN.out.bam.join(HISAT2_ALIGN.out.bai)
            ch_multiqc      = ch_multiqc.mix(HISAT2_ALIGN.out.summary.map { meta, f -> f })
        }

        SAMTOOLS_INDEX(ch_aligned_pair)
        ch_multiqc = ch_multiqc.mix(SAMTOOLS_INDEX.out.flagstat.map { meta, f -> f })

        if (run_fc) {
            ch_all_bams = ch_aligned_bams.map { meta, bam -> bam }.collect()
            FEATURECOUNTS(ch_all_bams, ch_gtf)
            ch_fc_counts = FEATURECOUNTS.out.counts
            ch_multiqc   = ch_multiqc.mix(FEATURECOUNTS.out.summary)
        }
    }

    // ---------------------------------------------------------------------------------
    // 4. Merge Count & TPM Matrices (Salmon, MetalKallisto, STAR GeneCounts, featureCounts)
    // ---------------------------------------------------------------------------------
    ch_gtf_opt      = params.gtf     ? Channel.fromPath(params.gtf, checkIfExists: true).first()     : Channel.value(file('NO_GTF'))
    ch_tx2gene_opt  = params.tx2gene ? Channel.fromPath(params.tx2gene, checkIfExists: true).first() : Channel.value(file('NO_TX2GENE'))
    ch_salmon_in    = run_salmon   ? ch_salmon_quants   : Channel.value(file('NO_SALMON'))
    ch_kallisto_in  = run_kallisto ? ch_kallisto_quants : Channel.value(file('NO_KALLISTO'))
    ch_stargc_in    = run_star     ? ch_star_gc_files   : Channel.value(file('NO_STARGC'))
    ch_fc_in        = run_fc       ? ch_fc_counts       : Channel.value(file('NO_FC'))

    MERGE_COUNTS(
        ch_samplesheet.first(),
        ch_gtf_opt,
        ch_tx2gene_opt,
        ch_salmon_in,
        ch_kallisto_in,
        ch_stargc_in,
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

        // -----------------------------------------------------------------------------
        // 7. End-to-End Scientific & Reproducibility Report (HTML + MD + Manifest)
        //    Captures EVERY explicit + default parameter, software version & DB URL/hash
        // -----------------------------------------------------------------------------
        def resolved_map = [:]
        params.each { k, v -> resolved_map[k] = (v instanceof Path) ? v.toString() : v }
        resolved_map['_profile'] = workflow.profile ?: 'local_env'
        def params_json_str = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(resolved_map))

        GENERATE_REPORT(
            ch_samplesheet.first(),
            MERGE_COUNTS.out.summary,
            ch_de_results,
            MLX_GPU_ANALYTICS.out.report_dir,
            Channel.value(params_json_str)
        )
    }

    // ---------------------------------------------------------------------------------
    // 8. MultiQC Aggregated Report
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
