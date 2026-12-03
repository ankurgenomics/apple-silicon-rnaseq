process HISAT2_ALIGN {
    tag "$meta.id"
    label 'process_medium'

    publishDir "${params.outdir}/align/hisat2", mode: 'copy', pattern: "*.{bam,bai,summary.txt}", enabled: params.save_bam

    input:
    tuple val(meta), path(reads)
    path index

    output:
    tuple val(meta), path("${meta.id}.Aligned.sortedByCoord.out.bam"),     emit: bam
    tuple val(meta), path("${meta.id}.Aligned.sortedByCoord.out.bam.bai"), emit: bai
    tuple val(meta), path("${meta.id}.hisat2.summary.txt"),                emit: summary

    script:
    def strand_arg = params.strandedness == 'forward' ? (meta.single_end ? '--rna-strandness F' : '--rna-strandness FR') :
                     params.strandedness == 'reverse' ? (meta.single_end ? '--rna-strandness R' : '--rna-strandness RF') : ''
    def read_args  = meta.single_end ? "-U ${reads[0]}" : "-1 ${reads[0]} -2 ${reads[1]}"
    def sort_threads = Math.max(1, (task.cpus as int).intdiv(2))
    """
    INDEX_PREFIX=\$(ls ${index}/*.1.ht2* | head -n 1 | sed 's/\\.1\\.ht2.*//')

    hisat2 \\
        -p ${task.cpus} \\
        -x "\$INDEX_PREFIX" \\
        ${read_args} \\
        ${strand_arg} \\
        --summary-file ${meta.id}.hisat2.summary.txt \\
        --new-summary \\
        ${params.hisat2_extra_args} \\
    | samtools sort \\
        -@ ${sort_threads} \\
        -l ${params.star_bam_compression} \\
        --write-index \\
        -o "${meta.id}.Aligned.sortedByCoord.out.bam##idx##${meta.id}.Aligned.sortedByCoord.out.bam.bai" \\
        -
    """
}
