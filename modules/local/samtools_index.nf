process SAMTOOLS_INDEX {
    tag "$meta.id"
    label 'process_low'

    publishDir "${params.outdir}/align/star", mode: 'copy'

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${bam}.bai"),             emit: bai
    tuple val(meta), path("${meta.id}.flagstat.txt"), emit: flagstat
    tuple val(meta), path("${meta.id}.idxstats.txt"), emit: idxstats

    script:
    """
    samtools index -@ ${task.cpus} ${bam}
    samtools flagstat -@ ${task.cpus} ${bam} > ${meta.id}.flagstat.txt
    samtools idxstats ${bam} > ${meta.id}.idxstats.txt
    """
}
