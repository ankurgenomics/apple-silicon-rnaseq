process STAR_ALIGN {
    tag "$meta.id"
    label 'process_star'

    publishDir "${params.outdir}/align/star", mode: 'copy', pattern: "*.{bam,Log.final.out,SJ.out.tab}", enabled: params.save_bam

    input:
    tuple val(meta), path(reads)
    path index
    path gtf

    output:
    tuple val(meta), path("${meta.id}.Aligned.sortedByCoord.out.bam"), emit: bam
    tuple val(meta), path("${meta.id}.Log.final.out"),                 emit: log_final
    tuple val(meta), path("${meta.id}.SJ.out.tab"),                    emit: splice_junctions

    script:
    def read_cmd = reads[0].toString().endsWith('.gz') ? '--readFilesCommand gunzip -c' : ''
    def read_files = meta.single_end ? "${reads[0]}" : "${reads[0]} ${reads[1]}"
    def sort_ram = task.memory ? ((task.memory.toBytes() * 0.6) as Long) : 16000000000L
    """
    STAR \\
        --runThreadN ${task.cpus} \\
        --genomeDir ${index} \\
        --sjdbGTFfile ${gtf} \\
        --readFilesIn ${read_files} \\
        ${read_cmd} \\
        --outFileNamePrefix ${meta.id}. \\
        --outSAMtype BAM SortedByCoordinate \\
        --outSAMunmapped Within \\
        --outSAMattributes Standard \\
        --limitBAMsortRAM ${sort_ram} \\
        ${params.star_extra_args}
    """
}
