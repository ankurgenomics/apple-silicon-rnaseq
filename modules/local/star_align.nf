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
    def is_gz = reads[0].toString().endsWith('.gz')
    def read_files = meta.single_end ? "${reads[0]}" : "${reads[0]} ${reads[1]}"
    def sort_ram = task.memory ? ((task.memory.toBytes() * 0.6) as Long) : 16000000000L
    def use_pigz = params.star_use_pigz ? 'true' : 'false'
    """
    READ_CMD=""
    if [ "${is_gz}" = "true" ]; then
        if [ "${use_pigz}" = "true" ] && command -v pigz >/dev/null 2>&1; then
            READ_CMD="--readFilesCommand pigz -dc"
        else
            READ_CMD="--readFilesCommand gunzip -c"
        fi
    fi

    STAR \\
        --runThreadN ${task.cpus} \\
        --genomeDir ${index} \\
        --sjdbGTFfile ${gtf} \\
        --readFilesIn ${read_files} \\
        \$READ_CMD \\
        --outFileNamePrefix ${meta.id}. \\
        --outSAMtype BAM SortedByCoordinate \\
        --outBAMcompression ${params.star_bam_compression} \\
        --outSAMunmapped Within \\
        --outSAMattributes Standard \\
        --limitBAMsortRAM ${sort_ram} \\
        ${params.star_extra_args}
    """
}
