process STAR_ALIGN {
    tag "$meta.id"
    label 'process_star'

    publishDir "${params.outdir}/align/star", mode: 'copy', pattern: "*.{bam,bai,Log.final.out,SJ.out.tab,ReadsPerGene.out.tab}", enabled: params.save_bam

    input:
    tuple val(meta), path(reads)
    path index
    path gtf

    output:
    tuple val(meta), path("${meta.id}.Aligned.sortedByCoord.out.bam"),     emit: bam
    tuple val(meta), path("${meta.id}.Aligned.sortedByCoord.out.bam.bai"), emit: bai
    tuple val(meta), path("${meta.id}.Log.final.out"),                     emit: log_final
    tuple val(meta), path("${meta.id}.SJ.out.tab"),                        emit: splice_junctions
    tuple val(meta), path("${meta.id}.ReadsPerGene.out.tab"),              emit: gene_counts

    script:
    def is_gz = reads[0].toString().endsWith('.gz')
    def read_files = meta.single_end ? "${reads[0]}" : "${reads[0]} ${reads[1]}"
    def sort_ram = task.memory ? ((task.memory.toBytes() * 0.6) as Long) : 16000000000L
    def decomp_pref = params.star_decompressor ?: 'auto'
    def stream_sort = params.star_stream_samtools_sort ? 'true' : 'false'
    def total_cpus = (task.cpus as int)
    def sort_threads = Math.max(1, Math.min(4, total_cpus.intdiv(3)))
    def star_threads = stream_sort == 'true' ? Math.max(1, total_cpus - sort_threads) : total_cpus
    """
    # 1. Select fastest available parallel gzip decompressor (rapidgzip -> pigz -> gunzip)
    READ_CMD=""
    if [ "${is_gz}" = "true" ]; then
        if [ "${decomp_pref}" = "rapidgzip" ] || { [ "${decomp_pref}" = "auto" ] && command -v rapidgzip >/dev/null 2>&1; }; then
            READ_CMD="--readFilesCommand rapidgzip -dc -P ${Math.max(2, Math.min(4, total_cpus))}"
        elif [ "${decomp_pref}" = "pigz" ] || { [ "${decomp_pref}" = "auto" ] && [ "${params.star_use_pigz}" = "true" ] && command -v pigz >/dev/null 2>&1; }; then
            READ_CMD="--readFilesCommand pigz -dc"
        else
            READ_CMD="--readFilesCommand gunzip -c"
        fi
    fi

    # 2. Stream unsorted BAM into libdeflate-accelerated samtools sort + --write-index (single pass!)
    #    OR use STAR's built-in coordinate sorter if star_stream_samtools_sort=false.
    #    Always runs --quantMode GeneCounts at ~0% overhead.
    if [ "${stream_sort}" = "true" ]; then
        echo "[STAR_TURBO] Streaming STAR (${star_threads}T) | samtools sort (${sort_threads}T, -l ${params.star_bam_compression}, --write-index) | \$READ_CMD"
        STAR \\
            --runThreadN ${star_threads} \\
            --genomeDir ${index} \\
            --sjdbGTFfile ${gtf} \\
            --readFilesIn ${read_files} \\
            \$READ_CMD \\
            --outFileNamePrefix ${meta.id}. \\
            --quantMode GeneCounts \\
            --outSAMtype BAM Unsorted \\
            --outStd BAM_Unsorted \\
            --outSAMunmapped Within \\
            --outSAMattributes Standard \\
            ${params.star_extra_args} \\
        | samtools sort \\
            -@ ${sort_threads} \\
            -l ${params.star_bam_compression} \\
            -m 2G \\
            --write-index \\
            -o "${meta.id}.Aligned.sortedByCoord.out.bam##idx##${meta.id}.Aligned.sortedByCoord.out.bam.bai" \\
            -
    else
        echo "[STAR] Running built-in SortedByCoordinate (${total_cpus}T, comp=${params.star_bam_compression}) | \$READ_CMD"
        STAR \\
            --runThreadN ${total_cpus} \\
            --genomeDir ${index} \\
            --sjdbGTFfile ${gtf} \\
            --readFilesIn ${read_files} \\
            \$READ_CMD \\
            --outFileNamePrefix ${meta.id}. \\
            --quantMode GeneCounts \\
            --outSAMtype BAM SortedByCoordinate \\
            --outBAMcompression ${params.star_bam_compression} \\
            --outSAMunmapped Within \\
            --outSAMattributes Standard \\
            --limitBAMsortRAM ${sort_ram} \\
            ${params.star_extra_args}
        samtools index -@ ${total_cpus} ${meta.id}.Aligned.sortedByCoord.out.bam
    fi
    """
}
