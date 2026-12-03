process STAR_INDEX {
    tag "star_index"
    label 'process_star'

    publishDir "${params.outdir}/indices", mode: 'copy'

    input:
    path genome_fasta
    path gtf

    output:
    path "star_index", emit: index

    script:
    def mem_bytes = task.memory ? task.memory.toBytes() : 30000000000
    """
    mkdir -p star_index
    STAR \\
        --runMode genomeGenerate \\
        --runThreadN ${task.cpus} \\
        --genomeDir star_index \\
        --genomeFastaFiles ${genome_fasta} \\
        --sjdbGTFfile ${gtf} \\
        --limitGenomeGenerateRAM ${mem_bytes}
    """
}
