process HISAT2_INDEX {
    tag "hisat2_index"
    label 'process_medium'

    publishDir "${params.outdir}/indices", mode: 'copy'

    input:
    path genome_fasta

    output:
    path "hisat2_index", emit: index

    script:
    """
    mkdir -p hisat2_index
    hisat2-build \\
        -p ${task.cpus} \\
        ${genome_fasta} \\
        hisat2_index/genome
    """
}
