process SALMON_INDEX {
    tag "salmon_index"
    label 'process_salmon'

    publishDir "${params.outdir}/indices", mode: 'copy'

    input:
    path transcriptome_fasta

    output:
    path "salmon_index", emit: index

    script:
    """
    salmon index \\
        -t ${transcriptome_fasta} \\
        -i salmon_index \\
        -p ${task.cpus}
    """
}
