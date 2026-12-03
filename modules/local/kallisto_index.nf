process KALLISTO_INDEX {
    tag "kallisto_index"
    label 'process_medium'

    publishDir "${params.outdir}/indices", mode: 'copy'

    input:
    path transcriptome_fasta

    output:
    path "kallisto_index.idx", emit: index

    script:
    """
    kallisto index \\
        -i kallisto_index.idx \\
        ${transcriptome_fasta}
    """
}
