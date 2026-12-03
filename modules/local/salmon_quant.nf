process SALMON_QUANT {
    tag "$meta.id"
    label 'process_salmon'

    publishDir "${params.outdir}/quant/salmon", mode: 'copy'

    input:
    tuple val(meta), path(reads)
    path index

    output:
    tuple val(meta), path("${meta.id}"), emit: results

    script:
    def lib_type = params.strandedness == 'auto'       ? 'A' :
                   params.strandedness == 'unstranded' ? (meta.single_end ? 'U'  : 'IU')  :
                   params.strandedness == 'forward'    ? (meta.single_end ? 'SF' : 'ISF') :
                   params.strandedness == 'reverse'    ? (meta.single_end ? 'SR' : 'ISR') : 'A'

    def read_args = meta.single_end ? "-r ${reads[0]}" : "-1 ${reads[0]} -2 ${reads[1]}"
    """
    salmon quant \\
        -i ${index} \\
        -l ${lib_type} \\
        ${read_args} \\
        -p ${task.cpus} \\
        -o ${meta.id} \\
        ${params.salmon_extra_args}
    """
}
