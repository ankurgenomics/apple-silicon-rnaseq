process DIFF_EXPR {
    tag "pydeseq2"
    label 'process_medium'

    publishDir "${params.outdir}/differential_expression", mode: 'copy'

    input:
    path counts_csv
    path samplesheet
    path contrasts

    output:
    path "de_results", emit: results_dir

    script:
    def contrasts_arg = contrasts.name != 'NO_CONTRASTS' ? "--contrasts ${contrasts}" : ""
    """
    ${params.gpu_python_bin} ${projectDir}/bin/run_pydeseq2.py \\
        --counts ${counts_csv} \\
        --samplesheet ${samplesheet} \\
        ${contrasts_arg} \\
        --design "${params.de_design}" \\
        --padj-cutoff ${params.de_padj_cutoff} \\
        --lfc-cutoff ${params.de_lfc_cutoff} \\
        --cpus ${task.cpus} \\
        --outdir de_results
    """
}
