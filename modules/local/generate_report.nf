process GENERATE_REPORT {
    tag "scientific_report"
    label 'process_low'

    publishDir "${params.outdir}/report", mode: 'copy'

    input:
    path samplesheet
    path count_summary
    path de_results
    path gpu_report
    val  params_json_str

    output:
    path "RNAseq_Analysis_Report.html",   emit: html
    path "RNAseq_Analysis_Report.md",     emit: markdown
    path "Methods_Draft.md",              emit: methods
    path "citations.bib",                 emit: bibtex
    path "reproducibility_manifest.json", emit: manifest

    script:
    def de_arg = de_results.name != 'NO_DE' ? "--de-dir ${de_results}" : ""
    """
    cat <<'EOF_PARAMS' > resolved_params.json
${params_json_str}
EOF_PARAMS

    ${params.gpu_python_bin} ${projectDir}/bin/generate_report.py \\
        --samplesheet ${samplesheet} \\
        --count-summary ${count_summary} \\
        ${de_arg} \\
        --gpu-dir ${gpu_report} \\
        --params-json resolved_params.json \\
        --outdir .
    """
}
