process FASTQC {
    tag "$meta.id"
    label 'process_low'

    publishDir "${params.outdir}/qc/fastqc", mode: 'copy'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*_report.html"),      optional: true, emit: falco_html
    tuple val(meta), path("*_fastqc_data.txt"),  optional: true, emit: falco_data
    tuple val(meta), path("*.html"),             optional: true, emit: html
    tuple val(meta), path("*.zip"),              optional: true, emit: zip
    tuple val(meta), path("*{_fastqc_data.txt,_summary.txt,.zip}"), emit: multiqc_files

    script:
    def qc_tool = params.qc_tool ?: 'auto'
    """
    USE_FALCO=false
    if [ "${qc_tool}" = "falco" ] || { [ "${qc_tool}" = "auto" ] && command -v falco >/dev/null 2>&1; }; then
        USE_FALCO=true
    fi

    if [ "\$USE_FALCO" = "true" ]; then
        echo "[QC] Running C++ falco (5-10x faster FastQC drop-in) on ${meta.id}..."
        for fq in ${reads}; do
            base=\$(basename "\$fq")
            prefix="\${base%.fastq.gz}"
            prefix="\${prefix%.fq.gz}"
            prefix="\${prefix%.fastq}"
            prefix="\${prefix%.fq}"
            falco \\
                -t ${task.cpus} \\
                -D "\${prefix}_fastqc_data.txt" \\
                -R "\${prefix}_fastqc_report.html" \\
                -S "\${prefix}_summary.txt" \\
                "\$fq"
        done
    else
        echo "[QC] Running FastQC on ${meta.id}..."
        fastqc \\
            --threads ${task.cpus} \\
            --quiet \\
            ${reads}
    fi
    """
}
