process FASTP {
    tag "$meta.id"
    label 'process_medium'

    publishDir "${params.outdir}/qc/fastp", mode: 'copy', pattern: "*.{html,json}"
    publishDir "${params.outdir}/trimmed",  mode: 'copy', pattern: "*.fastq.gz", enabled: params.save_trimmed

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}_trimmed*.fastq.gz"), emit: reads
    tuple val(meta), path("${meta.id}.fastp.json"),        emit: json
    tuple val(meta), path("${meta.id}.fastp.html"),        emit: html

    script:
    def threads = Math.min(task.cpus as int, 16)
    if (meta.single_end) {
        """
        fastp \\
            -i ${reads[0]} \\
            -o ${meta.id}_trimmed.fastq.gz \\
            --thread ${threads} \\
            --json ${meta.id}.fastp.json \\
            --html ${meta.id}.fastp.html
        """
    } else {
        """
        fastp \\
            -i ${reads[0]} \\
            -I ${reads[1]} \\
            -o ${meta.id}_trimmed_R1.fastq.gz \\
            -O ${meta.id}_trimmed_R2.fastq.gz \\
            --detect_adapter_for_pe \\
            --thread ${threads} \\
            --json ${meta.id}.fastp.json \\
            --html ${meta.id}.fastp.html
        """
    }
}
