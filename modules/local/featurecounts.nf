process FEATURECOUNTS {
    tag "featurecounts"
    label 'process_medium'

    publishDir "${params.outdir}/quant/featurecounts", mode: 'copy'

    input:
    path bams
    path gtf

    output:
    path "featurecounts_gene_counts.txt",         emit: counts
    path "featurecounts_gene_counts.txt.summary", emit: summary

    script:
    def strand_flag = params.strandedness == 'forward' ? '-s 1' :
                      params.strandedness == 'reverse' ? '-s 2' : '-s 0'
    """
    # Fast O(1) paired-end detection from first paired read in BAM (avoids scanning full BAM)
    FIRST_BAM=\$(ls *.bam | head -n 1)
    PE_FLAG=""
    if [ "\$(samtools view -f 1 "\$FIRST_BAM" | head -n 1 | wc -l)" -gt 0 ]; then
        PE_FLAG="-p --countReadPairs"
    fi

    featureCounts \\
        -T ${task.cpus} \\
        ${strand_flag} \\
        \$PE_FLAG \\
        ${params.featurecounts_extra_args} \\
        -a ${gtf} \\
        -o featurecounts_gene_counts.txt \\
        *.bam
    """
}
