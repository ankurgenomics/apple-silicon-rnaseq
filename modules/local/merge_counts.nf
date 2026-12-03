process MERGE_COUNTS {
    tag "merge_counts"
    label 'process_low'

    publishDir "${params.outdir}/counts", mode: 'copy'

    input:
    path samplesheet
    path gtf
    path tx2gene
    path salmon_dirs
    path kallisto_dirs
    path star_genecount_files
    path fc_counts

    output:
    path "primary_gene_counts.csv",         emit: primary_counts
    path "primary_gene_tpm.csv",            emit: primary_tpm
    path "salmon_gene_counts.csv",          optional: true, emit: salmon_counts
    path "salmon_gene_tpm.csv",             optional: true, emit: salmon_tpm
    path "metalkallisto_gene_counts.csv",   optional: true, emit: kallisto_counts
    path "metalkallisto_gene_tpm.csv",      optional: true, emit: kallisto_tpm
    path "star_genecounts_gene_counts.csv", optional: true, emit: star_gc_counts
    path "star_genecounts_gene_tpm.csv",    optional: true, emit: star_gc_tpm
    path "star_fc_gene_counts.csv",         optional: true, emit: star_counts
    path "star_fc_gene_tpm.csv",            optional: true, emit: star_tpm
    path "count_summary.json",              emit: summary

    script:
    def gtf_arg      = gtf.name != 'NO_GTF'                          ? "--gtf ${gtf}"                             : ""
    def tx2g_arg     = tx2gene.name != 'NO_TX2GENE'                  ? "--tx2gene ${tx2gene}"                     : ""
    def salmon_arg   = salmon_dirs.toString() != 'NO_SALMON'         ? "--salmon-dirs ${salmon_dirs}"             : ""
    def kallisto_arg = kallisto_dirs.toString() != 'NO_KALLISTO'     ? "--kallisto-dirs ${kallisto_dirs}"         : ""
    def stargc_arg   = star_genecount_files.toString() != 'NO_STARGC'? "--star-genecounts ${star_genecount_files}": ""
    def fc_arg       = fc_counts.name != 'NO_FC'                     ? "--featurecounts ${fc_counts}"             : ""
    """
    ${params.gpu_python_bin} ${projectDir}/bin/merge_counts.py \\
        --samplesheet ${samplesheet} \\
        ${gtf_arg} \\
        ${tx2g_arg} \\
        ${salmon_arg} \\
        ${kallisto_arg} \\
        ${stargc_arg} \\
        ${fc_arg} \\
        --strandedness ${params.strandedness} \\
        --primary-source ${params.de_count_source} \\
        --outdir .
    """
}
