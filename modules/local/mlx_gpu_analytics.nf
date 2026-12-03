process MLX_GPU_ANALYTICS {
    tag "apple_gpu_analytics"
    label 'process_gpu'

    publishDir "${params.outdir}/gpu_analytics", mode: 'copy'

    input:
    path counts_csv
    path tpm_csv
    path samplesheet
    path de_results

    output:
    path "gpu_report", emit: report_dir

    script:
    def gpu_flag    = params.gpu_enabled ? "--gpu-enabled" : "--no-gpu"
    def limit_arg   = params.gpu_memory_limit_gb ? "--gpu-memory-limit-gb ${params.gpu_memory_limit_gb}" : ""
    def de_arg      = de_results.name != 'NO_DE' ? "--de-dir ${de_results}" : ""
    """
    ${params.gpu_python_bin} ${projectDir}/bin/gpu_rnaseq_analytics.py \\
        --counts ${counts_csv} \\
        --tpm ${tpm_csv} \\
        --samplesheet ${samplesheet} \\
        ${de_arg} \\
        ${gpu_flag} \\
        --gpu-backend ${params.gpu_backend} \\
        --gpu-memory-fraction ${params.gpu_memory_fraction} \\
        ${limit_arg} \\
        --n-pcs ${params.gpu_n_pcs} \\
        --top-var-genes ${params.gpu_top_var_genes} \\
        --outdir gpu_report
    """
}
