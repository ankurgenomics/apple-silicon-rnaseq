process METALKALLISTO_QUANT {
    tag "$meta.id"
    label 'process_gpu'

    publishDir "${params.outdir}/quant/metalkallisto", mode: 'copy'

    input:
    tuple val(meta), path(reads)
    path index

    output:
    tuple val(meta), path("${meta.id}"), emit: results

    script:
    def strand_flag = params.strandedness == 'forward' ? '--fr-stranded' :
                      params.strandedness == 'reverse' ? '--rf-stranded' : ''
    def single_flag = meta.single_end ? "--single -l ${params.kallisto_frag_len} -s ${params.kallisto_frag_sd}" : ''
    def read_files  = meta.single_end ? "${reads[0]}" : "${reads[0]} ${reads[1]}"
    def metallib_arg = params.metalkallisto_metallib ? "--metallib ${params.metalkallisto_metallib}" : ''
    """
    mkdir -p ${meta.id}

    if command -v metalkallisto >/dev/null 2>&1; then
        echo "[METALKALLISTO] Running Apple Metal GPU pseudoalignment on ${meta.id}..."
        METALLIB_FLAG="${metallib_arg}"
        if [ -z "\$METALLIB_FLAG" ]; then
            MK_DIR=\$(dirname "\$(command -v metalkallisto)")
            if [ -f "\$MK_DIR/kallisto.metallib" ]; then
                METALLIB_FLAG="--metallib \$MK_DIR/kallisto.metallib"
            fi
        fi
        metalkallisto quant \\
            -i ${index} \\
            -o ${meta.id} \\
            -t ${task.cpus} \\
            ${strand_flag} \\
            ${single_flag} \\
            \$METALLIB_FLAG \\
            ${params.metalkallisto_extra_args} \\
            ${read_files}
    else
        echo "[METALKALLISTO] 'metalkallisto' binary not found — falling back to native ARM64 CPU 'kallisto quant'."
        echo "[METALKALLISTO] Run 'bash scripts/build_metalkallisto_mac.sh' on Apple Silicon to enable Metal GPU pseudoalignment."
        kallisto quant \\
            -i ${index} \\
            -o ${meta.id} \\
            -t ${task.cpus} \\
            ${strand_flag} \\
            ${single_flag} \\
            ${read_files}
    fi
    """
}
