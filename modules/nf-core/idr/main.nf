// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process IDR {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        peaks: List<Path>,
        peak_type: String,
        idr_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        idr: file("*idrValues.txt"),
        log: file("*log.txt"),
        png: file("*.png")
    )

    script:
    def args = idr_args ?: ''
    if (peaks.size() < 2) {
        log.error("[ERROR] idr needs at least two replicates only one provided.")
    }
    def peak_types = ['narrowPeak', 'broadPeak', 'bed']
    if (!peak_types.contains(peak_type)) {
        log.error("[ERROR] Invalid option: '${peak_type}'. Valid options for 'peak_type': ${peak_types.join(', ')}.")
    }
    prefix = output_prefix ?: id
    """
    idr \\
        --samples ${peaks.join(' ')} \\
        --input-file-type ${peak_type} \\
        --output-file ${prefix}.idrValues.txt \\
        --log-output-file ${prefix}.log.txt \\
        --plot \\
        ${args}
    """

    stub:
    if (peaks.size() < 2) {
        log.error("[ERROR] idr needs at least two replicates only one provided.")
    }
    def peak_types = ['narrowPeak', 'broadPeak', 'bed']
    if (!peak_types.contains(peak_type)) {
        log.error("[ERROR] Invalid option: '${peak_type}'. Valid options for 'peak_type': ${peak_types.join(', ')}.")
    }
    prefix = output_prefix ?: id
    """
    touch ${prefix}.idrValues.txt
    touch ${prefix}.log.txt
    touch ${prefix}.png
    """
}
