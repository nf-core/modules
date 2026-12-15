// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEACR_CALLPEAK {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bedgraph: Path,
        ctrlbedgraph: Path?,
        threshold: String,
        seacr_callpeak_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
    )

    script:
    def args = seacr_callpeak_args ?: ''
    def prefix = output_prefix ?: id
    def function_switch = ctrlbedgraph ? "${ctrlbedgraph}" : threshold
    """
    SEACR_1.3.sh \\
        ${bedgraph} \\
        ${function_switch} \\
        ${args} \\
        ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.bed
    """
}
