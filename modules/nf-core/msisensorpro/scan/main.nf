// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MSISENSORPRO_SCAN {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        msisensorpro_scan_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        list: file("*.list"),
    )

    script:
    def args = msisensorpro_scan_args ?: ''
    def prefix = output_prefix ?: id
    """
    msisensor-pro \\
        scan \\
        -d ${fasta} \\
        -o ${prefix}.msisensor_scan.list \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.msisensor_scan.list
    """
}
