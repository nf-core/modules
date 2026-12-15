// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process EIDO_CONVERT {
    tag "${samplesheet}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        samplesheet: Path,
        format: String,
        eido_convert_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        samplesheet_converted: file("${prefix}.${format}"),
    )

    script:
    def args = eido_convert_args ?: ''
    prefix = output_prefix ?: "samplesheet_converted"
    """
    eido \\
        convert \\
        -f ${format} \\
        ${samplesheet} \\
        ${args} \\
        -p samples=${prefix}.${format}
    """

    stub:
    prefix = output_prefix ?: "samplesheet_converted"
    """
    touch ${prefix}.${format}
    """
}
