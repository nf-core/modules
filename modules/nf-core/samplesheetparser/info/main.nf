// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMPLESHEETPARSER_INFO {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        samplesheet: Path,
        samplesheetparser_info_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("*.info.json"),
    )

    script:
    def args = samplesheetparser_info_args ?: ''
    def prefix = output_prefix ?: id
    """
    samplesheet info \\
        ${args} \\
        ${samplesheet} > ${prefix}.info.json
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.info.json
    """
}
