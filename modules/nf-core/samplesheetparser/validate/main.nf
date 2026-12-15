// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMPLESHEETPARSER_VALIDATE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        samplesheet: Path,
        schema: Path?,
        samplesheetparser_validate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("*.validation.json"),
    )

    script:
    def args = samplesheetparser_validate_args ?: ''
    def prefix = output_prefix ?: id
    def schema_arg = schema ? "--schema ${schema}" : ''
    """
    samplesheet validate \\
        ${args} \\
        ${schema_arg} \\
        ${samplesheet} > ${prefix}.validation.json
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.validation.json
    """
}
