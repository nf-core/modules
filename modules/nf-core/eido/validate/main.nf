// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process EIDO_VALIDATE {
    tag "${samplesheet}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        samplesheet: Path,
        schema: Path,
        eido_validate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        log: file("*.log"),
    )

    script:
    def args = eido_validate_args ?: ''
    def prefix = output_prefix ?: "validation"
    """
    eido validate ${args} ${samplesheet} -s ${schema} -e > ${prefix}.log
    """

    stub:
    def prefix = output_prefix ?: "validation"

    """
    touch ${prefix}.log
    """
}
