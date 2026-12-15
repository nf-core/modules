// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ASSEMBLYSCAN {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        assembly: Path,
        assemblyscan_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: file("*.{json,tsv}"),
    )

    script:
    def prefix = output_prefix ?: id
    def file_format = assemblyscan_args?.contains("--json") ? "json" : "tsv"
    """
    assembly-scan \\
        ${assemblyscan_args ?: ''} \\
        ${assembly} > ${prefix}.${file_format}
    """

    stub:
    def prefix = output_prefix ?: id
    def file_format = assemblyscan_args?.contains("--json") ? "json" : "tsv"
    """
    touch ${prefix}.${file_format}
    """
}
