// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OPENMS_IDCONFLICTRESOLVER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        consensus_file: Path,
        openms_idconflictresolver_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        resolved: file("${prefix}.${consensus_file.extension}"),
    )

    script:
    def args = openms_idconflictresolver_args ?: ''
    prefix = output_prefix ?: "${id}_resolved"
    if ("${consensus_file}" == "${prefix}.${consensus_file.extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    IDConflictResolver \\
        -in ${consensus_file} \\
        -out ${prefix}.${consensus_file.extension} \\
        -threads ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: "${id}_resolved"
    if ("${consensus_file}" == "${prefix}.${consensus_file.extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.${consensus_file.extension}
    """
}
