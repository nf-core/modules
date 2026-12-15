// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FAIRBIOHEADERS_VALIDATE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        metadata: Path,
        fairbioheaders_validate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: file("${prefix}.validate.txt"),
    )

    script:
    def args = fairbioheaders_validate_args ?: ''
    prefix = output_prefix ?: id
    // A group, not a pipe, so that invalid metadata fails the task.
    """
    {
        printf 'file: %s\\n' ${metadata}
        bioheaders \\
            validate \\
            ${args} \\
            ${metadata}
    } > "${prefix}.validate.txt"
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch "${prefix}.validate.txt"
    """
}
