// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FAIRBIOHEADERS_VERIFY {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sequence: Path,
        fairbioheaders_verify_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: file("${prefix}.verify.txt"),
    )

    script:
    def args = fairbioheaders_verify_args ?: ''
    prefix = output_prefix ?: id
    // A group, not a pipe, so that a failed check fails the task.
    """
    {
        printf 'file: %s\\n' ${sequence}
        bioheaders \\
            verify \\
            ${args} \\
            ${sequence}
    } > "${prefix}.verify.txt"
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch "${prefix}.verify.txt"
    """
}
