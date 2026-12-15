// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GNU_SORT {
    tag id
    label "process_low"

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        suffix: String,
        gnu_sort_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sorted: file(output_file),
    )

    script:
    def args = gnu_sort_args ?: ''
    def prefix = output_prefix ?: id
    output_file = "${prefix}.${suffix}"
    if ("${input}" == output_file) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    sort ${args} ${input} > ${output_file}
    """

    stub:
    def prefix = output_prefix ?: id
    output_file = "${prefix}.${suffix}"
    if ("${input}" == output_file) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${output_file}
    """
}
