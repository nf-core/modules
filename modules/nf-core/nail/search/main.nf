// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NAIL_SEARCH {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        query: Path,
        target: Path,
        write_align: Boolean,
        nail_search_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output: file("${prefix}.txt"),
        target_summary: file("${prefix}.tbl"),
        alignments: file("${prefix}.ali", optional: true),
    )

    script:
    def args = nail_search_args ?: ''
    prefix = output_prefix ?: id
    alignment = write_align ? "--ali-out ${prefix}.ali" : '' // no def here due to current Nextflow bug; cause: Variable `prefix` already defined in the process scope
    """
    nail search \\
        ${args} \\
        -t ${task.cpus} \\
        ${alignment} \\
        --tbl-out ${prefix}.tbl \\
        ${query} \\
        ${target} > ${prefix}.txt
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.txt
    touch ${prefix}.tbl
    ${write_align ? "touch ${prefix}.ali" : ''}
    """
}
