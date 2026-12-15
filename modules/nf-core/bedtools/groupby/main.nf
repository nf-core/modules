// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BEDTOOLS_GROUPBY {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        summary_col: String?,
        bedtools_groupby_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file('*.bed'),
    )

    script:
    def args = bedtools_groupby_args ?: ''
    def prefix = output_prefix ?: "${id}.grouped"
    def summary_col_arg = summary_col ? "-c ${summary_col}" : "-c 5"
    if ("${bed}" == "${prefix}.bed") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    bedtools \\
        groupby \\
        -i ${bed} \\
        ${summary_col_arg} \\
        ${args} \\
        > ${prefix}.bed
    """

    stub:
    def prefix = output_prefix ?: "${id}.grouped"
    if ("${bed}" == "${prefix}.bed") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.bed
    """
}
