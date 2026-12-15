// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BEDTOOLS_SORT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        intervals: Path,
        genome_file: Path?,
        suffix: String?,
        bedtools_sort_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sorted: file("*.${extension}"),
    )

    script:
    def args = bedtools_sort_args ?: ''
    def prefix = output_prefix ?: id
    def genome_cmd = genome_file ? "-g ${genome_file}" : ""
    extension = suffix ?: intervals.extension
    if ("${intervals}" == "${prefix}.${extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    bedtools \\
        sort \\
        -i ${intervals} \\
        ${genome_cmd} \\
        ${args} \\
        > ${prefix}.${extension}
    """

    stub:
    def prefix = output_prefix ?: id
    extension = suffix ?: intervals.extension
    """
    touch ${prefix}.${extension}
    """
}
