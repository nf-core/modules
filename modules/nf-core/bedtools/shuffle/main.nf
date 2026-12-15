// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BEDTOOLS_SHUFFLE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        intervals: Path,
        chrom_sizes: Path,
        exclude_file: Path?,
        include_file: Path?,
        bedtools_shuffle_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
    )

    script:
    def args = bedtools_shuffle_args ?: ''
    def prefix = output_prefix ?: id
    def exclude_arg = exclude_file ? "-excl ${exclude_file}" : ''
    def include_arg = include_file ? "-incl ${include_file}" : ''
    if ("${intervals}" == "${prefix}.bed") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    bedtools \\
        shuffle \\
        ${args} \\
        -i ${intervals} \\
        -g ${chrom_sizes} \\
        ${exclude_arg} \\
        ${include_arg} \\
        > ${prefix}.bed
    """

    stub:
    def prefix = output_prefix ?: id
    if ("${intervals}" == "${prefix}.bed") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.bed
    """
}
