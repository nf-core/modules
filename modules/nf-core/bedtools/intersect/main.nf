// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BEDTOOLS_INTERSECT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        intervals1: Path,
        intervals2: Path,
        chrom_sizes: Path?,
        suffix: String?,
        bedtools_intersect_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        intersect: file("*.${extension}"),
    )

    script:
    def args = bedtools_intersect_args ?: ''
    def prefix = output_prefix ?: id
    extension = suffix ?: intervals1.extension
    def sizes = chrom_sizes ? "-g ${chrom_sizes}" : ''
    if ("${intervals1}" == "${prefix}.${extension}" || "${intervals2}" == "${prefix}.${extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    bedtools \\
        intersect \\
        -a ${intervals1} \\
        -b ${intervals2} \\
        ${args} \\
        ${sizes} \\
        > ${prefix}.${extension}
    """

    stub:
    def prefix = output_prefix ?: id
    extension = suffix ?: "bed"
    if ("${intervals1}" == "${prefix}.${extension}" || "${intervals2}" == "${prefix}.${extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.${extension}
    """
}
