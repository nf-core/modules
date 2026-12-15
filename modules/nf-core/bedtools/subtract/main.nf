// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BEDTOOLS_SUBTRACT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        intervals1: Path,
        intervals2: Path,
        bedtools_subtract_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
    )

    script:
    def args = bedtools_subtract_args ?: ''
    def prefix = output_prefix ?: id
    if ("${intervals1}" == "${prefix}.bed" || "${intervals2}" == "${prefix}.bed") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    bedtools \\
        subtract \\
        -a ${intervals1} \\
        -b ${intervals2} \\
        ${args} \\
        > ${prefix}.bed
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bed
    """
}
