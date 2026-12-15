// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BEDTOOLS_COMPLEMENT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        sizes: Path,
        bedtools_complement_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file('*.bed'),
    )

    script:
    def args = bedtools_complement_args ?: ''
    def prefix = output_prefix ?: id
    if ("${bed}" == "${prefix}.bed") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    bedtools \\
        complement \\
        -i ${bed} \\
        -g ${sizes} \\
        ${args} \\
        > ${prefix}.bed
    """

    stub:
    def prefix = output_prefix ?: id
    if ("${bed}" == "${prefix}.bed") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.bed
    """
}
