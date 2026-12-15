// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BEDTOOLS_UNIONBEDG {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bedgraph: List<Path>,
        chrom_sizes: Path?,
        bedtools_unionbedg_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
    )

    script:
    def args = bedtools_unionbedg_args ?: ''
    def prefix = output_prefix ?: id
    def sizes = chrom_sizes ? "-g ${chrom_sizes}" : ''
    bedgraph.each { bed ->
        if ("${bed}" == "${prefix}.bed") {
            error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
        }
    }
    """
    bedtools \\
        unionbedg \\
        -i ${bedgraph.join(' ')} \\
        ${sizes} \\
        ${args} \\
        > ${prefix}.bed
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bed
    """
}
