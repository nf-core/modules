// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BEDTOOLS_MULTIINTER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        beds: List<Path>,
        chrom_sizes: Path?,
        bedtools_multiinter_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs beds, 'inputs/*'

    output:
    record(
        id: id,
        bed: file("*.bed"),
    )

    script:
    def args = bedtools_multiinter_args ?: ''
    def prefix = output_prefix ?: id
    def sizes_cmd = chrom_sizes ? "-g ${chrom_sizes}" : ''

    """
    bedtools \\
        multiinter \\
        ${args} \\
        ${sizes_cmd} \\
        -i ${beds.join(' ')} \\
        > ${prefix}.bed
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bed
    """
}
