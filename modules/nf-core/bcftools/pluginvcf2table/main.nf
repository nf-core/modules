// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BCFTOOLS_PLUGINVCF2TABLE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        regions: Path?,
        targets: Path?,
        samples: Path?,
        bcftools_pluginvcf2table_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.txt"),
    )

    script:
    def args = bcftools_pluginvcf2table_args ?: ''
    def prefix = output_prefix ?: id
    def regions_file = regions ? "--regions-file ${regions}" : ''
    def targets_file = targets ? "--targets-file ${targets}" : ''
    def samples_file = samples ? "--samples-file ${samples}" : ''
    """
    bcftools \\
        +vcf2table \\
        ${args} \\
        ${regions_file} \\
        ${targets_file} \\
        ${samples_file} \\
        ${vcf} \\
        > ${prefix}.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.txt
    """
}
