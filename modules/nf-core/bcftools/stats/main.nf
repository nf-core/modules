// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BCFTOOLS_STATS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path?,
        regions: Path?,
        targets: Path?,
        samples: Path?,
        exons: Path?,
        fasta: Path?,
        bcftools_stats_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        stats: file("*stats.txt"),
    )

    script:
    def args = bcftools_stats_args ?: ''
    def prefix = output_prefix ?: id
    def regions_file = regions ? "--regions-file ${regions}" : ""
    def targets_file = targets ? "--targets-file ${targets}" : ""
    def samples_file = samples ? "--samples-file ${samples}" : ""
    def reference_fasta = fasta ? "--fasta-ref ${fasta}" : ""
    def exons_file = exons ? "--exons ${exons}" : ""
    """
    bcftools stats \\
        ${args} \\
        ${regions_file} \\
        ${targets_file} \\
        ${samples_file} \\
        ${reference_fasta} \\
        ${exons_file} \\
        ${vcf} > ${prefix}.bcftools_stats.txt
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.bcftools_stats.txt
    """
}
