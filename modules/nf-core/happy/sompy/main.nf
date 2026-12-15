// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HAPPY_SOMPY {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        query_vcf: Path,
        truth_vcf: Path,
        regions_bed: Path?,
        targets_bed: Path?,
        fasta: Path,
        fasta_fai: Path,
        false_positives_bed: Path?,
        ambiguous_beds: Path?,
        bams: Path?,
        happy_sompy_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        features: file('*.features.csv', optional: true),
        metrics: file('*.metrics.json'),
        stats: file('*.stats.csv'),
    )

    script:
    def args = happy_sompy_args ?: ''
    def prefix = output_prefix ?: id
    def regions = regions_bed ? "-R ${regions_bed}" : ""
    def targets = targets_bed ? "-T ${targets_bed}" : ""
    def false_positives = false_positives_bed ? "--false-positives ${false_positives_bed}" : ""
    def ambiguous = ambiguous_beds ? "--ambiguous ${ambiguous_beds}" : ""
    def bams_opt = bams ? "--bam ${bams}" : ""
    """
    som.py \\
        ${truth_vcf} \\
        ${query_vcf} \\
        ${args} \\
        --reference ${fasta} \\
        ${regions} \\
        ${targets} \\
        ${false_positives} \\
        ${ambiguous} \\
        ${bams_opt} \\
        -o ${prefix}

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.features.csv
    touch ${prefix}.metrics.json
    touch ${prefix}.stats.csv

    """
}
