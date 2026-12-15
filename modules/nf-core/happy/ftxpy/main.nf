// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HAPPY_FTXPY {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        regions_bed: Path?,
        targets_bed: Path?,
        bam: Path?,
        fasta: Path,
        fasta_fai: Path,
        happy_ftxpy_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        features: file("*.csv"),
    )

    script:
    def args = happy_ftxpy_args ?: ''
    def prefix = output_prefix ?: id
    def regions = regions_bed ? "-R ${regions_bed}" : ""
    def targets = targets_bed ? "-T ${targets_bed}" : ""
    def bams = bam ? "--bam ${bam}" : ""

    """
    ftx.py \\
        -o ${prefix} \\
        ${regions} \\
        ${targets} \\
        ${bams} \\
        --reference ${fasta} \\
        ${args} \\
        ${vcf}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.csv
    """
}
