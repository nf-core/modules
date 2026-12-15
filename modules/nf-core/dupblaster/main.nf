// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DUPBLASTER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        dupblaster_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("${prefix}.bam"),
        metrics: file("*.duplicate-metrics.tsv"),
        sequencing_units: file("*.sequencing-units.tsv", optional: true),
        sampled: file("*.duplication-sampled.tsv"),
        spectrum: file("*.duplication-spectrum.tsv", optional: true),
        pdf: file("*.pdf", optional: true),
    )

    script:
    def args = dupblaster_args ?: ''
    prefix = output_prefix ?: id
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    dupblaster \\
        --input ${bam} \\
        --output ${prefix}.bam \\
        --metrics-prefix ${prefix} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.bam
    touch ${prefix}.duplicate-metrics.tsv
    touch ${prefix}.sequencing-units.tsv
    touch ${prefix}.duplication-sampled.tsv
    touch ${prefix}.duplication-sampled.pdf
    """
}
