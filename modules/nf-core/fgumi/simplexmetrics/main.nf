// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FGUMI_SIMPLEXMETRICS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        intervals: Path?,
        fgumi_simplexmetrics_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        family_sizes: file("*.family_sizes.txt"),
        simplex_yield_metrics: file("*.simplex_yield_metrics.txt"),
        umi_counts: file("*.umi_counts.txt"),
        pdf: file("*.simplex_qc.pdf", optional: true),
    )

    script:
    def args = fgumi_simplexmetrics_args ?: ''
    def prefix = output_prefix ?: id
    def intervals_command = intervals ? "--intervals ${intervals}" : ''
    """
    fgumi \\
        simplex-metrics \\
        --input ${bam} \\
        --output ${prefix} \\
        ${intervals_command} \\
        ${args}
    """

    stub:
    def args = fgumi_simplexmetrics_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}
    touch ${prefix}.family_sizes.txt
    touch ${prefix}.simplex_yield_metrics.txt
    touch ${prefix}.umi_counts.txt
    touch ${prefix}.simplex_qc.pdf
    """
}
