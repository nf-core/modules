// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FGUMI_DUPLEXMETRICS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        intervals: Path?,
        fgumi_duplexmetrics_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        family_sizes: file("*.family_sizes.txt"),
        duplex_family_sizes: file("*.duplex_family_sizes.txt"),
        duplex_yield_metrics: file("*.duplex_yield_metrics.txt"),
        umi_counts: file("*.umi_counts.txt"),
        pdf: file("*.duplex_qc.pdf", optional: true),
        duplex_umi_counts: file("*.duplex_umi_counts.txt", optional: true),
    )

    script:
    def args = fgumi_duplexmetrics_args ?: ''
    def prefix = output_prefix ?: id
    def intervals_command = intervals ? "--intervals ${intervals}" : ''
    """
    fgumi \\
        duplex-metrics \\
        --input ${bam} \\
        --output ${prefix} \\
        ${intervals_command} \\
        ${args}
    """

    stub:
    def args = fgumi_duplexmetrics_args ?: ''
    def prefix = output_prefix ?: id
    def touch_duplex_umi = args.contains("--duplex-umi-counts") ? "touch ${prefix}.duplex_umi_counts.txt" : ""
    """
    touch ${prefix}.family_sizes.txt
    touch ${prefix}.duplex_family_sizes.txt
    touch ${prefix}.duplex_yield_metrics.txt
    touch ${prefix}.umi_counts.txt
    touch ${prefix}.duplex_qc.pdf
    ${touch_duplex_umi}
    """
}
