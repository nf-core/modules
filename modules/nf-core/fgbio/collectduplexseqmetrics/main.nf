// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FGBIO_COLLECTDUPLEXSEQMETRICS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        grouped_bam: Path,
        interval_list: Path?,
        fgbio_collectduplexseqmetrics_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        family_sizes: file("**.family_sizes.txt"),
        duplex_family_sizes: file("**.duplex_family_sizes.txt"),
        duplex_yield_metrics: file("**.duplex_yield_metrics.txt"),
        umi_counts: file("**.umi_counts.txt"),
        duplex_qc: file("**.duplex_qc.pdf"),
        duplex_umi_counts: file("**.duplex_umi_counts.txt", optional: true),
    )

    script:
    def args = fgbio_collectduplexseqmetrics_args ?: ''
    def prefix = output_prefix ?: id
    def intervals = interval_list ? "--intervals ${interval_list}" : ""
    def mem_gb = task.memory ? (1 > task.memory.toGiga() - 1 ? 1 : task.memory.toGiga() - 1) : 8

    if (!task.memory) {
        log.info('[fgbio CollectDuplexSeqMetrics] Available memory not known - defaulting to 8GB. Specify process memory requirements to change this.')
    }

    """
    fgbio \\
        -Xmx${mem_gb}g \\
        --tmp-dir=. \\
        --async-io=true \\
        --compression=1 \\
        CollectDuplexSeqMetrics \\
        --input ${grouped_bam} \\
        --output ${prefix} \\
        ${intervals} \\
        ${args}
    """

    stub:
    def args = fgbio_collectduplexseqmetrics_args ?: ''
    def prefix = output_prefix ?: id
    def touch_duplex_umi = args.contains("--duplex-umi-counts") || args.contains("-u") ? "touch ${prefix}.duplex_umi_counts.txt" : ""

    """
    touch ${prefix}.family_sizes.txt
    touch ${prefix}.duplex_family_sizes.txt
    touch ${prefix}.duplex_yield_metrics.txt
    touch ${prefix}.umi_counts.txt
    touch ${prefix}.duplex_qc.pdf
    ${touch_duplex_umi}
    """
}
