// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PICARD_COLLECTWGSMETRICS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path,
        fai: Path,
        intervallist: Path?,
        picard_collectwgsmetrics_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        metrics: file("*_metrics"),
    )

    script:
    def args = picard_collectwgsmetrics_args ?: ''
    def prefix = output_prefix ?: id
    def avail_mem = 3072
    def interval = intervallist != null ? "--INTERVALS ${intervallist}" : ''
    if (!task.memory) {
        log.info('[Picard CollectWgsMetrics] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    picard \\
        -Xmx${avail_mem}M \\
        CollectWgsMetrics \\
        ${args} \\
        --INPUT ${bam} \\
        --OUTPUT ${prefix}.CollectWgsMetrics.coverage_metrics \\
        --REFERENCE_SEQUENCE ${fasta} \\
        ${interval}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.CollectWgsMetrics.coverage_metrics
    """
}
