// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PICARD_COLLECTINSERTSIZEMETRICS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        picard_collectinsertsizemetrics_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        metrics: file("*.txt"),
        histogram: file("*.pdf"),
    )

    script:
    def args = picard_collectinsertsizemetrics_args ?: ''
    def prefix = output_prefix ?: id

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[Picard CollectInsertSizeMetrics] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    picard \\
        -Xmx${avail_mem}M \\
        CollectInsertSizeMetrics \\
        --INPUT ${bam} \\
        --OUTPUT ${prefix}.txt \\
        --Histogram_FILE ${prefix}.pdf \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    if (!task.memory) {
        log.info('[Picard CollectInsertSizeMetrics] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    """
    touch ${prefix}.pdf
    touch ${prefix}.txt
    """
}
