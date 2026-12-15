// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PICARD_COLLECTALIGNMENTSUMMARYMETRICS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fasta: Path?,
        picard_collectalignmentsummarymetrics_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        metrics: file("*.txt"),
    )

    script:
    def args = picard_collectalignmentsummarymetrics_args ?: ''
    def prefix = output_prefix ?: id
    def reference = fasta ? "--REFERENCE_SEQUENCE ${fasta}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[Picard CollectAlignmentSummaryMetrics] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    picard \\
        -Xmx${avail_mem}M \\
        CollectAlignmentSummaryMetrics \\
        --INPUT ${bam} \\
        --OUTPUT ${prefix}.txt \\
        ${reference} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    def avail_mem = 3072
    if (!task.memory) {
        log.info('[Picard CollectAlignmentSummaryMetrics] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    touch ${prefix}.txt
    """
}
