// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PICARD_MARKDUPLICATES {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        fasta: Path?,
        fai: Path?,
        picard_markduplicates_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam", optional: true),
        bai: file("*.bai", optional: true),
        cram: file("*.cram", optional: true),
        metrics: file("*.metrics.txt"),
    )

    script:
    def args = picard_markduplicates_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = reads.extension
    def reference = fasta ? "--REFERENCE_SEQUENCE ${fasta}" : ""
    def avail_mem = 3072
    if (!task.memory) {
        log.info('[Picard MarkDuplicates] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }

    if ("${reads}" == "${prefix}.${suffix}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    picard \\
        -Xmx${avail_mem}M \\
        MarkDuplicates \\
        ${args} \\
        --INPUT ${reads} \\
        --OUTPUT ${prefix}.${suffix} \\
        ${reference} \\
        --METRICS_FILE ${prefix}.metrics.txt
    """

    stub:
    def prefix = output_prefix ?: id
    def suffix = reads.extension
    if ("${reads}" == "${prefix}.${suffix}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.${suffix}
    touch ${prefix}.${suffix}.bai
    touch ${prefix}.metrics.txt
    """
}
