// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PICARD_COLLECTRNASEQMETRICS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        ref_flat: Path,
        fasta: Path?,
        rrna_intervals: Path?,
        picard_collectrnaseqmetrics_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        metrics: file("*.rna_metrics"),
        pdf: file("*.pdf", optional: true),
    )

    script:
    def args = picard_collectrnaseqmetrics_args ?: ''
    def prefix = output_prefix ?: id
    def reference = fasta ? "--REFERENCE_SEQUENCE ${fasta}" : ""
    def rrna = rrna_intervals ? "--RIBOSOMAL_INTERVALS ${rrna_intervals}" : ""
    def avail_mem = 3072
    if (!task.memory) {
        log.info('[Picard CollectRnaSeqMetrics] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    picard \\
        -Xmx${avail_mem}M \\
        CollectRnaSeqMetrics \\
        ${args} \\
        ${reference} \\
        ${rrna} \\
        --REF_FLAT ${ref_flat} \\
        --INPUT ${bam} \\
        --OUTPUT ${prefix}.rna_metrics
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.rna_metrics
    """
}
