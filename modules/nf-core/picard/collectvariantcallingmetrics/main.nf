// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PICARD_COLLECTVARIANTCALLINGMETRICS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        index: Path,
        intervals_file: Path?,
        fasta: Path?,
        dict: Path,
        dbsnp: Path,
        dbsnp_index: Path,
        picard_collectvariantcallingmetrics_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        detail_metrics: file("*.variant_calling_detail_metrics"),
        summary_metrics: file("*.variant_calling_summary_metrics"),
    )

    script:
    def args = picard_collectvariantcallingmetrics_args ?: ''
    def prefix = output_prefix ?: id
    def reference = fasta ? "--REFERENCE_SEQUENCE ${fasta}" : ""
    def intervals = intervals_file ? "--TARGET_INTERVALS ${intervals_file}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[Picard CollectVariantCallingMetrics] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    picard \\
        -Xmx${avail_mem}M \\
        CollectVariantCallingMetrics \\
        ${args} \\
        --THREAD_COUNT ${task.cpus} \\
        --INPUT ${vcf} \\
        --OUTPUT ${prefix} \\
        --DBSNP ${dbsnp} \\
        ${reference} \\
        --TMP_DIR . \\
        ${intervals} \\
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.variant_calling_detail_metrics
    touch ${prefix}.variant_calling_summary_metrics
    """
}
