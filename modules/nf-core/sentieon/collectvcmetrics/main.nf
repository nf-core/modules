// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SENTIEON_COLLECTVCMETRICS {
    tag id
    label 'process_medium'
    label 'sentieon'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        dbsnp: Path,
        dbsnp_tbi: Path,
        fasta: Path,
        fai: Path,
        interval: Path?,
        sentieon_collectvcmetrics_args: String?,
        sentieon_collectvcmetrics_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        metrics: file("*.variant_calling_detail_metrics"),
        summary: file("*.variant_calling_summary_metrics"),
    )

    script:
    def prefix = output_prefix ?: id
    def args = sentieon_collectvcmetrics_args ?: ''
    def args2 = sentieon_collectvcmetrics_args2 ?: ''
    def interval_cmd = interval ? "--interval ${interval}" : ""
    """
    sentieon \\
        driver \\
        -t ${task.cpus} \\
        -r ${fasta} \\
        ${interval_cmd} \\
        ${args} \\
        --algo CollectVCMetrics \\
        -v ${vcf} \\
        -d ${dbsnp} \\
        ${args2} \\
        ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.variant_calling_detail_metrics
    touch ${prefix}.variant_calling_summary_metrics
    """
}
