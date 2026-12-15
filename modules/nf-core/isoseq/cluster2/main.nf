// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ISOSEQ_CLUSTER2 {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        isoseq_cluster2_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.transcripts.bam"),
        pbi: file("*.transcripts.bam.pbi"),
        cluster_report: file("*.transcripts.cluster_report.csv"),
    )

    script:
    def args = isoseq_cluster2_args ?: ''
    def prefix = output_prefix ?: id
    """
    isoseq \\
        cluster2 \\
        -j ${task.cpus} \\
        ${args} \\
        ${bam} \\
        ${prefix}.transcripts.bam
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.transcripts.bam
    touch ${prefix}.transcripts.bam.pbi
    touch ${prefix}.transcripts.cluster_report.csv
    """
}
