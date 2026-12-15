// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ISOSEQ_REFINE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        primers: Path,
        isoseq_refine_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
        pbi: file("*.bam.pbi"),
        consensusreadset: file("*.consensusreadset.xml"),
        summary: file("*.filter_summary.report.json"),
        report: file("*.report.csv"),
    )

    script:
    def args = isoseq_refine_args ?: ''
    def prefix = output_prefix ?: id
    """
    isoseq \\
        refine \\
        -j ${task.cpus} \\
        ${args} \\
        ${bam} \\
        ${primers} \\
        ${prefix}.bam
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    touch ${prefix}.bam.pbi
    touch ${prefix}.consensusreadset.xml
    touch ${prefix}.filter_summary.report.json
    touch ${prefix}.report.csv
    """
}
