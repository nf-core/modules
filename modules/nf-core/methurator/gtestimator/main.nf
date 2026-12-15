// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process METHURATOR_GTESTIMATOR {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path,
        fai: Path,
        methurator_gtestimator_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        summary_report: file("${prefix}.yml"),
    )

    script:
    def args = methurator_gtestimator_args ?: ''
    prefix = output_prefix ?: id
    """
    methurator gt-estimator \\
        ${bam} \\
        --fasta ${fasta} \\
        -@ ${task.cpus} \\
        --outdir . \\
        ${args}

    mv methurator_summary.yml ${prefix}.yml
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.yml

    """
}
