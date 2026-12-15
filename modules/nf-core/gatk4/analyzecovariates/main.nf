// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_ANALYZECOVARIATES {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        before_table: Path,
        after_table: Path,
        additional_table: Path?,
        gatk4_analyzecovariates_args: String?
    )

    output:
    record(
        id: id,
        plots: file("*.pdf"),
        data: file("*.csv"),
    )

    script:
    def args = gatk4_analyzecovariates_args ?: ''
    def third_table = additional_table ? "-bqsr ${additional_table}" : ""

    """
    gatk AnalyzeCovariates \\
        -before ${before_table} \\
        -after ${after_table} \\
        ${third_table} \\
        -csv ${id}.csv \\
        -plots ${id}.pdf \\
        ${args}
    """

    stub:
    def args = gatk4_analyzecovariates_args ?: ''

    """
    echo ${args}

    touch ${id}.csv
    touch ${id}.pdf
    """
}
