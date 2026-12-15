// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process INFLAMMATORYONCOPHYSICS_CALC {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        stage: String,
        grade: String,
        nlr: String,
        crp: String,
        alb: String,
        inflammatoryoncophysics_calc_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: file("*.txt"),
    )

    script:
    def args = inflammatoryoncophysics_calc_args ?: ''
    def prefix = output_prefix ?: id
    """
    oncophysics-calc \\
        --stage ${stage} \\
        --grade ${grade} \\
        --nlr ${nlr} \\
        --crp ${crp} \\
        --alb ${alb} \\
        ${args} \\
        > ${prefix}_htbi_report.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_htbi_report.txt
    """
}
