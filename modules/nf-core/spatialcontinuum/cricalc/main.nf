// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SPATIALCONTINUUM_CRICALC {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pattern: String,
        tp53: String,
        rb1: String,
        stroma: String,
        spatialcontinuum_cricalc_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: file("*.txt"),
    )

    script:
    def args = spatialcontinuum_cricalc_args ?: ''
    def prefix = output_prefix ?: id
    """
    cri-calc \\
        --pattern "${pattern}" \\
        --tp53 "${tp53}" \\
        --rb1 "${rb1}" \\
        --stroma "${stroma}" \\
        ${args} \\
        > ${prefix}_cri_report.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_cri_report.txt
    """
}
