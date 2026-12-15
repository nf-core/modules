// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FIBERTOOLSRS_PREDICTM6A {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fibertoolsrs_predictm6a_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
    )

    script:
    def args = fibertoolsrs_predictm6a_args ?: ''
    def prefix = output_prefix ?: "${id}_m6a"
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    ft \\
        predict-m6a \\
        ${args} \\
        --threads ${task.cpus} \\
        ${bam} \\
        ${prefix}.bam
    """

    stub:
    def prefix = output_prefix ?: "${id}_m6a"

    """
    touch ${prefix}.bam
    """
}
