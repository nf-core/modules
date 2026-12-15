// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PBJASMINE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        pbjasmine_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
    )

    script:
    def args = pbjasmine_args ?: ''
    def prefix = output_prefix ?: "${id}_jasmine"
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    jasmine \\
        ${args} \\
        --num-threads ${task.cpus} \\
        ${bam} \\
        ${prefix}.bam

    """

    stub:
    def prefix = output_prefix ?: "${id}_jasmine"

    """
    touch ${prefix}.bam
    """
}
