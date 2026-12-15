// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FGUMI_COPYUMI {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fgumi_copyumi_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
        metrics: file("*.metrics.txt"),
    )

    script:
    def args = fgumi_copyumi_args ?: ''
    def prefix = output_prefix ?: "${id}_copyumi"
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    fgumi \\
        copy-umi \\
        --input ${bam} \\
        --output ${prefix}.bam \\
        --metrics ${prefix}.metrics.txt \\
        --threads ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: "${id}_copyumi"
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.bam
    touch ${prefix}.metrics.txt
    """
}
