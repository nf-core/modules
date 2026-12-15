// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FGUMI_SORT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fgumi_sort_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
        index: file("*.{csi,bai}", optional: true),
    )

    script:
    def args = fgumi_sort_args ?: ''
    def prefix = output_prefix ?: "${id}_sorted"

    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    fgumi sort \\
        --input ${bam} \\
        --output ${prefix}.bam \\
        --threads ${task.cpus} \\
        ${args}
    """

    stub:
    def args = fgumi_sort_args ?: ''
    def prefix = output_prefix ?: "${id}_sorted"
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    def index = args.contains('--write-index') ? "touch ${prefix}.bam.bai" : ''
    """
    touch ${prefix}.bam
    ${index}
    """
}
