// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_REHEADER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        samtools_reheader_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
    )

    script:
    def args = samtools_reheader_args ?: ''
    def prefix = output_prefix ?: id

    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    samtools \\
        reheader \\
        ${args} \\
        ${bam} \\
        > ${prefix}.bam
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    """
}
