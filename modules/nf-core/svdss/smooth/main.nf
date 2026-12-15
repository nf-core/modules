// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SVDSS_SMOOTH {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path,
        svdss_smooth_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("${prefix}.bam"),
        bai: file("${prefix}.bam.bai"),
    )

    script:
    def args = svdss_smooth_args ?: ''
    prefix = output_prefix ?: "${id}.smoothed"
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    SVDSS smooth \\
        --threads ${task.cpus} \\
        --reference ${fasta} \\
        --bam ${bam} \\
        ${args} \\
        > ${prefix}.bam

    samtools index \\
        -@ ${task.cpus} \\
        ${prefix}.bam
    """

    stub:
    def args = svdss_smooth_args ?: ''
    prefix = output_prefix ?: "${id}.smoothed"
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    echo ${args}

    touch ${prefix}.bam
    touch ${prefix}.bam.bai
    """
}
