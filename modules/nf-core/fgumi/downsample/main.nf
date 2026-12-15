// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FGUMI_DOWNSAMPLE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fraction: String,
        keep_rejected: Boolean,
        fgumi_downsample_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("${prefix}.bam"),
        rejects: file("${prefix}.rejects.bam", optional: true),
        histogram_kept: file("${prefix}.histogram_kept.txt"),
        histogram_rejected: file("${prefix}.histogram_rejected.txt"),
    )

    script:
    def args = fgumi_downsample_args ?: ''
    prefix = output_prefix ?: "${id}_downsampled"
    def rejects_command = keep_rejected ? "--rejects ${prefix}.rejects.bam" : ''
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    fgumi \\
        downsample \\
        --input ${bam} \\
        --output ${prefix}.bam \\
        --fraction ${fraction} \\
        --histogram-kept ${prefix}.histogram_kept.txt \\
        --histogram-rejected ${prefix}.histogram_rejected.txt \\
        ${rejects_command} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: "${id}_downsampled"
    def rejects_command = keep_rejected ? "touch ${prefix}.rejects.bam" : ''
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.bam
    touch ${prefix}.histogram_kept.txt
    touch ${prefix}.histogram_rejected.txt
    ${rejects_command}
    """
}
