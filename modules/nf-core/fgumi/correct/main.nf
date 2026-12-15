// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FGUMI_CORRECT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        umis: List<Path>?,
        min_distance: Integer,
        keep_rejected: Boolean?,
        fgumi_correct_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("${prefix}.bam"),
        rejects: file("${prefix}.rejects.bam", optional: true),
        metrics: file("${prefix}.metrics.txt"),
    )

    script:
    // Additional known UMIs may also be supplied inline with --umis via fgumi_correct_args
    def args = fgumi_correct_args ?: ''
    prefix = output_prefix ?: "${id}_corrected"
    def umis_command = umis ? "--umi-files ${umis.join(' ')}" : ''
    def rejects_command = keep_rejected ? "--rejects ${prefix}.rejects.bam" : ''
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    fgumi \\
        correct \\
        --input ${bam} \\
        --output ${prefix}.bam \\
        --min-distance ${min_distance} \\
        --metrics ${prefix}.metrics.txt \\
        --threads ${task.cpus} \\
        ${umis_command} \\
        ${rejects_command} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: "${id}_corrected"
    def rejects_command = keep_rejected ? "touch ${prefix}.rejects.bam" : ''
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.bam
    touch ${prefix}.metrics.txt
    ${rejects_command}
    """
}
