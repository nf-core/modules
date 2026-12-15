// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FGUMI_CLIP {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fasta: Path,
        fgumi_clip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
        metrics: file("*.metrics.txt", optional: true),
    )

    script:
    def args = fgumi_clip_args ?: ''
    def prefix = output_prefix ?: "${id}_clipped"
    // fgumi clip cannot combine --metrics with --threads, so only request threads when metrics are not
    def threads = args.contains('--metrics') ? '' : "--threads ${task.cpus}"
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    fgumi \\
        clip \\
        --input ${bam} \\
        --output ${prefix}.bam \\
        --reference ${fasta} \\
        ${threads} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: "${id}_clipped"
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.bam
    """
}
