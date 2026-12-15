// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FGUMI_SIMPLEX {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        grouped_bam: Path,
        min_reads: Integer,
        keep_rejected: Boolean,
        fgumi_simplex_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("${prefix}.bam"),
        rejects: file("${prefix}.rejects.bam", optional: true),
        stats: file("${prefix}.stats.txt"),
    )

    script:
    def args = fgumi_simplex_args ?: ''
    prefix = output_prefix ?: "${id}_simplex_unmapped"
    def rejects_command = keep_rejected ? "--rejects ${prefix}.rejects.bam" : ''

    if ("${grouped_bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    fgumi simplex \\
        --input ${grouped_bam} \\
        --output ${prefix}.bam \\
        --min-reads ${min_reads} \\
        --threads ${task.cpus} \\
        --stats ${prefix}.stats.txt \\
        ${rejects_command} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: "${id}_simplex_unmapped"
    if ("${grouped_bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.bam
    touch ${prefix}.rejects.bam
    touch ${prefix}.stats.txt
    """
}
