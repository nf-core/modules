// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MAKO {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        mako_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("${prefix}.bam"),
        bai: file("${prefix}.bam.bai", optional: true),
    )

    script:
    def args = mako_args ?: ''
    prefix = output_prefix ?: id
    if ("${prefix}.bam" == "${bam}") {
        error('Input and output names are the same, use "output_prefix" to disambiguate!')
    }
    """
    mako \\
        --input ${bam} \\
        --output ${prefix}.bam \\
        --threads ${task.cpus} \\
        ${args}
    """

    stub:
    def args = mako_args ?: ''
    prefix = output_prefix ?: id
    def create_index = args.contains('--write-index') ? "touch ${prefix}.bam.bai" : ''
    """
    touch ${prefix}.bam
    ${create_index}
    """
}
