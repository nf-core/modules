// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CRAMINO {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        cramino_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        stats: file("*.txt"),
        arrow: file("*.arrow", optional: true),
    )

    script:
    def args = cramino_args ?: ''
    def prefix = output_prefix ?: id

    """
    cramino \\
        ${args} \\
        --threads ${task.cpus} \\
        ${bam} > ${prefix}.txt
    """

    stub:
    def args = cramino_args ?: ''
    def prefix = output_prefix ?: id
    def arrow_file = args.contains('--arrow') ? "touch ${args.replaceFirst(/^.*?--arrow/, '').trim().replaceFirst(/ .*$/, '')}" : ""

    """
    ${arrow_file}
    touch ${prefix}.txt
    """
}
