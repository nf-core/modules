// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process COOLTOOLS_INSULATION {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        cool: Path,
        cooltools_insulation_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*tsv"),
        bigwig: file("*.bw", optional: true),
    )

    script:
    def args = cooltools_insulation_args ?: ''
    def prefix = output_prefix ?: id
    """
    cooltools insulation \\
        -p ${task.cpus} \\
        -o ${prefix}_insulation.tsv \\
        ${cool} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_insulation.tsv
    """
}
