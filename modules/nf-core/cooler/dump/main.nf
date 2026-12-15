// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process COOLER_DUMP {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        cool: Path,
        resolution: String?,
        cooler_dump_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bedpe: file("*.bedpe"),
    )

    script:
    def args = cooler_dump_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = resolution ? "::/resolutions/${resolution}" : ""
    """
    cooler dump \\
        ${args} \\
        -o ${prefix}.bedpe \\
        ${cool}${suffix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bedpe
    """
}
