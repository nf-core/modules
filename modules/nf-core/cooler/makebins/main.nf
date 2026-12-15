// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process COOLER_MAKEBINS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        chromsizes: Path,
        cool_bin: String,
        cooler_makebins_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
    )

    script:
    def args = cooler_makebins_args ?: ''
    def prefix = output_prefix ?: id
    """
    cooler makebins \\
        ${args} \\
        ${chromsizes} \\
        ${cool_bin} > ${prefix}.bed
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bed
    """
}
