// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PYGENPROP_INFO {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        meda: Path,
        pygenprop_info_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        info: file("*.info"),
    )

    script:
    def args = pygenprop_info_args ?: ''
    def prefix = output_prefix ?: id
    """
    pygenprop \\
        info \\
        ${args} \\
        -i ${meda} > ${prefix}.info
    """

    stub:
    def args = pygenprop_info_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.info
    """
}
