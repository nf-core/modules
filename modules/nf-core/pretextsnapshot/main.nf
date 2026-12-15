// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PRETEXTSNAPSHOT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pretext_map: Path,
        order_file: Path?,
        pretextsnapshot_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        image: files('*.{jpeg,png,bmp}'),
    )

    script:
    def args = pretextsnapshot_args ?: ''
    def prefix = output_prefix ?: "${id}_"
    def order_arg = order_file ? "--order ${order_file}" : ""
    """
    PretextSnapshot \\
        ${args} \\
        ${order_arg} \\
        --map ${pretext_map} \\
        --prefix ${prefix} \\
        --folder .
    """

    stub:
    def prefix = output_prefix ?: "${id}_"
    """
    touch ${prefix}scaffold_{1,2,3,4}.png
    """
}
