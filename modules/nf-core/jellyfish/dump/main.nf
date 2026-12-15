// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process JELLYFISH_DUMP {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        jf: Path,
        jellyfish_dump_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output: file("${prefix}.${extension}"),
    )

    script:
    def args = jellyfish_dump_args ?: ''
    prefix = output_prefix ?: id
    extension = args.contains("-c") ? "txt" : "fa"
    """
    jellyfish \\
        dump \\
        ${args} \\
        ${jf} > ${prefix}.${extension}
    """

    stub:
    def args = jellyfish_dump_args ?: ''
    prefix = output_prefix ?: id
    extension = args.contains("-c") ? "txt" : "fa"
    """
    touch ${prefix}.${extension}
    """
}
