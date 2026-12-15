// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GFAFFIX {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gfa: Path,
        gfaffix_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gfa: file("*.gfa"),
        affixes: file("*.txt"),
    )

    script:
    def args = gfaffix_args ?: ''
    def prefix = output_prefix ?: id
    """
    gfaffix \\
        ${args} \\
        ${gfa} \\
        -o ${prefix}.gfaffix.gfa \\
        -a ${prefix}.affixes.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.gfaffix.gfa
    touch ${prefix}.affixes.txt
    """
}
