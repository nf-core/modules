// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MASH_SCREEN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        query: List<Path>,
        sequences_sketch: Path,
        mash_screen_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        screen: file("*.screen"),
    )

    script:
    def args = mash_screen_args ?: ''
    def prefix = output_prefix ?: id
    """
    mash \\
        screen \\
        ${args} \\
        -p ${task.cpus} \\
        ${sequences_sketch} \\
        ${query.join(' ')} \\
        > ${prefix}.screen
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.screen
    """
}
