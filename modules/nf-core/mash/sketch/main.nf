// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MASH_SKETCH {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        mash_sketch_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        mash: file("*.msh"),
        stats: file("*.mash_stats"),
    )

    script:
    def args = mash_sketch_args ?: ''
    def prefix = output_prefix ?: id
    """
    mash \\
        sketch \\
        ${args} \\
        ${reads.join(' ')} \\
        -p ${task.cpus} \\
        -o ${prefix} \\
        2>| >(tee ${prefix}.mash_stats >&2)
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.msh
    touch ${prefix}.mash_stats
    """
}
