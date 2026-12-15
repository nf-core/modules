// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MASH_DIST {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        query: Path,
        reference: Path,
        mash_dist_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        dist: file("*.txt"),
    )

    script:
    def args = mash_dist_args ?: ''
    def prefix = output_prefix ?: id
    """
    mash \\
        dist \\
        -p ${task.cpus} \\
        ${args} \\
        ${reference} \\
        ${query} > ${prefix}.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.txt
    """
}
