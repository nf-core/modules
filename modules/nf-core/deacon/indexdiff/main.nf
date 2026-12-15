// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEACON_INDEXDIFF {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        index: Path,
        genome: Path,
        deacon_indexdiff_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        index: file("${prefix}.idx"),
    )

    script:
    def args = deacon_indexdiff_args ?: ''
    prefix = output_prefix ?: "${id}.diff"
    """
    deacon \\
        index \\
        diff \\
        --threads ${task.cpus} \\
        ${args} \\
        ${index} \\
        ${genome} \\
        > ${prefix}.idx
    """

    stub:
    prefix = output_prefix ?: "${id}.diff"
    """
    touch ${prefix}.idx
    """
}
