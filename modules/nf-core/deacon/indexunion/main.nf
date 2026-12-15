// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEACON_INDEXUNION {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        indices: Set<Path>,
        deacon_indexunion_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        index: file("${prefix}.idx"),
    )

    script:
    prefix = output_prefix ?: "${id}.union"

    """
    deacon \\
        index \\
        union \\
        ${deacon_indexunion_args ?: ''} \\
        ${indices.join(' ')} \\
        > ${prefix}.idx
    """

    stub:
    prefix = output_prefix ?: "${id}.union"
    """
    touch ${prefix}.idx
    """
}
