// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FOLDDISCO_INDEX {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        structures: List<Path>,
        folddisco_index_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs structures, 'structures/*'

    output:
    record(
        id: id,
        index: file(prefix, type: 'dir'),
    )

    script:
    def args = folddisco_index_args ?: ''
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}

    folddisco \\
        index \\
        --pdbs structures \\
        --index ${prefix}/${prefix} \\
        --threads ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    touch ${prefix}/${prefix}
    touch ${prefix}/${prefix}.offset
    touch ${prefix}/${prefix}.lookup
    touch ${prefix}/${prefix}.type
    """
}
