// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FASTANI {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        query: Path?,
        reference: Path?,
        ql: Path?,
        rl: Path?,
        fastani_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        ani: file("*.txt"),
        visual: file("*.visual", optional: true),
        matrix: file("*.matrix", optional: true),
    )

    script:
    def prefix = output_prefix ?: (id ?: 'all')
    def input_query = query ? "-q ${query}" : "--ql ${ql}"
    def input_reference = reference ? "-r ${reference}" : "--rl ${rl}"
    """
    fastANI \\
        ${input_query} \\
        ${input_reference} \\
        --threads ${task.cpus} \\
        -o ${prefix}.txt
    """

    stub:
    def args = fastani_args ?: ''
    def prefix = output_prefix ?: (id ?: 'all')
    """
    echo ${args}

    touch ${prefix}.visual
    touch ${prefix}.txt
    touch ${prefix}.matrix
    """
}
