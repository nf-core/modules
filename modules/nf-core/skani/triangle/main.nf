// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SKANI_TRIANGLE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        queries: List<Path>,
        skani_triangle_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        triangle: file("${prefix}.tsv"),
    )

    script:
    def args = skani_triangle_args ?: ''
    prefix = output_prefix ?: id
    """
    skani \\
        triangle \\
            ${queries.join(' ')} \\
            --sparse \\
            -o ${prefix}.tsv \\
            -t ${task.cpus} \\
            ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}
