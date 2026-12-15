// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ODGI_SORT {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        graph: Path,
        odgi_sort_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sorted_graph: file("*.og"),
    )

    script:
    def args = odgi_sort_args ?: ''
    def prefix = output_prefix ?: id
    """
    odgi \\
        sort \\
        --threads ${task.cpus} \\
        --idx ${graph} \\
        --out ${prefix}.og \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.og
    """
}
