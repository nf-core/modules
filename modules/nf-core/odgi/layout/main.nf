// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ODGI_LAYOUT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        graph: Path,
        odgi_layout_args: String?
    )

    output:
    record(
        id: id,
        lay: file("*.lay", optional: true),
        tsv: file("*.tsv", optional: true),
    )

    script:
    def args = odgi_layout_args ?: "--out ${id}.lay"
    """
    odgi \\
        layout \\
        --threads ${task.cpus} \\
        --idx ${graph} \\
        ${args}
    """

    stub:
    """
    touch ${id}.lay
    """
}
