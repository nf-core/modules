// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ODGI_VIZ {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        graph: Path,
        odgi_viz_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        png: file("*.png"),
    )

    script:
    def args = odgi_viz_args ?: ''
    def prefix = output_prefix ?: id
    """
    odgi \\
        viz \\
        --threads ${task.cpus} \\
        --idx ${graph} \\
        --out ${prefix}.png \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.png
    """
}
