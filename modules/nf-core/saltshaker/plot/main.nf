// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SALTSHAKER_PLOT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        classify: Path,
        saltshaker_plot_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        plot: file("*saltshaker.png"),
    )

    script:
    def args = saltshaker_plot_args ?: ''
    def prefix = output_prefix ?: id

    """
    saltshaker plot \\
        --prefix ${prefix} \\
        --input-dir . \\
        ${args}

    """

    stub:
    def args = saltshaker_plot_args ?: ''
    def prefix = output_prefix ?: id

    """
    echo ${args}

    touch ${prefix}.saltshaker.png
    """
}
