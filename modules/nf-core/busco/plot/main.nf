// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BUSCO_PLOT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        short_summary_json: Set<Path>,
        busco_plot_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs short_summary_json, 'busco/*'

    output:
    record(
        id: id,
        png: files('*.png'),
    )

    script:
    def prefix = output_prefix ?: 'busco_figure'
    """
    busco \\
        --plot busco \\
        ${busco_plot_args ?: ''}

    mv ./busco/busco_figure.png ${prefix}.png
    """

    stub:
    def prefix = output_prefix ?: 'busco_figure'
    """
    touch ${prefix}.png
    """
}
