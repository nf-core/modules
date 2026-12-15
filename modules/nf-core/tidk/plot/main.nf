// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TIDK_PLOT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tsv: Path,
        tidk_plot_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        svg: file("*.svg"),
    )

    script:
    def args = tidk_plot_args ?: ''
    def prefix = output_prefix ?: id
    """
    tidk \\
        plot \\
        --output ${prefix} \\
        ${args} \\
        --tsv "${tsv}"

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.svg

    """
}
