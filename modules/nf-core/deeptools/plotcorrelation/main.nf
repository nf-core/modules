// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPTOOLS_PLOTCORRELATION {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        matrix: Path,
        method: String?,
        plot_type: String?,
        deeptools_plotcorrelation_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pdf: file("*.pdf"),
        matrix: file("*.tab"),
    )

    script:
    def args = deeptools_plotcorrelation_args ?: ''
    def prefix = output_prefix ?: id
    def resolved_method = method ?: 'spearman'
    def resolved_plot_type = plot_type ?: 'heatmap'
    """
    plotCorrelation \\
        ${args} \\
        --corData ${matrix} \\
        --corMethod ${resolved_method} \\
        --whatToPlot ${resolved_plot_type} \\
        --plotFile ${prefix}.plotCorrelation.pdf \\
        --outFileCorMatrix ${prefix}.plotCorrelation.mat.tab
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.plotCorrelation.pdf
    touch ${prefix}.plotCorrelation.mat.tab
    """
}
