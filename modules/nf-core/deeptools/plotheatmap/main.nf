// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPTOOLS_PLOTHEATMAP {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        matrix: Path,
        deeptools_plotheatmap_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pdf: file("*.pdf"),
        table: file("*.tab"),
    )

    script:
    def args = deeptools_plotheatmap_args ?: ''
    def prefix = output_prefix ?: id
    """
    plotHeatmap \\
        ${args} \\
        --matrixFile ${matrix} \\
        --outFileName ${prefix}.plotHeatmap.pdf \\
        --outFileNameMatrix ${prefix}.plotHeatmap.mat.tab
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.plotHeatmap.pdf
    touch ${prefix}.plotHeatmap.mat.tab
    """
}
