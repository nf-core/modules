// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SHINYNGS_STATICEXPLORATORY {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sample: Path,
        feature_meta: Path,
        assay_files: List<Path>,
        variable: String,
        shinyngs_staticexploratory_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        boxplots_png: file("*/png/boxplot.png"),
        boxplots_html: file("*/html/boxplot.html", optional: true),
        densities_png: file("*/png/density.png"),
        densities_html: file("*/html/density.html", optional: true),
        pca2d_png: file("*/png/pca2d.png"),
        pca2d_html: file("*/html/pca2d.html", optional: true),
        pca3d_png: file("*/png/pca3d.png"),
        pca3d_html: file("*/html/pca3d.html", optional: true),
        mad_png: file("*/png/mad_correlation.png", optional: true),
        mad_html: file("*/html/mad_correlation.html", optional: true),
        dendro: file("*/png/sample_dendrogram.png"),
    )

    script:
    // For full list of available args see
    // https://github.com/pinin4fjords/shinyngs/blob/develop/exec/exploratory_plots.R
    def args = shinyngs_staticexploratory_args ?: ''
    def prefix = output_prefix ?: id
    """
    exploratory_plots.R \\
        --sample_metadata "${sample}" \\
        --feature_metadata "${feature_meta}" \\
        --assay_files "${assay_files.join(',')}" \\
        --contrast_variable "${variable}" \\
        --outdir "${prefix}" \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}/png ${prefix}/html
    touch ${prefix}/png/boxplot.png
    touch ${prefix}/html/boxplot.html
    touch ${prefix}/png/density.png
    touch ${prefix}/html/density.html
    touch ${prefix}/png/pca2d.png
    touch ${prefix}/html/pca3d.html
    touch ${prefix}/png/pca3d.png
    touch ${prefix}/html/pca2d.html
    touch ${prefix}/png/mad_correlation.png
    touch ${prefix}/html/mad_correlation.html
    touch ${prefix}/png/sample_dendrogram.png
    """
}
