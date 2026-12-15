// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process IMMUNEDECONV {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_file: Path,
        method: String,
        function: String,
        gene_symbol_col: String,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/immunedeconv.R", checkIfExists: true), 'immunedeconv.R'

    output:
    record(
        id: id,
        deconv_table: file("*.deconvolution_results.tsv"),
        deconv_plots: files("*.png", optional: true),
    )

    script:
    prefix = output_prefix ?: id
    """
    ./immunedeconv.R '${input_file.name}' '${method}' '${function}' '${gene_symbol_col}' '${prefix}'
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.deconvolution_results.tsv
    touch ${prefix}.plot1_stacked_bar_chart.png
    touch ${prefix}.plot2_points_with_facets.png
    """
}
