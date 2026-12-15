// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GENOMESCOPE2 {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        histogram: Path,
        genomescope2_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        linear_plot_png: file("${prefix}_linear_plot.png"),
        transformed_linear_plot_png: file("${prefix}_transformed_linear_plot.png"),
        log_plot_png: file("${prefix}_log_plot.png"),
        transformed_log_plot_png: file("${prefix}_transformed_log_plot.png"),
        model: file("${prefix}_model.txt"),
        summary: file("${prefix}_summary.txt"),
        lookup_table: file("${prefix}_lookup_table.txt", optional: true),
        fitted_histogram_png: file("${prefix}_fitted_hist.png", optional: true),
        json_report: file("*.json", optional: true),
    )

    script:
    def args = genomescope2_args ?: ''
    prefix = output_prefix ?: id
    """
    genomescope2 \\
        --input ${histogram} \\
        ${args} \\
        --output . \\
        --name_prefix ${prefix}

    test -f "fitted_hist.png" && mv fitted_hist.png ${prefix}_fitted_hist.png
    test -f "lookup_table.txt" && mv lookup_table.txt ${prefix}_lookup_table.txt
    """

    stub:
    def args = genomescope2_args ?: ''
    prefix = output_prefix ?: id
    """
    touch ${prefix}_linear_plot.png
    touch ${prefix}_transformed_linear_plot.png
    touch ${prefix}_log_plot.png
    touch ${prefix}_transformed_log_plot.png
    touch ${prefix}_model.txt
    touch ${prefix}_summary.txt
    touch ${prefix}_fitted_hist.png
    touch ${prefix}_lookup_table.txt

    echo ${args}
    """
}
