// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OCTOPUSV_PLOT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        stats: Path,
        octopusv_plot_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sv_sizes_png: file("${prefix}_sv_sizes.png"),
        sv_sizes_svg: file("${prefix}_sv_sizes.svg", optional: true),
        sv_types_png: file("${prefix}_sv_types.png"),
        sv_types_svg: file("${prefix}_sv_types.svg", optional: true),
        chromosome_distribution_png: file("${prefix}_chromosome_distribution.png"),
        chromosome_distribution_svg: file("${prefix}_chromosome_distribution.svg", optional: true),
    )

    script:
    def args = octopusv_plot_args ?: ''
    prefix = output_prefix ?: id
    """
    octopusv plot \\
        --input-file ${stats} \\
        --output-prefix ${prefix} \\
        ${args}
    """

    stub:
    def args = octopusv_plot_args ?: ''
    prefix = output_prefix ?: id
    def svg_outputs = args.contains('--no-svg')
        ? ''
        : """
    touch ${prefix}_sv_sizes.svg
    touch ${prefix}_sv_types.svg
    touch ${prefix}_chromosome_distribution.svg
    """
    """
    echo ${args}

    touch ${prefix}_sv_sizes.png
    touch ${prefix}_sv_types.png
    touch ${prefix}_chromosome_distribution.png

    ${svg_outputs}
    """
}
