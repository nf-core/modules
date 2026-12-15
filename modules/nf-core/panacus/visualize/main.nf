// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PANACUS_VISUALIZE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tsv: Path,
        panacus_visualize_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        image: files("*.{eps,jpg,jpeg,pdf,pgf,png,ps,raw,rgba,svg,svgz,tif,tiff,webp}"),
    )

    script:
    def args = panacus_visualize_args ?: ''
    def prefix = output_prefix ?: id
    def extension = args.contains("--format eps") || args.contains("-f eps")
        ? "eps"
        : args.contains("--format jpg") || args.contains("-f jpg")
            ? "jpg"
            : args.contains("--format jpeg") || args.contains("-f jpeg")
                ? "jpeg"
                : args.contains("--format pdf") || args.contains("-f pdf")
                    ? "pdf"
                    : args.contains("--format pgf") || args.contains("-f pgf")
                        ? "pgf"
                        : args.contains("--format png") || args.contains("-f png")
                            ? "png"
                            : args.contains("--format ps") || args.contains("-f ps")
                                ? "ps"
                                : args.contains("--format raw") || args.contains("-f raw")
                                    ? "raw"
                                    : args.contains("--format rgba") || args.contains("-f rgba")
                                        ? "rgba"
                                        : args.contains("--format svg") || args.contains("-f svg")
                                            ? "svg"
                                            : args.contains("--format svgz") || args.contains("-f svgz")
                                                ? "svgz"
                                                : args.contains("--format tif") || args.contains("-f tif")
                                                    ? "tif"
                                                    : args.contains("--format tiff") || args.contains("-f tiff")
                                                        ? "tiff"
                                                        : args.contains("--format webp") || args.contains("-f webp")
                                                            ? "webp"
                                                            : "pdf"
    def output_pipe = args.contains("--split_subfigures") ? "" : "> ${prefix}.${extension}"
    """
    panacus-visualize \\
        ${args} \\
        ${tsv} \\
        ${output_pipe}
    """

    stub:
    def args = panacus_visualize_args ?: ''
    def prefix = output_prefix ?: id
    def extension = args.contains("--format eps") || args.contains("-f eps")
        ? "eps"
        : args.contains("--format jpg") || args.contains("-f jpg")
            ? "jpg"
            : args.contains("--format jpeg") || args.contains("-f jpeg")
                ? "jpeg"
                : args.contains("--format pdf") || args.contains("-f pdf")
                    ? "pdf"
                    : args.contains("--format pgf") || args.contains("-f pgf")
                        ? "pgf"
                        : args.contains("--format png") || args.contains("-f png")
                            ? "png"
                            : args.contains("--format ps") || args.contains("-f ps")
                                ? "ps"
                                : args.contains("--format raw") || args.contains("-f raw")
                                    ? "raw"
                                    : args.contains("--format rgba") || args.contains("-f rgba")
                                        ? "rgba"
                                        : args.contains("--format svg") || args.contains("-f svg")
                                            ? "svg"
                                            : args.contains("--format svgz") || args.contains("-f svgz")
                                                ? "svgz"
                                                : args.contains("--format tif") || args.contains("-f tif")
                                                    ? "tif"
                                                    : args.contains("--format tiff") || args.contains("-f tiff")
                                                        ? "tiff"
                                                        : args.contains("--format webp") || args.contains("-f webp")
                                                            ? "webp"
                                                            : "pdf"
    """
    touch ${prefix}.${extension}
    """
}
