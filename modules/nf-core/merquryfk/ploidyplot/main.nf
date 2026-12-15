// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MERQURYFK_PLOIDYPLOT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastk_hist: Path,
        fastk_ktab: List<Path>,
        merquryfk_ploidyplot_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        images: files("*.{png,pdf}"),
    )

    script:
    def args = merquryfk_ploidyplot_args ?: ''
    def prefix = output_prefix ?: id
    """
    PloidyPlot \\
        ${args} \\
        -T${task.cpus} \\
        ${fastk_ktab.find { path -> path.name.endsWith(".ktab") }} \\
        ${prefix}
    """

    stub:
    def args = merquryfk_ploidyplot_args ?: ''
    def prefix = output_prefix ?: id
    def outfmt = args.contains('-pdf') ? "pdf" : "png"
    """
    touch ${prefix}.fi.${outfmt}
    touch ${prefix}.ln.${outfmt}
    touch ${prefix}.st.${outfmt}
    """
}
