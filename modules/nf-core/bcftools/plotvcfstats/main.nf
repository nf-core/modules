// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BCFTOOLS_PLOTVCFSTATS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        stats: Path,
        bcftools_plotvcfstats_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        plot_dir: file("${prefix}_plots", type: 'dir'),
        plot_pdf: file("${prefix}.plot-vcfstats.pdf", optional: true),
        images_pdf: files("${prefix}_plots/*.pdf", optional: true),
        images_png: files("${prefix}_plots/*.png", optional: true),
    )

    script:
    def args = bcftools_plotvcfstats_args ?: ''
    prefix = output_prefix ?: id

    // plot-vcfstats requires an output directory, so create one with the prefix
    // The PDF output is also copied to the results directory with a standard name
    // HOME is set to a writable location to avoid matplotlib to fail when creating cache files

    """
    mkdir -p ${prefix}_plots
    mkdir nxf_home
    export HOME=\$PWD/nxf_home

    plot-vcfstats \\
        -p ${prefix}_plots \\
        ${args} \\
        ${stats}

    if [ -e ${prefix}_plots/summary.pdf ]
    then
        mv ${prefix}_plots/summary.pdf ${prefix}.plot-vcfstats.pdf
    fi
    """

    stub:
    prefix = output_prefix ?: id

    """
    mkdir ${prefix}_plots
    touch ${prefix}.plot-vcfstats.pdf
    """
}
