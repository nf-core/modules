// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process WISECONDORX_PREDICT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        npz: Path,
        reference: Path,
        blacklist: Path?,
        wisecondorx_predict_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        aberrations_bed: file("*_aberrations.bed", optional: true),
        bins_bed: file("*_bins.bed", optional: true),
        segments_bed: file("*_segments.bed", optional: true),
        chr_statistics: file("*_statistics.txt", optional: true),
        chr_plots: files("[!genome_wide]*.png", optional: true),
        genome_plot: file("genome_wide.png", optional: true),
    )

    script:
    def args = wisecondorx_predict_args ?: '--bed --plot'
    def prefix = output_prefix ?: id
    def bed = blacklist ? "--blacklist ${blacklist}" : ""

    def plots = args.contains("--plot") ? "mv ${prefix}.plots/* ." : ""
    """
    WisecondorX predict \\
        ${npz} \\
        ${reference} \\
        ${prefix} \\
        ${bed} \\
        ${args}

    ${plots}
    """

    stub:
    def args = wisecondorx_predict_args ?: '--bed --plot'
    def prefix = output_prefix ?: id

    def bed = args.contains("--bed") ? "touch ${prefix}_aberrations.bed && touch ${prefix}_bins.bed && touch ${prefix}_statistics.txt && touch ${prefix}_segments.bed" : ""
    def plot = args.contains("--plot") ? "touch genome_wide.png && touch chr22.png && touch chr1.png" : ""

    """
    ${bed}
    ${plot}
    """
}
