// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TOBIAS_BINDETECT {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        signals: List<Path>,
        peaks: Path,
        motifs: List<Path>,
        fasta: Path,
        tobias_bindetect_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        outdir: file("bindetect", type: 'dir'),
        results: file("bindetect/*_results.txt", optional: true),
        results_xlsx: file("bindetect/*_results.xlsx", optional: true),
        distances: file("bindetect/*_distances.txt", optional: true),
        figures: file("bindetect/*_figures.pdf", optional: true),
    )

    script:
    def args = tobias_bindetect_args ?: ''
    def prefix = output_prefix ?: id
    """
    mkdir -p .matplotlib
    export MPLCONFIGDIR="\${PWD}/.matplotlib"

    TOBIAS BINDetect \\
        --signals ${signals.join(' ')} \\
        --motifs ${motifs.join(' ')} \\
        --genome ${fasta} \\
        --peaks ${peaks} \\
        --outdir bindetect \\
        --prefix ${prefix} \\
        --cores ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir -p bindetect/TF1/beds
    touch bindetect/${prefix}_results.txt
    touch bindetect/${prefix}_results.xlsx
    touch bindetect/${prefix}_distances.txt
    touch bindetect/${prefix}_figures.pdf
    touch bindetect/TF1/TF1_overview.txt
    touch bindetect/TF1/beds/TF1_all.bed
    """
}
