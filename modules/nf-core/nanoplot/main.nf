// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NANOPLOT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        ontfile: Path,
        nanoplot_args: String?
    )

    output:
    record(
        id: id,
        html: files("*.html"),
        png: files("*.png", optional: true),
        txt: files("*.txt"),
    )

    script:
    def args = nanoplot_args ?: ''
    def input_file = ("${ontfile}".endsWith(".fastq.gz") || "${ontfile}".endsWith(".fq.gz") || "${ontfile}".endsWith(".fastq") || "${ontfile}".endsWith(".fq"))
        ? "--fastq ${ontfile}"
        : ("${ontfile}".endsWith(".txt")) ? "--summary ${ontfile}" : ''
    """
    NanoPlot \\
        ${args} \\
        -t ${task.cpus} \\
        ${input_file}
    """

    stub:
    """
    touch LengthvsQualityScatterPlot_dot.html
    touch LengthvsQualityScatterPlot_kde.html
    touch NanoPlot-report.html
    touch NanoStats.txt
    touch Non_weightedHistogramReadlength.html
    touch Non_weightedLogTransformed_HistogramReadlength.html
    touch WeightedHistogramReadlength.html
    touch WeightedLogTransformed_HistogramReadlength.html
    touch Yield_By_Length.html
    """
}
