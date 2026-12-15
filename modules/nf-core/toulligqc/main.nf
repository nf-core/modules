// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TOULLIGQC {
    label 'process_low'
    tag id

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        ontfile: Path,
        toulligqc_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report_data: file("*/*.data"),
        report_html: file("*/*.html", optional: true),
        plots_html: files("*/images/*.html"),
        plotly_js: file("*/images/plotly.min.js"),
    )

    script:
    def args = toulligqc_args ?: ''
    def prefix = output_prefix ?: id

    def input_file = "${ontfile}".endsWith(".fastq") || "${ontfile}".endsWith(".fastq.gz") || "${ontfile}".endsWith(".fq") || "${ontfile}".endsWith(".fq.gz")
        ? "--fastq ${ontfile}"
        : "${ontfile}".endsWith(".txt") || "${ontfile}".endsWith(".txt.gz")
            ? "--sequencing-summary-source ${ontfile}"
            : "${ontfile}".endsWith(".bam") ? "--bam ${ontfile}" : ''

    """
    toulligqc \\
        ${input_file} \\
        --output-directory . \\
        --report-name ${prefix} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir ${prefix}
    mkdir ${prefix}/images
    touch ${prefix}/report.data
    touch ${prefix}/images/Correlation_between_read_length_and_PHRED_score.html
    touch ${prefix}/images/Distribution_of_read_lengths.html
    touch ${prefix}/images/PHRED_score_density_distribution.html
    touch ${prefix}/images/Read_count_histogram.html
    touch ${prefix}/images/plotly.min.js
    """
}
