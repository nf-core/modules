// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GMMDEMUX {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        hto_matrix: Path,
        skip: Path?,
        examine: Path?,
        hto_names: String,
        type_report: Boolean,
        summary_report: Boolean,
        gmmdemux_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        barcodes: file("barcodes.tsv.gz"),
        matrix: file("matrix.mtx.gz"),
        features: file("features.tsv.gz"),
        classification_report: file("GMM_*.csv"),
        config_report: file("GMM_*.config"),
        summary_report: file("summary_report_*.txt", optional: true),
    )

    script:
    def args = gmmdemux_args ?: ''
    def prefix = output_prefix ?: id
    def skip_opt = skip ? "--skip ${skip}" : ""
    def examine_cells = examine ? "--examine ${examine}" : ""
    def type_report_opt = type_report ? "-f ." : "-s ."
    def summary_rep = summary_report ? "-r ${prefix}_summary_report.txt" : ""
    """
    if [[ ${summary_report} == true ]]; then
        cat /dev/null > ${prefix}_summary_report.txt
    fi

    GMM-demux ${args} \\
        ${type_report_opt} \\
        ${summary_rep} \\
        ${skip_opt} \\
        ${examine_cells} \\
        ${hto_matrix} \\
        ${hto_names} \\
        -o .
    """

    stub:
    def prefix = output_prefix ?: id
    """
    if [[ ${summary_report} == true ]]; then
        touch ${prefix}_summary_report.txt
    fi

    echo "" | gzip > barcodes.tsv.gz
    echo "" | gzip > features.tsv.gz
    echo "" | gzip > matrix.mtx.gz
    touch GMM_full.config
    touch GMM_full.csv
    """
}
