// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process QCATCH {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        chemistry: String?,
        quant_dir: Path,
        qcatch_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: file("*.html"),
        filtered_h5ad: file("*_filtered_quants.h5ad"),
        metrics_summary: file("*_metrics_summary.csv"),
    )

    script:
    def args = qcatch_args ?: ''
    def prefix = output_prefix ?: id
    def chemistry_arg = chemistry ? "--chemistry ${chemistry}" : ''

    """
    qcatch \\
        --input ${quant_dir} \\
        --output ${prefix} \\
        ${chemistry_arg} \\
        --save_filtered_h5ad \\
        --export_summary_table \\
        ${args}

    mv ${prefix}/QCatch_report.html ${prefix}_qcatch_report.html
    mv ${prefix}/filtered_quants.h5ad ${prefix}_filtered_quants.h5ad
    mv ${prefix}/summary_table.csv ${prefix}_metrics_summary.csv
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}_qcatch_report.html
    touch ${prefix}_filtered_quants.h5ad
    touch ${prefix}_metrics_summary.csv
    """
}
