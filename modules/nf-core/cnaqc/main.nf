// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CNAQC {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        snv_rds: Path,
        cna_rds: Path,
        tumour_sample: String,
        cnaqc_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/main_script.R", checkIfExists: true), 'main_script.R'

    output:
    record(
        id: id,
        qc_rds: file("*_qc.rds"),
        data_plot_rds: tuple(file("*_data_plot.rds"), file("*_qc_plot.rds")),
        qc_plot_rds: file("*_qc_plot.rds"),
        plot_pdf_data: file("*_data.pdf"),
        plot_pdf_qc: file("*_qc.pdf"),
        qc_by_chr_rds: file("*_qc_by_chr.rds", optional: true),
        plot_qc_by_chr: file("*_qc_by_chr_plot.rds", optional: true),
        plot_pdf_qc_by_chr: file("*_qc_by_chr.pdf", optional: true),
    )

    script:
    def args = cnaqc_args ?: ''
    def prefix = output_prefix ?: id
    """
    ./main_script.R '${snv_rds.name}' '${cna_rds.name}' '${tumour_sample}' '${prefix}' '${args}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_qc.rds
    touch ${prefix}_data_plot.rds
    touch ${prefix}_qc_plot.rds
    touch ${prefix}_qc.pdf
    touch ${prefix}_data.pdf
    touch ${prefix}_qc_by_chr.rds
    touch ${prefix}_qc_by_chr_plot.rds
    touch ${prefix}_qc_by_chr.pdf
    """
}
