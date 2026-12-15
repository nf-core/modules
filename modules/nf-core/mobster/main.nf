// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MOBSTER {
    tag id
    label "process_high"

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        patient: String,
        tumour_sample: String,
        rds_join: Path,
        mobster_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/main_script.R", checkIfExists: true), 'main_script.R'

    output:
    record(
        id: id,
        mobster_rds: file("*_mobster_fit.rds"),
        mobster_best_rds: file("*_mobster_best_fit.rds"),
        mobster_best_plots_rds: file("*_mobster_best_plots.rds"),
        mobster_report_rds: file("*_mobster_report.rds"),
        mobster_report_pdf: file("*_mobster_report.pdf"),
        mobster_report_png: file("*_mobster_report.png"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./main_script.R '${rds_join.name}' '${patient}' '${tumour_sample}' '${mobster_args ?: ''}' '${prefix}'
    """

    stub:
    def prefix = output_prefix ?: id
    """

    touch ${prefix}_mobster_fit.rds
    touch ${prefix}_mobster_best_fit.rds
    touch ${prefix}_mobster_best_plots.rds
    touch ${prefix}_mobster_report.rds
    touch ${prefix}_mobster_report.pdf
    touch ${prefix}_mobster_report.png
    """
}
