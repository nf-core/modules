// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VIBER {
    tag id
    label "process_single"

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        patient: String,
        rds_join: Path,
        tumour_samples: List<String>,
        viber_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/viber_main_script.R", checkIfExists: true), 'viber_main_script.R'

    output:
    record(
        id: id,
        viber_rds: file("*_viber_best_fit.rds"),
        viber_heuristic_rds: file("*_viber_best_heuristic_fit.rds"),
        viber_plots_rds: file("*_viber_best_fit_plots.rds"),
        viber_heuristic_plots_rds: file("*_viber_best_heuristic_fit_plots.rds"),
        viber_report_rds: file("*_viber_report.rds"),
        viber_report_pdf: file("*_viber_report.pdf"),
        viber_report_png: file("*_viber_report.png"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./viber_main_script.R '${rds_join.name}' '${patient}' '${tumour_samples}' '${viber_args ?: ''}' '${prefix}'
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}_viber_best_fit.rds
    touch ${prefix}_viber_best_heuristic_fit.rds
    touch ${prefix}_viber_best_fit_plots.rds
    touch ${prefix}_viber_best_heuristic_fit_plots.rds
    touch ${prefix}_viber_report.rds
    touch ${prefix}_viber_report.pdf
    touch ${prefix}_viber_report.png
    """
}
