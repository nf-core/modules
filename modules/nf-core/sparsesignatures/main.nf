// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SPARSE_SIGNATURES {
    tag id
    label "process_long"

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tsv_join: List<Path>,
        genome: String,
        sparsesignatures_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs tsv_join, '*.tsv'
    stageAs file("${moduleDir}/scripts/main_script.R", checkIfExists: true), 'main_script.R'

    output:
    record(
        id: id,
        signatures_mutCounts_rds: file("*_mut_counts.rds"),
        signatures_cv_rds: file("*_cv_means_mse.rds"),
        signatures_bestConf_rds: file("*_best_params_config.rds"),
        signatures_nmfOut_rds: file("*_nmf_Lasso_out.rds"),
        signatures_plot_rds: file("*_plot_all.rds"),
        signatures_plot_pdf: file("*_plot_all.pdf"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./main_script.R '${prefix}' '${genome}' '${sparsesignatures_args ?: ''}' '${tsv_join.join(' ')}' '${id}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_mut_counts.rds
    touch ${prefix}_cv_means_mse.rds
    touch ${prefix}_best_params_config.rds
    touch ${prefix}_nmf_Lasso_out.rds
    touch ${prefix}_plot_all.rds
    touch ${prefix}_plot_all.pdf
    """
}
