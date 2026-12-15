nextflow.enable.types = true

process METAPROVIZ_INTERNALSTANDARD {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        se_rds: Path?,
        data_matrix: Path?,
        feature_matrix: Path?,
        sample_matrix: Path?,
        output_format: String?,
        metaproviz_internalstandard_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/metaproviz_internalstandard.R", checkIfExists: true), 'metaproviz_internalstandard.R'

    output:
    record(
        id: id,
        se: file("*.is_filtered.rds", optional: true),
        filtered_matrices: files("*.is_filtered.*_matrix.{tsv,csv}", optional: true),
        cv_table: file("*.cv.tsv"),
        condition_cv: file("*.condition_cv.tsv"),
        plots: file("*.plots.rds"),
        report: file("*.report.html"),
        log: file("*.log"),
    )

    script:
    def args = metaproviz_internalstandard_args ?: ''
    def prefix = output_prefix ?: id
    // Upstream read the args through an R raw string, so a feature name such as 5'-AMP stays intact; escape ' for the shell
    def args_quoted = args.replace("'", "'\\''")
    """
    ./metaproviz_internalstandard.R '${args_quoted}' '${se_rds?.name ?: ''}' '${data_matrix?.name ?: ''}' '${feature_matrix?.name ?: ''}' '${sample_matrix?.name ?: ''}' '${prefix}' '${output_format ?: ''}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.is_filtered.rds ${prefix}.cv.tsv \\
          ${prefix}.is_filtered.{data_matrix,feature_matrix,sample_matrix}.tsv \\
          ${prefix}.condition_cv.tsv ${prefix}.plots.rds \\
          ${prefix}.report.html ${prefix}.log
    """
}
