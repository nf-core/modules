// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process EDGER_DIFFERENTIAL {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        samplesheet: Path,
        counts: Path,
        contrast_variable: String?,
        reference: String?,
        target: String?,
        formula: String?,
        comparison: String?,
        edger_differential_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/edger_differential.R", checkIfExists: true), 'edger_differential.R'

    output:
    record(
        id: id,
        results: file("*.edger.results.tsv"),
        md_plot: file("*.edger.mean_difference.png"),
        bcv_plot: file("*.edger.bcv.png"),
        rdata: file("*.DGEGLM.edger.rds"),
        model: file("*.edger.model.txt"),
        normalised_counts: file("*.normalised_counts.tsv"),
        session_info: file("*.R_sessionInfo.log"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./edger_differential.R \\
        '${prefix}' \\
        '${counts.name}' \\
        '${samplesheet.name}' \\
        '${contrast_variable ?: ''}' \\
        '${reference ?: ''}' \\
        '${target ?: ''}' \\
        '${formula ?: ''}' \\
        '${comparison ?: ''}' \\
        '${edger_differential_args ?: ''}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.edger.results.tsv
    touch ${prefix}.edger.mean_difference.png
    touch ${prefix}.edger.bcv.png
    touch ${prefix}.DGEGLM.edger.rds
    touch ${prefix}.edger.model.txt
    touch ${prefix}.normalised_counts.tsv
    touch ${prefix}.R_sessionInfo.log
    """
}
