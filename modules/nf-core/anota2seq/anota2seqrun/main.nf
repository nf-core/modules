// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ANOTA2SEQ_ANOTA2SEQRUN {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        samplesheet: Path,
        counts: Path,
        sample_treatment_col: String,
        reference: String,
        target: String,
        anota2seq_anota2seqrun_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/anota2seqrun.r", checkIfExists: true), 'anota2seqrun.r'

    output:
    record(
        id: id,
        translated_mrna: file("*.translated_mRNA.anota2seq.results.tsv", optional: true),
        total_mrna: file("*.total_mRNA.anota2seq.results.tsv", optional: true),
        translation: file("*.translation.anota2seq.results.tsv", optional: true),
        buffering: file("*.buffering.anota2seq.results.tsv", optional: true),
        mrna_abundance: file("*.mRNA_abundance.anota2seq.results.tsv", optional: true),
        rdata: file("*.Anota2seqDataSet.rds"),
        fold_change_plot: file("*.fold_change.png"),
        interaction_p_distribution_plot: file("*.interaction_p_distribution.pdf", optional: true),
        residual_distribution_summary_plot: file("*.residual_distribution_summary.jpeg", optional: true),
        residual_vs_fitted_plot: file("*.residual_vs_fitted.jpeg", optional: true),
        rvm_fit_for_all_contrasts_group_plot: file("*.rvm_fit_for_all_contrasts_group.jpg", optional: true),
        rvm_fit_for_interactions_plot: file("*.rvm_fit_for_interactions.jpg", optional: true),
        rvm_fit_for_omnibus_group_plot: file("*.rvm_fit_for_omnibus_group.jpg", optional: true),
        simulated_vs_obt_dfbetas_without_interaction_plot: file("*.simulated_vs_obt_dfbetas_without_interaction.pdf", optional: true),
        session_info: file("*.R_sessionInfo.log"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./anota2seqrun.r '${prefix}' '${counts.name}' '${samplesheet.name}' '${sample_treatment_col}' '${reference}' '${target}' '${anota2seq_anota2seqrun_args ?: ''}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    for analysis in translated_mRNA total_mRNA translation buffering mRNA_abundance; do
        touch ${prefix}.\$analysis.anota2seq.results.tsv
    done

    touch ${prefix}.fold_change.png
    touch ${prefix}.R_sessionInfo.log
    touch ${prefix}.Anota2seqDataSet.rds
    """
}
