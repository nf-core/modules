// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DOTSEQ_DOTSEQ {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        samplesheet: Path,
        counts: Path,
        annotation: Path,
        contrast_variable: String,
        reference: String,
        target: String,
        dotseq_dotseq_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/dotseq.R", checkIfExists: true), 'dotseq.R'

    output:
    record(
        id: id,
        translation: file("*.translation.dotseq.results.tsv", optional: true),
        dou: file("*.dou.dotseq.results.tsv", optional: true),
        dou_strategy: file("*.dou_strategy.dotseq.results.tsv", optional: true),
        dte_strategy: file("*.dte_strategy.dotseq.results.tsv", optional: true),
        volcano_plot: file("*.volcano.png", optional: true),
        composite_plot: file("*.composite.png", optional: true),
        venn_plot: file("*.venn.png", optional: true),
        heatmap_plot: file("*.heatmap.png", optional: true),
        interaction_p_distribution_plot: file("*.interaction_p_distribution.png", optional: true),
        rdata: file("*.DOTSeqDataSets.rds"),
        session_info: file("*.R_sessionInfo.log"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./dotseq.R '${prefix}' '${counts.name}' '${samplesheet.name}' '${annotation.name}' '${contrast_variable}' '${reference}' '${target}' '${task.cpus}' '${dotseq_dotseq_args ?: ''}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.translation.dotseq.results.tsv
    touch ${prefix}.dou.dotseq.results.tsv
    touch ${prefix}.dou_strategy.dotseq.results.tsv
    touch ${prefix}.dte_strategy.dotseq.results.tsv
    touch ${prefix}.volcano.png
    touch ${prefix}.composite.png
    touch ${prefix}.venn.png
    touch ${prefix}.heatmap.png
    touch ${prefix}.interaction_p_distribution.png
    touch ${prefix}.DOTSeqDataSets.rds
    touch ${prefix}.R_sessionInfo.log
    """
}
