// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PROPR_PROPD {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        contrast_variable: String,
        reference: String,
        target: String,
        samplesheet: Path,
        counts: Path,
        propr_propd_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/propd.R", checkIfExists: true), 'propd.R'

    output:
    record(
        id: id,
        results_genewise: file("*.propd.genewise.tsv"),
        genewise_plot: file("*.propd.genewise.png"),
        rdata: file("*.propd.rds", optional: true),
        results_pairwise: file("*.propd.pairwise.tsv", optional: true),
        results_pairwise_filtered: file("*.propd.pairwise_filtered.tsv", optional: true),
        adjacency: file("*.propd.adjacency.csv", optional: true),
        fdr: file("*.propd.fdr.tsv", optional: true),
        session_info: file("*.R_sessionInfo.log"),
    )

    script:
    def args = propr_propd_args ?: ''
    def prefix = output_prefix ?: id
    """
    ./propd.R '${prefix}' '${counts.name}' '${samplesheet.name}' '${contrast_variable}' '${reference}' '${target}' '${task.cpus}' '${args}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.propd.genewise.tsv
    touch ${prefix}.propd.genewise.png
    touch ${prefix}.propd.rds
    touch ${prefix}.propd.pairwise.tsv
    touch ${prefix}.propd.pairwise_filtered.tsv
    touch ${prefix}.propd.adjacency.csv
    touch ${prefix}.propd.fdr.tsv
    touch ${prefix}.R_sessionInfo.log
    """
}
