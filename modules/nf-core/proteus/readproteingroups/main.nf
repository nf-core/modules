// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PROTEUS_READPROTEINGROUPS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        samplesheet: Path,
        intensities: Path,
        proteus_readproteingroups_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/proteus_readproteingroups.R", checkIfExists: true), 'proteus_readproteingroups.R'

    output:
    record(
        id: id,
        dendro_plot: file("*dendrogram.png"),
        mean_var_plot: file("*mean_variance_relationship.png"),
        raw_dist_plot: file("*raw_distributions.png"),
        norm_dist_plot: file("*normalized_distributions.png"),
        raw_rdata: file("*raw_proteingroups.rds"),
        norm_rdata: file("*normalized_proteingroups.rds"),
        raw_tab: file("*raw_proteingroups_tab.tsv"),
        norm_tab: file("*normalized_proteingroups_tab.tsv"),
        session_info: file("*R_sessionInfo.log"),
    )

    script:
    """
    ./proteus_readproteingroups.R '${intensities.name}' '${samplesheet.name}' '${proteus_readproteingroups_args ?: ''}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_dendrogram.png
    touch ${prefix}_mean_variance_relationship.png
    touch ${prefix}_raw_distributions.png
    touch ${prefix}_normalized_distributions.png
    touch ${prefix}_raw_proteingroups.rds
    touch ${prefix}_normalized_proteingroups.rds
    touch ${prefix}_raw_proteingroups_tab.tsv
    touch ${prefix}_normalized_proteingroups_tab.tsv
    touch ${prefix}_R_sessionInfo.log
    """
}
