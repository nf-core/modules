// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process GPROFILER2_GOST {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/77/7750562fd2b962a6a191a07be5706e33a02e5e84889302f4f3420f346790e589/data'
        : 'community.wave.seqera.io/library/r-ggplot2_r-gprofiler2:f31008a1577c71ff'}"

    input:
    tuple val(meta), path(de_file)
    tuple val(meta2), path(gmt_file)
    tuple val(meta3), path(background_file)

    output:
    tuple val(meta), path("*.gprofiler2.all_enriched_pathways.tsv")     , emit: all_enrich
    tuple val(meta), path("*.gprofiler2.gost_results.rds")              , emit: rds         , optional: true
    tuple val(meta), path("*.gprofiler2.gostplot.png")                  , emit: plot_png    , optional: true
    tuple val(meta), path("*.gprofiler2.gostplot.html")                 , emit: plot_html   , optional: true
    tuple val(meta), path("*.gprofiler2.*.sub_enriched_pathways.tsv")   , emit: sub_enrich  , optional: true
    tuple val(meta), path("*.gprofiler2.*.sub_enriched_pathways.png")   , emit: sub_plot    , optional: true
    tuple val(meta), path("*ENSG_filtered.gmt")                         , emit: filtered_gmt, optional: true
    tuple val(meta), path("*R_sessionInfo.log")                         , emit: session_info
    path "versions.yml"                                                 , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    template 'gprofiler2_gost.R'

    stub:
    def prefix = task.ext.prefix ?: meta.id
    """
    touch ${prefix}.gprofiler2.all_enriched_pathways.tsv
    touch ${prefix}.gprofiler2.gost_results.rds
    touch ${prefix}.gprofiler2.gostplot.png
    touch ${prefix}.gprofiler2.gostplot.html
    touch ${prefix}.gprofiler2.*.sub_enriched_pathways.tsv
    touch ${prefix}.gprofiler2.*.sub_enriched_pathways.png
    touch ${prefix}.ENSG_filtered.gmt
    touch ${prefix}.R_sessionInfo.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(Rscript -e "cat(strsplit(R.version[['version.string']], ' ')[[1]][3])")
        r-ggplot2: \$(Rscript -e "cat(as.character(packageVersion('ggplot2')))")
        r-gprofiler2: \$(Rscript -e "cat(as.character(packageVersion('gprofiler2')))")
        gprofiler-data: \$(Rscript -e "cat(gprofiler2::get_version_info()[['gprofiler_version']])")
    END_VERSIONS
    """
}
