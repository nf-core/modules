// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process PROPR_GREA {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/49/49b54eebc899bfbccac306d41acea76f79ab438e5819486537ae58666be0a24f/data'
        : 'community.wave.seqera.io/library/bioconductor-limma_r-propr:36fa275620cb4013'}"

    input:
    tuple val(meta), path(adjacency)
    tuple val(meta2), path(gmt)

    output:
    tuple val(meta), path("*.grea.tsv"), emit: results
    path "versions.yml",                 emit: versions, topic: versions
    path "*.R_sessionInfo.log",          emit: session_info

    when:
    task.ext.when == null || task.ext.when

    script:
    template 'grea.R'

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.grea.tsv
    touch ${prefix}.R_sessionInfo.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-propr: \$(Rscript -e "cat(as.character(packageVersion('propr')))")
    END_VERSIONS
    """
}
