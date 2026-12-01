// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process SOUPX {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0c/0c0b6325579ee627b224b0cef44121927d9fb5535981b1bbfe028472d3527cd0/data'
        : 'community.wave.seqera.io/library/bioconductor-anndatar_bioconductor-rhdf5_r-seurat_r-soupx:d3ea3dd024a891ec'}"

    input:
    tuple val(meta), path(h5ad_filtered, stageAs: 'filtered/*'), path(h5ad_raw, stageAs: 'raw/*')
    val npcs
    val cluster_algorithm

    output:
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "versions.yml", emit: versions_soupx, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    args = task.ext.args ?: ''
    arguments = groovy.json.JsonOutput.toJson(args)
    prefix = task.ext.prefix ?: "${meta.id}_soupx"
    template('soupx.R')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_soupx"
    """
    touch "${prefix}.h5ad"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(Rscript -e 'cat(as.character(getRversion()))')
        anndatar: \$(Rscript -e 'cat(as.character(packageVersion("anndataR")))')
        rhdf5: \$(Rscript -e 'cat(as.character(packageVersion("rhdf5")))')
        seurat: \$(Rscript -e 'cat(as.character(packageVersion("Seurat")))')
        soupx: \$(Rscript -e 'cat(as.character(packageVersion("SoupX")))')
        leidenbase: \$(Rscript -e 'cat(as.character(packageVersion("leidenbase")))')
    END_VERSIONS
    """
}
