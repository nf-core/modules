// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process DEEPTOOLS_PLOTPCA {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/40/40427f154ca4ef626d977183e1aa66094a9a612266af67b79cf68cf9bd929a4d/data'
        : 'community.wave.seqera.io/library/deeptools:4.1.0--234fa5855b55be1e'}"

    input:
    tuple val(meta), path(matrix)

    output:
    tuple val(meta), path("*.pdf"), emit: pdf
    tuple val(meta), path("*.tab"), emit: tab
    tuple val("${task.process}"), val('deeptools'), eval('plotPCA --version | sed "s/plotPCA //g"') , emit: versions_deeptools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    plotPCA \\
        $args \\
        --corData $matrix \\
        --plotFile ${prefix}.plotPCA.pdf \\
        --outFileNameData ${prefix}.plotPCA.tab
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.plotPCA.pdf
    touch ${prefix}.plotPCA.tab
    """
}
