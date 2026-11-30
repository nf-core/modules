// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process TREEMIX {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/53/538e205a18accdf6a030a5a4f4afbfca54741535f829025ff992f6bd2f521819/data' :
        'community.wave.seqera.io/library/treemix:1.13--c6298c8e3a6ffda4' }"

    input:
    tuple val(meta), path(input, arity: '1'), path(tree)

    output:
    tuple val(meta), path("*.llik")       , emit: llik
    tuple val(meta), path("*.treeout.gz") , emit: treeout
    tuple val(meta), path("*.vertices.gz"), emit: vertices
    tuple val(meta), path("*.edges.gz")   , emit: edges
    tuple val(meta), path("*.cov.gz")     , emit: cov
    tuple val(meta), path("*.modelcov.gz"), emit: modelcov
    tuple val(meta), path("*.covse.gz")   , optional: true, emit: covse
    tuple val(meta), path("*.log")        , emit: log
    tuple val("${task.process}"), val('treemix'), eval("treemix -h 2>&1 | sed -n 's/^TreeMix v[.] *//p'"), emit: versions_treemix, topic: versions
    when:
    task.ext.when == null || task.ext.when

    script:
    def args     = task.ext.args ?: ''
    def prefix   = task.ext.prefix ?: "${meta.id}"
    def tree_cmd = tree ? '-tf "' + tree + '"' : ''
    """
    treemix \\
        -i "${input}" \\
        -o "${prefix}" \\
        ${tree_cmd} \\
        ${args} \\
        > "${prefix}.log" 2>&1 \\
        || { cat "${prefix}.log" >&2; exit 1; }
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.llik"
    touch "${prefix}.treeout.gz"
    touch "${prefix}.vertices.gz"
    touch "${prefix}.edges.gz"
    touch "${prefix}.cov.gz"
    touch "${prefix}.modelcov.gz"
    touch "${prefix}.covse.gz"
    touch "${prefix}.log"
    """
}
