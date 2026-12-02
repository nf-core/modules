// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process BRACKEN_COMBINEBRACKENOUTPUTS {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a6/a6d09b0e5b1b85914e71349ba441a8714124b9d051c00a7a1bf9a5c05b84de24/data'
        : 'community.wave.seqera.io/library/bracken:3.1--6021086a4063653d'}"

    input:
    tuple val(meta), path(input)

    output:
    tuple val(meta), path("${prefix}.txt"), emit: txt
    tuple val("${task.process}"), val('bracken'), eval('bracken -v | cut -f2 -d"v"'), emit: versions_bracken, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def files = [input].flatten().collect { f -> "\"${f}\"" }.join(' ')
    """
    combine_bracken_outputs.py \\
        $args \\
        --files ${files} \\
        -o "${prefix}.txt"
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.txt"
    """
}
